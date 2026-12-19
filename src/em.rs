/*
 * Copyright (c) 2020-2024 COMBINE-lab.
 *
 * This file is part of alevin-fry
 * (see https://www.github.com/COMBINE-lab/alevin-fry).
 *
 * License: 3-clause BSD, see https://opensource.org/licenses/BSD-3-Clause
 */

#[allow(unused_imports)]
use crate::eq_class::IndexedEqList;
use crate::multinomial::Multinomial;
use crate::utils::EqClassPayload;
#[allow(unused_imports)]
use ahash::{AHasher, RandomState};
use rand::RngExt;
#[allow(unused_imports)]
use slog::info;
use std::collections::HashMap;
use std::f32;

//#[derive(Clone, Debug)]
//pub struct SalmonEQClass {
//    pub labels: Vec<u32>,
//    pub counts: u32,
//}

const _MIN_ALPHA: f32 = 1e-8;
const MIN_OUTPUT_ALPHA_F64: f64 = 0.01;
const ALPHA_CHECK_CUTOFF_F64: f64 = 1e-2;

const MIN_ITER: u32 = 2;
const MAX_ITER: u32 = 200;
const REL_DIFF_TOLERANCE_F64: f64 = 1e-5;
const SQUAREM_MIN_STEP: f64 = 1.0;
const SQUAREM_INIT_STEP_MAX: f64 = 4.0;
const SQUAREM_MSTEP: f64 = 4.0;
const SQUAREM_MAX_STEP: f64 = 1e6;
const SQUAREM_NORM_EPS: f64 = 1e-30;

/// Compact scratch vectors for monotone S3 SQUAREM and flat CSR connected-
/// component decomposition in `f64`.
///
/// Sized to the cell's ambiguous features rather than `num_alphas`, so idle
/// workers retain only a few kilobytes of L1/L2-friendly buffers and pay zero
/// per-cell heap allocations inside EM after warm-up.
#[derive(Debug, Default)]
struct SquaremWork {
    t0: Vec<f64>,
    t1: Vec<f64>,
    t2: Vec<f64>,
    tq: Vec<f64>,
    ts: Vec<f64>,
    uniq: Vec<f64>,
    // Flat CSR component-decomposition scratch (reused across cells).
    feats: Vec<u32>,
    parent: Vec<u32>,
    comp_id_of_root: Vec<u32>,
    comp_of_feat: Vec<u32>,
    comp_local_idx: Vec<u32>,
    comp_feat_counts: Vec<u32>,
    comp_feat_offsets: Vec<u32>,
    comp_feats_flat: Vec<u32>,
    cls_label_pool: Vec<u32>,
    cls_raw: Vec<(u32, u32, u32, f64)>, // (cid, pool_start, len, count)
    comp_cls_counts: Vec<u32>,
    comp_cls_offsets: Vec<u32>,
    comp_cls_flat: Vec<(u32, u32, f64)>, // (pool_start, len, count)
}

impl SquaremWork {
    fn resize_vectors(&mut self, len: usize) {
        self.t0.resize(len, 0.0);
        self.t1.resize(len, 0.0);
        self.t2.resize(len, 0.0);
        self.tq.resize(len, 0.0);
        self.ts.resize(len, 0.0);
        self.uniq.resize(len, 0.0);
    }
}

#[inline]
fn em_converged(prev: &[f64], next: &[f64]) -> bool {
    for (&a, &b) in prev.iter().zip(next.iter()) {
        if (b > ALPHA_CHECK_CUTOFF_F64 || a > ALPHA_CHECK_CUTOFF_F64)
            && (a - b).abs() > REL_DIFF_TOLERANCE_F64
        {
            return false;
        }
    }
    true
}

/// Run monotone S3 SQUAREM (Varadhan & Roland 2008) with adaptive trust-region
/// `step_max` in `f64` over a compact contiguous component `[0..k)`.
///
/// `t0[..k]` must hold the initial estimate on entry and holds the converged
/// estimate on exit. `t1, t2, tq, ts` are scratch slices of length `>= k`.
/// Returns the number of EM evaluations performed.
#[allow(clippy::too_many_arguments)]
fn run_squarem_compact<FStep, FLogLik>(
    k: usize,
    t0: &mut [f64],
    t1: &mut [f64],
    t2: &mut [f64],
    tq: &mut [f64],
    ts: &mut [f64],
    mut step_fn: FStep,
    mut loglik_fn: Option<FLogLik>,
) -> u32
where
    FStep: FnMut(&[f64], &mut [f64]),
    FLogLik: FnMut(&[f64]) -> Option<f64>,
{
    if k == 0 {
        return 0;
    }

    let mut evals: u32 = 0;
    let mut have_t1 = false;
    let mut step_max = SQUAREM_INIT_STEP_MAX;

    while evals < MAX_ITER {
        if !have_t1 {
            t1[..k].fill(0.0);
            step_fn(&t0[..k], &mut t1[..k]);
            evals += 1;

            if evals >= MIN_ITER && em_converged(&t0[..k], &t1[..k]) {
                t0[..k].copy_from_slice(&t1[..k]);
                break;
            }
            if evals >= MAX_ITER {
                t0[..k].copy_from_slice(&t1[..k]);
                break;
            }
        }
        have_t1 = false;

        t2[..k].fill(0.0);
        step_fn(&t1[..k], &mut t2[..k]);
        evals += 1;

        if evals >= MIN_ITER && em_converged(&t1[..k], &t2[..k]) {
            t0[..k].copy_from_slice(&t2[..k]);
            break;
        }
        if evals >= MAX_ITER {
            t0[..k].copy_from_slice(&t2[..k]);
            break;
        }

        let mut r2 = 0.0_f64;
        let mut v2 = 0.0_f64;
        let mut res_t1_t2_sq = 0.0_f64;
        for i in 0..k {
            let r = t1[i] - t0[i];
            let d = t2[i] - t1[i];
            let v = d - r;
            r2 += r * r;
            v2 += v * v;
            res_t1_t2_sq += d * d;
        }

        if v2 <= SQUAREM_NORM_EPS || r2 <= SQUAREM_NORM_EPS {
            t0[..k].copy_from_slice(&t2[..k]);
            continue;
        }
        let ratio = r2 / v2;
        if !ratio.is_finite() {
            t0[..k].copy_from_slice(&t2[..k]);
            continue;
        }
        let mut s = ratio.sqrt().clamp(SQUAREM_MIN_STEP, step_max);
        if s <= SQUAREM_MIN_STEP {
            t0[..k].copy_from_slice(&t2[..k]);
            continue;
        }
        let hit_step_max = s >= step_max;

        let sum_t2: f64 = t2[..k].iter().sum();
        let ll_t2 = loglik_fn.as_mut().and_then(|ll| ll(&t2[..k]));

        let mut accepted = false;
        for attempt in 0..2 {
            if s <= SQUAREM_MIN_STEP || evals >= MAX_ITER {
                break;
            }
            for i in 0..k {
                let r = t1[i] - t0[i];
                let v = (t2[i] - t1[i]) - r;
                let cand = t0[i] + 2.0 * s * r + s * s * v;
                tq[i] = if cand.is_finite() && cand > 0.0 {
                    cand
                } else {
                    0.0
                };
            }

            ts[..k].fill(0.0);
            step_fn(&tq[..k], &mut ts[..k]);
            evals += 1;

            let sum_ts: f64 = ts[..k].iter().sum();
            let mass_ok = sum_ts.is_finite()
                && sum_t2.is_finite()
                && (sum_ts - sum_t2).abs() <= 1e-6 * sum_t2.max(1.0);

            if let Some(ref mut ll) = loglik_fn {
                if mass_ok
                    && let (Some(v_ts), Some(v_t2)) = (ll(&ts[..k]), ll_t2)
                    && v_ts.is_finite()
                    && v_t2.is_finite()
                    && v_ts >= v_t2
                {
                    t0[..k].copy_from_slice(&ts[..k]);
                    accepted = true;
                    if attempt == 0 && hit_step_max {
                        step_max = (step_max * SQUAREM_MSTEP).min(SQUAREM_MAX_STEP);
                    }
                    break;
                }
            } else if mass_ok && evals < MAX_ITER {
                t1[..k].fill(0.0);
                step_fn(&ts[..k], &mut t1[..k]);
                evals += 1;

                let mut res_new_sq = 0.0_f64;
                for i in 0..k {
                    let d = t1[i] - ts[i];
                    res_new_sq += d * d;
                }
                if res_new_sq.is_finite() && res_new_sq <= res_t1_t2_sq {
                    t0[..k].copy_from_slice(&ts[..k]);
                    accepted = true;
                    if attempt == 0 && hit_step_max {
                        step_max = (step_max * SQUAREM_MSTEP).min(SQUAREM_MAX_STEP);
                    }
                    if evals >= MIN_ITER && em_converged(&t0[..k], &t1[..k]) {
                        t0[..k].copy_from_slice(&t1[..k]);
                        return evals;
                    }
                    have_t1 = true;
                    break;
                }
            }
            s = 0.5 * (s + 1.0);
        }

        if !accepted {
            t0[..k].copy_from_slice(&t2[..k]);
            step_max = (step_max * 0.5).max(SQUAREM_INIT_STEP_MAX);
        }
    }

    evals
}

#[inline]
fn uf_find(parent: &mut [u32], mut x: u32) -> u32 {
    while parent[x as usize] != x {
        let p = parent[x as usize];
        parent[x as usize] = parent[p as usize];
        x = p;
    }
    x
}

#[inline]
fn uf_union(parent: &mut [u32], a: u32, b: u32) {
    let ra = uf_find(parent, a);
    let rb = uf_find(parent, b);
    if ra != rb {
        if ra < rb {
            parent[rb as usize] = ra;
        } else {
            parent[ra as usize] = rb;
        }
    }
}

/// Solves a standard (non-USA, unit-weight) EM problem by decomposing the
/// ambiguous equivalence classes into independent connected components and
/// running monotone `f64` SQUAREM on each component independently using flat
/// reusable CSR buffers (zero per-cell heap allocations after warm-up).
///
/// Singleton-only features never interact with any ambiguous class and keep
/// their exact unique counts untouched. `access(idx, None)` reads the existing
/// singleton count for `idx`; `access(idx, Some(val))` stores the solved value.
#[allow(clippy::too_many_arguments)]
fn solve_standard_components<'a, I, FAccess>(
    multi_classes: I,
    num_alphas: usize,
    init_type: EmInitType,
    do_last_round: bool,
    work: &mut SquaremWork,
    mut access: FAccess,
) -> u32
where
    I: IntoIterator<Item = (&'a [u32], u32)>,
    FAccess: FnMut(u32, Option<f64>) -> f64,
{
    let SquaremWork {
        t0,
        t1,
        t2,
        tq,
        ts,
        uniq,
        feats,
        parent,
        comp_id_of_root,
        comp_of_feat,
        comp_local_idx,
        comp_feat_counts,
        comp_feat_offsets,
        comp_feats_flat,
        cls_label_pool,
        cls_raw,
        comp_cls_counts,
        comp_cls_offsets,
        comp_cls_flat,
    } = work;

    // Collect raw multi-label classes into flat label pool + span list in one pass.
    feats.clear();
    cls_label_pool.clear();
    cls_raw.clear();
    for (labels, count) in multi_classes {
        if labels.len() > 1 && count > 0 {
            let start = cls_label_pool.len() as u32;
            cls_label_pool.extend_from_slice(labels);
            feats.extend_from_slice(labels);
            cls_raw.push((0, start, labels.len() as u32, count as f64));
        }
    }
    if cls_raw.is_empty() {
        return 0;
    }

    feats.sort_unstable();
    feats.dedup();
    let n_feats = feats.len();

    // Union-find over 0..n_feats; also rewrite cls_label_pool in place to
    // indices in `0..n_feats` so we never binary-search a second time.
    parent.clear();
    parent.extend(0..n_feats as u32);
    for &(_, start, len, _) in cls_raw.iter() {
        let s = start as usize;
        let e = s + len as usize;
        let first = feats.binary_search(&cls_label_pool[s]).unwrap() as u32;
        cls_label_pool[s] = first;
        for slot in &mut cls_label_pool[s + 1..e] {
            let idx = feats.binary_search(slot).unwrap() as u32;
            *slot = idx;
            uf_union(parent, first, idx);
        }
    }

    // Assign compact component IDs in ascending order of minimum feature ID.
    comp_id_of_root.clear();
    comp_id_of_root.resize(n_feats, u32::MAX);
    comp_of_feat.clear();
    comp_of_feat.resize(n_feats, 0);
    comp_local_idx.clear();
    comp_local_idx.resize(n_feats, 0);
    comp_feat_counts.clear();

    for i in 0..n_feats {
        let root = uf_find(parent, i as u32) as usize;
        let cid = if comp_id_of_root[root] == u32::MAX {
            let id = comp_feat_counts.len() as u32;
            comp_id_of_root[root] = id;
            comp_feat_counts.push(0);
            id
        } else {
            comp_id_of_root[root]
        };
        comp_of_feat[i] = cid;
        comp_local_idx[i] = comp_feat_counts[cid as usize];
        comp_feat_counts[cid as usize] += 1;
    }

    // Build CSR of component feature lists.
    let n_comps = comp_feat_counts.len();
    comp_feat_offsets.clear();
    comp_feat_offsets.reserve(n_comps + 1);
    let mut acc = 0u32;
    for &c in comp_feat_counts.iter() {
        comp_feat_offsets.push(acc);
        acc += c;
    }
    comp_feat_offsets.push(acc);
    comp_feats_flat.clear();
    comp_feats_flat.resize(n_feats, 0);
    for i in 0..n_feats {
        let cid = comp_of_feat[i] as usize;
        let pos = comp_feat_offsets[cid] + comp_local_idx[i];
        comp_feats_flat[pos as usize] = feats[i];
    }

    // Remap class labels in place to component-local indices `0..comp_len` and
    // group classes by component in CSR layout.
    comp_cls_counts.clear();
    comp_cls_counts.resize(n_comps, 0);
    for (cid_slot, start, len, _) in cls_raw.iter_mut() {
        let s = *start as usize;
        let e = s + *len as usize;
        let cid = comp_of_feat[cls_label_pool[s] as usize];
        *cid_slot = cid;
        comp_cls_counts[cid as usize] += 1;
        for slot in &mut cls_label_pool[s..e] {
            *slot = comp_local_idx[*slot as usize];
        }
    }

    comp_cls_offsets.clear();
    comp_cls_offsets.reserve(n_comps + 1);
    let mut cls_acc = 0u32;
    for &c in comp_cls_counts.iter() {
        comp_cls_offsets.push(cls_acc);
        cls_acc += c;
    }
    comp_cls_offsets.push(cls_acc);
    comp_cls_flat.clear();
    comp_cls_flat.resize(cls_raw.len(), (0, 0, 0.0));
    comp_cls_counts.fill(0);
    for &(cid, start, len, count) in cls_raw.iter() {
        let c = cid as usize;
        let pos = (comp_cls_offsets[c] + comp_cls_counts[c]) as usize;
        comp_cls_counts[c] += 1;
        comp_cls_flat[pos] = (start, len, count);
    }

    let mut rng = rand::rng();
    let uni_prior = 1.0 / (num_alphas as f64);
    let mut total_evals = 0u32;

    for cid in 0..n_comps {
        let f_start = comp_feat_offsets[cid] as usize;
        let f_end = comp_feat_offsets[cid + 1] as usize;
        let g_feats = &comp_feats_flat[f_start..f_end];
        let k = g_feats.len();

        if t0.len() < k {
            t0.resize(k, 0.0);
            t1.resize(k, 0.0);
            t2.resize(k, 0.0);
            tq.resize(k, 0.0);
            ts.resize(k, 0.0);
            uniq.resize(k, 0.0);
        }

        for (li, &gf) in g_feats.iter().enumerate() {
            let u = access(gf, None);
            uniq[li] = u;
            t0[li] = match init_type {
                EmInitType::Uniform => uni_prior,
                EmInitType::Informative => (u + 0.5) * 1e-3,
                EmInitType::Random => rng.random::<f64>() + 1e-5,
            };
        }

        let c_start = comp_cls_offsets[cid] as usize;
        let c_end = comp_cls_offsets[cid + 1] as usize;
        let c_classes = &mut comp_cls_flat[c_start..c_end];
        if c_classes.len() > 1 {
            c_classes.sort_unstable_by(|a, b| {
                let la = &cls_label_pool[a.0 as usize..(a.0 + a.1) as usize];
                let lb = &cls_label_pool[b.0 as usize..(b.0 + b.1) as usize];
                la.cmp(lb)
            });
        }

        let uniq_slice = &uniq[..k];
        let pool = cls_label_pool.as_slice();
        let classes_ref = &*c_classes;

        let step_comp = |a_in: &[f64], a_out: &mut [f64]| {
            a_out.copy_from_slice(uniq_slice);
            for &(start, len, count) in classes_ref {
                let labels = &pool[start as usize..(start + len) as usize];
                let mut denom = 0.0_f64;
                for &l in labels {
                    denom += a_in[l as usize];
                }
                if denom > 0.0 {
                    let inv = count / denom;
                    for &l in labels {
                        let i = l as usize;
                        a_out[i] += a_in[i] * inv;
                    }
                }
            }
        };

        let ll_comp = |a: &[f64]| -> Option<f64> {
            let mut sum_a = 0.0_f64;
            for &v in a {
                if !v.is_finite() || v < 0.0 {
                    return None;
                }
                sum_a += v;
            }
            if sum_a <= 0.0 {
                return None;
            }
            let mut ll = 0.0_f64;
            let mut total_c = 0.0_f64;
            for (li, &u) in uniq_slice.iter().enumerate() {
                if u > 0.0 {
                    let v = a[li];
                    if v <= 0.0 {
                        return None;
                    }
                    total_c += u;
                    ll += u * v.ln();
                }
            }
            for &(start, len, count) in classes_ref {
                let labels = &pool[start as usize..(start + len) as usize];
                total_c += count;
                let mut denom = 0.0_f64;
                for &l in labels {
                    denom += a[l as usize];
                }
                if denom <= 0.0 || !denom.is_finite() {
                    return None;
                }
                ll += count * denom.ln();
            }
            Some(ll - total_c * sum_a.ln())
        };

        total_evals += run_squarem_compact(k, t0, t1, t2, tq, ts, step_comp, Some(ll_comp));

        if do_last_round {
            for v in &mut t0[..k] {
                if *v < MIN_OUTPUT_ALPHA_F64 {
                    *v = 0.0;
                }
            }
            t1[..k].fill(0.0);
            step_comp(&t0[..k], &mut t1[..k]);
            t0[..k].copy_from_slice(&t1[..k]);
        }

        for (li, &gf) in g_feats.iter().enumerate() {
            access(gf, Some(t0[li]));
        }
    }

    total_evals
}

/// Solves a coupled USA-mode EM problem by decomposing the gene-interaction
/// graph into independent connected components (packing each gene's S/U/A
/// states adjacently as `[3*j, 3*j+1, 3*j+2]`) and running residual-guarded
/// `f64` SQUAREM on each component independently using flat reusable CSR
/// buffers (zero per-cell heap allocations after warm-up).
#[allow(clippy::too_many_arguments)]
fn solve_usa_components<FAccess>(
    eqclasses: &IndexedEqList,
    cell_data: &[(u32, u32)],
    usa_offsets: (usize, usize),
    num_alphas: usize,
    init_type: EmInitType,
    do_last_round: bool,
    work: &mut SquaremWork,
    mut access: FAccess,
) -> u32
where
    FAccess: FnMut(u32, Option<f64>) -> f64,
{
    let (u_off, a_off) = usa_offsets;
    let decode_usa = |label: u32| -> (u32, u32) {
        let idx = label as usize;
        if idx >= a_off {
            ((idx - a_off) as u32, 2)
        } else if idx >= u_off {
            ((idx - u_off) as u32, 1)
        } else {
            (label, 0)
        }
    };
    let encode_usa = |gene: u32, state: u32| -> u32 {
        match state {
            0 => gene,
            1 => gene + u_off as u32,
            _ => gene + a_off as u32,
        }
    };

    let SquaremWork {
        t0,
        t1,
        t2,
        tq,
        ts,
        uniq,
        feats: genes,
        parent,
        comp_id_of_root,
        comp_of_feat: comp_of_gene,
        comp_local_idx: comp_local_gene,
        comp_feat_counts,
        comp_feat_offsets,
        comp_feats_flat,
        cls_label_pool,
        cls_raw,
        comp_cls_counts,
        comp_cls_offsets,
        comp_cls_flat,
    } = work;

    // Collect multi-label classes into flat pool; pack `(gene_id, state)` once.
    genes.clear();
    cls_label_pool.clear();
    cls_raw.clear();
    for &(eq_id, count) in cell_data {
        if count == 0 {
            continue;
        }
        let labels = eqclasses.refs_for_eqc(eq_id);
        if labels.len() > 1 {
            let start = cls_label_pool.len() as u32;
            for &l in labels {
                let (g, st) = decode_usa(l);
                genes.push(g);
                cls_label_pool.push((g << 2) | st);
            }
            cls_raw.push((0, start, labels.len() as u32, count as f64));
        }
    }
    if cls_raw.is_empty() {
        return 0;
    }

    genes.sort_unstable();
    genes.dedup();
    let n_genes = genes.len();

    // Union-find over 0..n_genes and rewrite pool entries to `(gi << 2) | st`
    // in place so we never binary-search a second time.
    parent.clear();
    parent.extend(0..n_genes as u32);
    for &(_, start, len, _) in cls_raw.iter() {
        let s = start as usize;
        let e = s + len as usize;
        let p0 = cls_label_pool[s];
        let first_g = genes.binary_search(&(p0 >> 2)).unwrap() as u32;
        cls_label_pool[s] = (first_g << 2) | (p0 & 3);
        for slot in &mut cls_label_pool[s + 1..e] {
            let p = *slot;
            let gi = genes.binary_search(&(p >> 2)).unwrap() as u32;
            *slot = (gi << 2) | (p & 3);
            uf_union(parent, first_g, gi);
        }
    }

    comp_id_of_root.clear();
    comp_id_of_root.resize(n_genes, u32::MAX);
    comp_of_gene.clear();
    comp_of_gene.resize(n_genes, 0);
    comp_local_gene.clear();
    comp_local_gene.resize(n_genes, 0);
    comp_feat_counts.clear();

    for i in 0..n_genes {
        let root = uf_find(parent, i as u32) as usize;
        let cid = if comp_id_of_root[root] == u32::MAX {
            let id = comp_feat_counts.len() as u32;
            comp_id_of_root[root] = id;
            comp_feat_counts.push(0);
            id
        } else {
            comp_id_of_root[root]
        };
        comp_of_gene[i] = cid;
        comp_local_gene[i] = comp_feat_counts[cid as usize];
        comp_feat_counts[cid as usize] += 1;
    }

    let n_comps = comp_feat_counts.len();
    comp_feat_offsets.clear();
    comp_feat_offsets.reserve(n_comps + 1);
    let mut acc = 0u32;
    for &c in comp_feat_counts.iter() {
        comp_feat_offsets.push(acc);
        acc += c;
    }
    comp_feat_offsets.push(acc);
    comp_feats_flat.clear();
    comp_feats_flat.resize(n_genes, 0);
    for i in 0..n_genes {
        let cid = comp_of_gene[i] as usize;
        let pos = comp_feat_offsets[cid] + comp_local_gene[i];
        comp_feats_flat[pos as usize] = genes[i];
    }

    // Rewrite pool entries to packed `(local_gene << 2) | state` so
    // `eff_usa_packed` uses 1-cycle shifts instead of `% 3`.
    comp_cls_counts.clear();
    comp_cls_counts.resize(n_comps, 0);
    for (cid_slot, start, len, _) in cls_raw.iter_mut() {
        let s = *start as usize;
        let e = s + *len as usize;
        let cid = comp_of_gene[(cls_label_pool[s] >> 2) as usize];
        *cid_slot = cid;
        comp_cls_counts[cid as usize] += 1;
        for slot in &mut cls_label_pool[s..e] {
            let p = *slot;
            let lg = comp_local_gene[(p >> 2) as usize];
            *slot = (lg << 2) | (p & 3);
        }
    }

    comp_cls_offsets.clear();
    comp_cls_offsets.reserve(n_comps + 1);
    let mut cls_acc = 0u32;
    for &c in comp_cls_counts.iter() {
        comp_cls_offsets.push(cls_acc);
        cls_acc += c;
    }
    comp_cls_offsets.push(cls_acc);
    comp_cls_flat.clear();
    comp_cls_flat.resize(cls_raw.len(), (0, 0, 0.0));
    comp_cls_counts.fill(0);
    for &(cid, start, len, count) in cls_raw.iter() {
        let c = cid as usize;
        let pos = (comp_cls_offsets[c] + comp_cls_counts[c]) as usize;
        comp_cls_counts[c] += 1;
        comp_cls_flat[pos] = (start, len, count);
    }

    #[inline(always)]
    fn eff_usa_packed(packed: u32, a: &[f64]) -> (usize, f64) {
        let st = (packed & 3) as usize;
        let base = ((packed >> 2) as usize) * 3;
        let eff = match st {
            0 => a[base] + a[base + 2],
            1 => a[base + 1] + a[base + 2],
            _ => a[base] + a[base + 1] + a[base + 2],
        };
        (base + st, eff)
    }

    let mut rng = rand::rng();
    let uni_prior = 1.0 / (num_alphas as f64);
    let mut total_evals = 0u32;

    for cid in 0..n_comps {
        let f_start = comp_feat_offsets[cid] as usize;
        let f_end = comp_feat_offsets[cid + 1] as usize;
        let g_list = &comp_feats_flat[f_start..f_end];
        let k = 3 * g_list.len();

        if t0.len() < k {
            t0.resize(k, 0.0);
            t1.resize(k, 0.0);
            t2.resize(k, 0.0);
            tq.resize(k, 0.0);
            ts.resize(k, 0.0);
            uniq.resize(k, 0.0);
        }

        for (lg, &g) in g_list.iter().enumerate() {
            for st in 0..3u32 {
                let li = 3 * lg + st as usize;
                let u = access(encode_usa(g, st), None);
                uniq[li] = u;
                t0[li] = match init_type {
                    EmInitType::Uniform => uni_prior,
                    EmInitType::Informative => (u + 0.5) * 1e-3,
                    EmInitType::Random => rng.random::<f64>() + 1e-5,
                };
            }
        }

        let c_start = comp_cls_offsets[cid] as usize;
        let c_end = comp_cls_offsets[cid + 1] as usize;
        let c_classes = &mut comp_cls_flat[c_start..c_end];
        if c_classes.len() > 1 {
            c_classes.sort_unstable_by(|a, b| {
                let la = &cls_label_pool[a.0 as usize..(a.0 + a.1) as usize];
                let lb = &cls_label_pool[b.0 as usize..(b.0 + b.1) as usize];
                la.cmp(lb)
            });
        }

        let uniq_slice = &uniq[..k];
        let pool = cls_label_pool.as_slice();
        let classes_ref = &*c_classes;

        let step_comp = |a_in: &[f64], a_out: &mut [f64]| {
            a_out.copy_from_slice(uniq_slice);
            for &(start, len, count) in classes_ref {
                let labels = &pool[start as usize..(start + len) as usize];
                let mut denom = 0.0_f64;
                for &p in labels {
                    denom += eff_usa_packed(p, a_in).1;
                }
                if denom > 0.0 {
                    let inv = count / denom;
                    for &p in labels {
                        let (idx, eff) = eff_usa_packed(p, a_in);
                        a_out[idx] += eff * inv;
                    }
                }
            }
        };

        total_evals += run_squarem_compact(
            k,
            t0,
            t1,
            t2,
            tq,
            ts,
            step_comp,
            None::<fn(&[f64]) -> Option<f64>>,
        );

        if do_last_round {
            for v in &mut t0[..k] {
                if *v < MIN_OUTPUT_ALPHA_F64 {
                    *v = 0.0;
                }
            }
            t1[..k].fill(0.0);
            step_comp(&t0[..k], &mut t1[..k]);
            t0[..k].copy_from_slice(&t1[..k]);
        }

        for (lg, &g) in g_list.iter().enumerate() {
            for st in 0..3u32 {
                access(encode_usa(g, st), Some(t0[3 * lg + st as usize]));
            }
        }
    }

    total_evals
}

#[derive(Copy, Clone)]
pub enum EmInitType {
    Informative,
    Uniform,
    Random,
}

/// Reusable storage for [`em_optimize_subset_with_scratch`].
///
/// Create one value per worker thread and reuse it across cells. The
/// bit-packed membership vector lets support construction append each alpha
/// index at most once without first collecting and sorting duplicate labels.
/// Dense alpha workspaces deliberately remain invocation-local so idle workers
/// do not retain a full gene-axis allocation.
#[derive(Debug, Default)]
pub(crate) struct EmSubsetScratch {
    support: Vec<u32>,
    support_membership: Vec<bool>,
    squarem: SquaremWork,
}

impl EmSubsetScratch {
    fn new(num_alphas: usize) -> Self {
        Self {
            support: Vec::new(),
            support_membership: vec![false; num_alphas],
            squarem: SquaremWork::default(),
        }
    }

    fn clear_support(&mut self) {
        for &index in &self.support {
            self.support_membership[index as usize] = false;
        }
        self.support.clear();
    }

    #[inline]
    fn mark_supported(&mut self, index: usize, num_alphas: usize) {
        assert!(
            index < num_alphas,
            "equivalence-class label {index} is outside {num_alphas} alphas"
        );
        if !self.support_membership[index] {
            self.support_membership[index] = true;
            self.support
                .push(u32::try_from(index).expect("alpha index does not fit in u32"));
        }
    }

    /// Populate the possible support for a cell. Counts are intentionally not
    /// consulted: the resulting superset can be reused when bootstrap
    /// replicates assign zero observations to some equivalence classes.
    fn prepare_support(
        &mut self,
        eqclasses: &IndexedEqList,
        cell_data: &[(u32, u32)],
        num_alphas: usize,
        usa_offsets: Option<(usize, usize)>,
    ) {
        self.clear_support();
        self.support_membership.resize(num_alphas, false);

        for (eq_id, _) in cell_data {
            for &label in eqclasses.refs_for_eqc(*eq_id) {
                let index = label as usize;
                self.mark_supported(index, num_alphas);
                if let Some((unspliced_offset, ambig_offset)) = usa_offsets {
                    if index >= ambig_offset {
                        self.mark_supported(index - unspliced_offset, num_alphas);
                        self.mark_supported(index - ambig_offset, num_alphas);
                    } else if index >= unspliced_offset {
                        self.mark_supported(index + unspliced_offset, num_alphas);
                    } else {
                        self.mark_supported(index + ambig_offset, num_alphas);
                    }
                }
            }
        }
        self.support.sort_unstable();
    }
}

/// The subset EM's dense storage, retained by one inference worker. Only
/// indices in the previous cell's possible support need clearing. This keeps
/// `infer` from allocating, zeroing and scanning the entire feature axis for
/// every cell; the EM arithmetic and stopping criteria remain unchanged.
#[derive(Default)]
pub(crate) struct SubsetInferenceCounts {
    support: EmSubsetScratch,
    values: Vec<f32>,
    unique_evidence: Vec<bool>,
    no_ambiguity: Vec<bool>,
}

impl SubsetInferenceCounts {
    pub(crate) fn optimize(
        &mut self,
        eqclasses: &IndexedEqList,
        cell_data: &[(u32, u32)],
        num_alphas: usize,
        usa_offsets: Option<(usize, usize)>,
    ) {
        // Clear before resizing: the axis can shrink between invocations.
        for &index in &self.support.support {
            let i = index as usize;
            self.values[i] = 0.0;
            self.unique_evidence[i] = false;
            self.no_ambiguity[i] = false;
        }
        self.values.resize(num_alphas, 0.0);
        self.unique_evidence.resize(num_alphas, false);
        self.no_ambiguity.resize(num_alphas, false);
        // Include the sibling statuses read by USA denominators, even if a
        // sibling is absent from every label or has zero count in this cell.
        self.support
            .prepare_support(eqclasses, cell_data, num_alphas, usa_offsets);
        em_optimize_subset_into(
            eqclasses,
            cell_data,
            &mut self.unique_evidence,
            &mut self.no_ambiguity,
            EmInitType::Informative,
            num_alphas,
            false,
            usa_offsets,
            &mut self.support,
            true,
            &mut self.values,
        );
    }

    pub(crate) fn write_nonzero(&mut self, indices: &mut Vec<usize>, values: &mut Vec<f32>) {
        indices.clear();
        values.clear();
        // `prepare_support` already sorts `support`, preserving the original
        // dense scan's increasing feature order.
        for &index in &self.support.support {
            let value = self.values[index as usize];
            if value > 0.0 {
                indices.push(index as usize);
                values.push(value);
            }
        }
    }
}

#[allow(dead_code)]
fn mean(data: &[f64]) -> Option<f64> {
    let sum = data.iter().sum::<f64>();
    let count = data.len();

    match count {
        positive if positive > 0 => Some(sum / count as f64),
        _ => None,
    }
}

#[allow(dead_code)]
fn std_deviation(data: &[f64]) -> Option<f64> {
    match (mean(data), data.len()) {
        (Some(data_mean), count) if count > 0 => {
            let variance = data
                .iter()
                .map(|value| {
                    let diff = data_mean - *value;

                    diff * diff
                })
                .sum::<f64>()
                / count as f64;

            Some(variance.sqrt())
        }
        _ => None,
    }
}

#[allow(dead_code)]
#[inline(always)]
fn spliced_idx_of(idx: u32, usa_offset: (usize, usize)) -> u32 {
    // if this index is ambiguous, subtract off
    // the ambig offset
    if idx as usize >= usa_offset.1 {
        idx - (usa_offset.1 as u32)
    } else if idx as usize >= usa_offset.0 {
        // otherwise, if it is unspliced, subtract
        // off the unspliced offset
        idx - (usa_offset.0 as u32)
    } else {
        // otherwise it is spliced, return it as is
        idx
    }
}

/// Based on the type of the index `idx` (spliced, unspliced or ambiguous)
/// get the appropriate count for this gene, status pair to use in the EM.
#[inline(always)]
fn get_abundance_for(idx: u32, alphas_in: &[f32], usa_offset: (usize, usize)) -> f32 {
    let index = idx as usize;
    // if this index is ambiguous, subtract off
    // the ambig offset
    if index >= usa_offset.1 {
        // in the ambiguous case, get the abundance
        // of spliced / unspliced / and ambiguous
        alphas_in[index - usa_offset.0] + // unspliced
        alphas_in[index - usa_offset.1] + // spliced
        alphas_in[index] // ambig
    } else if index >= usa_offset.0 {
        // in the unspliced case, get the abundance of
        // unspliced and ambiguous
        alphas_in[index + usa_offset.0] + // ambiguous
        alphas_in[index] // unspliced
    } else {
        // otherwise it is spliced, return it as is
        alphas_in[index + usa_offset.1] + // ambiguous
        alphas_in[index] // spliced
    }
}

#[cfg(test)]
#[inline(always)]
fn get_abundance_for_f64(idx: u32, alphas_in: &[f64], usa_offset: (usize, usize)) -> f64 {
    let index = idx as usize;
    if index >= usa_offset.1 {
        alphas_in[index - usa_offset.0] + alphas_in[index - usa_offset.1] + alphas_in[index]
    } else if index >= usa_offset.0 {
        alphas_in[index + usa_offset.0] + alphas_in[index]
    } else {
        alphas_in[index + usa_offset.1] + alphas_in[index]
    }
}

#[allow(dead_code)]
pub(crate) fn em_update_subset(
    alphas_in: &[f32],
    alphas_out: &mut [f32],
    eqclasses: &IndexedEqList,
    cell_data: &[(u32, u32)], // indices into eqclasses relevant for this cell
) {
    for (i, count) in cell_data {
        let labels = eqclasses.refs_for_eqc(*i);

        if labels.len() > 1 {
            let mut denominator: f32 = 0.0;
            for label in labels {
                denominator += alphas_in[*label as usize];
            }

            if denominator > 0.0 {
                let inv_denominator = *count as f32 / denominator;
                for label in labels {
                    let index = *label as usize;
                    let count = alphas_in[index] * inv_denominator;
                    alphas_out[index] += count;
                }
            }
        } else {
            let tidx = labels.first().expect("can't extract labels");
            alphas_out[*tidx as usize] += *count as f32;
        }
    }
}

#[cfg(test)]
fn em_update_subset_f64(
    alphas_in: &[f64],
    alphas_out: &mut [f64],
    eqclasses: &IndexedEqList,
    cell_data: &[(u32, u32)],
) {
    for &(i, count) in cell_data {
        if count == 0 {
            continue;
        }
        let labels = eqclasses.refs_for_eqc(i);
        if labels.len() > 1 {
            let mut denominator = 0.0_f64;
            for &label in labels {
                denominator += alphas_in[label as usize];
            }
            if denominator > 0.0 {
                let inv_denominator = (count as f64) / denominator;
                for &label in labels {
                    let index = label as usize;
                    alphas_out[index] += alphas_in[index] * inv_denominator;
                }
            }
        } else {
            let tidx = labels.first().expect("can't extract labels");
            alphas_out[*tidx as usize] += count as f64;
        }
    }
}

#[allow(dead_code)]
pub(crate) fn em_update_subset_usa(
    alphas_in: &[f32],
    alphas_out: &mut [f32],
    eqclasses: &IndexedEqList,
    cell_data: &[(u32, u32)], // indices into eqclasses relevant for this cell
    usa_offsets: (usize, usize),
) {
    for (i, count) in cell_data {
        let labels = eqclasses.refs_for_eqc(*i);

        if labels.len() > 1 {
            let mut denominator: f32 = 0.0;
            for label in labels {
                denominator += get_abundance_for(*label, alphas_in, usa_offsets);
            }

            if denominator > 0.0 {
                let inv_denominator = *count as f32 / denominator;
                for label in labels {
                    let count = get_abundance_for(*label, alphas_in, usa_offsets) * inv_denominator;
                    let index = *label as usize;
                    alphas_out[index] += count;
                }
            }
        } else {
            let tidx = labels.first().expect("can't extract labels");
            alphas_out[*tidx as usize] += *count as f32;
        }
    }
}

#[cfg(test)]
fn em_update_subset_usa_f64(
    alphas_in: &[f64],
    alphas_out: &mut [f64],
    eqclasses: &IndexedEqList,
    cell_data: &[(u32, u32)],
    usa_offsets: (usize, usize),
) {
    for &(i, count) in cell_data {
        if count == 0 {
            continue;
        }
        let labels = eqclasses.refs_for_eqc(i);
        if labels.len() > 1 {
            let mut denominator = 0.0_f64;
            for &label in labels {
                denominator += get_abundance_for_f64(label, alphas_in, usa_offsets);
            }
            if denominator > 0.0 {
                let inv_denominator = (count as f64) / denominator;
                for &label in labels {
                    let eff = get_abundance_for_f64(label, alphas_in, usa_offsets);
                    alphas_out[label as usize] += eff * inv_denominator;
                }
            }
        } else {
            let tidx = labels.first().expect("can't extract labels");
            alphas_out[*tidx as usize] += count as f64;
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub fn em_optimize_subset(
    eqclasses: &IndexedEqList,
    cell_data: &[(u32, u32)], // indices into eqclasses relevant for this cell
    unique_evidence: &mut [bool],
    no_ambiguity: &mut [bool],
    init_type: EmInitType,
    num_alphas: usize,
    only_unique: bool,
    usa_offsets: Option<(usize, usize)>,
    _log: &slog::Logger,
) -> Vec<f32> {
    let mut scratch = EmSubsetScratch::new(num_alphas);
    em_optimize_subset_with_scratch(
        eqclasses,
        cell_data,
        unique_evidence,
        no_ambiguity,
        init_type,
        num_alphas,
        only_unique,
        usa_offsets,
        _log,
        &mut scratch,
    )
}

/// Optimize one cell while reusing worker-local allocation buffers.
#[allow(clippy::too_many_arguments)]
pub(crate) fn em_optimize_subset_with_scratch(
    eqclasses: &IndexedEqList,
    cell_data: &[(u32, u32)],
    unique_evidence: &mut [bool],
    no_ambiguity: &mut [bool],
    init_type: EmInitType,
    num_alphas: usize,
    only_unique: bool,
    usa_offsets: Option<(usize, usize)>,
    _log: &slog::Logger,
    scratch: &mut EmSubsetScratch,
) -> Vec<f32> {
    em_optimize_subset_impl(
        eqclasses,
        cell_data,
        unique_evidence,
        no_ambiguity,
        init_type,
        num_alphas,
        only_unique,
        usa_offsets,
        scratch,
        false,
    )
}

#[allow(clippy::too_many_arguments)]
fn em_optimize_subset_impl(
    eqclasses: &IndexedEqList,
    cell_data: &[(u32, u32)],
    unique_evidence: &mut [bool],
    no_ambiguity: &mut [bool],
    init_type: EmInitType,
    num_alphas: usize,
    only_unique: bool,
    usa_offsets: Option<(usize, usize)>,
    scratch: &mut EmSubsetScratch,
    support_is_prepared: bool,
) -> Vec<f32> {
    let mut alphas_out: Vec<f32> = vec![0.0; num_alphas];
    em_optimize_subset_into(
        eqclasses,
        cell_data,
        unique_evidence,
        no_ambiguity,
        init_type,
        num_alphas,
        only_unique,
        usa_offsets,
        scratch,
        support_is_prepared,
        &mut alphas_out,
    );
    alphas_out
}

#[allow(clippy::too_many_arguments)]
fn em_optimize_subset_into(
    eqclasses: &IndexedEqList,
    cell_data: &[(u32, u32)],
    unique_evidence: &mut [bool],
    no_ambiguity: &mut [bool],
    init_type: EmInitType,
    num_alphas: usize,
    only_unique: bool,
    usa_offsets: Option<(usize, usize)>,
    scratch: &mut EmSubsetScratch,
    support_is_prepared: bool,
    alphas_out: &mut [f32],
) {
    let mut needs_em = false;
    for &(i, count) in cell_data {
        let labels = eqclasses.refs_for_eqc(i);
        if labels.len() == 1 {
            let idx = labels.first().expect("can't extract labels");
            alphas_out[*idx as usize] += count as f32;
            unique_evidence[*idx as usize] = true;
        } else {
            for &idx in labels {
                no_ambiguity[idx as usize] = false;
            }
            needs_em = true;
        }
    }

    // if we are just pulling out unique counts
    // or there were no multi-mapping reads, then
    // we're done
    if only_unique || !needs_em {
        return;
    }

    let _ = support_is_prepared;
    let squarem = &mut scratch.squarem;
    let access = |idx: u32, val_opt: Option<f64>| match val_opt {
        None => alphas_out[idx as usize] as f64,
        Some(val) => {
            alphas_out[idx as usize] = if val < MIN_OUTPUT_ALPHA_F64 {
                0.0_f32
            } else {
                val as f32
            };
            0.0
        }
    };
    match usa_offsets {
        Some(otup) => {
            solve_usa_components(
                eqclasses, cell_data, otup, num_alphas, init_type, true, squarem, access,
            );
        }
        None => {
            solve_standard_components(
                cell_data
                    .iter()
                    .map(|&(eq_id, count)| (eqclasses.refs_for_eqc(eq_id), count)),
                num_alphas,
                init_type,
                true,
                squarem,
                access,
            );
        }
    }
}

pub fn em_update<P: EqClassPayload>(
    alphas_in: &[f32],
    alphas_out: &mut [f32],
    eqclasses: &HashMap<Vec<u32>, P, ahash::RandomState>,
) {
    // loop over all the eqclasses
    for (labels, payload) in eqclasses {
        let count = payload.count();
        if labels.len() > 1 {
            let mut denominator: f32 = 0.0;
            for label in labels {
                denominator += alphas_in[*label as usize];
            }

            if denominator > 0.0 {
                let inv_denominator = count as f32 / denominator;
                for label in labels {
                    let index = *label as usize;
                    let count = alphas_in[index] * inv_denominator;
                    alphas_out[index] += count;
                }
            }
        } else {
            let tidx = labels.first().expect("can't extract labels");
            alphas_out[*tidx as usize] += count as f32;
        }
    }
}

#[cfg(test)]
fn em_update_f64<P: EqClassPayload>(
    alphas_in: &[f64],
    alphas_out: &mut [f64],
    eqclasses: &HashMap<Vec<u32>, P, ahash::RandomState>,
) {
    for (labels, payload) in eqclasses {
        let count = payload.count();
        if count == 0 {
            continue;
        }
        if labels.len() > 1 {
            let mut denominator = 0.0_f64;
            for &label in labels {
                denominator += alphas_in[label as usize];
            }
            if denominator > 0.0 {
                let inv_denominator = (count as f64) / denominator;
                for &label in labels {
                    let index = label as usize;
                    alphas_out[index] += alphas_in[index] * inv_denominator;
                }
            }
        } else {
            let tidx = labels.first().expect("can't extract labels");
            alphas_out[*tidx as usize] += count as f64;
        }
    }
}

#[cfg(test)]
fn loglik_hash_f64<P: EqClassPayload>(
    alphas: &[f64],
    support: &[u32],
    eqclasses: &HashMap<Vec<u32>, P, ahash::RandomState>,
) -> Option<f64> {
    let mut sum_alpha = 0.0_f64;
    for &idx in support {
        let a = alphas[idx as usize];
        if !a.is_finite() || a < 0.0 {
            return None;
        }
        sum_alpha += a;
    }
    if sum_alpha <= 0.0 {
        return None;
    }
    let mut ll = 0.0_f64;
    let mut total_count = 0.0_f64;
    for (labels, payload) in eqclasses {
        let count = payload.count();
        if count == 0 {
            continue;
        }
        let c = count as f64;
        total_count += c;
        let mut denom = 0.0_f64;
        for &label in labels {
            denom += alphas[label as usize];
        }
        if denom <= 0.0 || !denom.is_finite() {
            return None;
        }
        ll += c * denom.ln();
    }
    Some(ll - total_count * sum_alpha.ln())
}

pub fn em_optimize<P: EqClassPayload>(
    eqclasses: &HashMap<Vec<u32>, P, ahash::RandomState>,
    unique_evidence: &mut [bool],
    no_ambiguity: &mut [bool],
    init_type: EmInitType,
    num_alphas: usize,
    only_unique: bool,
    _log: &slog::Logger,
) -> Vec<f32> {
    let mut out: Vec<f32> = vec![0.0; num_alphas];
    let mut needs_em = false;

    for (labels, payload) in eqclasses {
        let count = payload.count();
        if labels.len() == 1 {
            let idx = *labels.first().expect("can't extract labels") as usize;
            out[idx] += count as f32;
            unique_evidence[idx] = true;
        } else {
            needs_em = true;
            for &idx in labels {
                no_ambiguity[idx as usize] = false;
            }
        }
    }

    if only_unique || !needs_em {
        return out;
    }

    let mut work = SquaremWork::default();
    solve_standard_components(
        eqclasses
            .iter()
            .map(|(labels, payload)| (labels.as_slice(), payload.count())),
        num_alphas,
        init_type,
        false,
        &mut work,
        |idx, val_opt| match val_opt {
            None => out[idx as usize] as f64,
            Some(val) => {
                out[idx as usize] = if val < MIN_OUTPUT_ALPHA_F64 {
                    0.0_f32
                } else {
                    val as f32
                };
                0.0
            }
        },
    );

    out
}

/// One cell's counts on a feature axis (genes, or probes at probe level),
/// held by a worker and reused for every cell it resolves.
///
/// `em_optimize` allocates and scans a dense output vector over the whole axis
/// for every cell, although a cell only touches the features its own
/// equivalence classes name. Here `values` spans the axis once per worker, and
/// every per-cell pass walks only `support`: the features this cell's classes
/// name. Ambiguous equivalence classes are decomposed into independent
/// connected components and solved in compact L1-resident `f64` SQUAREM
/// buffers. Every method that starts a cell (`reset`, `unique_counts`, `em`,
/// and the resolvers that fill a `SparseCellCounts`) forgets the previous one
/// first.
#[derive(Default)]
pub struct SparseCellCounts {
    values: Vec<f32>,
    squarem: SquaremWork,
    in_support: Vec<bool>,
    support: Vec<u32>,
}

impl SparseCellCounts {
    /// Forgets the previous cell and sizes the axis to `num_features`.
    pub fn reset(&mut self, num_features: usize) {
        for &index in &self.support {
            let index = index as usize;
            self.values[index] = 0.0;
            self.in_support[index] = false;
        }
        self.support.clear();
        self.values.resize(num_features, 0.0);
        self.in_support.resize(num_features, false);
    }

    #[inline]
    fn mark(&mut self, index: usize) {
        if !self.in_support[index] {
            self.in_support[index] = true;
            self.support
                .push(u32::try_from(index).expect("feature index does not fit in u32"));
        }
    }

    /// Adds `count` to feature `index`.
    #[inline]
    pub fn add(&mut self, index: usize, count: f32) {
        self.mark(index);
        self.values[index] += count;
    }

    /// Forgets the previous cell and counts the classes that name a single
    /// feature, over an axis of `num_features`, as
    /// `em_optimize(.., only_unique = true)` does.
    pub fn unique_counts<P: EqClassPayload>(
        &mut self,
        eqclasses: &HashMap<Vec<u32>, P, ahash::RandomState>,
        num_features: usize,
    ) {
        self.reset(num_features);
        for (labels, payload) in eqclasses {
            if let [index] = labels[..] {
                self.add(index as usize, payload.count() as f32);
            }
        }
    }

    /// Forgets the previous cell and runs `em_optimize(.., only_unique = false)`
    /// over this cell's support, on an axis of `num_alphas` features.
    ///
    /// For uniform and informative initializations the result is bit-identical
    /// to `em_optimize`.
    pub fn em<P: EqClassPayload>(
        &mut self,
        eqclasses: &HashMap<Vec<u32>, P, ahash::RandomState>,
        init_type: EmInitType,
        num_alphas: usize,
    ) {
        self.reset(num_alphas);

        let mut needs_em = false;
        for (labels, payload) in eqclasses {
            if let [index] = labels[..] {
                self.add(index as usize, payload.count() as f32);
            } else {
                needs_em = true;
                for &index in labels {
                    self.mark(index as usize);
                }
            }
        }

        if !needs_em {
            return;
        }

        let Self {
            values, squarem, ..
        } = self;

        solve_standard_components(
            eqclasses
                .iter()
                .map(|(labels, payload)| (labels.as_slice(), payload.count())),
            num_alphas,
            init_type,
            false,
            squarem,
            |idx, val_opt| match val_opt {
                None => values[idx as usize] as f64,
                Some(val) => {
                    values[idx as usize] = if val < MIN_OUTPUT_ALPHA_F64 {
                        0.0_f32
                    } else {
                        val as f32
                    };
                    0.0
                }
            },
        );
    }

    /// Writes this cell's nonzero counts to `ind`/`vals` in increasing
    /// feature order, and returns their maximum and sum. These are exactly
    /// the entries, order and floating-point sum of a scan over the dense
    /// vector: the entries skipped here are all zero.
    pub fn write_nonzero(&mut self, ind: &mut Vec<usize>, vals: &mut Vec<f32>) -> (f32, f32) {
        self.support.sort_unstable();
        ind.clear();
        vals.clear();
        let mut max = 0.0f32;
        let mut sum = 0.0f32;
        for &index in &self.support {
            let c = self.values[index as usize];
            if c > max {
                max = c;
            }
            sum += c;
            if c > 0.0 {
                ind.push(index as usize);
                vals.push(c);
            }
        }
        (max, sum)
    }

    /// The counts as a dense vector over the axis `reset` last sized.
    pub fn to_dense(&self) -> Vec<f32> {
        let mut dense = vec![0.0f32; self.values.len()];
        for &index in &self.support {
            dense[index as usize] = self.values[index as usize];
        }
        dense
    }
}

#[allow(clippy::too_many_arguments)]
fn run_bootstrap_subset_with_scratch(
    eqclasses: &IndexedEqList,
    cell_data: &[(u32, u32)],
    num_alphas: u32,
    num_bootstraps: u32,
    _init_uniform: bool,
    summary_stat: bool,
    _log: &slog::Logger,
    scratch: &mut EmSubsetScratch,
) -> Vec<Vec<f32>> {
    // the population sample size
    let total_fragments: usize = cell_data.iter().map(|x| x.1 as usize).sum();
    assert!(
        total_fragments > 0,
        "Cannot bootstrap from a sample with 0 counts."
    );

    let num_alphas_us = num_alphas as usize;
    let mut unique_evidence = vec![false; num_alphas_us];
    let mut no_ambiguity = vec![false; num_alphas_us];

    let mut alphas_sum: Vec<f32> = vec![0.0; num_alphas_us];
    let mut alphas_square_sum: Vec<f32> = vec![0.0; num_alphas_us];
    let mut sample_mean: Vec<f32> = vec![0.0; num_alphas_us];
    let mut sample_var: Vec<f32> = vec![0.0; num_alphas_us];

    // define the sampling weights for our multinomial
    let eq_counts: Vec<u32> = cell_data.iter().map(|x| x.1).collect();
    let mut dist = Multinomial::new(eq_counts, total_fragments).unwrap();

    // store bootstraps
    let mut bootstrap_counts = Vec::with_capacity(cell_data.len());

    // store bootstraps
    let num_output_bs = if summary_stat {
        2usize
    } else {
        num_bootstraps as usize
    };
    let mut bootstraps = Vec::with_capacity(num_output_bs);

    // A bootstrap changes equivalence-class counts, not the classes or their
    // labels. Compute the cell's possible support once and reuse that safe
    // superset even when a replicate assigns zero observations to every class
    // containing a particular gene.
    scratch.prepare_support(eqclasses, cell_data, num_alphas_us, None);

    // bootstrap loop starts
    // let mut old_resampled_counts = Vec::new();
    let mut rnd = rand::rng();
    for _bs_num in 0..num_bootstraps {
        // resample from multinomial
        let resampled_counts = dist.sample_u32(&mut rnd);
        for (idx, (eq_id, _orig_count)) in cell_data.iter().enumerate() {
            bootstrap_counts.push((*eq_id, resampled_counts[idx]));
        }

        let alphas = em_optimize_subset_impl(
            eqclasses,
            &bootstrap_counts[..], // indices into eqclasses relevant for this cell
            &mut unique_evidence,
            &mut no_ambiguity,
            EmInitType::Random,
            num_alphas_us,
            false, // only unique
            None,
            scratch,
            true,
        );

        // clear out for the next iteration.
        bootstrap_counts.clear();

        let est_frags: f32 = alphas.iter().sum();
        assert!(est_frags > 0.0, "Alpha sum is too small");
        // if we are collecting summary stats, we'll need these
        if summary_stat {
            for i in 0..num_alphas_us {
                alphas_sum[i] += alphas[i];
                alphas_square_sum[i] += alphas[i] * alphas[i];
            }
        } else {
            // otherwise, just push the bootstrap
            bootstraps.push(alphas.clone());
        }
    }

    // if we are only providing summary stats, then
    // do that computation here.
    if summary_stat {
        for i in 0..num_alphas_us {
            let mean_alpha = alphas_sum[i] / num_bootstraps as f32;
            sample_mean[i] = mean_alpha;
            sample_var[i] =
                (alphas_square_sum[i] / num_bootstraps as f32) - (mean_alpha * mean_alpha);
        }

        bootstraps.push(sample_mean);
        bootstraps.push(sample_var);
    }

    bootstraps
}

pub fn run_bootstrap<P: EqClassPayload>(
    eqclasses: &HashMap<Vec<u32>, P, ahash::RandomState>,
    num_bootstraps: u32,
    gene_alpha: &[f32],
    // unique_evidence: &mut Vec<bool>,
    // no_ambiguity: &mut Vec<bool>,
    // num_alphas: usize,
    // only_unique: bool,
    _init_uniform: bool,
    summary_stat: bool,
    _log: &slog::Logger,
) -> Vec<Vec<f32>> {
    let mut scratch = EmSubsetScratch::new(gene_alpha.len());
    run_bootstrap_with_scratch(
        eqclasses,
        num_bootstraps,
        gene_alpha,
        _init_uniform,
        summary_stat,
        _log,
        &mut scratch,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn run_bootstrap_with_scratch<P: EqClassPayload>(
    eqclasses: &HashMap<Vec<u32>, P, ahash::RandomState>,
    num_bootstraps: u32,
    gene_alpha: &[f32],
    _init_uniform: bool,
    summary_stat: bool,
    _log: &slog::Logger,
    scratch: &mut EmSubsetScratch,
) -> Vec<Vec<f32>> {
    // This function is just a thin wrapper around run_bootstrap_subset.
    // Here, we convert the hashmap to an `IndexedEqList`, we map the
    // counts to a `Vec<(u32, u32)>` representing the equivalence class
    // indices and counts for this cell's data.

    // NOTE: This working properly relies on iteration over a static hash
    // yielding the key value pairs in the same order.  This isn't generally
    // true between runs (b/c of how rust initalizes hashes), but within the
    // same run and over the same hash table (as here), it should always hold.
    let eql = IndexedEqList::init_from_hash(eqclasses, gene_alpha.len());

    // since this is a local (not global) eq-list, the cell data is just
    // the indices of all equivalence classes and their corresponding counts.
    let cell_data: Vec<(u32, u32)> = eqclasses
        .iter()
        .enumerate()
        .map(|(idx, (_labels, payload))| {
            let count = payload.count();
            (idx as u32, count)
        })
        .collect();

    // now that we have the `IndexedEqList` representation of this data, just
    // run that version of the bootstrap function and return the result.
    run_bootstrap_subset_with_scratch(
        &eql,
        &cell_data[..],
        gene_alpha.len() as u32,
        num_bootstraps,
        _init_uniform,
        summary_stat,
        _log,
        scratch,
    )
}

/*
#[allow(dead_code)]
pub fn run_bootstrap_old(
    eqclasses: &HashMap<Vec<u32>, u32, ahash::RandomState>,
    num_bootstraps: u32,
    gene_alpha: &[f32],
    // unique_evidence: &mut Vec<bool>,
    // no_ambiguity: &mut Vec<bool>,
    // num_alphas: usize,
    // only_unique: bool,
    init_uniform: bool,
    summary_stat: bool,
    _log: &slog::Logger,
) -> Vec<Vec<f32>> {
    let mut total_fragments = 0u64;

    // println!("In bootstrapping");

    let mut alphas: Vec<f32> = vec![0.0; gene_alpha.len()];
    let mut alphas_mean: Vec<f32> = vec![0.0; gene_alpha.len()];
    let mut alphas_square: Vec<f32> = vec![0.0; gene_alpha.len()];
    let mut sample_mean: Vec<f32> = vec![0.0; gene_alpha.len()];
    let mut sample_var: Vec<f32> = vec![0.0; gene_alpha.len()];
    let mut alphas_prime: Vec<f32> = vec![0.0; gene_alpha.len()];
    // let mut means: Vec<f32> = vec![0.0; gene_alpha.len()];
    // let mut square_means: Vec<f32> = vec![0.0; gene_alpha.len()];

    // make discrete distribution of the eqclass counts
    // hash map to serialize the eqclasses
    // eqclasses_serialize : id -> label
    // eqclasses : label -> count
    let mut eq_counts = Vec::new();
    let mut eqclasses_serialize: HashMap<usize, Vec<u32>> = HashMap::new();

    for (idx, (labels, count)) in eqclasses.iter().enumerate() {
        eq_counts.push(*count);
        total_fragments += *count as u64;
        eqclasses_serialize
            .entry(idx)
            .or_insert_with(|| labels.to_vec());
    }

    // println!("total fragments {:?}", total_fragments);

    // a new hashmap to be updated in each bootstrap
    let s = ahash::RandomState::with_seeds(2u64, 7u64, 1u64, 8u64);
    let mut eqclass_bootstrap: HashMap<Vec<u32>, u32, ahash::RandomState> = HashMap::with_hasher(s);
    // define a multinomial
    let mut dist = Multinomial::new(eq_counts, total_fragments as usize).unwrap();

    // store bootstraps
    let mut bootstraps = Vec::new();

    // bootstrap loop starts
    // let mut old_resampled_counts = Vec::new();
    let mut rnd = rand::rng();
    for _bs_num in 0..num_bootstraps {
        // resample from multinomial
        let resampled_counts = dist.sample_u32(&mut rnd);

        for (eq_id, labels) in &eqclasses_serialize {
            eqclass_bootstrap.insert(labels.to_vec(), resampled_counts[*eq_id]);
            // eqclass_bootstrap
            //     .entry(labels.to_vec())
            //     .or_insert(resampled_counts[*eq_id].round() as u32);
        }

        // fill new alpha
        for i in 0..gene_alpha.len() {
            if init_uniform {
                alphas[i] = 1.0 / gene_alpha.len() as f32;
            } else {
                alphas[i] = (gene_alpha[i] + 0.5) * 1e-3;
            }
        }

        // let alpha_sum : f32 = alphas.iter().sum();
        // println!("Bootstrap num ... {:?}, alpha_sum ... {:?}", _bs_num, alpha_sum);

        let mut it_num: u32 = 0;
        let mut converged: bool = false;
        while it_num < MIN_ITER || (it_num < MAX_ITER && !converged) {
            // perform one round of em update
            em_update(&alphas, &mut alphas_prime, &eqclass_bootstrap);

            converged = true;
            let mut max_rel_diff = -f64::INFINITY;

            for index in 0..gene_alpha.len() {
                if alphas_prime[index] > ALPHA_CHECK_CUTOFF {
                    let diff = alphas[index] - alphas_prime[index];
                    let rel_diff = diff.abs();

                    max_rel_diff = match rel_diff > max_rel_diff as f32 {
                        true => rel_diff,
                        false => max_rel_diff as f32,
                    } as f64;

                    if rel_diff > REL_DIFF_TOLERANCE {
                        converged = false;
                    }
                } // end- in>out if

                alphas[index] = alphas_prime[index];
                alphas_prime[index] = 0.0_f32;
            } //end-for

            it_num += 1;
        }

        // update too small alphas
        alphas.iter_mut().for_each(|alpha| {
            if *alpha < MIN_ALPHA {
                *alpha = 0.0_f32;
            }
        });

        let alphas_sum: f32 = alphas.iter().sum();
        assert!(alphas_sum > 0.0, "Alpha Sum too small");
        if summary_stat {
            for i in 0..gene_alpha.len() {
                alphas_mean[i] += alphas[i];
                alphas_square[i] += alphas[i] * alphas[i];
            }
        } else {
            bootstraps.push(alphas.clone());
        }
        // println!("After alpha sum: {:?}, it_num: {:?}", alphas_sum, it_num);
        // old_resampled_counts = resampled_counts.clone();
    }
    if summary_stat {
        for i in 0..gene_alpha.len() {
            let mean_alpha = alphas_mean[i] / num_bootstraps as f32;
            sample_mean[i] = mean_alpha;
            sample_var[i] = (alphas_square[i] / num_bootstraps as f32) - (mean_alpha * mean_alpha);
        }

        bootstraps.push(sample_mean);
        bootstraps.push(sample_var);
    }

    bootstraps
}
*/

//em tailored for long read dataset
pub fn em_update_long_read<P: EqClassPayload>(
    alphas_in: &[f32],
    alphas_out: &mut [f32],
    eqclasses_prob: &HashMap<Vec<u32>, P, ahash::RandomState>,
) {
    // loop over all the eqclasses
    for (labels, payload) in eqclasses_prob {
        let count = payload.count();
        if labels.len() > 1 {
            let probs = payload.probs();
            let mut denominator: f32 = 0.0;
            let mut avg_probs: Vec<f32> = Vec::with_capacity(labels.len());
            for (tx_idx, label) in labels.iter().enumerate() {
                let sum_prob: f64 = (0..count as usize).map(|i| probs[i][tx_idx]).sum();
                let avg_prob: f32 = sum_prob as f32 / count as f32;
                avg_probs.push(avg_prob);
                denominator += alphas_in[*label as usize] * avg_prob;
            }

            if denominator > 0.0 {
                let inv_denominator = (count as f32) / denominator;
                for (tx_idx, label) in labels.iter().enumerate() {
                    let index = *label as usize;
                    let count = alphas_in[index] * avg_probs[tx_idx] * inv_denominator;
                    alphas_out[index] += count;
                }
            }
        } else {
            let tidx = labels.first().expect("can't extract labels");
            alphas_out[*tidx as usize] += count as f32;
        }
    }
}

pub fn em_optimize_long_read<P: EqClassPayload>(
    eqclasses_prob: &HashMap<Vec<u32>, P, ahash::RandomState>,
    unique_evidence: &mut [bool],
    no_ambiguity: &mut [bool],
    init_type: EmInitType,
    num_alphas: usize,
    only_unique: bool,
    _log: &slog::Logger,
) -> Vec<f32> {
    let mut out: Vec<f32> = vec![0.0; num_alphas];
    let mut uniq_f64: HashMap<u32, f64, ahash::RandomState> =
        HashMap::with_hasher(ahash::RandomState::with_seeds(2, 7, 1, 8));
    let mut needs_em = false;

    for (labels, payload) in eqclasses_prob {
        if labels.len() == 1 {
            let idx = *labels.first().expect("can't extract labels");
            let v = uniq_f64.entry(idx).or_insert(0.0);
            *v += payload.count() as f64;
            out[idx as usize] = *v as f32;
            unique_evidence[idx as usize] = true;
        } else {
            needs_em = true;
            for &idx in labels {
                no_ambiguity[idx as usize] = false;
            }
        }
    }

    if only_unique || !needs_em {
        if !only_unique {
            for (&idx, &v) in &uniq_f64 {
                if v < MIN_OUTPUT_ALPHA_F64 {
                    out[idx as usize] = 0.0_f32;
                }
            }
        }
        return out;
    }

    // Precompute per-class mean alignment probabilities in f64 once and
    // decompose multi-label classes into independent connected components.
    let mut multi: Vec<(&[u32], f64, Vec<f64>)> = Vec::new();
    let mut feats: Vec<u32> = Vec::new();
    for (labels, payload) in eqclasses_prob {
        let count = payload.count();
        if count == 0 || labels.len() <= 1 {
            continue;
        }
        let probs = payload.probs();
        let mut avg_probs = Vec::with_capacity(labels.len());
        for tx_idx in 0..labels.len() {
            let sum_prob: f64 = (0..count as usize).map(|i| probs[i][tx_idx]).sum();
            avg_probs.push(sum_prob / count as f64);
        }
        feats.extend_from_slice(labels);
        multi.push((labels.as_slice(), count as f64, avg_probs));
    }
    if multi.is_empty() {
        return out;
    }

    feats.sort_unstable();
    feats.dedup();
    let n_feats = feats.len();

    let mut parent: Vec<u32> = (0..n_feats as u32).collect();
    for (labels, _, _) in &multi {
        let first = feats.binary_search(&labels[0]).unwrap() as u32;
        for &l in &labels[1..] {
            let idx = feats.binary_search(&l).unwrap() as u32;
            uf_union(&mut parent, first, idx);
        }
    }

    let mut comp_id_of_root = vec![u32::MAX; n_feats];
    let mut comp_of_feat = vec![0u32; n_feats];
    let mut comp_local_idx = vec![0u32; n_feats];
    let mut comp_feats: Vec<Vec<u32>> = Vec::new();
    for i in 0..n_feats {
        let root = uf_find(&mut parent, i as u32) as usize;
        let cid = if comp_id_of_root[root] == u32::MAX {
            let id = comp_feats.len() as u32;
            comp_id_of_root[root] = id;
            comp_feats.push(Vec::new());
            id
        } else {
            comp_id_of_root[root]
        };
        comp_of_feat[i] = cid;
        comp_local_idx[i] = comp_feats[cid as usize].len() as u32;
        comp_feats[cid as usize].push(feats[i]);
    }

    type WeightedCompClass = (Vec<u32>, f64, Vec<f64>);
    let mut comp_classes: Vec<Vec<WeightedCompClass>> = vec![Vec::new(); comp_feats.len()];
    for (labels, count, avg_probs) in multi {
        let first_idx = feats.binary_search(&labels[0]).unwrap();
        let cid = comp_of_feat[first_idx] as usize;
        let local_labels: Vec<u32> = labels
            .iter()
            .map(|l| comp_local_idx[feats.binary_search(l).unwrap()])
            .collect();
        comp_classes[cid].push((local_labels, count, avg_probs));
    }

    let mut rng = rand::rng();
    let uni_prior = 1.0 / (num_alphas as f64);
    let mut work = SquaremWork::default();

    for (cid, g_feats) in comp_feats.iter().enumerate() {
        let k = g_feats.len();
        work.resize_vectors(k);
        for (li, &gf) in g_feats.iter().enumerate() {
            let u = uniq_f64.get(&gf).copied().unwrap_or(0.0);
            work.uniq[li] = u;
            work.t0[li] = match init_type {
                EmInitType::Uniform => uni_prior,
                EmInitType::Informative => (u + 0.5) * 1e-3,
                EmInitType::Random => rng.random::<f64>() + 1e-5,
            };
        }

        let mut c_classes = std::mem::take(&mut comp_classes[cid]);
        c_classes.sort_unstable_by(|a, b| a.0.cmp(&b.0));

        let uniq_slice = &work.uniq[..k];
        run_squarem_compact(
            k,
            &mut work.t0,
            &mut work.t1,
            &mut work.t2,
            &mut work.tq,
            &mut work.ts,
            |a_in, a_out| {
                a_out.copy_from_slice(uniq_slice);
                for (labels, count, avg_probs) in &c_classes {
                    let mut denom = 0.0_f64;
                    for (&l, &w) in labels.iter().zip(avg_probs.iter()) {
                        denom += a_in[l as usize] * w;
                    }
                    if denom > 0.0 {
                        let inv = *count / denom;
                        for (&l, &w) in labels.iter().zip(avg_probs.iter()) {
                            let i = l as usize;
                            a_out[i] += a_in[i] * w * inv;
                        }
                    }
                }
            },
            Some(|a: &[f64]| {
                let mut sum_a = 0.0_f64;
                for &v in a {
                    if !v.is_finite() || v < 0.0 {
                        return None;
                    }
                    sum_a += v;
                }
                if sum_a <= 0.0 {
                    return None;
                }
                let mut ll = 0.0_f64;
                let mut total_c = 0.0_f64;
                for (li, &u) in uniq_slice.iter().enumerate() {
                    if u > 0.0 {
                        let v = a[li];
                        if v <= 0.0 {
                            return None;
                        }
                        total_c += u;
                        ll += u * v.ln();
                    }
                }
                for (labels, count, avg_probs) in &c_classes {
                    total_c += *count;
                    let denom: f64 = labels
                        .iter()
                        .zip(avg_probs.iter())
                        .map(|(&l, &w)| a[l as usize] * w)
                        .sum();
                    if denom <= 0.0 || !denom.is_finite() {
                        return None;
                    }
                    ll += *count * denom.ln();
                }
                Some(ll - total_c * sum_a.ln())
            }),
        );

        for (li, &gf) in g_feats.iter().enumerate() {
            let val = work.t0[li];
            out[gf as usize] = if val < MIN_OUTPUT_ALPHA_F64 {
                0.0_f32
            } else {
                val as f32
            };
        }
    }

    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn eq_list(num_genes: usize, labels: &[&[u32]]) -> IndexedEqList {
        let mut eqclasses = IndexedEqList::new();
        eqclasses.num_genes = num_genes;
        eqclasses.eq_label_starts.push(0);
        for label in labels {
            eqclasses.add_label_vec(label);
        }
        eqclasses
    }

    #[allow(clippy::too_many_arguments)]
    fn dense_reference(
        eqclasses: &IndexedEqList,
        cell_data: &[(u32, u32)],
        unique_evidence: &mut [bool],
        no_ambiguity: &mut [bool],
        init_type: EmInitType,
        num_alphas: usize,
        only_unique: bool,
        usa_offsets: Option<(usize, usize)>,
    ) -> Vec<f32> {
        let mut alphas_in = vec![0.0_f64; num_alphas];
        let mut alphas_out = vec![0.0_f64; num_alphas];
        let mut active = vec![false; num_alphas];

        let mut needs_em = false;
        for &(eq_id, count) in cell_data {
            let labels = eqclasses.refs_for_eqc(eq_id);
            for &index in labels {
                let i = index as usize;
                active[i] = true;
                if let Some((unspliced_offset, ambig_offset)) = usa_offsets {
                    if i >= ambig_offset {
                        active[i - unspliced_offset] = true;
                        active[i - ambig_offset] = true;
                    } else if i >= unspliced_offset {
                        active[i + unspliced_offset] = true;
                    } else {
                        active[i + ambig_offset] = true;
                    }
                }
            }
            if labels.len() == 1 {
                let index = labels[0] as usize;
                alphas_in[index] += count as f64;
                unique_evidence[index] = true;
            } else {
                for &index in labels {
                    no_ambiguity[index as usize] = false;
                }
                needs_em = true;
            }
        }

        if only_unique || !needs_em {
            return alphas_in.into_iter().map(|x| x as f32).collect();
        }

        let uniform_prior = 1.0 / num_alphas as f64;
        for alpha in &mut alphas_in {
            match init_type {
                EmInitType::Uniform => *alpha = uniform_prior,
                EmInitType::Informative => *alpha = (*alpha + 0.5) * 1e-3,
                EmInitType::Random => unreachable!("random output is not reproducible"),
            }
        }

        // Independent dense f64 plain-EM oracle run to tight convergence (1e-9).
        let _ = active;
        for _ in 0..10_000 {
            alphas_out.fill(0.0);
            match usa_offsets {
                Some(offsets) => em_update_subset_usa_f64(
                    &alphas_in,
                    &mut alphas_out,
                    eqclasses,
                    cell_data,
                    offsets,
                ),
                None => em_update_subset_f64(&alphas_in, &mut alphas_out, eqclasses, cell_data),
            }
            let max_diff = alphas_in
                .iter()
                .zip(&alphas_out)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0_f64, f64::max);
            alphas_in.copy_from_slice(&alphas_out);
            if max_diff < 1e-9 {
                break;
            }
        }

        for alpha in &mut alphas_in {
            if *alpha < MIN_OUTPUT_ALPHA_F64 {
                *alpha = 0.0;
            }
        }
        alphas_out.fill(0.0);
        match usa_offsets {
            Some(offsets) => {
                em_update_subset_usa_f64(&alphas_in, &mut alphas_out, eqclasses, cell_data, offsets)
            }
            None => em_update_subset_f64(&alphas_in, &mut alphas_out, eqclasses, cell_data),
        }

        alphas_out
            .into_iter()
            .map(|alpha| {
                if alpha < MIN_OUTPUT_ALPHA_F64 {
                    0.0_f32
                } else {
                    alpha as f32
                }
            })
            .collect()
    }

    #[test]
    fn inference_workspace_clears_counts_between_usa_cells() {
        let eql = eq_list(2, &[&[0], &[2], &[4], &[1], &[3], &[5], &[0, 4], &[1, 5]]);
        // Reuse after an EM cell, a unique-only early return, another EM,
        // and an empty cell. Old counts and USA sibling states must not leak.
        let cells: &[&[(u32, u32)]] = &[
            &[(0, 20), (1, 4), (2, 3), (6, 8)],
            &[(3, 7)],
            &[(7, 5)],
            &[],
        ];
        let mut workspace = SubsetInferenceCounts::default();
        let mut indices = Vec::new();
        let mut values = Vec::new();
        for cell in cells {
            let expected =
                assert_sparse_matches_dense(&eql, cell, EmInitType::Informative, 6, Some((2, 4)));
            workspace.optimize(&eql, cell, 6, Some((2, 4)));
            assert_eq!(bits(&workspace.values), bits(&expected));

            workspace.write_nonzero(&mut indices, &mut values);
            let exp_nz: Vec<(usize, u32)> = expected
                .iter()
                .enumerate()
                .filter(|&(_, &v)| v > 0.0)
                .map(|(i, &v)| (i, v.to_bits()))
                .collect();
            let got_nz: Vec<(usize, u32)> = indices
                .iter()
                .copied()
                .zip(values.iter().map(|v| v.to_bits()))
                .collect();
            assert_eq!(got_nz, exp_nz);
        }
    }

    fn assert_sparse_matches_dense(
        eqclasses: &IndexedEqList,
        cell_data: &[(u32, u32)],
        init_type: EmInitType,
        num_alphas: usize,
        usa_offsets: Option<(usize, usize)>,
    ) -> Vec<f32> {
        let mut sparse_unique = vec![false; num_alphas];
        let mut sparse_no_ambiguity = vec![true; num_alphas];
        let sparse = em_optimize_subset(
            eqclasses,
            cell_data,
            &mut sparse_unique,
            &mut sparse_no_ambiguity,
            init_type,
            num_alphas,
            false,
            usa_offsets,
            &slog::Logger::root(slog::Discard, slog::o!()),
        );

        let mut dense_unique = vec![false; num_alphas];
        let mut dense_no_ambiguity = vec![true; num_alphas];
        let dense = dense_reference(
            eqclasses,
            cell_data,
            &mut dense_unique,
            &mut dense_no_ambiguity,
            init_type,
            num_alphas,
            false,
            usa_offsets,
        );

        for (i, (&s, &d)) in sparse.iter().zip(&dense).enumerate() {
            assert!(
                (s - d).abs() <= 1e-3,
                "mismatch at feature {i}: sparse={s} vs dense_oracle={d} (full sparse={sparse:?}, dense={dense:?})"
            );
        }
        assert_eq!(sparse_unique, dense_unique);
        assert_eq!(sparse_no_ambiguity, dense_no_ambiguity);
        sparse
    }

    #[test]
    fn sparse_matches_dense_for_empty_singleton_mixed_and_converged_cells() {
        let eqclasses = eq_list(8, &[&[0], &[1], &[0, 1], &[1, 2], &[2, 3, 4]]);
        let cases: &[&[(u32, u32)]] = &[&[], &[(0, 7)], &[(0, 20), (1, 4), (2, 8), (3, 1), (4, 2)]];
        for &init_type in &[EmInitType::Uniform, EmInitType::Informative] {
            for cell_data in cases {
                assert_sparse_matches_dense(&eqclasses, cell_data, init_type, 8, None);
            }
        }
    }

    #[test]
    fn sparse_matches_dense_for_all_usa_states_and_mixed_labels() {
        // Three genes occupy spliced [0,3), unspliced [3,6), and ambiguous
        // [6,9). Each case has a multi-label class so it exercises the EM.
        let eqclasses = eq_list(3, &[&[0, 1], &[3, 4], &[6, 7], &[0, 4, 8], &[2]]);
        let cases: &[&[(u32, u32)]] = &[
            &[(0, 5)],
            &[(1, 5)],
            &[(2, 5)],
            &[(0, 3), (1, 4), (2, 5), (3, 7), (4, 2)],
        ];
        for &init_type in &[EmInitType::Uniform, EmInitType::Informative] {
            for cell_data in cases {
                assert_sparse_matches_dense(&eqclasses, cell_data, init_type, 9, Some((3, 6)));
            }
        }
    }

    #[test]
    fn sparse_matches_dense_at_output_threshold() {
        let eqclasses = eq_list(6, &[&[0], &[0, 1], &[1, 2], &[2, 3, 4]]);
        let output = assert_sparse_matches_dense(
            &eqclasses,
            &[(0, 10_000), (1, 1), (2, 1), (3, 1)],
            EmInitType::Informative,
            6,
            None,
        );
        assert!(output.contains(&0.0));
    }

    #[test]
    fn random_initialization_uses_only_possible_cell_support() {
        let eqclasses = eq_list(8, &[&[1, 2], &[2, 3]]);
        let mut scratch = EmSubsetScratch::new(8);
        scratch.prepare_support(&eqclasses, &[(0, 4), (1, 0)], 8, None);
        assert_eq!(scratch.support, vec![1, 2, 3]);

        let mut unique = vec![false; 8];
        let mut no_ambiguity = vec![true; 8];
        let output = em_optimize_subset_impl(
            &eqclasses,
            &[(0, 4), (1, 0)],
            &mut unique,
            &mut no_ambiguity,
            EmInitType::Random,
            8,
            false,
            None,
            &mut scratch,
            true,
        );
        assert!(output[1] + output[2] > 0.0);
        assert_eq!(output[0], 0.0);
        assert_eq!(output[3..], [0.0; 5]);
    }

    #[test]
    fn bootstrap_reuses_possible_support_and_never_emits_outside_it() {
        let eqclasses = eq_list(8, &[&[1, 2], &[2, 3], &[3]]);
        let cell_data = [(0, 5), (1, 3), (2, 2)];
        let mut scratch = EmSubsetScratch::new(8);
        let bootstraps = run_bootstrap_subset_with_scratch(
            &eqclasses,
            &cell_data,
            8,
            8,
            false,
            false,
            &slog::Logger::root(slog::Discard, slog::o!()),
            &mut scratch,
        );

        assert_eq!(scratch.support, vec![1, 2, 3]);
        assert_eq!(bootstraps.len(), 8);
        for output in bootstraps {
            assert!(output[1] + output[2] + output[3] > 0.0);
            assert_eq!(output[0], 0.0);
            assert_eq!(output[4..], [0.0; 4]);
        }
    }

    #[test]
    fn scratch_support_deduplicates_clears_and_reuses_membership() {
        let eqclasses = eq_list(5, &[&[0, 1, 1], &[1, 2], &[3, 4]]);
        let mut scratch = EmSubsetScratch::new(5);
        let membership_capacity = scratch.support_membership.capacity();

        scratch.prepare_support(&eqclasses, &[(0, 2), (1, 3)], 5, None);
        assert_eq!(scratch.support, vec![0, 1, 2]);
        scratch.prepare_support(&eqclasses, &[(2, 1)], 5, None);
        assert_eq!(scratch.support, vec![3, 4]);
        assert!(!scratch.support_membership[0]);
        assert!(!scratch.support_membership[1]);
        assert!(!scratch.support_membership[2]);
        assert_eq!(scratch.support_membership.capacity(), membership_capacity);
    }

    fn cell_eqc(
        classes: &[(&[u32], u32)],
    ) -> HashMap<Vec<u32>, crate::utils::BasicEqClassPayload, ahash::RandomState> {
        let mut eqc = HashMap::with_hasher(ahash::RandomState::with_seeds(2, 7, 1, 8));
        for &(labels, ct) in classes {
            eqc.insert(labels.to_vec(), crate::utils::BasicEqClassPayload { ct });
        }
        eqc
    }

    fn bits(v: &[f32]) -> Vec<u32> {
        v.iter().map(|x| x.to_bits()).collect()
    }

    /// The dense path this replaces: `em_optimize`, then a scan of its output.
    fn dense_cell(
        eqc: &HashMap<Vec<u32>, crate::utils::BasicEqClassPayload, ahash::RandomState>,
        init_type: EmInitType,
        num_alphas: usize,
        only_unique: bool,
    ) -> (Vec<f32>, Vec<usize>, Vec<f32>, f32, f32) {
        let mut unique_evidence = vec![false; num_alphas];
        let mut no_ambiguity = vec![false; num_alphas];
        let counts = em_optimize(
            eqc,
            &mut unique_evidence,
            &mut no_ambiguity,
            init_type,
            num_alphas,
            only_unique,
            &slog::Logger::root(slog::Discard, slog::o!()),
        );
        let (mut ind, mut vals, mut max, mut sum) = (Vec::new(), Vec::new(), 0.0f32, 0.0f32);
        for (i, &c) in counts.iter().enumerate() {
            max = if c > max { c } else { max };
            sum += c;
            if c > 0.0 {
                ind.push(i);
                vals.push(c);
            }
        }
        (counts, ind, vals, max, sum)
    }

    fn assert_cell_counts_match_dense(
        sparse: &mut SparseCellCounts,
        classes: &[(&[u32], u32)],
        init_type: EmInitType,
        num_alphas: usize,
        only_unique: bool,
    ) {
        let eqc = cell_eqc(classes);
        let (dense, d_ind, d_vals, d_max, d_sum) =
            dense_cell(&eqc, init_type, num_alphas, only_unique);
        if only_unique {
            sparse.unique_counts(&eqc, num_alphas);
        } else {
            sparse.em(&eqc, init_type, num_alphas);
        }
        assert_eq!(bits(&sparse.to_dense()), bits(&dense), "{classes:?}");
        let (mut ind, mut vals) = (vec![usize::MAX], vec![-1.0]);
        let (max, sum) = sparse.write_nonzero(&mut ind, &mut vals);
        assert_eq!(ind, d_ind, "{classes:?}");
        assert_eq!(bits(&vals), bits(&d_vals), "{classes:?}");
        assert_eq!(max.to_bits(), d_max.to_bits(), "{classes:?}");
        assert_eq!(sum.to_bits(), d_sum.to_bits(), "{classes:?}");
    }

    #[test]
    fn cell_counts_match_em_optimize_and_the_dense_scan() {
        let cells: &[&[(&[u32], u32)]] = &[
            &[],
            &[(&[3], 5)],
            &[
                (&[0], 20),
                (&[1], 4),
                (&[0, 1], 8),
                (&[1, 2], 1),
                (&[2, 3, 4], 2),
            ],
            // only ambiguous classes: every feature starts from its prior
            &[(&[5, 9], 3), (&[9, 11], 7)],
            // a feature whose EM share falls under MIN_OUTPUT_ALPHA
            &[(&[2], 1000), (&[2, 7], 1)],
            // slow convergence: a long chain of overlapping classes
            &[
                (&[0, 1], 9),
                (&[1, 2], 9),
                (&[2, 3], 9),
                (&[3, 4], 9),
                (&[4], 1),
                (&[0], 30),
            ],
        ];
        let mut sparse = SparseCellCounts::default();
        for &init_type in &[EmInitType::Uniform, EmInitType::Informative] {
            for only_unique in [true, false] {
                for cell in cells {
                    assert_cell_counts_match_dense(&mut sparse, cell, init_type, 12, only_unique);
                }
            }
        }
    }

    #[test]
    fn cell_counts_match_dense_on_generated_cells_with_one_reused_scratch() {
        // A worker reuses one scratch for every cell: each result must not
        // depend on what the previous cells touched.
        let mut state = 0x2545_f491_4f6c_dd1du64;
        let mut next = move |n: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state % n
        };
        let num_alphas = 200;
        let mut sparse = SparseCellCounts::default();
        for cell_num in 0..500 {
            let num_classes = next(40) as usize;
            let mut owned: Vec<(Vec<u32>, u32)> = Vec::new();
            for _ in 0..num_classes {
                let len = 1 + next(4) as usize;
                let mut labels: Vec<u32> =
                    (0..len).map(|_| next(num_alphas as u64) as u32).collect();
                labels.sort_unstable();
                labels.dedup();
                owned.push((labels, 1 + next(50) as u32));
            }
            let classes: Vec<(&[u32], u32)> = owned.iter().map(|(l, c)| (&l[..], *c)).collect();
            let init_type = if cell_num % 2 == 0 {
                EmInitType::Uniform
            } else {
                EmInitType::Informative
            };
            assert_cell_counts_match_dense(
                &mut sparse,
                &classes,
                init_type,
                num_alphas,
                cell_num % 3 == 0,
            );
        }
    }

    #[test]
    fn usa_unique_counts_match_extract_counts_with_one_reused_scratch() {
        // USA labels are `gene << 1 | unspliced`; the axis is genes x {S, U, A}.
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = move |n: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state % n
        };
        let num_genes = 60u64;
        let num_counts = 3 * num_genes as usize;
        let mut sparse = SparseCellCounts::default();
        for _ in 0..500 {
            let mut owned: Vec<(Vec<u32>, u32)> = Vec::new();
            for _ in 0..next(30) {
                let len = 1 + next(4) as usize;
                let mut labels: Vec<u32> = (0..len)
                    .map(|_| {
                        let g = next(num_genes) as u32;
                        // often both statuses of one gene, the A column's case
                        (g << 1) | next(2) as u32
                    })
                    .collect();
                labels.sort_unstable();
                labels.dedup();
                owned.push((labels, 1 + next(50) as u32));
            }
            let classes: Vec<(&[u32], u32)> = owned.iter().map(|(l, c)| (&l[..], *c)).collect();
            let eqc = cell_eqc(&classes);
            let dense = crate::utils::extract_counts(&eqc, num_counts);
            crate::utils::extract_counts_sparse(&eqc, num_counts, &mut sparse);
            assert_eq!(bits(&sparse.to_dense()), bits(&dense), "{classes:?}");
        }
    }

    /// Plain legacy f32 EM (100-iteration cap, 1e-2 stopping tol) for
    /// head-to-head convergence/accuracy comparison against monotone f64 SQUAREM.
    fn legacy_plain_f32_em<P: EqClassPayload>(
        eqclasses: &HashMap<Vec<u32>, P, ahash::RandomState>,
        num_alphas: usize,
    ) -> (Vec<f64>, u32) {
        let mut a_in = vec![1.0_f32 / num_alphas as f32; num_alphas];
        let mut a_out = vec![0.0_f32; num_alphas];
        let mut it = 0u32;
        let mut converged = false;
        while it < 2 || (it < 100 && !converged) {
            em_update(&a_in, &mut a_out, eqclasses);
            converged = true;
            for i in 0..num_alphas {
                if a_out[i] > 1e-2 && (a_in[i] - a_out[i]).abs() > 1e-2 {
                    converged = false;
                }
                a_in[i] = a_out[i];
                a_out[i] = 0.0;
            }
            it += 1;
        }
        (a_in.into_iter().map(|x| x as f64).collect(), it)
    }

    #[test]
    fn squarem_beats_legacy_f32_em_on_stiff_paralog_problem() {
        // Stiff paralog pair + chain: gene 0 has 1 unique UMI, gene 1 has 0
        // unique UMIs, and {0, 1} has 5,000 shared UMIs (true MLE is [5001, 0]),
        // alongside an overlapping chain {2,3}, {3,4}, {4,5} with weak anchors.
        let eqc = cell_eqc(&[
            (&[0], 1),
            (&[0, 1], 5000),
            (&[2], 2),
            (&[2, 3], 400),
            (&[3, 4], 400),
            (&[4, 5], 400),
            (&[5], 1),
        ]);
        let num_alphas = 6;
        let support: Vec<u32> = (0..num_alphas as u32).collect();

        // Exact oracle: 200,000 plain f64 EM iterations (needed because
        // (5000/5001)^50000 * 2500 is still ~0.114 away from the MLE!).
        let mut oracle = vec![1.0_f64 / num_alphas as f64; num_alphas];
        let mut scratch = vec![0.0_f64; num_alphas];
        for _ in 0..200_000 {
            em_update_f64(&oracle, &mut scratch, &eqc);
            oracle.copy_from_slice(&scratch);
            scratch.fill(0.0);
        }

        let (legacy, legacy_iters) = legacy_plain_f32_em(&eqc, num_alphas);

        let mut sq = vec![0.0_f64; num_alphas];
        for (labels, payload) in &eqc {
            if labels.len() == 1 {
                sq[labels[0] as usize] += payload.count() as f64;
            }
        }
        let mut work = SquaremWork::default();
        let sq_evals = solve_standard_components(
            eqc.iter()
                .map(|(labels, payload)| (labels.as_slice(), payload.count())),
            num_alphas,
            EmInitType::Uniform,
            false,
            &mut work,
            |idx, val_opt| match val_opt {
                None => sq[idx as usize],
                Some(val) => {
                    sq[idx as usize] = val;
                    0.0
                }
            },
        );

        let l1_legacy: f64 = legacy.iter().zip(&oracle).map(|(a, b)| (a - b).abs()).sum();
        let l1_sq: f64 = sq.iter().zip(&oracle).map(|(a, b)| (a - b).abs()).sum();
        let ll_legacy = loglik_hash_f64(&legacy, &support, &eqc).unwrap();
        let ll_sq = loglik_hash_f64(&sq, &support, &eqc).unwrap();

        assert!(
            ll_sq > ll_legacy,
            "SQUAREM log-likelihood ({ll_sq}) should exceed legacy f32 EM ({ll_legacy})"
        );
        assert!(
            l1_sq < 0.05 && l1_sq * 1000.0 < l1_legacy,
            "SQUAREM L1 error ({l1_sq:.6}, {sq_evals} evals) should be >1000x smaller than legacy f32 EM ({l1_legacy:.4}, {legacy_iters} iters)"
        );
        // Total molecule mass must be conserved.
        let total_sq: f64 = sq.iter().sum();
        assert!((total_sq - 6204.0).abs() < 1e-6, "mass drift: {total_sq}");
    }

    #[test]
    fn squarem_usa_converges_to_fixed_point_and_conserves_mass() {
        // 3 genes x {S, U, A} = 9 states; stiff shared S/U/A classes.
        let eqclasses = eq_list(
            3,
            &[&[0], &[0, 1], &[3, 4], &[6, 7], &[0, 4, 8], &[2, 5, 8]],
        );
        let cell_data = [(0, 2), (1, 1000), (2, 500), (3, 500), (4, 200), (5, 300)];
        let usa_offsets = (3, 6);
        let num_alphas = 9;

        let mut a = vec![0.0_f64; num_alphas];
        for &(eq_id, count) in &cell_data {
            let labels = eqclasses.refs_for_eqc(eq_id);
            if labels.len() == 1 {
                a[labels[0] as usize] += count as f64;
            }
        }
        let mut work = SquaremWork::default();
        let _evals = solve_usa_components(
            &eqclasses,
            &cell_data,
            usa_offsets,
            num_alphas,
            EmInitType::Uniform,
            false,
            &mut work,
            |idx, val_opt| match val_opt {
                None => a[idx as usize],
                Some(val) => {
                    a[idx as usize] = val;
                    0.0
                }
            },
        );

        // Verify fixed-point residual and mass conservation.
        let total: f64 = a.iter().sum();
        assert!((total - 2502.0).abs() < 1e-6, "USA mass drift: {total}");
        let mut out = vec![0.0_f64; num_alphas];
        em_update_subset_usa_f64(&a, &mut out, &eqclasses, &cell_data, usa_offsets);
        let max_res = a
            .iter()
            .zip(&out)
            .map(|(x, y)| (x - y).abs())
            .fold(0.0_f64, f64::max);
        assert!(
            max_res <= REL_DIFF_TOLERANCE_F64 * 2.0,
            "USA fixed-point residual too large: {max_res}"
        );
    }

    #[test]
    fn squarem_long_read_weighted_em_converges_and_conserves_mass() {
        let mut eqc: HashMap<Vec<u32>, crate::utils::LongReadEqClassPayload, ahash::RandomState> =
            HashMap::with_hasher(ahash::RandomState::with_seeds(2, 7, 1, 8));
        // Unique support on tx 0, weighted ambiguous class {0, 1} favoring tx 0 (0.8 vs 0.2)
        // and stiff ambiguous class {1, 2}.
        eqc.insert(
            vec![0],
            crate::utils::LongReadEqClassPayload::new_from_count(1, 5),
        );
        let mut p01 = crate::utils::LongReadEqClassPayload::new(2);
        for _ in 0..500 {
            p01.inc();
            p01.add_probs(&[0.8, 0.2]);
        }
        eqc.insert(vec![0, 1], p01);
        let mut p12 = crate::utils::LongReadEqClassPayload::new(2);
        for _ in 0..200 {
            p12.inc();
            p12.add_probs(&[0.6, 0.4]);
        }
        eqc.insert(vec![1, 2], p12);

        let mut unique = vec![false; 4];
        let mut no_ambig = vec![true; 4];
        let res = em_optimize_long_read(
            &eqc,
            &mut unique,
            &mut no_ambig,
            EmInitType::Uniform,
            4,
            false,
            &slog::Logger::root(slog::Discard, slog::o!()),
        );
        let total: f32 = res.iter().sum();
        assert!((total - 705.0).abs() < 0.1, "long-read mass drift: {total}");
        // Verify fixed point against analytical solution (~[439.34, 265.66, 0.0, 0.0]):
        // tx 2 loses all mass to tx 1 (weight 0.6 vs 0.4 plus {0,1} support on tx 1),
        // and tx 0 / tx 1 satisfy a0 = 5 + 500*(0.8*a0)/(0.8*a0 + 0.2*a1).
        let a0 = res[0] as f64;
        let a1 = res[1] as f64;
        let expected_a0 = 5.0 + 500.0 * (0.8 * a0) / (0.8 * a0 + 0.2 * a1);
        assert!(
            (a0 - expected_a0).abs() < 1e-2 && res[2] == 0.0 && res[3] == 0.0,
            "long-read result did not match weighted MLE fixed point: {res:?} (expected a0={expected_a0:.4})"
        );
    }
}
