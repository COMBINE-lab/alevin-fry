/*
 * Copyright (c) 2020-2026 COMBINE-lab.
 *
 * This file is part of alevin-fry
 * (see https://www.github.com/COMBINE-lab/alevin-fry).
 *
 * License: 3-clause BSD, see https://opensource.org/licenses/BSD-3-Clause
 */

//! Whitelist-free shared-`(target, UMI)` Log-Bayes-Factor (LBF) barcode
//! deconvolution.
//!
//! In whitelist-free modes (`--knee-distance`, `--expect-cells`,
//! `--force-cells`), correcting edit-1 barcodes purely by edit distance or read
//! abundance risks two errors:
//!
//! 1. **False merges** — absorbing a distinct low-count real cell that happens
//!    to lie at edit distance 1 from a high-count cell (contaminating the larger
//!    cell and destroying the smaller one).
//! 2. **Missed rescues / ghost cells** — failing to collapse an edit-1
//!    sequencing-error child barcode that either lies equidistant between two
//!    candidate parents or accumulated enough reads to cross the cell cutoff.
//!
//! Following VERNIER's shared-molecule LBF formulation, we use a bounded-RAM
//! two-pass streaming scan over `map.rad`:
//!
//! 1. Identify candidate `(child, parent)` pairs within the configured 1-edit
//!    neighborhood where `count(parent) > count(child)` and
//!    `count(parent) >= min_parent_reads`.
//! 2. **Pass A**: collect sorted unique 64-bit `(target_set, UMI)` molecule
//!    hashes *only* for candidate child barcodes, forming a compact filter set
//!    `child_mol_set`, plus empirical per-position UMI base frequencies and
//!    distinct observed target count.
//! 3. **Pass B**: scan candidate parent barcodes and retain *only* molecule
//!    hashes present in `child_mol_set` (strictly bounded RAM, 100% exact
//!    shared-molecule recall, thread- and order-invariant).
//! 4. Score each candidate `(child c, parent p)` by the Log-Bayes-Factor
//!    combining read-count prior and exact `(target_set, UMI)` overlap, merge
//!    `c -> argmax_p LBF(c, p)` iff `LBF > 0`, and path-compress chains to root
//!    parents.

use crate::barcode_correction::{BarcodeNeighborhood, for_each_candidate_parent};
use ahash::{AHashMap, AHashSet};
use anyhow::Context;
use bio_types::strand::Strand;
use libradicl::header::RadPrelude;
use libradicl::rad_types::TagRole;
use libradicl::readers::ParallelRadReader;
use libradicl::record::{
    CollatableMappedRecord, ConvertiblePrimitiveInteger, KnownSize, MappedRecord, RecordContext,
    UmiTaggedRecord,
};
use serde::Serialize;
use slog::info;
use std::collections::HashMap;
use std::fs::File;
use std::io::BufReader;
use std::num::NonZeroUsize;
use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicU8, Ordering};

/// Minimum read count required for a barcode to act as a candidate parent.
pub const DEFAULT_MIN_PARENT_READS: u64 = 10;
/// Maximum UMI length tracked for empirical anisotropic `M_eff` estimation.
const MAX_UMI_LEN: usize = 32;
/// Maximum hops during path compression to a root parent.
const MAX_PATH_COMPRESSION_HOPS: usize = 8;
/// Floor on effective UMI space `M_eff` (supports short 5-bp UMI chemistries).
const MIN_EFFECTIVE_UMI_SPACE: f64 = 16.0;
/// Penalty cap when a child shares zero molecules with a candidate parent.
const LBF_ZERO_OVERLAP_CAP: f64 = 15.0;
/// Per-molecule penalty when a child shares zero molecules with a candidate parent.
const LBF_ZERO_OVERLAP_PER_MOL: f64 = 4.0;
/// Prior ratio denominator (`n_p / (20 * n_c)`).
const LBF_PRIOR_RATIO_DENOM: f64 = 20.0;
/// Tie tolerance for deterministic lexicographic parent tie-breaking.
const LBF_TIE_EPS: f64 = 1e-12;

/// Configuration for whitelist-free shared-molecule LBF barcode deconvolution.
#[derive(Debug, Clone, Copy)]
pub struct LbfDeconvConfig {
    pub barcode_len: u8,
    pub umi_len: Option<usize>,
    pub neighborhood: BarcodeNeighborhood,
    pub min_parent_reads: u64,
}

/// Summary statistics recorded in `generate_permit_list.json`.
#[derive(Debug, Clone, Serialize)]
pub struct LbfDeconvStats {
    pub candidate_children: usize,
    pub candidate_parents: usize,
    pub merged_barcodes: usize,
    pub merged_reads: u64,
    /// Merged children supported by at least one exact shared `(target, UMI)` molecule.
    pub merged_with_shared_molecules: usize,
    pub merged_shared_molecule_reads: u64,
    /// Merged children with zero shared molecules whose high parent read-count prior exceeded the threshold.
    pub merged_prior_only: usize,
    pub merged_prior_only_reads: u64,
    /// Candidate children with >= 2 competing edit-1 parents resolved cleanly via LBF.
    pub ambiguous_resolved: usize,
    pub rejected_edit1_barcodes: usize,
    /// Rejected edit-1 children with >= 2 distinct molecules and zero shared molecules
    /// (strongest evidence of independent real cells / ambient barcodes protected from false merging).
    pub rejected_zero_overlap_multi_mol: usize,
    pub n_targets_obs: u64,
    pub m_eff: f64,
}

/// Result of LBF barcode deconvolution: a map from merged child barcodes to
/// their path-compressed root parent barcodes, plus summary statistics.
#[derive(Debug, Clone)]
pub struct LbfDeconvResult {
    pub remap: HashMap<u64, u64, ahash::RandomState>,
    pub stats: LbfDeconvStats,
}

/// SplitMix64 avalanche finalizer (fast, deterministic, high-entropy 64-bit hash).
#[inline(always)]
pub fn mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

/// Order-invariant, zero-allocation 64-bit hash of a read's reference target set.
#[inline]
pub fn hash_target_set(refs: &[u32]) -> u64 {
    let mut acc = mix64(refs.len() as u64);
    for &r in refs {
        acc = acc.wrapping_add(mix64(r as u64));
    }
    mix64(acc)
}

/// 64-bit content hash for a `(target_set, UMI)` molecule observation.
#[inline]
pub fn molecule_hash(refs: &[u32], umi: u64) -> u64 {
    mix64(hash_target_set(refs) ^ mix64(umi))
}

/// Compute the zero-tuning-knob per-target union-collision Log-Bayes-Factor for
/// merging child barcode `c` (`n_c` reads, sorted `(mol_hash, target_hash)` pairs)
/// into candidate parent `p` (`n_p` reads, `parent_tot_mols` distinct molecules,
/// sorted `parent_shared_mols` matching child hashes, and per-target distinct
/// molecule counts `parent_target_counts` on `p`).
///
/// Under `H_0` (independent cell), a child molecule on target `g` collides with
/// parent `p` with exact per-target probability `p_r(g) = 1 - exp(-n_{p,g} / m_space)`
/// (falling back to `r_p * p_rand_fallback` when `n_{p,g} == 0`). Under `H_1`
/// (sequencing-error child of `p`), the molecule appears on `p` either via a PCR
/// sibling (`q_dup = clamp(1 - m_p / r_p, 0.05, 0.95)`) or an independent collision:
/// `q_1(g) = q_dup + (1 - q_dup) * p_r(g)`. This guarantees strictly non-negative
/// match LLRs `ln(q_1 / p_r) >= 0` (vanishing smoothly on saturated genes) and
/// strictly non-positive non-match LLRs `ln(1 - q_dup) <= 0` adapting to sequencing
/// depth with zero hardcoded penalty constants (adapted from VERNIER v0.9.11/v0.9.12).
///
/// Returns `(lbf, overlap_count)`.
#[inline]
#[allow(clippy::too_many_arguments)]
pub fn score_lbf_per_gene(
    n_c: u64,
    n_p: u64,
    parent_tot_mols: u64,
    child_mols: &[(u64, u64)],
    parent_shared_mols: &[u64],
    parent_target_counts: Option<&AHashMap<u64, u32>>,
    p_rand_fallback: f64,
    m_space: f64,
) -> (f64, usize) {
    let rp = n_p.max(1) as f64;
    let mp = parent_tot_mols.max(1) as f64;
    let q_dup = (1.0 - mp / rp).clamp(0.05, 0.95);
    let log_one_minus_qdup = (1.0 - q_dup).ln();

    let mut ov = 0usize;
    let mut lbf_mol_sum = 0.0f64;
    let mut ib = 0usize;
    for &(mh, th) in child_mols {
        while ib < parent_shared_mols.len() && parent_shared_mols[ib] < mh {
            ib += 1;
        }
        let n_pg = parent_target_counts
            .and_then(|gc| gc.get(&th).copied())
            .unwrap_or(0) as f64;
        let pr = if n_pg > 0.0 {
            (-(-n_pg / m_space).exp_m1()).clamp(1e-12, 0.999)
        } else {
            (rp * p_rand_fallback).clamp(1e-12, 0.5)
        };
        let q1 = q_dup + (1.0 - q_dup) * pr;
        if ib < parent_shared_mols.len() && parent_shared_mols[ib] == mh {
            ov += 1;
            lbf_mol_sum += (q1 / pr).ln();
            ib += 1;
        } else {
            lbf_mol_sum += log_one_minus_qdup;
        }
    }

    let lbf_mol = if ov > 0 {
        lbf_mol_sum
    } else {
        -(LBF_ZERO_OVERLAP_PER_MOL * (child_mols.len() as f64)).min(LBF_ZERO_OVERLAP_CAP)
    };
    let lbf_prior = ((n_p as f64) / (LBF_PRIOR_RATIO_DENOM * (n_c as f64)).max(1.0))
        .max(1e-6)
        .ln();
    (lbf_prior + lbf_mol, ov)
}

/// Build the candidate `(child -> parents)` graph from raw observed barcode
/// read counts. A barcode `p` is a candidate parent of `c` iff `p` lies in `c`'s
/// configured 1-edit neighborhood, `count(p) >= min_parent_reads`, and
/// `count(p) > count(c)`.
pub fn build_candidate_graph(
    bc_counts: &HashMap<u64, u64, ahash::RandomState>,
    config: LbfDeconvConfig,
) -> (AHashMap<u64, Vec<u64>>, AHashSet<u64>) {
    let mut parents_eligible: AHashMap<u64, u64> = AHashMap::new();
    for (&bc, &cnt) in bc_counts {
        if cnt >= config.min_parent_reads {
            parents_eligible.insert(bc, cnt);
        }
    }
    if parents_eligible.is_empty() {
        return (AHashMap::new(), AHashSet::new());
    }

    let mut child_cands: AHashMap<u64, Vec<u64>> = AHashMap::new();
    let mut parent_cbs: AHashSet<u64> = AHashSet::new();
    let mut cands_buf: Vec<u64> = Vec::new();

    for (&bc, &n_c) in bc_counts {
        cands_buf.clear();
        for_each_candidate_parent(bc, config.barcode_len, config.neighborhood, |nb| {
            if let Some(&n_p) = parents_eligible.get(&nb)
                && n_p > n_c
            {
                cands_buf.push(nb);
            }
        });
        if !cands_buf.is_empty() {
            cands_buf.sort_unstable();
            cands_buf.dedup();
            for &p in &cands_buf {
                parent_cbs.insert(p);
            }
            child_cands.insert(bc, cands_buf.clone());
        }
    }

    (child_cands, parent_cbs)
}

/// Compact L1/L2-cache-friendly 2-probe Bloom prefilter over pre-mixed 64-bit
/// molecule hashes, avoiding L3 HashSet misses on the ~99% of parent reads that
/// do not match any candidate child molecule.
struct MolBloomFilter {
    words: Vec<u64>,
    bit_mask: usize,
}

impl MolBloomFilter {
    fn from_hashes<'a>(hashes: impl ExactSizeIterator<Item = &'a u64>) -> Self {
        let n = hashes.len();
        // ~16 bits per key (false-positive rate ~0.8% with 2 probes), clamped to
        // [2 KiB, 512 KiB] so it stays L1/L2 cache-resident.
        let n_bits = (n.saturating_mul(16))
            .next_power_of_two()
            .clamp(16_384, 4_194_304);
        let mut words = vec![0u64; n_bits / 64];
        let bit_mask = n_bits - 1;
        for &h in hashes {
            let b1 = (h as usize) & bit_mask;
            let b2 = ((h >> 32) as usize) & bit_mask;
            words[b1 >> 6] |= 1u64 << (b1 & 63);
            words[b2 >> 6] |= 1u64 << (b2 & 63);
        }
        Self { words, bit_mask }
    }

    #[inline(always)]
    fn might_contain(&self, h: u64) -> bool {
        let b1 = (h as usize) & self.bit_mask;
        if (self.words[b1 >> 6] & (1u64 << (b1 & 63))) == 0 {
            return false;
        }
        let b2 = ((h >> 32) as usize) & self.bit_mask;
        (self.words[b2 >> 6] & (1u64 << (b2 & 63))) != 0
    }
}

/// Score all candidate `(child, parent)` pairs using collected sorted molecule
/// hash vectors and per-parent target molecule counts, select positive-LBF merges
/// with deterministic lexicographic tie-breaking, and path-compress merge chains
/// to root parents.
#[allow(clippy::too_many_arguments)]
pub fn resolve_lbf_deconvolution(
    bc_counts: &HashMap<u64, u64, ahash::RandomState>,
    child_cands: &AHashMap<u64, Vec<u64>>,
    child_mols: &AHashMap<u64, Vec<(u64, u64)>>,
    parent_mols: &AHashMap<u64, Vec<u64>>,
    parent_tot_mols: &AHashMap<u64, u64>,
    parent_target_counts: &AHashMap<u64, AHashMap<u64, u32>>,
    n_targets_obs: u64,
    m_eff: f64,
) -> LbfDeconvResult {
    let m_space = m_eff.max(MIN_EFFECTIVE_UMI_SPACE);
    let n_targets = n_targets_obs.max(100);
    let p_rand_fallback = 1.0 / ((n_targets as f64) * m_eff.max(1000.0));

    let mut direct_parent: AHashMap<u64, u64> = AHashMap::with_capacity(child_cands.len());
    let mut merged_with_shared_molecules = 0usize;
    let mut merged_shared_molecule_reads = 0u64;
    let mut merged_prior_only = 0usize;
    let mut merged_prior_only_reads = 0u64;
    let mut ambiguous_resolved = 0usize;
    let mut rejected_zero_overlap_multi_mol = 0usize;

    for (&child_bc, cands) in child_cands {
        let Some(cm) = child_mols.get(&child_bc) else {
            continue;
        };
        if cm.is_empty() {
            continue;
        }
        let n_c = bc_counts.get(&child_bc).copied().unwrap_or(0);
        let mut best_p = child_bc;
        let mut best_lbf = 0.0f64;
        let mut best_ov = 0usize;
        let mut max_ov = 0usize;

        for &parent_bc in cands {
            let n_p = bc_counts.get(&parent_bc).copied().unwrap_or(0);
            let pm = parent_mols
                .get(&parent_bc)
                .map_or(&[][..], |v| v.as_slice());
            let p_tot = parent_tot_mols
                .get(&parent_bc)
                .copied()
                .unwrap_or_else(|| (n_p / 2).max(1));
            let p_gc = parent_target_counts.get(&parent_bc);
            let (lbf, ov) =
                score_lbf_per_gene(n_c, n_p, p_tot, cm, pm, p_gc, p_rand_fallback, m_space);
            if ov > max_ov {
                max_ov = ov;
            }
            if lbf > best_lbf + LBF_TIE_EPS
                || ((lbf - best_lbf).abs() <= LBF_TIE_EPS
                    && lbf > 0.0
                    && best_p != child_bc
                    && parent_bc < best_p)
            {
                best_lbf = lbf;
                best_p = parent_bc;
                best_ov = ov;
            }
        }
        if best_p != child_bc {
            direct_parent.insert(child_bc, best_p);
            if best_ov > 0 {
                merged_with_shared_molecules += 1;
                merged_shared_molecule_reads += n_c;
            } else {
                merged_prior_only += 1;
                merged_prior_only_reads += n_c;
            }
            if cands.len() >= 2 {
                ambiguous_resolved += 1;
            }
        } else if max_ov == 0 && cm.len() >= 2 {
            rejected_zero_overlap_multi_mol += 1;
        }
    }

    // Path compression to root parent (strictly acyclic since n_p > n_c on every edge).
    let mut remap: HashMap<u64, u64, ahash::RandomState> = HashMap::with_capacity_and_hasher(
        direct_parent.len(),
        ahash::RandomState::with_seeds(2u64, 7u64, 1u64, 8u64),
    );
    let mut merged_reads = 0u64;
    for (&child_bc, &p0) in &direct_parent {
        let mut cur = p0;
        for _ in 0..MAX_PATH_COMPRESSION_HOPS {
            match direct_parent.get(&cur) {
                Some(&next) => cur = next,
                None => break,
            }
        }
        if cur != child_bc {
            remap.insert(child_bc, cur);
            merged_reads += bc_counts.get(&child_bc).copied().unwrap_or(0);
        }
    }

    let parent_set: AHashSet<u64> = child_cands
        .values()
        .flat_map(|v| v.iter().copied())
        .collect();
    let merged_barcodes = remap.len();
    let candidate_children = child_cands.len();
    let rejected_edit1_barcodes = candidate_children.saturating_sub(merged_barcodes);

    LbfDeconvResult {
        remap,
        stats: LbfDeconvStats {
            candidate_children,
            candidate_parents: parent_set.len(),
            merged_barcodes,
            merged_reads,
            merged_with_shared_molecules,
            merged_shared_molecule_reads,
            merged_prior_only,
            merged_prior_only_reads,
            ambiguous_resolved,
            rejected_edit1_barcodes,
            rejected_zero_overlap_multi_mol,
            n_targets_obs: n_targets,
            m_eff: m_space,
        },
    }
}

fn estimate_m_eff(
    umi_len: Option<usize>,
    pos_cnt: &[[u64; 4]; MAX_UMI_LEN],
    pos_tot: &[u64; MAX_UMI_LEN],
) -> f64 {
    let Some(l) = umi_len.filter(|&l| (1..=MAX_UMI_LEN).contains(&l)) else {
        return 1_000_000.0;
    };
    let uniform = 4.0f64.powi(l as i32);
    let mut pm = 1.0f64;
    for j in 0..l {
        if pos_tot[j] < 20 {
            return uniform;
        }
        let inv_t = 1.0 / (pos_tot[j] as f64);
        let mut p2 = 0.0f64;
        for &cnt in &pos_cnt[j] {
            let pb = (cnt as f64) * inv_t;
            p2 += pb * pb;
        }
        if !p2.is_finite() || p2 <= 0.0 {
            return uniform;
        }
        pm *= 1.0 / p2;
    }
    if pm.is_finite() && pm > 1.0 {
        pm
    } else {
        uniform
    }
}

/// Extract declared UMI length from RAD read-tag roles or `ulen` file tag.
pub fn resolve_umi_len(
    prelude: &RadPrelude,
    file_tag_map: &libradicl::rad_types::TagMap,
) -> Option<usize> {
    if let Some(len) = prelude.read_tags.tags.iter().find_map(|td| match td.role {
        TagRole::Umi { len } if len > 0 => Some(len as usize),
        _ => None,
    }) {
        return Some(len);
    }
    file_tag_map
        .get("ulen")
        .and_then(|v| {
            let len: u16 = v.try_into().ok()?;
            Some(len as usize)
        })
        .filter(|&l| l > 0)
}

/// Open `rad_path` as a fresh `ParallelRadReader` positioned right after the
/// prelude and file tags.
fn open_rad_reader<R>(
    rad_path: &Path,
    nworkers: usize,
) -> anyhow::Result<ParallelRadReader<R, BufReader<File>>>
where
    R: MappedRecord,
{
    let file = File::open(rad_path).with_context(|| {
        format!(
            "could not reopen {} for shared-molecule LBF deconvolution",
            rad_path.display()
        )
    })?;
    let mut br = BufReader::new(file);
    let prelude = RadPrelude::from_bytes(&mut br)
        .with_context(|| format!("could not read RAD prelude from {}", rad_path.display()))?;
    let file_tag_map = prelude
        .file_tags
        .parse_tags_from_bytes(&mut br)
        .with_context(|| format!("could not read RAD file tags from {}", rad_path.display()))?;
    Ok(ParallelRadReader::<R, _>::from_prelude_and_file_tag_map(
        br,
        prelude,
        file_tag_map,
        NonZeroUsize::new(nworkers.max(1)).unwrap(),
    ))
}

/// Run bounded-RAM two-pass shared-`(target, UMI)` LBF barcode deconvolution
/// over `rad_path`.
pub fn run_lbf_deconvolution_from_rad<B, R>(
    rad_path: &Path,
    expected_ori: Strand,
    bc_counts: &HashMap<u64, u64, ahash::RandomState>,
    config: LbfDeconvConfig,
    nworkers: usize,
    log: &slog::Logger,
) -> anyhow::Result<LbfDeconvResult>
where
    B: ConvertiblePrimitiveInteger,
    u64: From<B>,
    R: MappedRecord + CollatableMappedRecord<B> + UmiTaggedRecord + KnownSize,
    <R as MappedRecord>::ParsingContext: RecordContext + Clone + Send,
{
    let (child_cands, parent_cbs) = build_candidate_graph(bc_counts, config);
    if child_cands.is_empty() {
        let m_eff = config
            .umi_len
            .map_or(1_000_000.0, |l| 4.0f64.powi(l.min(MAX_UMI_LEN) as i32));
        info!(
            log,
            "LBF barcode deconvolution: no edit-1 candidate children found; skipping molecule passes"
        );
        return Ok(LbfDeconvResult {
            remap: HashMap::with_hasher(ahash::RandomState::with_seeds(2u64, 7u64, 1u64, 8u64)),
            stats: LbfDeconvStats {
                candidate_children: 0,
                candidate_parents: 0,
                merged_barcodes: 0,
                merged_reads: 0,
                merged_with_shared_molecules: 0,
                merged_shared_molecule_reads: 0,
                merged_prior_only: 0,
                merged_prior_only_reads: 0,
                ambiguous_resolved: 0,
                rejected_edit1_barcodes: 0,
                rejected_zero_overlap_multi_mol: 0,
                n_targets_obs: 100,
                m_eff: m_eff.max(MIN_EFFECTIVE_UMI_SPACE),
            },
        });
    }

    let child_set: Arc<AHashSet<u64>> = Arc::new(child_cands.keys().copied().collect());
    let parent_set: Arc<AHashSet<u64>> = Arc::new(parent_cbs);

    // Pass A: collect `(mol_hash, target_hash)` pairs ONLY for candidate child barcodes,
    // plus observed target count (via a single shared atomic bitset) and
    // empirical UMI base composition.
    let (mut child_mols, n_targets_obs, m_eff) = {
        let mut reader_a = open_rad_reader::<R>(rad_path, nworkers)?;
        let ref_count = reader_a.prelude.hdr.ref_count as usize;
        let umi_len = config.umi_len.filter(|&l| (1..=MAX_UMI_LEN).contains(&l));
        let seen_targets: Arc<Vec<AtomicU8>> =
            Arc::new((0..ref_count).map(|_| AtomicU8::new(0)).collect());

        let (child_mols, pos_cnt, pos_tot) = std::thread::scope(|s| {
            let mut handles = Vec::with_capacity(nworkers);
            for _ in 0..nworkers {
                let chunks = reader_a.chunk_iter();
                let child_set = child_set.clone();
                let seen_targets = seen_targets.clone();
                handles.push(s.spawn(move || {
                    let mut local_mols: AHashMap<u64, Vec<(u64, u64)>> = AHashMap::new();
                    let mut local_pos_cnt = [[0u64; 4]; MAX_UMI_LEN];
                    let mut local_pos_tot = [0u64; MAX_UMI_LEN];

                    for meta in chunks {
                        for c in meta.iter() {
                            for r in &c.reads {
                                if !r.has_alignment_on_strand(expected_ori) {
                                    continue;
                                }
                                let refs = r.refs();
                                if refs.is_empty() {
                                    continue;
                                }
                                let first_ref = refs[0] as usize;
                                if let Some(slot) = seen_targets.get(first_ref)
                                    && slot.load(Ordering::Relaxed) == 0
                                {
                                    slot.store(1, Ordering::Relaxed);
                                }
                                let bc: u64 = r.collate_key().into();
                                if child_set.contains(&bc) {
                                    let umi = r.umi();
                                    let th = hash_target_set(refs);
                                    let mh = mix64(th ^ mix64(umi));
                                    let entry = local_mols.entry(bc).or_default();
                                    if entry.last().map(|&(m, _)| m) != Some(mh) {
                                        entry.push((mh, th));
                                    }
                                    if let Some(l) = umi_len {
                                        for j in 0..l {
                                            let b = ((umi >> (2 * j)) & 0x3) as usize;
                                            local_pos_cnt[j][b] += 1;
                                            local_pos_tot[j] += 1;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    // Deduplicate locally before returning to reduce cross-thread memory.
                    for mv in local_mols.values_mut() {
                        mv.sort_unstable_by_key(|&(mh, _)| mh);
                        mv.dedup_by_key(|&mut (mh, _)| mh);
                    }
                    (local_mols, local_pos_cnt, local_pos_tot)
                }));
            }

            let _ = reader_a.start_chunk_parsing(None::<fn(u64, u64)>);

            let mut merged_mols: AHashMap<u64, Vec<(u64, u64)>> =
                AHashMap::with_capacity(child_set.len());
            let mut merged_pos_cnt = [[0u64; 4]; MAX_UMI_LEN];
            let mut merged_pos_tot = [0u64; MAX_UMI_LEN];

            for h in handles {
                let (lm, lpc, lpt) = h.join().expect("LBF Pass A worker panicked");
                for (bc, mut v) in lm {
                    merged_mols.entry(bc).or_default().append(&mut v);
                }
                for j in 0..MAX_UMI_LEN {
                    merged_pos_tot[j] += lpt[j];
                    for b in 0..4 {
                        merged_pos_cnt[j][b] += lpc[j][b];
                    }
                }
            }
            (merged_mols, merged_pos_cnt, merged_pos_tot)
        });

        let n_targets_obs = seen_targets
            .iter()
            .filter(|a| a.load(Ordering::Relaxed) != 0)
            .count() as u64;
        let m_eff = estimate_m_eff(umi_len, &pos_cnt, &pos_tot);
        (child_mols, n_targets_obs, m_eff)
    };
    drop(child_set);

    let mut child_mol_set: AHashSet<u64> = AHashSet::new();
    let mut child_target_set: AHashSet<u64> = AHashSet::new();
    for mv in child_mols.values_mut() {
        mv.sort_unstable_by_key(|&(mh, _)| mh);
        mv.dedup_by_key(|&mut (mh, _)| mh);
        for &(mh, th) in mv.iter() {
            child_mol_set.insert(mh);
            child_target_set.insert(th);
        }
    }

    // Pass B: stream candidate parents and collect:
    //  1) exact shared molecule hashes matching `child_mol_set` (Bloom-filtered),
    //  2) exact per-(parent, target_hash) distinct molecule counts ONLY for targets
    //     present in `child_target_set` (Bloom-filtered), and
    //  3) exact per-parent total distinct molecule counts `parent_tot_mols` for
    //     empirical PCR duplication rate `q_dup = clamp(1 - m_p / r_p, 0.05, 0.95)`.
    let mut parent_mols: AHashMap<u64, Vec<u64>> = AHashMap::new();
    let mut parent_tot_mols: AHashMap<u64, u64> = AHashMap::new();
    let mut parent_target_counts: AHashMap<u64, AHashMap<u64, u32>> = AHashMap::new();
    if !child_mol_set.is_empty() {
        let mol_bloom = Arc::new(MolBloomFilter::from_hashes(child_mol_set.iter()));
        let target_bloom = Arc::new(MolBloomFilter::from_hashes(child_target_set.iter()));
        let child_mol_set = Arc::new(child_mol_set);
        let child_target_set = Arc::new(child_target_set);
        let mut reader_b = open_rad_reader::<R>(rad_path, nworkers)?;

        let (merged_pm, merged_all, merged_pt) = std::thread::scope(|s| {
            let mut handles = Vec::with_capacity(nworkers);
            for _ in 0..nworkers {
                let chunks = reader_b.chunk_iter();
                let parent_set = parent_set.clone();
                let mol_bloom = mol_bloom.clone();
                let target_bloom = target_bloom.clone();
                let child_mol_set = child_mol_set.clone();
                let child_target_set = child_target_set.clone();
                handles.push(s.spawn(move || {
                    let mut local_pm: AHashMap<u64, Vec<u64>> = AHashMap::new();
                    let mut local_all: AHashMap<u64, Vec<u64>> = AHashMap::new();
                    let mut local_pt: AHashMap<u64, Vec<(u64, u64)>> = AHashMap::new();
                    for meta in chunks {
                        for c in meta.iter() {
                            for r in &c.reads {
                                if !r.has_alignment_on_strand(expected_ori) {
                                    continue;
                                }
                                let bc: u64 = r.collate_key().into();
                                if !parent_set.contains(&bc) {
                                    continue;
                                }
                                let refs = r.refs();
                                if refs.is_empty() {
                                    continue;
                                }
                                let th = hash_target_set(refs);
                                let mh = mix64(th ^ mix64(r.umi()));
                                let all_entry = local_all.entry(bc).or_default();
                                if all_entry.last() != Some(&mh) {
                                    all_entry.push(mh);
                                }
                                if mol_bloom.might_contain(mh) && child_mol_set.contains(&mh) {
                                    let entry = local_pm.entry(bc).or_default();
                                    if entry.last() != Some(&mh) {
                                        entry.push(mh);
                                    }
                                }
                                if target_bloom.might_contain(th) && child_target_set.contains(&th)
                                {
                                    let pt_entry = local_pt.entry(bc).or_default();
                                    if pt_entry.last() != Some(&(th, mh)) {
                                        pt_entry.push((th, mh));
                                    }
                                }
                            }
                        }
                    }
                    for mv in local_pm.values_mut() {
                        mv.sort_unstable();
                        mv.dedup();
                    }
                    for mv in local_all.values_mut() {
                        mv.sort_unstable();
                        mv.dedup();
                    }
                    for tv in local_pt.values_mut() {
                        tv.sort_unstable();
                        tv.dedup();
                    }
                    (local_pm, local_all, local_pt)
                }));
            }

            let _ = reader_b.start_chunk_parsing(None::<fn(u64, u64)>);

            let mut merged_pm: AHashMap<u64, Vec<u64>> = AHashMap::new();
            let mut merged_all: AHashMap<u64, Vec<u64>> = AHashMap::new();
            let mut merged_pt: AHashMap<u64, Vec<(u64, u64)>> = AHashMap::new();
            for h in handles {
                let (lpm, lall, lpt) = h.join().expect("LBF Pass B worker panicked");
                for (bc, mut v) in lpm {
                    merged_pm.entry(bc).or_default().append(&mut v);
                }
                for (bc, mut v) in lall {
                    merged_all.entry(bc).or_default().append(&mut v);
                }
                for (bc, mut v) in lpt {
                    merged_pt.entry(bc).or_default().append(&mut v);
                }
            }
            (merged_pm, merged_all, merged_pt)
        });

        parent_mols = merged_pm;
        for mv in parent_mols.values_mut() {
            mv.sort_unstable();
            mv.dedup();
        }
        parent_tot_mols.reserve(merged_all.len());
        for (bc, mut mv) in merged_all {
            mv.sort_unstable();
            mv.dedup();
            parent_tot_mols.insert(bc, mv.len() as u64);
        }
        parent_target_counts.reserve(merged_pt.len());
        for (bc, mut tv) in merged_pt {
            tv.sort_unstable();
            tv.dedup();
            let mut gc: AHashMap<u64, u32> = AHashMap::new();
            let mut i = 0usize;
            while i < tv.len() {
                let th = tv[i].0;
                let mut j = i + 1;
                while j < tv.len() && tv[j].0 == th {
                    j += 1;
                }
                gc.insert(th, (j - i) as u32);
                i = j;
            }
            parent_target_counts.insert(bc, gc);
        }
    }

    let result = resolve_lbf_deconvolution(
        bc_counts,
        &child_cands,
        &child_mols,
        &parent_mols,
        &parent_tot_mols,
        &parent_target_counts,
        n_targets_obs,
        m_eff,
    );
    info!(
        log,
        "LBF barcode deconvolution: {} candidate children ({} candidate parents) -> {} merged ({} shared-mol / {} prior-only, {} ambig-resolved, {} reads), {} rejected ({} multi-mol zero-overlap) [n_targets_obs={}, M_eff={:.1}]",
        result.stats.candidate_children,
        result.stats.candidate_parents,
        result.stats.merged_barcodes,
        result.stats.merged_with_shared_molecules,
        result.stats.merged_prior_only,
        result.stats.ambiguous_resolved,
        result.stats.merged_reads,
        result.stats.rejected_edit1_barcodes,
        result.stats.rejected_zero_overlap_multi_mol,
        result.stats.n_targets_obs,
        result.stats.m_eff
    );
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn map_counts(pairs: &[(u64, u64)]) -> HashMap<u64, u64, ahash::RandomState> {
        let mut m = HashMap::with_hasher(ahash::RandomState::with_seeds(2, 7, 1, 8));
        for &(k, v) in pairs {
            m.insert(k, v);
        }
        m
    }

    fn pair_mols(mhs: impl IntoIterator<Item = u64>) -> Vec<(u64, u64)> {
        mhs.into_iter().map(|mh| (mh, mh)).collect()
    }

    #[test]
    fn shared_molecules_rescue_error_child_and_reject_independent_cell() {
        // Parent P = 0 (2000 reads)
        // Error child C_err = 1 (Hamming-1 from P, 20 reads, shares 8 of 10 molecules with P)
        // Distinct real cell C_real = 2 (Hamming-1 from P, 50 reads, shares 0 of 20 molecules with P)
        let p = 0u64;
        let c_err = 1u64; // 0b00_01: Hamming-1 from P at pos 0
        let c_real = 4u64; // 0b01_00: Hamming-1 from P at pos 1 (Hamming-2 from c_err)
        let bc_counts = map_counts(&[(p, 2000), (c_err, 20), (c_real, 50)]);
        let config = LbfDeconvConfig {
            barcode_len: 16,
            umi_len: Some(12),
            neighborhood: BarcodeNeighborhood::HammingOne,
            min_parent_reads: 10,
        };
        let (child_cands, _) = build_candidate_graph(&bc_counts, config);
        assert_eq!(child_cands.get(&c_err), Some(&vec![p]));
        assert_eq!(child_cands.get(&c_real), Some(&vec![p]));

        let mut child_mols = AHashMap::new();
        let mut parent_mols = AHashMap::new();
        let mut parent_tot = AHashMap::new();
        let parent_gc = AHashMap::new();
        child_mols.insert(c_err, pair_mols(100..110));
        child_mols.insert(c_real, pair_mols(500..520));
        parent_mols.insert(p, (100..108).collect()); // shares 8 with c_err, 0 with c_real
        parent_tot.insert(p, 1000);

        let res = resolve_lbf_deconvolution(
            &bc_counts,
            &child_cands,
            &child_mols,
            &parent_mols,
            &parent_tot,
            &parent_gc,
            10_000,
            1_000_000.0,
        );
        assert_eq!(res.remap.get(&c_err), Some(&p));
        assert_eq!(res.remap.get(&c_real), None);
        assert_eq!(res.stats.merged_barcodes, 1);
        assert_eq!(res.stats.rejected_edit1_barcodes, 1);
    }

    #[test]
    fn ambiguous_child_between_two_parents_resolves_to_molecule_sharing_parent() {
        // Parent P1 = 0b00_00 (1000 reads), Parent P2 = 0b01_01 (1200 reads)
        // Child C = 0b00_01 (Hamming-1 from BOTH P1 and P2, 10 reads)
        // Even though P2 has MORE reads than P1, C shares molecules ONLY with P1!
        let p1 = 0b00_00u64;
        let p2 = 0b01_01u64;
        let child = 0b00_01u64;
        let bc_counts = map_counts(&[(p1, 1000), (p2, 1200), (child, 10)]);
        let config = LbfDeconvConfig {
            barcode_len: 16,
            umi_len: Some(12),
            neighborhood: BarcodeNeighborhood::HammingOne,
            min_parent_reads: 10,
        };
        let (child_cands, _) = build_candidate_graph(&bc_counts, config);
        assert_eq!(child_cands.get(&child), Some(&vec![p1, p2]));

        let mut child_mols = AHashMap::new();
        let mut parent_mols = AHashMap::new();
        let mut parent_tot = AHashMap::new();
        let parent_gc = AHashMap::new();
        child_mols.insert(child, pair_mols([10, 20, 30]));
        parent_mols.insert(p1, vec![10, 20]); // 2 shared molecules
        parent_mols.insert(p2, vec![]); // 0 shared molecules
        parent_tot.insert(p1, 500);
        parent_tot.insert(p2, 600);

        let res = resolve_lbf_deconvolution(
            &bc_counts,
            &child_cands,
            &child_mols,
            &parent_mols,
            &parent_tot,
            &parent_gc,
            10_000,
            1_000_000.0,
        );
        assert_eq!(res.remap.get(&child), Some(&p1));
    }

    #[test]
    fn path_compression_collapses_two_hop_error_chain_to_root() {
        // Root P = 0b00_00 (5000 reads)
        // Mid  M = 0b00_01 (Hamming-1 from P, 100 reads, shares molecules with P)
        // Leaf L = 0b01_01 (Hamming-1 from M, 5 reads, shares molecules with M)
        let root = 0b00_00u64;
        let mid = 0b00_01u64;
        let leaf = 0b01_01u64;
        let bc_counts = map_counts(&[(root, 5000), (mid, 100), (leaf, 5)]);
        let config = LbfDeconvConfig {
            barcode_len: 16,
            umi_len: Some(12),
            neighborhood: BarcodeNeighborhood::HammingOne,
            min_parent_reads: 10,
        };
        let (child_cands, _) = build_candidate_graph(&bc_counts, config);
        let mut child_mols = AHashMap::new();
        let mut parent_mols = AHashMap::new();
        let mut parent_tot = AHashMap::new();
        let parent_gc = AHashMap::new();
        child_mols.insert(mid, pair_mols([1, 2, 3, 4]));
        child_mols.insert(leaf, pair_mols([2, 3]));
        parent_mols.insert(root, vec![1, 2, 3, 4]);
        parent_mols.insert(mid, vec![2, 3]);
        parent_tot.insert(root, 2000);
        parent_tot.insert(mid, 50);

        let res = resolve_lbf_deconvolution(
            &bc_counts,
            &child_cands,
            &child_mols,
            &parent_mols,
            &parent_tot,
            &parent_gc,
            10_000,
            1_000_000.0,
        );
        assert_eq!(res.remap.get(&mid), Some(&root));
        assert_eq!(res.remap.get(&leaf), Some(&root));
    }

    #[test]
    fn equal_lbf_tie_breaks_deterministically_by_smallest_barcode() {
        let p1 = 0b00_00u64;
        let p2 = 0b01_01u64;
        let child = 0b00_01u64;
        let bc_counts = map_counts(&[(p1, 1000), (p2, 1000), (child, 5)]);
        let config = LbfDeconvConfig {
            barcode_len: 16,
            umi_len: Some(12),
            neighborhood: BarcodeNeighborhood::HammingOne,
            min_parent_reads: 10,
        };
        let (child_cands, _) = build_candidate_graph(&bc_counts, config);
        let mut child_mols = AHashMap::new();
        let mut parent_mols = AHashMap::new();
        let mut parent_tot = AHashMap::new();
        let parent_gc = AHashMap::new();
        child_mols.insert(child, pair_mols([42, 43]));
        parent_mols.insert(p1, vec![42]);
        parent_mols.insert(p2, vec![42]);
        parent_tot.insert(p1, 500);
        parent_tot.insert(p2, 500);

        let res = resolve_lbf_deconvolution(
            &bc_counts,
            &child_cands,
            &child_mols,
            &parent_mols,
            &parent_tot,
            &parent_gc,
            10_000,
            1_000_000.0,
        );
        assert_eq!(res.remap.get(&child), Some(&p1));
    }

    #[test]
    fn short_umi_saturated_gene_protects_independent_cell_from_chimeric_merge() {
        // Short 5-bp UMI (M_eff = 256): parent P has 200 distinct UMIs on a
        // highly expressed housekeeping gene `g_hot` (p_r(g_hot) ~ 0.54).
        // Independent real edit-1 cell C shares 2 `g_hot` UMIs purely by chance
        // plus 8 non-overlapping molecules on other genes. The per-gene union-
        // collision LBF recognizes `g_hot` is saturated and refuses to merge C -> P.
        let p = 0u64;
        let c_real = 1u64;
        let g_hot = 9999u64;
        let bc_counts = map_counts(&[(p, 4000), (c_real, 40)]);
        let config = LbfDeconvConfig {
            barcode_len: 16,
            umi_len: Some(5),
            neighborhood: BarcodeNeighborhood::HammingOne,
            min_parent_reads: 10,
        };
        let (child_cands, _) = build_candidate_graph(&bc_counts, config);

        let mut child_mols = AHashMap::new();
        let mut cm: Vec<(u64, u64)> = vec![(10, g_hot), (11, g_hot)];
        for m in 100..108 {
            cm.push((m, m));
        }
        child_mols.insert(c_real, cm);

        let mut parent_mols = AHashMap::new();
        parent_mols.insert(p, vec![10, 11]);
        let mut parent_tot = AHashMap::new();
        parent_tot.insert(p, 1000); // q_dup = 0.75
        let mut parent_gc = AHashMap::new();
        let mut gc_p = AHashMap::new();
        gc_p.insert(g_hot, 200u32);
        parent_gc.insert(p, gc_p);

        let res = resolve_lbf_deconvolution(
            &bc_counts,
            &child_cands,
            &child_mols,
            &parent_mols,
            &parent_tot,
            &parent_gc,
            5_000,
            256.0,
        );
        assert_eq!(
            res.remap.get(&c_real),
            None,
            "independent edit-1 cell sharing only saturated housekeeping UMIs must not merge"
        );
    }

    #[test]
    fn shallow_pcr_duplication_rescues_true_error_child_without_hardcoded_penalty() {
        // Lightly sequenced parent P (1200 reads, 1000 distinct molecules -> q_dup = 0.167):
        // most true error-child molecules have no sibling copy on P (ln(1 - q_dup) = -0.18,
        // NOT hardcoded -1.5). Sharing 2 rare-gene molecules out of 10 cleanly rescues C -> P.
        let p = 0u64;
        let c_err = 1u64;
        let bc_counts = map_counts(&[(p, 1200), (c_err, 10)]);
        let config = LbfDeconvConfig {
            barcode_len: 16,
            umi_len: Some(12),
            neighborhood: BarcodeNeighborhood::HammingOne,
            min_parent_reads: 10,
        };
        let (child_cands, _) = build_candidate_graph(&bc_counts, config);

        let mut child_mols = AHashMap::new();
        child_mols.insert(c_err, pair_mols(1..=10));
        let mut parent_mols = AHashMap::new();
        parent_mols.insert(p, vec![1, 2]);
        let mut parent_tot = AHashMap::new();
        parent_tot.insert(p, 1000); // q_dup = 1 - 1000/1200 = 0.167
        let mut parent_gc = AHashMap::new();
        let mut gc_p = AHashMap::new();
        gc_p.insert(1, 2u32);
        gc_p.insert(2, 2u32);
        parent_gc.insert(p, gc_p);

        let res = resolve_lbf_deconvolution(
            &bc_counts,
            &child_cands,
            &child_mols,
            &parent_mols,
            &parent_tot,
            &parent_gc,
            10_000,
            1_000_000.0,
        );
        assert_eq!(
            res.remap.get(&c_err),
            Some(&p),
            "true error child under shallow PCR duplication should be rescued"
        );
    }
}
