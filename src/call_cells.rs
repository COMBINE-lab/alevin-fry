/*
 * Copyright (c) 2020-2026 COMBINE-lab.
 *
 * This file is part of alevin-fry
 * (see https://www.github.com/COMBINE-lab/alevin-fry).
 *
 * License: 3-clause BSD, see https://opensource.org/licenses/BSD-3-Clause
 */

//! Post-quantification ambient-aware cell calling.
//!
//! Combines three strictly deterministic, zero-RNG stages:
//!
//! 1. **Scale-invariant Zipf-critical log-rank inflection** (adapted from
//!    VERNIER): locates the upper cell-to-ambient cliff on
//!    $y(t) = \log_{10}(\max(1, u(10^t)))$ where $-dy/dt > 1$ (the Zipf
//!    integrability boundary) with zero absolute UMI cutoffs.
//! 2. **Dual-reference Poissonized Bhattacharyya / Hellinger ambient-soup
//!    pruning**: compares above-knee candidates simultaneously against the
//!    empirical empty-droplet profile $p_{\text{empty}}$ and lower-quartile
//!    candidate profile $p_{\text{bot}}$ using exact closed-form Poissonized
//!    expectations $E[\sum_g \sqrt{c_g p_g}]$, then fits a 2-component diagonal
//!    Gaussian EM on $(h^2, \log_{10} u)$ to prune high-ambient soup plateaus
//!    (e.g. snRNA) while preserving small homogeneous real cell populations.
//! 3. **Zero-RNG EmptyDrops-style sub-knee rescue**: computes the exact
//!    conditioned Multinomial variance of the Bhattacharyya statistic against
//!    $p_{\text{empty}}$, evaluates deterministic one-sided $z$-scores and
//!    Benjamini-Hochberg FDR $q$-values for sub-knee droplets, and rescues
//!    low-RNA real cells whose expression profile significantly diverges from
//!    ambient RNA.

use crate::matrix_market::{MatrixBatch, MatrixMarketWriter};
use anyhow::{Context, bail};
use serde::Serialize;
use slog::info;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;

/// Minimum UMI count considered for sub-knee EmptyDrops-style rescue.
pub const DEFAULT_MIN_RESCUE_UMIS: f64 = 20.0;
/// Minimum depth-invariant Hellinger divergence `h2_empty` required to rescue a
/// sub-knee droplet (guards against statistically significant but biologically
/// trivial ambient shifts at high depth).
pub const DEFAULT_MIN_RESCUE_H2: f64 = 0.15;
/// Default Benjamini-Hochberg FDR threshold for sub-knee rescue.
pub const DEFAULT_RESCUE_FDR: f64 = 0.01;

/// Configuration for post-quantification ambient-aware cell calling.
#[derive(Debug, Clone)]
pub struct CallCellsConfig {
    pub enable_prune: bool,
    pub enable_rescue: bool,
    pub rescue_fdr: f64,
    pub min_rescue_umis: f64,
    pub min_rescue_h2: f64,
    pub num_threads: usize,
}

impl Default for CallCellsConfig {
    fn default() -> Self {
        Self {
            enable_prune: true,
            enable_rescue: true,
            rescue_fdr: DEFAULT_RESCUE_FDR,
            min_rescue_umis: DEFAULT_MIN_RESCUE_UMIS,
            min_rescue_h2: DEFAULT_MIN_RESCUE_H2,
            num_threads: 4,
        }
    }
}

/// Classification outcome for each quantified barcode.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum CellCallStatus {
    /// Called above the Zipf knee and retained through ambient-soup pruning.
    CalledKnee,
    /// Initially above the Zipf knee, then pruned as part of an ambient-soup plateau.
    PrunedSoup,
    /// Initially below the Zipf knee, then rescued via significant ambient divergence.
    RescuedAmbient,
    /// Below the Zipf knee and consistent with ambient RNA.
    Empty,
}

impl CellCallStatus {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::CalledKnee => "called-knee",
            Self::PrunedSoup => "pruned-soup",
            Self::RescuedAmbient => "rescued-ambient",
            Self::Empty => "empty",
        }
    }

    pub fn is_cell(self) -> bool {
        matches!(self, Self::CalledKnee | Self::RescuedAmbient)
    }
}

/// Compact CSR representation of gene-level UMI counts (rows = barcodes, cols = genes).
#[derive(Debug, Clone)]
pub struct SparseCountMatrix {
    pub n_rows: usize,
    pub n_cols: usize,
    pub indptr: Vec<usize>,
    pub indices: Vec<u32>,
    pub data: Vec<f32>,
    pub row_sums: Vec<f64>,
}

/// Per-barcode diagnostic output of `call_cells_csr`.
#[derive(Debug, Clone)]
pub struct CellCallOutput {
    pub initial_p_cell: Vec<f32>,
    pub final_p_cell: Vec<f32>,
    pub h2_empty: Vec<f32>,
    pub h2_bot: Vec<f32>,
    pub z_empty: Vec<f32>,
    pub fdr_empty: Vec<f32>,
    pub status: Vec<CellCallStatus>,
    pub summary: CallCellsSummary,
}

/// Run-level summary written to `call_cells.json`.
#[derive(Debug, Clone, Serialize)]
pub struct CallCellsSummary {
    pub n_barcodes_total: usize,
    pub n_genes: usize,
    pub n_initial_knee_cells: usize,
    pub n_pruned_soup: usize,
    pub n_rescued_ambient: usize,
    pub n_cells_called: usize,
    pub zipf_knee_log10_umi: Option<f64>,
    pub zipf_knee_umi: Option<f64>,
    pub ambient_contrast_weight: f64,
    pub n_empty_droplets_for_profile: usize,
    pub empty_profile_total_umis: f64,
}

/// Lanczos approximation for `ln(Gamma(x))` (`x > 0`), accurate to `< 1e-13`.
#[inline]
fn lgamma(x: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let z = x - 1.0;
    let mut sum = COEFFS[0];
    for (i, &c) in COEFFS.iter().enumerate().skip(1) {
        sum += c / (z + i as f64);
    }
    let t = z + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + sum.ln()
}

/// Complementary error function `erfc(x)` via Abramowitz & Stegun 7.1.26
/// (max absolute error `< 1.5e-7`, monotone and exact at extremes).
#[inline]
fn erfc_approx(x: f64) -> f64 {
    if x < 0.0 {
        return 2.0 - erfc_approx(-x);
    }
    if x > 26.0 {
        return 0.0;
    }
    let t = 1.0 / (1.0 + 0.327_591_1 * x);
    let poly = t
        * (0.254_829_592
            + t * (-0.284_496_736
                + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));
    (poly * (-x * x).exp()).clamp(0.0, 2.0)
}

/// Standard normal upper-tail survival probability `P(Z >= z)`.
#[inline]
fn normal_sf(z: f64) -> f64 {
    if z <= -8.0 {
        1.0
    } else if z >= 36.0 {
        0.0
    } else {
        0.5 * erfc_approx(z * std::f64::consts::FRAC_1_SQRT_2)
    }
}

/// Exact closed-form (zero-RNG) Poissonized mean and conditioned Multinomial
/// standard deviation of the Bhattacharyya affinity $B = \sum_g \sqrt{c_g p_g}$
/// under $\text{Mult}(n, p)$.
///
/// Uses:
/// - exact 3rd-order series for $\lambda < 0.05$,
/// - exact Poisson summation over $[\lambda - 6\sqrt{\lambda}, \lambda + 7\sqrt{\lambda}+5]$
///   for $0.05 \le \lambda \le 100$,
/// - exact $O(1)$ asymptotic expansion for $\lambda > 100$.
pub fn exact_bhatt_mean_and_std(p_nz: &[f64], n_val: f64) -> (f64, f64) {
    let mut mu_sum = 0.0f64;
    let mut var_pois = 0.0f64;
    let mut cov_bn = 0.0f64;

    for &pg in p_nz {
        let lam = n_val * pg;
        if lam <= 0.0 {
            continue;
        }
        let sp = pg.sqrt();
        if lam < 0.05 {
            let p1 = lam * (-lam).exp();
            let p2 = 0.5 * lam * p1;
            let p3 = (1.0 / 3.0) * lam * p2;
            const SQRT2: f64 = std::f64::consts::SQRT_2;
            const SQRT3: f64 = 1.732_050_807_568_877_2;
            let e_sqrt = p1 + SQRT2 * p2 + SQRT3 * p3;
            let e_c32 = p1 + (2.0 * SQRT2) * p2 + (3.0 * SQRT3) * p3;
            mu_sum += sp * e_sqrt;
            var_pois += pg * (lam - e_sqrt * e_sqrt).max(0.0);
            cov_bn += sp * (e_c32 - lam * e_sqrt);
        } else if lam > 100.0 {
            // Exact 2nd-order asymptotics for Pois(lam):
            // E[sqrt(c)] = sqrt(lam) * (1 - 1/(8*lam) - 7/(128*lam^2))
            // Var(sqrt(c)) = 1/4 + 3/(32*lam)
            // Cov(sqrt(c), c) = sqrt(lam)/2 * (1 + 1/(8*lam))
            let sq = lam.sqrt();
            let inv_l = 1.0 / lam;
            let e_sqrt = sq * (1.0 - 0.125 * inv_l - (7.0 / 128.0) * inv_l * inv_l);
            mu_sum += sp * e_sqrt;
            var_pois += pg * (0.25 + (3.0 / 32.0) * inv_l);
            cov_bn += sp * (0.5 * sq * (1.0 + 0.125 * inv_l));
        } else {
            let sq = lam.sqrt();
            let log_lam = lam.ln();
            let c_lo = if lam > 25.0 {
                ((lam - 6.0 * sq).floor() as i64).max(1)
            } else {
                1
            };
            let c_hi = if lam > 25.0 {
                (lam + 6.0 * sq).ceil() as i64
            } else {
                (lam + 7.0 * sq + 5.0).ceil() as i64
            };
            let mut e_sqrt = 0.0f64;
            let mut e_c32 = 0.0f64;
            for c in c_lo..=c_hi {
                let cd = c as f64;
                let pmf = (cd * log_lam - lam - lgamma(cd + 1.0)).exp();
                let sc = cd.sqrt();
                e_sqrt += pmf * sc;
                e_c32 += pmf * cd * sc;
            }
            mu_sum += sp * e_sqrt;
            var_pois += pg * (lam - e_sqrt * e_sqrt).max(0.0);
            cov_bn += sp * (e_c32 - lam * e_sqrt);
        }
    }

    // Condition out total count N = sum_g c_g (Poisson variance = n_val) to get
    // the Multinomial(n, p) variance of B.
    let var_mult = if n_val > 0.0 {
        (var_pois - (cov_bn * cov_bn) / n_val).max(1e-12)
    } else {
        1e-12
    };
    (mu_sum, var_mult.sqrt())
}

/// Precomputed 20-point log-UMI lookup grid for `(mu(u), sigma(u))` of the
/// Bhattacharyya affinity under `Mult(u, p_ref)`.
struct BhattNullGrid {
    log_n: Vec<f64>,
    mu: Vec<f64>,
    sigma: Vec<f64>,
}

impl BhattNullGrid {
    fn build(p_nz: &[f64], u_min: f64, u_max: f64, num_threads: usize) -> Self {
        const NG: usize = 20;
        let n_lo = u_min.max(5.0);
        let n_hi = u_max.max(n_lo + 1.0);
        let mut nv_grid = Vec::with_capacity(NG);
        let mut prev_n = -1.0f64;
        for k in 0..NG {
            let frac = (k as f64) / ((NG - 1) as f64);
            let nv = (n_lo * (n_hi / n_lo).powf(frac) + 0.5).floor();
            if nv <= prev_n {
                continue;
            }
            prev_n = nv;
            nv_grid.push(nv);
        }

        let n_grid = nv_grid.len();
        let workers = num_threads.clamp(1, n_grid.max(1));
        let mut results = vec![(0.0f64, 0.0f64); n_grid];

        if workers <= 1 || n_grid <= 2 {
            for (slot, &nv) in results.iter_mut().zip(nv_grid.iter()) {
                *slot = exact_bhatt_mean_and_std(p_nz, nv);
            }
        } else {
            let chunk_size = n_grid.div_ceil(workers);
            std::thread::scope(|s| {
                for (chunk_idx, out_chunk) in results.chunks_mut(chunk_size).enumerate() {
                    let start = chunk_idx * chunk_size;
                    let nv_slice = &nv_grid[start..start + out_chunk.len()];
                    s.spawn(move || {
                        for (slot, &nv) in out_chunk.iter_mut().zip(nv_slice.iter()) {
                            *slot = exact_bhatt_mean_and_std(p_nz, nv);
                        }
                    });
                }
            });
        }

        let log_n = nv_grid.iter().map(|&n| n.ln()).collect();
        let mu = results.iter().map(|&(m, _)| m).collect();
        let sigma = results.iter().map(|&(_, sd)| sd).collect();
        Self { log_n, mu, sigma }
    }

    #[inline]
    fn eval(&self, u: f64) -> (f64, f64) {
        let lx = u.max(1.0).ln();
        let n = self.log_n.len();
        if n == 0 {
            return (1.0, 1.0);
        }
        if n == 1 || lx <= self.log_n[0] {
            return (self.mu[0], self.sigma[0]);
        }
        if lx >= self.log_n[n - 1] {
            return (self.mu[n - 1], self.sigma[n - 1]);
        }
        let hi = self.log_n.partition_point(|&v| v <= lx).min(n - 1);
        let lo = hi - 1;
        let t = (lx - self.log_n[lo]) / (self.log_n[hi] - self.log_n[lo]).max(1e-12);
        let m = self.mu[lo] + t * (self.mu[hi] - self.mu[lo]);
        let s = self.sigma[lo] + t * (self.sigma[hi] - self.sigma[lo]);
        (m, s)
    }
}

/// Compute observed Bhattacharyya affinity $B_j = \sum_g \frac{c_g}{\sqrt{\max(1, c_g)}} \sqrt{p_g}$
/// for row `row_idx`. Note that for integer counts $c_g \ge 1$, $c_g / \sqrt{c_g} = \sqrt{c_g}$,
/// while fractional EM counts $0 < c_g < 1$ remain bounded cleanly by $c_g \sqrt{p_g}$.
#[inline]
fn row_bhatt_stat(mat: &SparseCountMatrix, row_idx: usize, sp_ref: &[f64]) -> f64 {
    let start = mat.indptr[row_idx];
    let end = mat.indptr[row_idx + 1];
    let mut bs = 0.0f64;
    for k in start..end {
        let c = (mat.data[k] as f64).max(0.0);
        let g = mat.indices[k] as usize;
        if c > 0.0 && g < sp_ref.len() {
            let sp = sp_ref[g];
            if sp > 0.0 {
                bs += c * sp / c.max(1.0).sqrt();
            }
        }
    }
    bs
}

fn quantile_val(mut v: Vec<f64>, q: f64) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    v.sort_unstable_by(f64::total_cmp);
    let pos = q.clamp(0.0, 1.0) * ((v.len() - 1) as f64);
    let lo = pos.floor() as usize;
    let hi = (lo + 1).min(v.len() - 1);
    v[lo] + (pos - (lo as f64)) * (v[hi] - v[lo])
}

/// Benjamini-Hochberg step-up FDR adjustment.
fn benjamini_hochberg(pvals: &[f64]) -> Vec<f64> {
    let m = pvals.len();
    if m == 0 {
        return Vec::new();
    }
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_unstable_by(|&a, &b| pvals[a].total_cmp(&pvals[b]).then_with(|| a.cmp(&b)));
    let mut qvals = vec![1.0f64; m];
    let mut min_q = 1.0f64;
    for rank_rev in (0..m).rev() {
        let idx = order[rank_rev];
        let rank = (rank_rev + 1) as f64;
        let q = (pvals[idx] * (m as f64) / rank).min(min_q).clamp(0.0, 1.0);
        min_q = q;
        qvals[idx] = q;
    }
    qvals
}

/// Run the full 3-stage deterministic ambient-aware cell caller on a CSR
/// gene-by-barcode count matrix.
pub fn call_cells_csr(
    mat: &SparseCountMatrix,
    barcodes: &[String],
    config: &CallCellsConfig,
) -> CellCallOutput {
    let n_cells = mat.n_rows;
    let n_genes = mat.n_cols;
    let mut initial_p_cell = vec![1.0f32; n_cells];
    let mut final_p_cell = vec![1.0f32; n_cells];
    let mut h2_empty = vec![0.0f32; n_cells];
    let mut h2_bot = vec![0.0f32; n_cells];
    let mut z_empty = vec![0.0f32; n_cells];
    let mut fdr_empty = vec![1.0f32; n_cells];
    let mut status = vec![CellCallStatus::CalledKnee; n_cells];

    let mut zipf_knee_log10_umi: Option<f64> = None;
    let mut zipf_knee_umi: Option<f64> = None;
    let mut ambient_contrast_weight = 0.0f64;
    let mut n_empty_profile = 0usize;

    // -----------------------------------------------------------------------
    // Stage 1: Strictly Scale-Invariant Zipf-Critical Log-Rank Inflection
    // -----------------------------------------------------------------------
    let mut has_zipf_knee = false;
    if n_cells >= 20 {
        let mut u_desc: Vec<f64> = mat.row_sums.iter().map(|&u| u.max(1.0)).collect();
        u_desc.sort_unstable_by(|a, b| b.total_cmp(a));
        let r_min = 10usize.min(n_cells - 1);
        let t_lo = (r_min as f64).log10();
        let t_hi = (n_cells as f64).log10();

        if t_hi > t_lo + 0.05 {
            const G: usize = 200;
            let mut yg = [0.0f64; G];
            for (i, yg_i) in yg.iter_mut().enumerate() {
                let t = t_lo + (t_hi - t_lo) * (i as f64) / ((G - 1) as f64);
                let ridx = ((10.0f64.powf(t).round() - 1.0).max(0.0) as usize).min(n_cells - 1);
                *yg_i = u_desc[ridx].log10();
            }

            const R: usize = 12;
            let mut kern = [0.0f64; 2 * R + 1];
            let mut ksum = 0.0f64;
            for (idx, k_val) in kern.iter_mut().enumerate() {
                let k = (idx as isize) - (R as isize);
                let w = (-0.5 * ((k as f64) / 4.0).powi(2)).exp();
                *k_val = w;
                ksum += w;
            }
            for w in &mut kern {
                *w /= ksum;
            }

            let mut ysm = [0.0f64; G];
            for (i, ysm_i) in ysm.iter_mut().enumerate() {
                let mut acc = 0.0f64;
                for (kidx, &kw) in kern.iter().enumerate() {
                    let j = (i as isize + kidx as isize - R as isize).clamp(0, (G - 1) as isize)
                        as usize;
                    acc += yg[j] * kw;
                }
                *ysm_i = acc;
            }

            let dt = (t_hi - t_lo) / ((G - 1) as f64);
            let mut sl = [0.0f64; G];
            for (i, sl_i) in sl.iter_mut().enumerate() {
                let i0 = i.saturating_sub(1);
                let i1 = (i + 1).min(G - 1);
                *sl_i = -(ysm[i1] - ysm[i0]) / (((i1 - i0) as f64) * dt);
            }

            let y_max = ysm[0];
            let y_min = ysm[G - 1];
            let y_span = (y_max - y_min).max(0.1);
            let mut best_sc = -1.0f64;
            let mut best_y = 0.0f64;
            let mut best_w = 0.1f64;

            for i in 2..(G - 2) {
                if sl[i] > sl[i - 1] && sl[i] >= sl[i + 1] && sl[i] > 1.0 {
                    let mut jl = i;
                    let mut jr = i;
                    while jl > 0 && sl[jl] > 0.5 {
                        jl -= 1;
                    }
                    while jr < G - 1 && sl[jr] > 0.5 {
                        jr += 1;
                    }
                    let rel_mid = ((ysm[i] - y_min) / y_span).clamp(0.0, 1.0);
                    let sc = sl[i] * rel_mid * rel_mid;
                    if sc > best_sc {
                        best_sc = sc;
                        best_y = ysm[i];
                        best_w = (0.25 * (ysm[jl] - ysm[jr]).max(0.05)).max(0.05);
                    }
                }
            }

            if best_sc > 0.0 {
                has_zipf_knee = true;
                zipf_knee_log10_umi = Some(best_y);
                zipf_knee_umi = Some(10.0f64.powf(best_y));
                for i in 0..n_cells {
                    let xi = mat.row_sums[i].max(1.0).log10();
                    let p = 1.0 / (1.0 + ((best_y - xi) / best_w).clamp(-50.0, 50.0).exp());
                    initial_p_cell[i] = p as f32;
                    final_p_cell[i] = p as f32;
                    status[i] = if p >= 0.5 {
                        CellCallStatus::CalledKnee
                    } else {
                        CellCallStatus::Empty
                    };
                }
            }
        }
    }

    let n_initial_knee_cells = status
        .iter()
        .filter(|&&s| s == CellCallStatus::CalledKnee)
        .count();

    // -----------------------------------------------------------------------
    // Pool empirical empty-droplet profile p_empty for Stages 2 & 3
    // -----------------------------------------------------------------------
    let mut cand_idx = Vec::new();
    let mut sub_knee_idx = Vec::new();
    let mut ep_sum = vec![0.0f64; n_genes];
    let mut ep_tot = 0.0f64;

    if has_zipf_knee && n_cells >= 70 && n_genes >= 10 {
        for (i, &p0) in initial_p_cell.iter().enumerate() {
            if p0 >= 0.5 {
                cand_idx.push(i);
            } else {
                sub_knee_idx.push(i);
                n_empty_profile += 1;
                let start = mat.indptr[i];
                let end = mat.indptr[i + 1];
                for k in start..end {
                    let g = mat.indices[k] as usize;
                    let v = (mat.data[k] as f64).max(0.0);
                    if g < n_genes && v > 0.0 {
                        ep_sum[g] += v;
                        ep_tot += v;
                    }
                }
            }
        }
    }
    let ep_tot_saved = ep_tot;

    let mut sp_ep = vec![0.0f64; n_genes];
    let mut p_ep_nz = Vec::new();
    if n_empty_profile >= 50 && ep_tot >= 200.0 {
        for g in 0..n_genes {
            if ep_sum[g] > 0.0 {
                let pg = ep_sum[g] / ep_tot;
                sp_ep[g] = pg.sqrt();
                p_ep_nz.push(pg);
            }
        }
    }

    // Build shared empty-profile Bhattacharyya grid covering all droplets we score.
    let mut u_global_min = f64::INFINITY;
    let mut u_global_max = 0.0f64;
    if p_ep_nz.len() >= 10 {
        for &ci in cand_idx.iter().chain(sub_knee_idx.iter()) {
            let u = mat.row_sums[ci];
            if u > 0.0 {
                u_global_min = u_global_min.min(u);
                u_global_max = u_global_max.max(u);
            }
        }
    }
    let ep_grid = if p_ep_nz.len() >= 10 && u_global_max >= 5.0 && u_global_min <= u_global_max {
        Some(BhattNullGrid::build(
            &p_ep_nz,
            u_global_min,
            u_global_max,
            config.num_threads,
        ))
    } else {
        None
    };

    // -----------------------------------------------------------------------
    // Stage 2: Dual-Reference Bhattacharyya / Hellinger 2D EM Soup Pruning
    // -----------------------------------------------------------------------
    let mut n_pruned_soup = 0usize;
    if config.enable_prune
        && let Some(ref ep_grid) = ep_grid
        && cand_idx.len() >= 40
    {
        let n_cand = cand_idx.len();
        let u_cand: Vec<f64> = cand_idx.iter().map(|&ci| mat.row_sums[ci]).collect();
        let u_min = u_cand
            .iter()
            .copied()
            .filter(|&u| u > 0.0)
            .fold(f64::INFINITY, f64::min);
        let u_max = u_cand.iter().copied().fold(0.0f64, f64::max);

        if u_max >= 5.0 && u_min <= u_max {
            let mut ord: Vec<usize> = (0..n_cand).collect();
            ord.sort_unstable_by(|&a, &b| {
                u_cand[a]
                    .total_cmp(&u_cand[b])
                    .then_with(|| barcodes[cand_idx[a]].cmp(&barcodes[cand_idx[b]]))
            });
            let n_bot = (n_cand / 4).max(20).min(n_cand);
            let mut bot_sum = vec![0.0f64; n_genes];
            let mut bot_tot = 0.0f64;
            for &ord_idx in ord.iter().take(n_bot) {
                let ci = cand_idx[ord_idx];
                let start = mat.indptr[ci];
                let end = mat.indptr[ci + 1];
                for k in start..end {
                    let g = mat.indices[k] as usize;
                    let v = (mat.data[k] as f64).max(0.0);
                    if g < n_genes && v > 0.0 {
                        bot_sum[g] += v;
                        bot_tot += v;
                    }
                }
            }

            let mut sp_bot = vec![0.0f64; n_genes];
            let mut p_bot_nz = Vec::new();
            if bot_tot >= 200.0 {
                for g in 0..n_genes {
                    if bot_sum[g] > 0.0 {
                        let pg = bot_sum[g] / bot_tot;
                        sp_bot[g] = pg.sqrt();
                        p_bot_nz.push(pg);
                    }
                }
            }

            if p_bot_nz.len() >= 10 {
                let bot_grid = BhattNullGrid::build(&p_bot_nz, u_min, u_max, config.num_threads);
                let mut h2 = vec![0.0f64; n_cand];
                let mut x = vec![0.0f64; n_cand];

                for j in 0..n_cand {
                    let ci = cand_idx[j];
                    let u = u_cand[j].max(1.0);
                    let b_ep = row_bhatt_stat(mat, ci, &sp_ep);
                    let (mu_ep, sd_ep) = ep_grid.eval(u);
                    let h2_e = (1.0 - b_ep / mu_ep.max(1e-9)).max(0.0);
                    let z_e = (mu_ep - b_ep) / sd_ep.max(1e-9);

                    let b_bot = row_bhatt_stat(mat, ci, &sp_bot);
                    let (mu_bot, _) = bot_grid.eval(u);
                    let h2_b = (1.0 - b_bot / mu_bot.max(1e-9)).max(0.0);

                    h2_empty[ci] = h2_e as f32;
                    h2_bot[ci] = h2_b as f32;
                    z_empty[ci] = z_e as f32;
                    h2[j] = 0.5 * (h2_b + h2_e);
                    x[j] = u.log10();
                }

                // Deterministic 2-component equal-variance diagonal Gaussian EM on (h2, log10(u)).
                let mut mb0 = quantile_val(h2.clone(), 0.25);
                let mut mb1 = quantile_val(h2.clone(), 0.75).max(mb0 + 0.02);
                let mut mx0 = quantile_val(x.clone(), 0.25);
                let mut mx1 = quantile_val(x.clone(), 0.75);
                let mean_b = h2.iter().sum::<f64>() / (n_cand as f64);
                let mean_x = x.iter().sum::<f64>() / (n_cand as f64);
                let var_b = h2.iter().map(|&v| (v - mean_b).powi(2)).sum::<f64>() / (n_cand as f64);
                let var_x = x.iter().map(|&v| (v - mean_x).powi(2)).sum::<f64>() / (n_cand as f64);
                let mut sb = (0.5 * var_b.sqrt()).max(0.015);
                let mut sx = (0.5 * var_x.sqrt()).max(0.08);
                let mut pi1 = 0.5f64;
                let mut r1 = vec![0.5f64; n_cand];

                for _ in 0..50 {
                    let inv_b2 = 1.0 / (sb * sb).max(1e-6);
                    let inv_x2 = 1.0 / (sx * sx).max(1e-4);
                    let lp0 = (1.0 - pi1).max(1e-6).ln();
                    let lp1 = pi1.max(1e-6).ln();
                    let (mut w0, mut w1) = (0.0, 0.0);
                    let (mut nb0, mut nb1) = (0.0, 0.0);
                    let (mut nx0, mut nx1) = (0.0, 0.0);

                    for j in 0..n_cand {
                        let db0 = h2[j] - mb0;
                        let dx0 = x[j] - mx0;
                        let db1 = h2[j] - mb1;
                        let dx1 = x[j] - mx1;
                        let ll0 = lp0 - 0.5 * (db0 * db0 * inv_b2 + dx0 * dx0 * inv_x2);
                        let ll1 = lp1 - 0.5 * (db1 * db1 * inv_b2 + dx1 * dx1 * inv_x2);
                        let p1j = 1.0 / (1.0 + (ll0 - ll1).clamp(-50.0, 50.0).exp());
                        let p0j = 1.0 - p1j;
                        r1[j] = p1j;
                        w0 += p0j;
                        w1 += p1j;
                        nb0 += p0j * h2[j];
                        nb1 += p1j * h2[j];
                        nx0 += p0j * x[j];
                        nx1 += p1j * x[j];
                    }
                    w0 = w0.max(1e-6);
                    w1 = w1.max(1e-6);
                    pi1 = (w1 / (n_cand as f64)).clamp(1e-4, 1.0 - 1e-4);
                    let mut mb0_n = nb0 / w0;
                    let mut mb1_n = nb1 / w1;
                    let mut mx0_n = nx0 / w0;
                    let mut mx1_n = nx1 / w1;
                    if mb0_n > mb1_n {
                        std::mem::swap(&mut mb0_n, &mut mb1_n);
                        std::mem::swap(&mut mx0_n, &mut mx1_n);
                        pi1 = 1.0 - pi1;
                        for r in &mut r1 {
                            *r = 1.0 - *r;
                        }
                    }
                    let delta = (mb0_n - mb0).abs()
                        + (mb1_n - mb1).abs()
                        + (mx0_n - mx0).abs()
                        + (mx1_n - mx1).abs();
                    mb0 = mb0_n;
                    mb1 = mb1_n;
                    mx0 = mx0_n;
                    mx1 = mx1_n;

                    let mut vb = 0.0;
                    let mut vx = 0.0;
                    for j in 0..n_cand {
                        let p1j = r1[j];
                        let p0j = 1.0 - p1j;
                        vb += p0j * (h2[j] - mb0).powi(2) + p1j * (h2[j] - mb1).powi(2);
                        vx += p0j * (x[j] - mx0).powi(2) + p1j * (x[j] - mx1).powi(2);
                    }
                    sb = (vb / (n_cand as f64)).max(1e-6).sqrt().max(0.012);
                    sx = (vx / (n_cand as f64)).max(1e-4).sqrt().max(0.08);
                    if delta < 1e-6 {
                        break;
                    }
                }

                // Strictly dimensionless ambient-plateau contrast weight w_amb in [0, 1].
                let rho = mb0 / mb1.max(1e-6);
                let d_bc = ((mb1 - mb0) / sb).max(0.0);
                let d_x = ((mx1 - mx0) / sx).max(0.0);
                let c_ratio = ((1.0 - rho) / (1.0 + rho)).max(0.0);
                let w_amb = c_ratio
                    * (1.0 - (-0.5 * d_x * d_x).exp())
                    * (1.0 - (-0.125 * d_bc * d_bc).exp());
                ambient_contrast_weight = w_amb;

                for j in 0..n_cand {
                    let ci = cand_idx[j];
                    let p_non_soup = 1.0 - (1.0 - r1[j]) * w_amb;
                    let p_new = (initial_p_cell[ci] as f64).min(p_non_soup);
                    final_p_cell[ci] = p_new as f32;
                    if p_new < 0.5 {
                        status[ci] = CellCallStatus::PrunedSoup;
                        n_pruned_soup += 1;
                    }
                }
            }
        }
    }

    // -----------------------------------------------------------------------
    // Stage 3: Zero-RNG EmptyDrops-Style Sub-Knee Ambient-Divergent Rescue
    // -----------------------------------------------------------------------
    let mut n_rescued_ambient = 0usize;
    if config.enable_rescue
        && let Some(ref ep_grid) = ep_grid
        && !sub_knee_idx.is_empty()
    {
        let rescue_cands: Vec<usize> = sub_knee_idx
            .iter()
            .copied()
            .filter(|&ci| mat.row_sums[ci] >= config.min_rescue_umis)
            .collect();

        if !rescue_cands.is_empty() {
            let mut pvals = Vec::with_capacity(rescue_cands.len());
            for &ci in &rescue_cands {
                let u = mat.row_sums[ci].max(1.0);
                let b_ep = row_bhatt_stat(mat, ci, &sp_ep);
                let (mu_ep, sd_ep) = ep_grid.eval(u);
                let h2_e = (1.0 - b_ep / mu_ep.max(1e-9)).max(0.0);
                let z_e = (mu_ep - b_ep) / sd_ep.max(1e-9);
                h2_empty[ci] = h2_e as f32;
                z_empty[ci] = z_e as f32;
                pvals.push(normal_sf(z_e));
            }
            let qvals = benjamini_hochberg(&pvals);
            for (&ci, &q) in rescue_cands.iter().zip(qvals.iter()) {
                fdr_empty[ci] = q as f32;
                if q <= config.rescue_fdr && (h2_empty[ci] as f64) >= config.min_rescue_h2 {
                    status[ci] = CellCallStatus::RescuedAmbient;
                    final_p_cell[ci] = (1.0 - q).max(0.5) as f32;
                    n_rescued_ambient += 1;
                }
            }
        }
    }

    let n_cells_called = status.iter().filter(|s| s.is_cell()).count();
    CellCallOutput {
        initial_p_cell,
        final_p_cell,
        h2_empty,
        h2_bot,
        z_empty,
        fdr_empty,
        status,
        summary: CallCellsSummary {
            n_barcodes_total: n_cells,
            n_genes,
            n_initial_knee_cells,
            n_pruned_soup,
            n_rescued_ambient,
            n_cells_called,
            zipf_knee_log10_umi,
            zipf_knee_umi,
            ambient_contrast_weight,
            n_empty_droplets_for_profile: n_empty_profile,
            empty_profile_total_umis: ep_tot_saved,
        },
    }
}

/// Load a Matrix Market count matrix from an `alevin-fry quant` output directory
/// into a gene-level `SparseCountMatrix` (collapsing USA `S + U + A` columns
/// per gene when `usa_mode` is true).
pub fn load_quant_csr(
    quant_dir: &Path,
) -> anyhow::Result<(SparseCountMatrix, Vec<String>, Vec<String>, bool)> {
    let alevin_dir = quant_dir.join("alevin");
    let rows_path = alevin_dir.join("quants_mat_rows.txt");
    let cols_path = alevin_dir.join("quants_mat_cols.txt");
    let mtx_path = alevin_dir.join("quants_mat.mtx");

    let barcodes: Vec<String> = BufReader::new(
        File::open(&rows_path)
            .with_context(|| format!("could not open {}", rows_path.display()))?,
    )
    .lines()
    .collect::<std::io::Result<Vec<_>>>()?;

    let raw_cols: Vec<String> = BufReader::new(
        File::open(&cols_path)
            .with_context(|| format!("could not open {}", cols_path.display()))?,
    )
    .lines()
    .collect::<std::io::Result<Vec<_>>>()?;

    let usa_mode = quant_dir
        .join("quant.json")
        .exists()
        .then(|| {
            fs::read_to_string(quant_dir.join("quant.json"))
                .ok()
                .and_then(|s| serde_json::from_str::<serde_json::Value>(&s).ok())
                .and_then(|v| v.get("usa_mode")?.as_bool())
        })
        .flatten()
        .unwrap_or(false);

    let n_rows = barcodes.len();
    let raw_n_cols = raw_cols.len();
    let n_genes = if usa_mode && raw_n_cols.is_multiple_of(3) {
        raw_n_cols / 3
    } else {
        raw_n_cols
    };

    // Stream MTX coordinate triplets into per-row buckets (handles arbitrary row
    // order emitted by multi-threaded `quant` cleanly).
    let mut reader = BufReader::new(
        File::open(&mtx_path).with_context(|| format!("could not open {}", mtx_path.display()))?,
    );
    let mut line = String::new();
    let mut dims_seen = false;
    let mut row_entries: Vec<Vec<(u32, f32)>> = vec![Vec::new(); n_rows];

    while reader.read_line(&mut line)? > 0 {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('%') {
            line.clear();
            continue;
        }
        if !dims_seen {
            let mut parts = trimmed.split_whitespace();
            let mtx_rows: usize = parts
                .next()
                .context("malformed MTX header (missing rows)")?
                .parse()?;
            let mtx_cols: usize = parts
                .next()
                .context("malformed MTX header (missing cols)")?
                .parse()?;
            if mtx_rows < n_rows || mtx_cols != raw_n_cols {
                bail!(
                    "MTX dimensions ({mtx_rows} x {mtx_cols}) do not match rows/cols files ({n_rows} x {raw_n_cols})"
                );
            }
            dims_seen = true;
            line.clear();
            continue;
        }
        let mut parts = trimmed.split_whitespace();
        let r1: usize = parts
            .next()
            .context("malformed MTX triplet (missing row)")?
            .parse()?;
        let c1: usize = parts
            .next()
            .context("malformed MTX triplet (missing col)")?
            .parse()?;
        let val: f32 = parts
            .next()
            .context("malformed MTX triplet (missing value)")?
            .parse()?;
        if r1 >= 1 && r1 <= n_rows && c1 >= 1 && c1 <= raw_n_cols && val > 0.0 {
            let gene_col = ((c1 - 1) % n_genes) as u32;
            row_entries[r1 - 1].push((gene_col, val));
        }
        line.clear();
    }

    let mut indptr = Vec::with_capacity(n_rows + 1);
    let mut indices = Vec::new();
    let mut data = Vec::new();
    let mut row_sums = Vec::with_capacity(n_rows);
    indptr.push(0);

    for mut entries in row_entries {
        if usa_mode && entries.len() > 1 {
            // Merge S + U + A entries belonging to the same gene.
            entries.sort_unstable_by_key(|&(g, _)| g);
            let mut write = 0usize;
            for read in 0..entries.len() {
                let (g, v) = entries[read];
                if write > 0 && entries[write - 1].0 == g {
                    entries[write - 1].1 += v;
                } else {
                    entries[write] = (g, v);
                    write += 1;
                }
            }
            entries.truncate(write);
        }
        let mut rsum = 0.0f64;
        for (g, v) in entries {
            indices.push(g);
            data.push(v);
            rsum += v as f64;
        }
        indptr.push(indices.len());
        row_sums.push(rsum);
    }

    let mat = SparseCountMatrix {
        n_rows,
        n_cols: n_genes,
        indptr,
        indices,
        data,
        row_sums,
    };
    Ok((mat, barcodes, raw_cols, usa_mode))
}

/// Write a filtered MTX matrix preserving the exact original columns (including
/// full USA S/U/A columns) for only the called cell barcodes.
fn write_filtered_mtx(
    quant_dir: &Path,
    output_dir: &Path,
    barcodes: &[String],
    raw_cols: &[String],
    status: &[CellCallStatus],
) -> anyhow::Result<u64> {
    let out_alevin = output_dir.join("alevin");
    fs::create_dir_all(&out_alevin)?;

    let mut old_to_new: Vec<Option<usize>> = vec![None; barcodes.len()];
    let mut new_row = 0usize;
    {
        let mut rows_out = BufWriter::new(File::create(out_alevin.join("quants_mat_rows.txt"))?);
        for (i, bc) in barcodes.iter().enumerate() {
            if status[i].is_cell() {
                old_to_new[i] = Some(new_row);
                writeln!(rows_out, "{bc}")?;
                new_row += 1;
            }
        }
        rows_out.flush()?;
    }
    {
        let mut cols_out = BufWriter::new(File::create(out_alevin.join("quants_mat_cols.txt"))?);
        for col in raw_cols {
            writeln!(cols_out, "{col}")?;
        }
        cols_out.flush()?;
    }

    let mtx_in_path = quant_dir.join("alevin/quants_mat.mtx");
    let mut reader = BufReader::new(File::open(&mtx_in_path)?);
    let mtx_out_file = File::create(out_alevin.join("quants_mat.mtx"))?;
    let writer = Mutex::new(MatrixMarketWriter::new(
        mtx_out_file,
        new_row,
        raw_cols.len(),
    )?);
    let mut batch = MatrixBatch::default();

    let mut line = String::new();
    let mut dims_seen = false;
    while reader.read_line(&mut line)? > 0 {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('%') {
            line.clear();
            continue;
        }
        if !dims_seen {
            dims_seen = true;
            line.clear();
            continue;
        }
        let mut parts = trimmed.split_whitespace();
        let r1: usize = parts.next().unwrap().parse()?;
        let c1: usize = parts.next().unwrap().parse()?;
        let val: f32 = parts.next().unwrap().parse()?;
        if r1 >= 1
            && r1 <= old_to_new.len()
            && let Some(nr) = old_to_new[r1 - 1]
        {
            batch.push(nr, c1 - 1, val, &writer)?;
        }
        line.clear();
    }
    batch.flush(&writer)?;
    let nnz = writer
        .into_inner()
        .map_err(|_| anyhow::anyhow!("filtered MTX writer lock poisoned"))?
        .finish()?;
    Ok(nnz)
}

/// CLI options for `alevin-fry call-cells`.
pub struct CallCellsOpts<'a> {
    pub input_dir: &'a PathBuf,
    pub output_dir: &'a PathBuf,
    pub config: CallCellsConfig,
    pub write_filtered_mtx: bool,
    pub cmdline: &'a str,
    pub version: &'a str,
    pub log: &'a slog::Logger,
}

/// Run the `alevin-fry call-cells` workflow on a quantified output directory.
pub fn run_call_cells(opts: CallCellsOpts) -> anyhow::Result<CallCellsSummary> {
    fs::create_dir_all(opts.output_dir).with_context(|| {
        format!(
            "could not create call-cells output directory {}",
            opts.output_dir.display()
        )
    })?;

    let (mat, barcodes, raw_cols, usa_mode) = load_quant_csr(opts.input_dir)?;
    info!(
        opts.log,
        "loaded count matrix: {} barcodes x {} genes (usa_mode={})",
        mat.n_rows,
        mat.n_cols,
        usa_mode
    );

    let output = call_cells_csr(&mat, &barcodes, &opts.config);
    let summary = output.summary.clone();

    // Write per-barcode diagnostics table.
    let tsv_path = opts.output_dir.join("cell_calls.tsv");
    {
        let mut w = BufWriter::new(File::create(&tsv_path)?);
        writeln!(
            w,
            "CB\tTotalUMIs\tInitialPCell\tFinalPCell\tH2Empty\tH2Bot\tZEmpty\tFdrEmpty\tStatus\tIsCell"
        )?;
        for (i, bc) in barcodes.iter().enumerate() {
            writeln!(
                w,
                "{}\t{:.2}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.4}\t{:.6e}\t{}\t{}",
                bc,
                mat.row_sums[i],
                output.initial_p_cell[i],
                output.final_p_cell[i],
                output.h2_empty[i],
                output.h2_bot[i],
                output.z_empty[i],
                output.fdr_empty[i],
                output.status[i].as_str(),
                u8::from(output.status[i].is_cell()),
            )?;
        }
        w.flush()?;
    }

    // Write called barcodes list (one per line, ready for --quant-subset or downstream tools).
    let called_path = opts.output_dir.join("called_barcodes.txt");
    {
        let mut w = BufWriter::new(File::create(&called_path)?);
        for (i, bc) in barcodes.iter().enumerate() {
            if output.status[i].is_cell() {
                writeln!(w, "{bc}")?;
            }
        }
        w.flush()?;
    }

    let filtered_nnz = if opts.write_filtered_mtx {
        Some(write_filtered_mtx(
            opts.input_dir,
            opts.output_dir,
            &barcodes,
            &raw_cols,
            &output.status,
        )?)
    } else {
        None
    };

    let meta = serde_json::json!({
        "cmd": opts.cmdline,
        "version_str": opts.version,
        "usa_mode": usa_mode,
        "enable_prune": opts.config.enable_prune,
        "enable_rescue": opts.config.enable_rescue,
        "rescue_fdr": opts.config.rescue_fdr,
        "min_rescue_umis": opts.config.min_rescue_umis,
        "min_rescue_h2": opts.config.min_rescue_h2,
        "filtered_mtx_nnz": filtered_nnz,
        "summary": summary,
    });
    fs::write(
        opts.output_dir.join("call_cells.json"),
        serde_json::to_string_pretty(&meta)?,
    )?;

    info!(
        opts.log,
        "call-cells finished: {} called ({} initial knee, {} soup pruned, {} ambient-divergent rescued) out of {} barcodes (ambient contrast w_amb={:.3})",
        summary.n_cells_called,
        summary.n_initial_knee_cells,
        summary.n_pruned_soup,
        summary.n_rescued_ambient,
        summary.n_barcodes_total,
        summary.ambient_contrast_weight
    );

    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn new(seed: u64) -> Self {
            Self(seed)
        }
        fn next_u64(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
            z ^ (z >> 31)
        }
        fn next_f64(&mut self) -> f64 {
            ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
        }
        /// Sample `n` counts from discrete CDF `cdf` into dense `out`.
        fn sample_multinomial(&mut self, cdf: &[f64], n: usize, out: &mut [u32]) {
            out.fill(0);
            for _ in 0..n {
                let r = self.next_f64();
                let idx = cdf.partition_point(|&c| c < r).min(out.len() - 1);
                out[idx] += 1;
            }
        }
    }

    fn make_cdf(weights: &[f64]) -> Vec<f64> {
        let sum: f64 = weights.iter().sum();
        let mut acc = 0.0;
        weights
            .iter()
            .map(|&w| {
                acc += w / sum;
                acc
            })
            .collect()
    }

    fn build_csr(rows: &[Vec<(u32, f32)>], n_cols: usize) -> SparseCountMatrix {
        let mut indptr = Vec::with_capacity(rows.len() + 1);
        let mut indices = Vec::new();
        let mut data = Vec::new();
        let mut row_sums = Vec::with_capacity(rows.len());
        indptr.push(0);
        for row in rows {
            let mut s = 0.0;
            for &(g, v) in row {
                indices.push(g);
                data.push(v);
                s += v as f64;
            }
            indptr.push(indices.len());
            row_sums.push(s);
        }
        SparseCountMatrix {
            n_rows: rows.len(),
            n_cols,
            indptr,
            indices,
            data,
            row_sums,
        }
    }

    #[test]
    fn exact_bhatt_mean_and_std_matches_monte_carlo_multinomial() {
        let n_genes = 200;
        let weights: Vec<f64> = (0..n_genes).map(|g| 1.0 / ((g + 3) as f64)).collect();
        let sum: f64 = weights.iter().sum();
        let p: Vec<f64> = weights.iter().map(|&w| w / sum).collect();
        let sp: Vec<f64> = p.iter().map(|&v| v.sqrt()).collect();
        let cdf = make_cdf(&weights);
        let mut rng = Rng::new(12345);
        let mut counts = vec![0u32; n_genes];

        for &u in &[50usize, 500, 5000] {
            let (pred_mu, pred_sd) = exact_bhatt_mean_and_std(&p, u as f64);
            let trials = 400;
            let mut vals = Vec::with_capacity(trials);
            for _ in 0..trials {
                rng.sample_multinomial(&cdf, u, &mut counts);
                let b: f64 = counts
                    .iter()
                    .enumerate()
                    .filter(|&(_, &c)| c > 0)
                    .map(|(g, &c)| (c as f64).sqrt() * sp[g])
                    .sum();
                vals.push(b);
            }
            let emp_mu = vals.iter().sum::<f64>() / (trials as f64);
            let emp_var =
                vals.iter().map(|&v| (v - emp_mu).powi(2)).sum::<f64>() / ((trials - 1) as f64);
            let emp_sd = emp_var.sqrt();
            assert!(
                (pred_mu - emp_mu).abs() / emp_mu < 0.01,
                "u={u}: pred_mu={pred_mu:.4} vs emp_mu={emp_mu:.4}"
            );
            assert!(
                (pred_sd - emp_sd).abs() / emp_sd < 0.20,
                "u={u}: pred_sd={pred_sd:.4} vs emp_sd={emp_sd:.4}"
            );
        }
    }

    #[test]
    fn ambient_caller_prunes_snrna_soup_plateau_and_rescues_small_real_cells() {
        let n_genes = 300;
        // Ambient RNA profile concentrated in genes 0..100
        let mut w_amb = vec![0.05; n_genes];
        for w in w_amb.iter_mut().take(100) {
            *w = 5.0;
        }
        // Real cell type A (high UMI, genes 100..200)
        let mut w_cell_a = vec![0.05; n_genes];
        for w in w_cell_a.iter_mut().take(200).skip(100) {
            *w = 6.0;
        }
        // Small real cell type B (low UMI below knee, e.g., neutrophils/platelets, genes 200..300)
        let mut w_cell_b = vec![0.02; n_genes];
        for w in w_cell_b.iter_mut().skip(200) {
            *w = 8.0;
        }

        let cdf_amb = make_cdf(&w_amb);
        let cdf_a = make_cdf(&w_cell_a);
        let cdf_b = make_cdf(&w_cell_b);

        let mut rng = Rng::new(98765);
        let mut buf = vec![0u32; n_genes];
        let mut rows = Vec::new();
        let mut barcodes = Vec::new();
        let mut push_group = |prefix: &str, count: usize, u_lo: usize, u_hi: usize, cdf: &[f64]| {
            for i in 0..count {
                let u = u_lo + ((rng.next_u64() as usize) % (u_hi - u_lo + 1));
                rng.sample_multinomial(cdf, u, &mut buf);
                let sparse: Vec<(u32, f32)> = buf
                    .iter()
                    .enumerate()
                    .filter(|&(_, &c)| c > 0)
                    .map(|(g, &c)| (g as u32, c as f32))
                    .collect();
                rows.push(sparse);
                barcodes.push(format!("{prefix}_{i:04}"));
            }
        };

        // 120 high-UMI true cells (2500-4000 UMIs)
        push_group("CELLA", 120, 2500, 4000, &cdf_a);
        // 80 high-ambient soup plateau droplets (600-1000 UMIs, pure ambient RNA!)
        push_group("SOUP", 80, 600, 1000, &cdf_amb);
        // 30 small distinct real cells below knee (70-120 UMIs, cell type B!)
        push_group("SMALLB", 30, 70, 120, &cdf_b);
        // 500 true empty ambient droplets (10-40 UMIs, pure ambient RNA)
        push_group("EMPTY", 500, 10, 40, &cdf_amb);

        let mat = build_csr(&rows, n_genes);
        let cfg = CallCellsConfig {
            enable_prune: true,
            enable_rescue: true,
            rescue_fdr: 0.01,
            min_rescue_umis: 25.0,
            min_rescue_h2: 0.15,
            num_threads: 2,
        };
        let out = call_cells_csr(&mat, &barcodes, &cfg);

        let count_called = |prefix: &str| {
            barcodes
                .iter()
                .zip(out.status.iter())
                .filter(|(b, s)| b.starts_with(prefix) && s.is_cell())
                .count()
        };
        let cell_a_called = count_called("CELLA");
        let soup_called = count_called("SOUP");
        let small_b_called = count_called("SMALLB");
        let empty_called = count_called("EMPTY");

        assert!(
            cell_a_called >= 115,
            "expected >=115/120 CELLA kept, got {cell_a_called}"
        );
        assert!(
            soup_called <= 5,
            "expected <=5/80 SOUP plateau droplets surviving pruning, got {soup_called} (w_amb={:.3})",
            out.summary.ambient_contrast_weight
        );
        assert!(
            small_b_called >= 27,
            "expected >=27/30 SMALLB low-UMI real cells rescued, got {small_b_called}"
        );
        assert!(
            empty_called <= 5,
            "expected <=5/500 EMPTY droplets falsely called, got {empty_called}"
        );
    }
}
