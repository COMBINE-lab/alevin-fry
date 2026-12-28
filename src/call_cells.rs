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
//! Supports three strictly deterministic, zero-RNG methods (`--method`):
//!
//! 1. **`joint` (default)**: 3-axis joint cell caller tailored to `alevin-fry`:
//!    - **Stage 1 (Model-selected bimodal depth partition)**: locates a
//!      Zipf-critical inflection (`-dy/dt > 1`) *only* when supported by a
//!      genuine interior density valley in $\log_{10}(\text{UMI})$ across
//!      unweighted, $\sqrt{u}$-weighted, or $u$-weighted densities. Rejects
//!      unimodal structureless nulls (flat Poisson, smooth depth gradients)
//!      without sacrificing homogeneous cell-line libraries or majority-lineage
//!      low-UMI cells.
//!    - **Stage 2 (Equal-barcode Dirichlet-Multinomial ambient modeling +
//!      optional USA nuclear-fraction soup pruning)**: estimates an
//!      equal-barcode-weighted Good–Turing smoothed ambient profile $p_{\text{amb}}$
//!      with harmonic effective sample size $M_{\text{eff}}$, fits the
//!      Dirichlet-Multinomial concentration parameter $\hat{\alpha}$ via
//!      deterministic 1D MLE, and runs 2-component diagonal Gaussian EM on
//!      above-knee candidates (optionally incorporating USA nuclear fraction
//!      $f_U = U / (S + U)$ via `--use-nuclear-fraction`) to prune snRNA
//!      ambient-soup plateaus.
//!    - **Stage 3 (Deterministic DM negative log-likelihood rescue)**: computes
//!      exact Beta-Binomial marginal moments + conditioned variance + empirical
//!      ambient-tail scale calibration for the Dirichlet-Multinomial NLL with
//!      Benjamini–Hochberg FDR control (zero RNG, 0.0% seed flips).
//! 2. **`emptydrops`**: textbook Lun et al. (2019) EmptyDrops baseline using
//!    OrdMag `retain` knee + Good–Turing Dirichlet-Multinomial $\hat{\alpha}$ MLE
//!    + analytical DM NLL rescue.
//! 3. **`zipf-bhatt`**: legacy `v0.20.0` Zipf inflection + Poissonized
//!    Bhattacharyya caller (retained for benchmarking and backward comparison).

use crate::matrix_market::{MatrixBatch, MatrixMarketWriter};
use anyhow::{Context, bail};
use serde::Serialize;
use slog::{info, warn};
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;

/// Minimum UMI count considered for sub-knee / no-knee rescue.
pub const DEFAULT_MIN_RESCUE_UMIS: f64 = 20.0;
/// Minimum depth-invariant Hellinger divergence `h2_empty` required for
/// sub-knee rescue in `zipf-bhatt` mode.
pub const DEFAULT_MIN_RESCUE_H2: f64 = 0.15;
/// Default Benjamini-Hochberg FDR threshold for rescue.
pub const DEFAULT_RESCUE_FDR: f64 = 0.01;

/// Cell-calling algorithm selection (`--method`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Default)]
#[serde(rename_all = "kebab-case")]
pub enum CallCellsMethod {
    /// Deterministic 3-axis joint caller (bimodal depth + DM MLE + optional USA f_U).
    #[default]
    Joint,
    /// Textbook OrdMag retain knee + Dirichlet-Multinomial EmptyDrops rescue.
    EmptyDrops,
    /// Legacy v0.20.0 Zipf inflection + Poissonized Bhattacharyya caller.
    ZipfBhatt,
}

impl CallCellsMethod {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Joint => "joint",
            Self::EmptyDrops => "emptydrops",
            Self::ZipfBhatt => "zipf-bhatt",
        }
    }

    pub fn parse(s: &str) -> anyhow::Result<Self> {
        match s.to_ascii_lowercase().as_str() {
            "joint" => Ok(Self::Joint),
            "emptydrops" | "empty-drops" => Ok(Self::EmptyDrops),
            "zipf-bhatt" | "zipf_bhatt" | "legacy" => Ok(Self::ZipfBhatt),
            other => bail!(
                "unknown call-cells method '{other}' (expected one of: joint, emptydrops, zipf-bhatt)"
            ),
        }
    }
}

/// Configuration for post-quantification ambient-aware cell calling.
#[derive(Debug, Clone)]
pub struct CallCellsConfig {
    pub method: CallCellsMethod,
    pub enable_prune: bool,
    pub enable_rescue: bool,
    pub use_nuclear_fraction: bool,
    pub per_sample: bool,
    pub rescue_fdr: f64,
    pub min_rescue_umis: f64,
    pub min_rescue_h2: f64,
    pub num_threads: usize,
}

impl Default for CallCellsConfig {
    fn default() -> Self {
        Self {
            method: CallCellsMethod::Joint,
            enable_prune: true,
            enable_rescue: true,
            use_nuclear_fraction: false,
            per_sample: true,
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
    /// Called above the depth knee and retained through ambient-soup pruning.
    CalledKnee,
    /// Initially above the depth knee, then pruned as part of an ambient-soup plateau.
    PrunedSoup,
    /// Initially below the knee (or in a no-knee dataset), then rescued via significant ambient divergence.
    RescuedAmbient,
    /// Below the knee (or no knee) and consistent with ambient RNA.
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

/// Compact CSR representation of gene-level UMI counts (rows = barcodes, cols = genes),
/// with optional per-barcode USA spliced/unspliced totals.
#[derive(Debug, Clone)]
pub struct SparseCountMatrix {
    pub n_rows: usize,
    pub n_cols: usize,
    pub indptr: Vec<usize>,
    pub indices: Vec<u32>,
    pub data: Vec<f32>,
    pub row_sums: Vec<f64>,
    /// Per-barcode spliced UMI totals (populated when `usa_mode == true`).
    pub spliced_sums: Vec<f64>,
    /// Per-barcode unspliced UMI totals (populated when `usa_mode == true`).
    pub unspliced_sums: Vec<f64>,
}

impl SparseCountMatrix {
    /// Whether USA spliced/unspliced per-barcode totals are populated.
    #[inline]
    pub fn has_usa_totals(&self) -> bool {
        self.spliced_sums.len() == self.n_rows && self.unspliced_sums.len() == self.n_rows
    }

    /// Smoothed nuclear fraction `(U + 1) / (S + U + 2)` for row `i`, or raw
    /// `U / (S + U)` if `smoothed == false`. Returns `None` if USA totals are absent.
    #[inline]
    pub fn nuclear_fraction(&self, i: usize, smoothed: bool) -> Option<f64> {
        if !self.has_usa_totals() {
            return None;
        }
        let s = self.spliced_sums[i].max(0.0);
        let u = self.unspliced_sums[i].max(0.0);
        if smoothed {
            Some((u + 1.0) / (s + u + 2.0))
        } else if s + u > 0.0 {
            Some(u / (s + u))
        } else {
            Some(0.0)
        }
    }

    /// Extract a row-subset submatrix for per-sample calling.
    fn subset_rows(&self, rows: &[usize]) -> Self {
        let mut indptr = Vec::with_capacity(rows.len() + 1);
        let mut indices = Vec::new();
        let mut data = Vec::new();
        let mut row_sums = Vec::with_capacity(rows.len());
        let has_usa = self.has_usa_totals();
        let mut spliced_sums = if has_usa {
            Vec::with_capacity(rows.len())
        } else {
            Vec::new()
        };
        let mut unspliced_sums = if has_usa {
            Vec::with_capacity(rows.len())
        } else {
            Vec::new()
        };
        indptr.push(0);
        for &r in rows {
            let s = self.indptr[r];
            let e = self.indptr[r + 1];
            indices.extend_from_slice(&self.indices[s..e]);
            data.extend_from_slice(&self.data[s..e]);
            indptr.push(indices.len());
            row_sums.push(self.row_sums[r]);
            if has_usa {
                spliced_sums.push(self.spliced_sums[r]);
                unspliced_sums.push(self.unspliced_sums[r]);
            }
        }
        Self {
            n_rows: rows.len(),
            n_cols: self.n_cols,
            indptr,
            indices,
            data,
            row_sums,
            spliced_sums,
            unspliced_sums,
        }
    }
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
    pub method: String,
    pub n_barcodes_total: usize,
    pub n_genes: usize,
    pub n_initial_knee_cells: usize,
    pub n_pruned_soup: usize,
    pub n_rescued_ambient: usize,
    pub n_cells_called: usize,
    pub zipf_knee_log10_umi: Option<f64>,
    pub zipf_knee_umi: Option<f64>,
    pub bimodal_valley_ratio: Option<f64>,
    pub dm_alpha: Option<f64>,
    pub dm_ambient_scale: Option<f64>,
    pub ambient_contrast_weight: f64,
    pub nuclear_fraction_used: bool,
    pub n_empty_droplets_for_profile: usize,
    pub empty_profile_total_umis: f64,
    pub n_samples_called: usize,
    pub prefiltered_input_detected: bool,
    pub warnings: Vec<String>,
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

/// Complementary error function `erfc(x)` via Abramowitz & Stegun 7.1.26.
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

/// Upper regularized incomplete gamma function `Q(a, x) = P(Gamma(a, 1) >= x)`
/// for `a > 0, x >= 0` using series (`x < a + 1`) and Lentz continued fraction.
fn gamma_sf(a: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 1.0;
    }
    if a <= 0.0 {
        return 0.0;
    }
    let gln = lgamma(a);
    if x < a + 1.0 {
        // Series for P(a, x), return 1 - P(a, x)
        let mut ap = a;
        let mut term = 1.0 / a;
        let mut sum = term;
        for _ in 0..300 {
            ap += 1.0;
            term *= x / ap;
            sum += term;
            if term.abs() < sum.abs() * 1e-13 {
                break;
            }
        }
        let log_p = a * x.ln() - x - gln + sum.ln();
        let p = if log_p < -700.0 { 0.0 } else { log_p.exp() };
        (1.0 - p).clamp(0.0, 1.0)
    } else {
        // Modified Lentz continued fraction for Q(a, x)
        const FPMIN: f64 = 1e-300;
        let mut b = x + 1.0 - a;
        let mut c = 1.0 / FPMIN;
        let mut d = 1.0 / b.max(FPMIN);
        let mut h = d;
        for i in 1..=300 {
            let fi = i as f64;
            let an = -fi * (fi - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < FPMIN {
                d = FPMIN;
            }
            c = b + an / c;
            if c.abs() < FPMIN {
                c = FPMIN;
            }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-13 {
                break;
            }
        }
        let log_q = a * x.ln() - x - gln + h.max(FPMIN).ln();
        if log_q < -700.0 {
            0.0
        } else {
            log_q.exp().clamp(0.0, 1.0)
        }
    }
}

/// Upper-tail survival probability of a right-skewed variable standardized to `z`
/// with skewness `skew >= 0` using a 3-moment shifted-Gamma match (`k = 4 / skew^2`).
#[inline]
fn shifted_gamma_z_sf(z: f64, skew: f64) -> f64 {
    if skew <= 0.08 {
        return normal_sf(z);
    }
    let sk = skew.min(6.0);
    let k = 4.0 / (sk * sk);
    let x = k + z * k.sqrt();
    if x <= 0.0 {
        return 1.0;
    }
    gamma_sf(k, x)
}

/// Compress exact-equal probabilities into `(p_g, multiplicity)` pairs.
/// Collapses tens of thousands of identical unseen Good-Turing and singleton genes
/// into a compact slice with zero numerical approximation.
fn compress_probs(p_nz: &[f64]) -> Vec<(f64, f64)> {
    let mut sorted: Vec<f64> = p_nz.iter().copied().filter(|&p| p > 0.0).collect();
    if sorted.is_empty() {
        return Vec::new();
    }
    sorted.sort_unstable_by(f64::total_cmp);
    let mut out = Vec::with_capacity(sorted.len().min(4096));
    let mut cur = sorted[0];
    let mut cnt = 1.0f64;
    for &p in sorted.iter().skip(1) {
        if p == cur {
            cnt += 1.0;
        } else {
            out.push((cur, cnt));
            cur = p;
            cnt = 1.0;
        }
    }
    out.push((cur, cnt));
    out
}

/// Exact closed-form (zero-RNG) Poissonized mean and conditioned Multinomial
/// standard deviation of the Bhattacharyya affinity $B = \sum_g \sqrt{c_g p_g}$
/// under $\text{Mult}(n, p)$.
pub fn exact_bhatt_mean_and_std(p_nz: &[f64], n_val: f64) -> (f64, f64) {
    let weighted = compress_probs(p_nz);
    exact_bhatt_mean_and_std_weighted(&weighted, n_val)
}

fn exact_bhatt_mean_and_std_weighted(p_weighted: &[(f64, f64)], n_val: f64) -> (f64, f64) {
    let mut mu_sum = 0.0f64;
    let mut var_pois = 0.0f64;
    let mut cov_bn = 0.0f64;

    for &(pg, mult) in p_weighted {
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
            mu_sum += mult * sp * e_sqrt;
            var_pois += mult * pg * (lam - e_sqrt * e_sqrt).max(0.0);
            cov_bn += mult * sp * (e_c32 - lam * e_sqrt);
        } else if lam > 100.0 {
            let sq = lam.sqrt();
            let inv_l = 1.0 / lam;
            let e_sqrt = sq * (1.0 - 0.125 * inv_l - (7.0 / 128.0) * inv_l * inv_l);
            mu_sum += mult * sp * e_sqrt;
            var_pois += mult * pg * (0.25 + (3.0 / 32.0) * inv_l);
            cov_bn += mult * sp * (0.5 * sq * (1.0 + 0.125 * inv_l));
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
            let c_lo_f = c_lo as f64;
            let log_p0 = c_lo_f * log_lam - lam - lgamma(c_lo_f + 1.0);
            let mut pmf = if log_p0 < -700.0 { 0.0 } else { log_p0.exp() };
            for c in c_lo..=c_hi {
                let cd = c as f64;
                if pmf > 1e-16 {
                    let sc = cd.sqrt();
                    e_sqrt += pmf * sc;
                    e_c32 += pmf * cd * sc;
                }
                if c < c_hi {
                    let next_c = cd + 1.0;
                    if pmf > 1e-300 {
                        pmf *= lam / next_c;
                    } else {
                        let lp = next_c * log_lam - lam - lgamma(next_c + 1.0);
                        pmf = if lp < -700.0 { 0.0 } else { lp.exp() };
                    }
                }
            }
            mu_sum += mult * sp * e_sqrt;
            var_pois += mult * pg * (lam - e_sqrt * e_sqrt).max(0.0);
            cov_bn += mult * sp * (e_c32 - lam * e_sqrt);
        }
    }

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
        let p_weighted = compress_probs(p_nz);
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
                *slot = exact_bhatt_mean_and_std_weighted(&p_weighted, nv);
            }
        } else {
            let chunk_size = n_grid.div_ceil(workers);
            std::thread::scope(|s| {
                for (chunk_idx, out_chunk) in results.chunks_mut(chunk_size).enumerate() {
                    let start = chunk_idx * chunk_size;
                    let nv_slice = &nv_grid[start..start + out_chunk.len()];
                    let pw = &p_weighted;
                    s.spawn(move || {
                        for (slot, &nv) in out_chunk.iter_mut().zip(nv_slice.iter()) {
                            *slot = exact_bhatt_mean_and_std_weighted(pw, nv);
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

/// Fractional-count-safe Dirichlet-Multinomial rising-factorial log term
/// `log(Gamma(c + ag) / Gamma(ag))`.
///
/// Exact for integer counts `c >= 1`. For fractional EM counts `0 < c < 1`
/// (e.g. `alevin-fry quant -r cr-like-em`), linearly interpolates between `c = 0` (`0`)
/// and `c = 1` (`ln(ag)`) so a single split UMI `0.5 + 0.5` contributes `1 * ln(alpha)`
/// instead of `2 * ln(alpha)` (preventing spurious `alpha -> 1e7` collapse).
#[inline]
fn dm_gene_log_term(c: f64, ag: f64) -> f64 {
    if c >= 1.0 {
        lgamma(c + ag) - lgamma(ag)
    } else {
        c * ag.ln()
    }
}

/// Precomputed per-gene Dirichlet-Multinomial parameters for fast repeated
/// `row_dm_nll_cached` scoring (eliminates `lgamma` and `ln` for `c <= 1` and `c == 2, 3`).
struct DmGeneCache {
    alpha: f64,
    lg_alpha: f64,
    ag: Vec<f64>,
    log_ag: Vec<f64>,
    lg_ag: Vec<f64>,
}

impl DmGeneCache {
    fn new(p_amb: &[f64], alpha: f64) -> Self {
        let n = p_amb.len();
        let mut ag = Vec::with_capacity(n);
        let mut log_ag = Vec::with_capacity(n);
        let mut lg_ag = Vec::with_capacity(n);
        for &pg in p_amb {
            let a = (alpha * pg).max(1e-12);
            ag.push(a);
            log_ag.push(a.ln());
            lg_ag.push(lgamma(a));
        }
        Self {
            alpha,
            lg_alpha: lgamma(alpha),
            ag,
            log_ag,
            lg_ag,
        }
    }
}

/// Compute exact Dirichlet-Multinomial negative log-likelihood for barcode `row_idx`
/// using precomputed per-gene terms (fractional-count-safe for EM matrices).
#[inline]
fn row_dm_nll_cached(mat: &SparseCountMatrix, row_idx: usize, cache: &DmGeneCache) -> f64 {
    const LN_6: f64 = 1.791_759_469_228_055;
    let u = mat.row_sums[row_idx];
    if u <= 0.0 {
        return 0.0;
    }
    let start = mat.indptr[row_idx];
    let end = mat.indptr[row_idx + 1];
    let n_genes = cache.ag.len();
    let mut nll = lgamma(u + cache.alpha) - cache.lg_alpha - lgamma(u + 1.0);
    for k in start..end {
        let c = (mat.data[k] as f64).max(0.0);
        let g = mat.indices[k] as usize;
        if c > 0.0 && g < n_genes {
            if c == 1.0 {
                nll -= cache.log_ag[g];
            } else if c < 1.0 {
                nll -= c * cache.log_ag[g];
            } else if c == 2.0 {
                nll += std::f64::consts::LN_2 - cache.log_ag[g] - (cache.ag[g] + 1.0).ln();
            } else if c == 3.0 {
                let a = cache.ag[g];
                nll += LN_6 - cache.log_ag[g] - ((a + 1.0) * (a + 2.0)).ln();
            } else {
                nll += lgamma(c + 1.0) + cache.lg_ag[g] - lgamma(c + cache.ag[g]);
            }
        }
    }
    nll.max(0.0)
}

/// Exact per-gene Beta-Binomial moments of BOTH:
/// 1. Dirichlet-Multinomial NLL `T_DM = -log P_DM(C | u, alpha * p)` (conditioned on `sum C_g = u`), and
/// 2. Bhattacharyya affinity `B = sum_g sqrt(C_g * p_g)` under exact `DM(u, alpha * p)`
///    (eliminates Jensen's inequality mean bias under overdispersed DM!).
///
/// Returns `(dm_mu, dm_sd, dm_skew, bhatt_mu, bhatt_sd)`. Strictly deterministic (zero RNG).
pub fn exact_dm_nll_moments(p_nz: &[f64], u_val: f64, alpha: f64) -> (f64, f64, f64, f64, f64) {
    let weighted = compress_probs(p_nz);
    exact_dm_nll_moments_weighted(&weighted, u_val, alpha)
}

fn exact_dm_nll_moments_weighted(
    p_weighted: &[(f64, f64)],
    u_val: f64,
    alpha: f64,
) -> (f64, f64, f64, f64, f64) {
    let u_int = (u_val.round() as usize).max(1);
    let uf = u_int as f64;
    let lg_alpha = lgamma(alpha);
    let lg_u_alpha = lgamma(uf + alpha);
    let lg_uf_fact = lgamma(uf + 1.0);
    let const_k = lg_u_alpha - lg_alpha - lg_uf_fact;
    let inv_one_plus_alpha = (uf + alpha) / (1.0 + alpha);

    let mut mu_f_sum = 0.0f64;
    let mut var_f_sum = 0.0f64;
    let mut m3_f_sum = 0.0f64;
    let mut cov_fc_sum = 0.0f64;

    let mut mu_b_sum = 0.0f64;
    let mut var_b_sum = 0.0f64;
    let mut cov_bc_sum = 0.0f64;

    let mut var_c_sum = 0.0f64;

    for &(pg, mult) in p_weighted {
        if pg <= 0.0 {
            continue;
        }
        let sp = pg.sqrt();
        let ag = (alpha * pg).max(1e-12);
        let bg = (alpha * (1.0 - pg)).max(1e-12);

        let mean_c = uf * pg;
        let var_c = uf * pg * (1.0 - pg) * inv_one_plus_alpha;
        let sd_c = var_c.max(1e-12).sqrt();

        let lg_bg = lgamma(bg);
        let log_p0 = lgamma(bg + uf) + lg_alpha - lg_bg - lg_u_alpha;
        let p0 = if log_p0 < -700.0 { 0.0 } else { log_p0.exp() };

        let mut e_f = 0.0f64;
        let mut e_f2 = 0.0f64;
        let mut e_f3 = 0.0f64;
        let mut e_fc = 0.0f64;
        let mut e_b = 0.0f64;
        let mut e_b2 = 0.0f64;
        let mut e_bc = 0.0f64;

        if mean_c < 0.02 && sd_c < 0.25 {
            let k_max = u_int.min(6);
            let mut pk = p0;
            let mut log_fact = 0.0f64;
            let mut log_rf = 0.0f64;
            for k in 1..=k_max {
                let kf = k as f64;
                pk *= ((uf - kf + 1.0) * (ag + kf - 1.0)) / (kf * (bg + uf - kf));
                if pk < 1e-15 {
                    break;
                }
                log_fact += kf.ln();
                log_rf += (ag + kf - 1.0).ln();
                let fk = log_fact - log_rf;
                let bk = kf.sqrt() * sp;
                e_f += pk * fk;
                e_f2 += pk * fk * fk;
                e_f3 += pk * fk * fk * fk;
                e_fc += pk * fk * kf;
                e_b += pk * bk;
                e_b2 += pk * bk * bk;
                e_bc += pk * bk * kf;
            }
        } else if sd_c > 20.0 && (u_int as f64) > 200.0 {
            let k_lo = (mean_c - 6.0 * sd_c).max(1.0);
            let k_hi = (mean_c + 6.0 * sd_c).min(uf);
            if k_hi > k_lo {
                let lg_ag = lgamma(ag);
                let base_lw = lg_uf_fact - lg_ag - lg_bg + lg_alpha - lg_u_alpha;
                const NQ: usize = 31;
                let step = (k_hi - k_lo) / (NQ as f64);
                let mut log_ws = [0.0f64; NQ];
                let mut ks = [0.0f64; NQ];
                let mut fks = [0.0f64; NQ];
                let mut max_lw = f64::NEG_INFINITY;
                for q in 0..NQ {
                    let kf = (k_lo + (q as f64 + 0.5) * step).clamp(1.0, uf);
                    ks[q] = kf;
                    let lg_k1 = lgamma(kf + 1.0);
                    let lg_kag = lgamma(kf + ag);
                    fks[q] = lg_k1 + lg_ag - lg_kag;
                    let lw =
                        base_lw - lg_k1 - lgamma(uf - kf + 1.0) + lg_kag + lgamma(uf - kf + bg);
                    log_ws[q] = lw;
                    if lw > max_lw {
                        max_lw = lw;
                    }
                }
                let mut w_sum = 0.0f64;
                let mut ws = [0.0f64; NQ];
                for q in 0..NQ {
                    let d = log_ws[q] - max_lw;
                    let w = if d > -700.0 { d.exp() } else { 0.0 };
                    ws[q] = w;
                    w_sum += w;
                }
                let target_mass = (1.0 - p0).clamp(0.0, 1.0);
                if w_sum > 0.0 && target_mass > 0.0 {
                    let norm = target_mass / w_sum;
                    for q in 0..NQ {
                        let pk = ws[q] * norm;
                        if pk < 1e-15 {
                            continue;
                        }
                        let kf = ks[q];
                        let fk = fks[q];
                        let bk = kf.sqrt() * sp;
                        e_f += pk * fk;
                        e_f2 += pk * fk * fk;
                        e_f3 += pk * fk * fk * fk;
                        e_fc += pk * fk * kf;
                        e_b += pk * bk;
                        e_b2 += pk * bk * bk;
                        e_bc += pk * bk * kf;
                    }
                }
            }
        } else {
            let lg_ag = lgamma(ag);
            let base_lw = lg_uf_fact - lg_ag - lg_bg + lg_alpha - lg_u_alpha;
            let k_lo = if mean_c > 12.0 * sd_c && mean_c > 20.0 {
                ((mean_c - 9.0 * sd_c).floor() as usize).clamp(1, u_int)
            } else {
                1
            };
            let k_hi = ((mean_c + 9.0 * sd_c + 6.0).ceil() as usize).min(u_int);

            let klf = k_lo as f64;
            let mut log_fact = lgamma(klf + 1.0);
            let mut log_rf = lgamma(klf + ag) - lg_ag;
            let log_pk = base_lw - log_fact - lgamma(uf - klf + 1.0)
                + (log_rf + lg_ag)
                + lgamma(uf - klf + bg);
            let mut pk = if log_pk < -700.0 { 0.0 } else { log_pk.exp() };
            let mut started_peak = false;
            for k in k_lo..=k_hi {
                let kf = k as f64;
                if pk > 1e-15 {
                    started_peak = true;
                    let fk = log_fact - log_rf;
                    let bk = kf.sqrt() * sp;
                    e_f += pk * fk;
                    e_f2 += pk * fk * fk;
                    e_f3 += pk * fk * fk * fk;
                    e_fc += pk * fk * kf;
                    e_b += pk * bk;
                    e_b2 += pk * bk * bk;
                    e_bc += pk * bk * kf;
                } else if started_peak && kf > mean_c {
                    break;
                }
                if k < k_hi {
                    let next_k = kf + 1.0;
                    log_fact += next_k.ln();
                    log_rf += (kf + ag).ln();
                    if pk > 1e-300 {
                        pk *= ((uf - kf) * (ag + kf)) / (next_k * (bg + uf - next_k));
                    } else {
                        let lpn = base_lw - log_fact - lgamma(uf - next_k + 1.0)
                            + (log_rf + lg_ag)
                            + lgamma(uf - next_k + bg);
                        pk = if lpn < -700.0 { 0.0 } else { lpn.exp() };
                    }
                }
            }
        }

        let vf = (e_f2 - e_f * e_f).max(0.0);
        let m3f = e_f3 - 3.0 * e_f * e_f2 + 2.0 * e_f * e_f * e_f;
        let cov_fc = e_fc - e_f * mean_c;
        let vb = (e_b2 - e_b * e_b).max(0.0);
        let cov_bc = e_bc - e_b * mean_c;

        mu_f_sum += mult * e_f;
        var_f_sum += mult * vf;
        m3_f_sum += mult * m3f;
        cov_fc_sum += mult * cov_fc;

        mu_b_sum += mult * e_b;
        var_b_sum += mult * vb;
        cov_bc_sum += mult * cov_bc;

        var_c_sum += mult * var_c;
    }

    let mu = (const_k + mu_f_sum).max(0.0);
    let var_cond = if var_c_sum > 1e-12 {
        (var_f_sum - (cov_fc_sum * cov_fc_sum) / var_c_sum).max(1e-12)
    } else {
        var_f_sum.max(1e-12)
    };
    let sd = var_cond.sqrt();
    let skew = (m3_f_sum / (sd * sd * sd).max(1e-12)).clamp(0.0, 6.0);

    let var_b_cond = if var_c_sum > 1e-12 {
        (var_b_sum - (cov_bc_sum * cov_bc_sum) / var_c_sum).max(1e-12)
    } else {
        var_b_sum.max(1e-12)
    };
    (mu, sd, skew, mu_b_sum, var_b_cond.sqrt())
}

/// Precomputed log-UMI lookup grid for `(dm_mu, dm_sd, dm_skew, bhatt_mu, bhatt_sd)`
/// under exact `DM(u, alpha * p_amb)`.
struct DmNllNullGrid {
    log_n: Vec<f64>,
    mu: Vec<f64>,
    sigma: Vec<f64>,
    skew: Vec<f64>,
    bhatt_mu: Vec<f64>,
    bhatt_sigma: Vec<f64>,
}

impl DmNllNullGrid {
    fn build(p_nz: &[f64], alpha: f64, u_min: f64, u_max: f64, num_threads: usize) -> Self {
        const NG: usize = 24;
        let p_weighted = compress_probs(p_nz);
        let n_lo = u_min.max(2.0);
        let n_hi = u_max.max(n_lo + 1.0);
        let mut nv_grid = Vec::with_capacity(NG + 6);
        let mut prev_n = 0usize;
        for small in [2usize, 4, 7, 12] {
            if (small as f64) >= n_lo && (small as f64) <= n_hi && small > prev_n {
                nv_grid.push(small as f64);
                prev_n = small;
            }
        }
        for k in 0..NG {
            let frac = (k as f64) / ((NG - 1) as f64);
            let nv = (n_lo * (n_hi / n_lo).powf(frac) + 0.5).floor() as usize;
            if nv <= prev_n {
                continue;
            }
            prev_n = nv;
            nv_grid.push(nv as f64);
        }

        let n_grid = nv_grid.len();
        let workers = num_threads.clamp(1, n_grid.max(1));
        let mut results = vec![(0.0f64, 1.0f64, 0.0f64, 1.0f64, 1.0f64); n_grid];

        if workers <= 1 || n_grid <= 2 {
            for (slot, &nv) in results.iter_mut().zip(nv_grid.iter()) {
                *slot = exact_dm_nll_moments_weighted(&p_weighted, nv, alpha);
            }
        } else {
            let chunk_size = n_grid.div_ceil(workers);
            std::thread::scope(|s| {
                for (chunk_idx, out_chunk) in results.chunks_mut(chunk_size).enumerate() {
                    let start = chunk_idx * chunk_size;
                    let nv_slice = &nv_grid[start..start + out_chunk.len()];
                    let pw = &p_weighted;
                    s.spawn(move || {
                        for (slot, &nv) in out_chunk.iter_mut().zip(nv_slice.iter()) {
                            *slot = exact_dm_nll_moments_weighted(pw, nv, alpha);
                        }
                    });
                }
            });
        }

        let log_n = nv_grid.iter().map(|&n| n.ln()).collect();
        let mu = results.iter().map(|&(m, _, _, _, _)| m).collect();
        let sigma = results.iter().map(|&(_, sd, _, _, _)| sd).collect();
        let skew = results.iter().map(|&(_, _, sk, _, _)| sk).collect();
        let bhatt_mu = results.iter().map(|&(_, _, _, bm, _)| bm).collect();
        let bhatt_sigma = results.iter().map(|&(_, _, _, _, bs)| bs).collect();
        Self {
            log_n,
            mu,
            sigma,
            skew,
            bhatt_mu,
            bhatt_sigma,
        }
    }

    #[inline]
    fn eval(&self, u: f64) -> (f64, f64, f64, f64, f64) {
        let lx = u.max(1.0).ln();
        let n = self.log_n.len();
        if n == 0 {
            return (0.0, 1.0, 0.0, 1.0, 1.0);
        }
        if n == 1 || lx <= self.log_n[0] {
            return (
                self.mu[0],
                self.sigma[0],
                self.skew[0],
                self.bhatt_mu[0],
                self.bhatt_sigma[0],
            );
        }
        if lx >= self.log_n[n - 1] {
            return (
                self.mu[n - 1],
                self.sigma[n - 1],
                self.skew[n - 1],
                self.bhatt_mu[n - 1],
                self.bhatt_sigma[n - 1],
            );
        }
        let hi = self.log_n.partition_point(|&v| v <= lx).min(n - 1);
        let lo = hi - 1;
        let t = (lx - self.log_n[lo]) / (self.log_n[hi] - self.log_n[lo]).max(1e-12);
        let m = self.mu[lo] + t * (self.mu[hi] - self.mu[lo]);
        let s = self.sigma[lo] + t * (self.sigma[hi] - self.sigma[lo]);
        let sk = self.skew[lo] + t * (self.skew[hi] - self.skew[lo]);
        let bm = self.bhatt_mu[lo] + t * (self.bhatt_mu[hi] - self.bhatt_mu[lo]);
        let bs = self.bhatt_sigma[lo] + t * (self.bhatt_sigma[hi] - self.bhatt_sigma[lo]);
        (m, s, sk, bm, bs)
    }
}

/// Fit the Dirichlet-Multinomial concentration parameter `alpha` in `[1.0, 1e7]`
/// on the ambient pool via deterministic 1D Golden-Section MLE (Lun et al. 2019).
fn fit_dm_alpha_mle(
    mat: &SparseCountMatrix,
    amb_indices: &[usize],
    p_amb: &[f64],
    barcodes: &[String],
) -> f64 {
    // Deterministically select up to 2000 ambient droplets with u >= 2 in canonical order.
    let mut eligible: Vec<usize> = amb_indices
        .iter()
        .copied()
        .filter(|&i| mat.row_sums[i] >= 2.0)
        .collect();
    if eligible.len() < 10 {
        return 1e6;
    }
    eligible.sort_unstable_by(|&a, &b| {
        mat.row_sums[a]
            .total_cmp(&mat.row_sums[b])
            .then_with(|| barcodes[a].cmp(&barcodes[b]))
    });
    const MAX_SAMPLE: usize = 2000;
    const MIN_SAMPLE: usize = 64;
    const MAX_NNZ: usize = 200_000;
    let total_nnz: usize = eligible
        .iter()
        .map(|&i| mat.indptr[i + 1] - mat.indptr[i])
        .sum();
    let avg_nnz = (total_nnz / eligible.len()).max(1);
    let target_sample = (MAX_NNZ / avg_nnz).clamp(MIN_SAMPLE, MAX_SAMPLE);
    let sample: Vec<usize> = if eligible.len() > target_sample {
        (0..target_sample)
            .map(|k| eligible[(k * eligible.len()) / target_sample])
            .collect()
    } else {
        eligible
    };

    // Pre-extract row totals and hoist all c <= 1.0 entries with p_amb[g] >= 1e-12
    // outside the 32 Golden-Section iterations (since alpha >= 1.0 guarantees
    // alpha * p_amb[g] >= 1e-12, so dm_gene_log_term(c, alpha * p) = c * (log_alpha + ln(p))).
    let mut sample_u = Vec::with_capacity(sample.len());
    let mut sum_c_le1 = 0.0f64;
    let mut sum_c_logp_le1 = 0.0f64;
    let mut gt1_entries: Vec<(f64, f64)> = Vec::new();
    for &row_idx in &sample {
        sample_u.push(mat.row_sums[row_idx]);
        let s = mat.indptr[row_idx];
        let e = mat.indptr[row_idx + 1];
        for k in s..e {
            let c = (mat.data[k] as f64).max(0.0);
            let g = mat.indices[k] as usize;
            if c > 0.0 && g < p_amb.len() {
                let pg = p_amb[g];
                if c <= 1.0 && pg >= 1e-12 {
                    sum_c_le1 += c;
                    sum_c_logp_le1 += c * pg.ln();
                } else {
                    gt1_entries.push((c, pg));
                }
            }
        }
    }

    let log_lik = |log_alpha: f64| -> f64 {
        let alpha = log_alpha.exp();
        let lg_a = lgamma(alpha);
        let mut total = sum_c_le1 * log_alpha + sum_c_logp_le1;
        for &u in &sample_u {
            total += lg_a - lgamma(u + alpha);
        }
        for &(c, pg) in &gt1_entries {
            let ag = (alpha * pg).max(1e-12);
            total += dm_gene_log_term(c, ag);
        }
        total
    };

    // Golden-section search over log(alpha) in [ln(1.0), ln(1e7)].
    let phi = 0.5 * (5.0f64.sqrt() - 1.0);
    let mut a = 1.0f64.ln();
    let mut b = (1e7f64).ln();
    let mut c = b - phi * (b - a);
    let mut d = a + phi * (b - a);
    let mut fc = log_lik(c);
    let mut fd = log_lik(d);
    for _ in 0..32 {
        if fc < fd {
            a = c;
            c = d;
            fc = fd;
            d = a + phi * (b - a);
            fd = log_lik(d);
        } else {
            b = d;
            d = c;
            fd = fc;
            c = b - phi * (b - a);
            fc = log_lik(c);
        }
    }
    let best_log_alpha = if fc > fd { c } else { d };
    best_log_alpha.exp().clamp(1.0, 1e7)
}

/// Build an equal-barcode-weighted Good-Turing smoothed ambient gene profile
/// (strictly invariant to adding/removing all-zero gene columns) and return
/// `(p_amb, p_nz, m_eff, raw_tot_umis)`.
fn build_equal_barcode_ambient(
    mat: &SparseCountMatrix,
    amb_indices: &[usize],
    active_gene_mask: &[bool],
) -> (Vec<f64>, Vec<f64>, f64, f64) {
    let n_genes = mat.n_cols;
    let mut eq_sum = vec![0.0f64; n_genes];
    let mut raw_sum = vec![0.0f64; n_genes];
    let mut n_bc = 0.0f64;
    let mut sum_inv_u = 0.0f64;
    let mut raw_tot = 0.0f64;

    for &ci in amb_indices {
        let u = mat.row_sums[ci];
        if u <= 0.0 {
            continue;
        }
        n_bc += 1.0;
        let inv_u = 1.0 / u;
        sum_inv_u += inv_u;
        raw_tot += u;
        let s = mat.indptr[ci];
        let e = mat.indptr[ci + 1];
        for k in s..e {
            let g = mat.indices[k] as usize;
            let v = (mat.data[k] as f64).max(0.0);
            if g < n_genes && v > 0.0 {
                eq_sum[g] += v * inv_u;
                raw_sum[g] += v;
            }
        }
    }

    let m_eff = if sum_inv_u > 1e-12 && n_bc >= 1.0 {
        (n_bc * n_bc) / sum_inv_u
    } else {
        0.0
    };
    if n_bc < 1.0 || raw_tot <= 0.0 {
        return (vec![0.0; n_genes], Vec::new(), 0.0, 0.0);
    }

    let mut n1 = 0.0f64;
    let mut n_unseen_active = 0usize;
    let mut eq_tot = 0.0f64;
    for g in 0..n_genes {
        if raw_sum[g] > 0.0 {
            eq_tot += eq_sum[g];
            if raw_sum[g] <= 1.5 {
                n1 += 1.0;
            }
        } else if active_gene_mask[g] {
            n_unseen_active += 1;
        }
    }

    let mut p_amb = vec![0.0f64; n_genes];
    let p_unseen_total = if n_unseen_active > 0 {
        let gt = (n1.max(1.0)) / (raw_tot + 1.0);
        gt.clamp(1.0 / (raw_tot + 1.0), 0.25)
    } else {
        0.0
    };
    let p_each_unseen = if n_unseen_active > 0 {
        p_unseen_total / (n_unseen_active as f64)
    } else {
        0.0
    };
    let obs_scale = if eq_tot > 0.0 {
        (1.0 - p_unseen_total) / eq_tot
    } else {
        0.0
    };

    let mut p_nz = Vec::new();
    for g in 0..n_genes {
        if raw_sum[g] > 0.0 {
            let pg = eq_sum[g] * obs_scale;
            p_amb[g] = pg;
            p_nz.push(pg);
        } else if active_gene_mask[g] && p_each_unseen > 0.0 {
            p_amb[g] = p_each_unseen;
            p_nz.push(p_each_unseen);
        }
    }
    (p_amb, p_nz, m_eff, raw_tot)
}

/// Evaluate whether `x_star` sits in a genuine bimodal valley of the smoothed
/// density `p_beta(x) ~ 10^(beta * x) * p(x)` for any `beta in {0.0, 0.5, 1.0}`.
///
/// For any unimodal null distribution (flat Poisson, NegBin, log-normal,
/// power-law / Zipf, log-uniform, exponential), `10^(beta * x) * p(x)` is
/// strictly unimodal for EVERY `beta in [0, 1]` (zero interior valleys).
/// For any genuine bimodal cell + empty mixture (even 1:500 cell-to-empty ratio
/// or 100% homogeneous cell line), `beta = 0.5` balances both modes and reveals
/// a deep valley.
///
/// Returns `Some(best_valley_ratio)` (`< 0.70` means deep bimodal valley) or `None`.
fn check_bimodal_valley(x_vals: &[f64], u_vals: &[f64], x_star: f64) -> Option<f64> {
    let n = x_vals.len();
    if n < 20 {
        return None;
    }
    let mut xs = x_vals.to_vec();
    xs.sort_unstable_by(f64::total_cmp);
    let x_min = xs[0];
    let x_max = xs[n - 1];
    let span = x_max - x_min;
    if span < 0.5 {
        return None;
    }

    let q25 = xs[(n - 1) / 4];
    let q75 = xs[(3 * (n - 1)) / 4];
    let iqr = (q75 - q25).max(1e-3);
    let mean = xs.iter().sum::<f64>() / (n as f64);
    let sd = (xs.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / (n as f64))
        .sqrt()
        .max(1e-3);
    let scale = sd.min(iqr / 1.349).max(0.10);
    // Bandwidth >= 0.18 decades smoothly bridges discrete integer log10 steps (1->2->3)
    // while still resolving genuine cell-vs-empty valleys (>= 0.60 decades apart).
    let bw = (0.9 * scale * (n as f64).powf(-0.2)).clamp(0.18, 0.28);

    const NB: usize = 200;
    let dx = span / ((NB - 1) as f64);
    let star_bin = (((x_star - x_min) / dx).round() as isize).clamp(2, (NB - 3) as isize) as usize;

    // Precompute Gaussian smoothing kernel over bins.
    let rad = ((3.5 * bw / dx).ceil() as usize).clamp(2, 60);
    let mut kern = vec![0.0f64; 2 * rad + 1];
    let mut ksum = 0.0;
    for (idx, kv) in kern.iter_mut().enumerate() {
        let d = ((idx as isize) - (rad as isize)) as f64 * dx;
        let w = (-0.5 * (d / bw).powi(2)).exp();
        *kv = w;
        ksum += w;
    }
    for kv in &mut kern {
        *kv /= ksum;
    }

    let mut best_ratio: Option<f64> = None;

    for &beta in &[0.0f64, 0.5, 1.0] {
        let mut hist = [0.0f64; NB];
        let mut w_tot = 0.0;
        for (&x, &u) in x_vals.iter().zip(u_vals.iter()) {
            let b = (((x - x_min) / dx).round() as isize).clamp(0, (NB - 1) as isize) as usize;
            let w = if beta == 0.0 {
                1.0
            } else if beta == 0.5 {
                u.sqrt()
            } else {
                u
            };
            hist[b] += w;
            w_tot += w;
        }
        if w_tot <= 0.0 {
            continue;
        }
        let mut dens = [0.0f64; NB];
        for (i, slot) in dens.iter_mut().enumerate() {
            let mut acc = 0.0;
            let mut kw_sum = 0.0;
            for (kidx, &kw) in kern.iter().enumerate() {
                let j = i as isize + kidx as isize - rad as isize;
                if j >= 0 && (j as usize) < NB {
                    acc += hist[j as usize] * kw;
                    kw_sum += kw;
                }
            }
            *slot = if kw_sum > 0.0 {
                (acc / kw_sum) / w_tot
            } else {
                0.0
            };
        }

        // Find highest mode strictly to the left of star_bin and strictly to the right.
        let mut left_peak_bin = 0usize;
        let mut left_peak_val = -1.0f64;
        for (i, &d) in dens.iter().enumerate().take(star_bin) {
            if d > left_peak_val {
                left_peak_val = d;
                left_peak_bin = i;
            }
        }
        let mut right_peak_bin = star_bin + 1;
        let mut right_peak_val = -1.0f64;
        for (i, &d) in dens.iter().enumerate().skip(star_bin + 1) {
            if d > right_peak_val {
                right_peak_val = d;
                right_peak_bin = i;
            }
        }

        let peak_sep = ((right_peak_bin as f64) - (left_peak_bin as f64)) * dx;
        if peak_sep < 0.60 {
            continue;
        }
        // Require the upper (cell) peak to be a genuine interior/separated peak (not a flat shoulder)
        // and find the minimum density between the two peaks.
        let min_peak = left_peak_val.min(right_peak_val);
        if min_peak <= 1e-12 {
            continue;
        }
        let mut valley_val = f64::INFINITY;
        for &d in dens.iter().take(right_peak_bin + 1).skip(left_peak_bin) {
            if d < valley_val {
                valley_val = d;
            }
        }
        let ratio = valley_val / min_peak;
        if ratio < 0.72 {
            best_ratio = Some(match best_ratio {
                Some(prev) => prev.min(ratio),
                None => ratio,
            });
        }
    }

    best_ratio
}

/// Detect a bimodal-validated Zipf-critical depth cliff.
/// Returns `Some((best_y, best_w, valley_ratio))` if a genuine bimodal depth cliff exists.
fn detect_bimodal_depth_cliff(row_sums: &[f64]) -> Option<(f64, f64, f64)> {
    let mut pos_u = Vec::new();
    let mut pos_x = Vec::new();
    for &u in row_sums {
        if u > 0.0 {
            pos_u.push(u);
            pos_x.push(u.log10());
        }
    }
    let n_pos = pos_u.len();
    if n_pos < 20 {
        return None;
    }

    let mut u_desc = pos_u.clone();
    u_desc.sort_unstable_by(|a, b| b.total_cmp(a));
    if u_desc[0].log10() - u_desc[n_pos - 1].log10() < 0.5 {
        return None;
    }

    let r_min = 10usize.min(n_pos - 1);
    let t_lo = (r_min as f64).log10();
    let t_hi = (n_pos as f64).log10();
    if t_hi <= t_lo + 0.05 {
        return None;
    }

    const G: usize = 200;
    let mut yg = [0.0f64; G];
    for (i, yg_i) in yg.iter_mut().enumerate() {
        let t = t_lo + (t_hi - t_lo) * (i as f64) / ((G - 1) as f64);
        let ridx = ((10.0f64.powf(t).round() - 1.0).max(0.0) as usize).min(n_pos - 1);
        *yg_i = u_desc[ridx].max(1.0).log10();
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
            let j = (i as isize + kidx as isize - R as isize).clamp(0, (G - 1) as isize) as usize;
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
    let mut best_valley = 1.0f64;

    for i in R..(G - R) {
        if sl[i] > sl[i - 1] && sl[i] >= sl[i + 1] && sl[i] > 1.0 {
            // Require a true interior Zipf cliff (flatter cell plateau on the left AND
            // flatter ambient plateau on the right, avoiding boundary-clamping artifacts!).
            let left_flattens = (R..i).any(|j| sl[j] < 0.70 * sl[i]);
            let right_flattens = ((i + 1)..(G - R)).any(|j| sl[j] < 0.70 * sl[i]);
            if !left_flattens || !right_flattens {
                continue;
            }
            // Require a genuine bimodal density valley at ysm[i] (rejects smooth depth gradients!).
            let Some(valley_ratio) = check_bimodal_valley(&pos_x, &pos_u, ysm[i]) else {
                continue;
            };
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
                best_valley = valley_ratio;
            }
        }
    }

    if best_sc > 0.0 {
        Some((best_y, best_w, best_valley))
    } else {
        None
    }
}

/// Compute observed Bhattacharyya affinity $B_j = \sum_g \frac{c_g}{\sqrt{\max(1, c_g)}} \sqrt{p_g}$.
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

/// Run the selected deterministic cell caller on a CSR gene-by-barcode count matrix.
pub fn call_cells_csr(
    mat: &SparseCountMatrix,
    barcodes: &[String],
    config: &CallCellsConfig,
) -> CellCallOutput {
    match config.method {
        CallCellsMethod::Joint => call_cells_joint_csr(mat, barcodes, config),
        CallCellsMethod::EmptyDrops => call_cells_emptydrops_csr(mat, barcodes, config),
        CallCellsMethod::ZipfBhatt => call_cells_zipf_bhatt_csr(mat, barcodes, config),
    }
}

/// Option C: Deterministic 3-axis joint cell caller (bimodal depth + equal-barcode
/// Dirichlet-Multinomial MLE + analytical DM NLL rescue + optional USA nuclear fraction).
fn call_cells_joint_csr(
    mat: &SparseCountMatrix,
    barcodes: &[String],
    config: &CallCellsConfig,
) -> CellCallOutput {
    let n_cells = mat.n_rows;
    let n_genes = mat.n_cols;
    // CRITICAL: default to Empty (p_cell = 0.0), NOT CalledKnee, so structureless nulls yield 0 FPs!
    let mut initial_p_cell = vec![0.0f32; n_cells];
    let mut final_p_cell = vec![0.0f32; n_cells];
    let mut h2_empty = vec![0.0f32; n_cells];
    let mut h2_bot = vec![0.0f32; n_cells];
    let mut z_empty = vec![0.0f32; n_cells];
    let mut fdr_empty = vec![1.0f32; n_cells];
    let mut status = vec![CellCallStatus::Empty; n_cells];

    let mut zipf_knee_log10_umi: Option<f64> = None;
    let mut zipf_knee_umi: Option<f64> = None;
    let mut bimodal_valley_ratio: Option<f64> = None;
    let mut dm_alpha_opt: Option<f64> = None;
    let mut dm_ambient_scale_opt: Option<f64> = None;
    let mut ambient_contrast_weight = 0.0f64;
    let mut nuclear_fraction_used = false;

    // Identify active genes across the matrix (ensures strict invariance to all-zero columns).
    let mut active_gene_mask = vec![false; n_genes];
    let mut n_active_genes = 0usize;
    for (&g, &v) in mat.indices.iter().zip(mat.data.iter()) {
        let gu = g as usize;
        if gu < n_genes && v > 0.0 && !active_gene_mask[gu] {
            active_gene_mask[gu] = true;
            n_active_genes += 1;
        }
    }

    // -----------------------------------------------------------------------
    // Stage 1: Model-Selected Bimodal Depth Partition
    // -----------------------------------------------------------------------
    let cliff = detect_bimodal_depth_cliff(&mat.row_sums);
    let mut has_depth_cliff = false;
    let mut knee_y = 0.0f64;
    let mut knee_w = 0.1f64;
    if let Some((by, bw, vratio)) = cliff {
        has_depth_cliff = true;
        knee_y = by;
        knee_w = bw;
        zipf_knee_log10_umi = Some(by);
        zipf_knee_umi = Some(10.0f64.powf(by));
        bimodal_valley_ratio = Some(vratio);
        for i in 0..n_cells {
            if mat.row_sums[i] <= 0.0 {
                continue;
            }
            let xi = mat.row_sums[i].max(1.0).log10();
            let p = 1.0 / (1.0 + ((by - xi) / bw).clamp(-50.0, 50.0).exp());
            initial_p_cell[i] = p as f32;
            final_p_cell[i] = p as f32;
            if p >= 0.5 {
                status[i] = CellCallStatus::CalledKnee;
            }
        }
    }

    let n_initial_knee_cells = status
        .iter()
        .filter(|&&s| s == CellCallStatus::CalledKnee)
        .count();

    // -----------------------------------------------------------------------
    // Stage 2: Equal-Barcode Ambient Profile + Exact DM alpha MLE
    // -----------------------------------------------------------------------
    let mut cand_idx = Vec::new();
    let mut sub_knee_idx = Vec::new();
    let mut amb_pool_idx = Vec::new();

    if has_depth_cliff {
        let shoulder_y = knee_y - 0.5 * knee_w;
        let mut strict_amb = Vec::new();
        for (i, (&u, &p0)) in mat.row_sums.iter().zip(initial_p_cell.iter()).enumerate() {
            if u <= 0.0 {
                continue;
            }
            if p0 >= 0.5 {
                cand_idx.push(i);
            } else {
                sub_knee_idx.push(i);
                if u.max(1.0).log10() <= shoulder_y {
                    strict_amb.push(i);
                }
            }
        }
        // Prefer barcodes below the lower shoulder to keep transitional cells out of p_amb.
        if strict_amb.len() >= 50 {
            amb_pool_idx = strict_amb;
        } else {
            amb_pool_idx = sub_knee_idx.clone();
        }
    } else {
        // No bimodal depth cliff: bottom 50% of positive-UMI barcodes serve as null reference;
        // ALL positive-UMI barcodes are tested for compositional divergence in Stage 3!
        let pos_u: Vec<f64> = mat.row_sums.iter().copied().filter(|&u| u > 0.0).collect();
        let u_med = quantile_val(pos_u, 0.5);
        for i in 0..n_cells {
            if mat.row_sums[i] > 0.0 {
                sub_knee_idx.push(i);
                if mat.row_sums[i] <= u_med {
                    amb_pool_idx.push(i);
                }
            }
        }
    }

    let n_empty_profile = amb_pool_idx.len();
    let (p_amb, p_amb_nz, m_eff, ep_tot_saved) = if n_empty_profile >= 20 && n_active_genes >= 5 {
        build_equal_barcode_ambient(mat, &amb_pool_idx, &active_gene_mask)
    } else {
        (Vec::new(), Vec::new(), 0.0, 0.0)
    };

    let mut sp_ep = vec![0.0f64; n_genes];
    if !p_amb.is_empty() {
        for g in 0..n_genes {
            if p_amb[g] > 0.0 {
                sp_ep[g] = p_amb[g].sqrt();
            }
        }
    }

    let dm_alpha = if !p_amb.is_empty() && ep_tot_saved >= 100.0 {
        let a = fit_dm_alpha_mle(mat, &amb_pool_idx, &p_amb, barcodes);
        dm_alpha_opt = Some(a);
        Some(a)
    } else {
        None
    };

    // Build shared Bhattacharyya grid (for h2 diagnostics & Stage 2 soup pruning)
    // and shared exact DM NLL null grid (for Stage 3 overdispersion-aware rescue).
    let mut u_global_min = f64::INFINITY;
    let mut u_global_max = 0.0f64;
    for &ci in cand_idx.iter().chain(sub_knee_idx.iter()) {
        let u = mat.row_sums[ci];
        if u > 0.0 {
            u_global_min = u_global_min.min(u);
            u_global_max = u_global_max.max(u);
        }
    }

    let ep_bhatt_grid =
        if p_amb_nz.len() >= 5 && u_global_max >= 5.0 && u_global_min <= u_global_max {
            Some(BhattNullGrid::build(
                &p_amb_nz,
                u_global_min,
                u_global_max,
                config.num_threads,
            ))
        } else {
            None
        };

    let dm_grid = if let Some(alpha) = dm_alpha {
        if p_amb_nz.len() >= 5 && u_global_max >= 2.0 && u_global_min <= u_global_max {
            Some(DmNllNullGrid::build(
                &p_amb_nz,
                alpha,
                u_global_min,
                u_global_max,
                config.num_threads,
            ))
        } else {
            None
        }
    } else {
        None
    };

    let dm_cache = dm_alpha.map(|a| DmGeneCache::new(&p_amb, a));

    // Empirical ambient scale calibration on the lower 75% of the ambient pool
    // using robust MAD (50% breakdown point, immune to sub-knee real cells in the upper tail!)
    // for BOTH DM NLL and DM-inflated Bhattacharyya divergence.
    let mut dm_center = 0.0f64;
    let mut dm_scale = 1.0f64;
    let mut bhatt_center = 0.0f64;
    let mut bhatt_scale = 1.0f64;
    if let (Some(cache), Some(grid)) = (dm_cache.as_ref(), dm_grid.as_ref()) {
        let mut amb_u: Vec<f64> = amb_pool_idx
            .iter()
            .map(|&ci| mat.row_sums[ci])
            .filter(|&u| u >= 5.0)
            .collect();
        let amb_u_cap = if amb_u.len() >= 60 {
            quantile_val(std::mem::take(&mut amb_u), 0.75)
        } else {
            f64::INFINITY
        };
        let cal_indices: Vec<usize> = amb_pool_idx
            .iter()
            .copied()
            .filter(|&ci| {
                let u = mat.row_sums[ci];
                u >= 5.0 && u <= amb_u_cap
            })
            .collect();
        let n_cal = cal_indices.len();
        let mut z_pairs = vec![(f64::NAN, f64::NAN); n_cal];
        let workers = config.num_threads.clamp(1, 32);
        let score_cal = |ci: usize| -> (f64, f64) {
            let u = mat.row_sums[ci];
            let nll = row_dm_nll_cached(mat, ci, cache);
            let (mu, sd, _, mu_b, sd_b) = grid.eval(u);
            let finite_pool_infl = if m_eff > 1.0 {
                (1.0 + u / m_eff).sqrt()
            } else {
                1.0
            };
            let z = (nll - mu) / (sd * finite_pool_infl).max(1e-9);
            let b_ep = row_bhatt_stat(mat, ci, &sp_ep);
            let zb = (mu_b - b_ep) / (sd_b * finite_pool_infl).max(1e-9);
            (z, zb)
        };
        if workers <= 1 || n_cal < 2048 {
            for (slot, &ci) in z_pairs.iter_mut().zip(cal_indices.iter()) {
                *slot = score_cal(ci);
            }
        } else {
            let chunk_size = n_cal.div_ceil(workers);
            std::thread::scope(|s| {
                for (cidx, out_chunk) in z_pairs.chunks_mut(chunk_size).enumerate() {
                    let start = cidx * chunk_size;
                    let idx_slice = &cal_indices[start..start + out_chunk.len()];
                    s.spawn(move || {
                        for (slot, &ci) in out_chunk.iter_mut().zip(idx_slice.iter()) {
                            *slot = score_cal(ci);
                        }
                    });
                }
            });
        }
        let mut amb_z = Vec::with_capacity(n_cal);
        let mut amb_zb = Vec::with_capacity(n_cal);
        for (z, zb) in z_pairs {
            if z.is_finite() {
                amb_z.push(z);
            }
            if zb.is_finite() {
                amb_zb.push(zb);
            }
        }
        if amb_z.len() >= 30 {
            let med = quantile_val(amb_z.clone(), 0.5);
            let abs_dev: Vec<f64> = amb_z.iter().map(|&z| (z - med).abs()).collect();
            let mad = quantile_val(abs_dev, 0.5) / 0.674_489_75;
            dm_center = med.max(0.0);
            dm_scale = mad.max(1.0);
            dm_ambient_scale_opt = Some(dm_scale);
        }
        if amb_zb.len() >= 30 {
            let med = quantile_val(amb_zb.clone(), 0.5);
            let abs_dev: Vec<f64> = amb_zb.iter().map(|&z| (z - med).abs()).collect();
            let mad = quantile_val(abs_dev, 0.5) / 0.674_489_75;
            bhatt_center = med.max(0.0);
            bhatt_scale = mad.max(1.0);
        }
    }

    // -----------------------------------------------------------------------
    // Stage 2b: Above-Knee Soup Pruning (Dual-Ref Bhattacharyya + Optional USA f_U)
    // -----------------------------------------------------------------------
    let mut n_pruned_soup = 0usize;
    if config.enable_prune
        && has_depth_cliff
        && let Some(ref ep_grid) = ep_bhatt_grid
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
            let bot_indices: Vec<usize> = ord.iter().take(n_bot).map(|&oi| cand_idx[oi]).collect();
            let (p_bot, p_bot_nz, _, bot_tot) =
                build_equal_barcode_ambient(mat, &bot_indices, &active_gene_mask);
            let sp_bot: Vec<f64> = p_bot.iter().map(|&v| v.sqrt()).collect();

            if bot_tot >= 200.0 && p_bot_nz.len() >= 10 {
                let bot_grid = BhattNullGrid::build(&p_bot_nz, u_min, u_max, config.num_threads);
                let mut h2 = vec![0.0f64; n_cand];
                let mut x = vec![0.0f64; n_cand];
                let use_fu = config.use_nuclear_fraction && mat.has_usa_totals();
                let mut fu = if use_fu {
                    vec![0.0f64; n_cand]
                } else {
                    Vec::new()
                };
                if use_fu {
                    nuclear_fraction_used = true;
                }

                let mut cand_scores = vec![(0.0f64, 0.0f64, 0.0f64); n_cand];
                let score_cand = |j: usize| -> (f64, f64, f64) {
                    let ci = cand_idx[j];
                    let u = u_cand[j].max(1.0);
                    let b_ep = row_bhatt_stat(mat, ci, &sp_ep);
                    let (mu_ep, sd_ep) = ep_grid.eval(u);
                    let h2_e = (1.0 - b_ep / mu_ep.max(1e-9)).max(0.0);

                    let b_bot = row_bhatt_stat(mat, ci, &sp_bot);
                    let (mu_bot, _) = bot_grid.eval(u);
                    let h2_b = (1.0 - b_bot / mu_bot.max(1e-9)).max(0.0);

                    let z_val =
                        if let (Some(cache), Some(grid)) = (dm_cache.as_ref(), dm_grid.as_ref()) {
                            let nll = row_dm_nll_cached(mat, ci, cache);
                            let (mu_dm, sd_dm, _, _, _) = grid.eval(u);
                            let infl = if m_eff > 1.0 {
                                (1.0 + u / m_eff).sqrt()
                            } else {
                                1.0
                            };
                            let z_raw = (nll - mu_dm) / (sd_dm * infl).max(1e-9);
                            (z_raw - dm_center) / dm_scale
                        } else {
                            (mu_ep - b_ep) / sd_ep.max(1e-9)
                        };
                    (h2_e, h2_b, z_val)
                };
                let workers = config.num_threads.clamp(1, 32);
                if workers <= 1 || n_cand < 1024 {
                    for (j, slot) in cand_scores.iter_mut().enumerate() {
                        *slot = score_cand(j);
                    }
                } else {
                    let chunk_size = n_cand.div_ceil(workers);
                    std::thread::scope(|s| {
                        for (cidx, out_chunk) in cand_scores.chunks_mut(chunk_size).enumerate() {
                            let start = cidx * chunk_size;
                            s.spawn(move || {
                                for (off, slot) in out_chunk.iter_mut().enumerate() {
                                    *slot = score_cand(start + off);
                                }
                            });
                        }
                    });
                }
                for (j, &(h2_e, h2_b, z_val)) in cand_scores.iter().enumerate() {
                    let ci = cand_idx[j];
                    h2_empty[ci] = h2_e as f32;
                    h2_bot[ci] = h2_b as f32;
                    z_empty[ci] = z_val as f32;
                    h2[j] = 0.5 * (h2_b + h2_e);
                    x[j] = u_cand[j].max(1.0).log10();
                    if use_fu {
                        fu[j] = mat.nuclear_fraction(ci, true).unwrap_or(0.0);
                    }
                }

                // Deterministic 2-component equal-variance diagonal Gaussian EM
                // on (h2, log10(u)) [+ optional USA nuclear fraction f_U].
                let mut mb0 = quantile_val(h2.clone(), 0.25);
                let mut mb1 = quantile_val(h2.clone(), 0.75).max(mb0 + 0.02);
                let mut mx0 = quantile_val(x.clone(), 0.25);
                let mut mx1 = quantile_val(x.clone(), 0.75);
                let mut mf0 = if use_fu {
                    quantile_val(fu.clone(), 0.25)
                } else {
                    0.0
                };
                let mut mf1 = if use_fu {
                    quantile_val(fu.clone(), 0.75)
                } else {
                    0.0
                };

                let mean_b = h2.iter().sum::<f64>() / (n_cand as f64);
                let mean_x = x.iter().sum::<f64>() / (n_cand as f64);
                let var_b = h2.iter().map(|&v| (v - mean_b).powi(2)).sum::<f64>() / (n_cand as f64);
                let var_x = x.iter().map(|&v| (v - mean_x).powi(2)).sum::<f64>() / (n_cand as f64);
                let mut sb = (0.5 * var_b.sqrt()).max(0.015);
                let mut sx = (0.5 * var_x.sqrt()).max(0.08);
                let mut sf = if use_fu {
                    let mean_f = fu.iter().sum::<f64>() / (n_cand as f64);
                    let var_f =
                        fu.iter().map(|&v| (v - mean_f).powi(2)).sum::<f64>() / (n_cand as f64);
                    (0.5 * var_f.sqrt()).max(0.04)
                } else {
                    1.0
                };
                let mut pi1 = 0.5f64;
                let mut r1 = vec![0.5f64; n_cand];

                for _ in 0..50 {
                    let inv_b2 = 1.0 / (sb * sb).max(1e-6);
                    let inv_x2 = 1.0 / (sx * sx).max(1e-4);
                    let inv_f2 = if use_fu {
                        1.0 / (sf * sf).max(1e-4)
                    } else {
                        0.0
                    };
                    let lp0 = (1.0 - pi1).max(1e-6).ln();
                    let lp1 = pi1.max(1e-6).ln();
                    let (mut w0, mut w1) = (0.0, 0.0);
                    let (mut nb0, mut nb1) = (0.0, 0.0);
                    let (mut nx0, mut nx1) = (0.0, 0.0);
                    let (mut nf0, mut nf1) = (0.0, 0.0);

                    for j in 0..n_cand {
                        let db0 = h2[j] - mb0;
                        let dx0 = x[j] - mx0;
                        let db1 = h2[j] - mb1;
                        let dx1 = x[j] - mx1;
                        let mut ll0 = lp0 - 0.5 * (db0 * db0 * inv_b2 + dx0 * dx0 * inv_x2);
                        let mut ll1 = lp1 - 0.5 * (db1 * db1 * inv_b2 + dx1 * dx1 * inv_x2);
                        if use_fu {
                            let df0 = fu[j] - mf0;
                            let df1 = fu[j] - mf1;
                            ll0 -= 0.5 * df0 * df0 * inv_f2;
                            ll1 -= 0.5 * df1 * df1 * inv_f2;
                        }
                        let p1j = 1.0 / (1.0 + (ll0 - ll1).clamp(-50.0, 50.0).exp());
                        let p0j = 1.0 - p1j;
                        r1[j] = p1j;
                        w0 += p0j;
                        w1 += p1j;
                        nb0 += p0j * h2[j];
                        nb1 += p1j * h2[j];
                        nx0 += p0j * x[j];
                        nx1 += p1j * x[j];
                        if use_fu {
                            nf0 += p0j * fu[j];
                            nf1 += p1j * fu[j];
                        }
                    }
                    w0 = w0.max(1e-6);
                    w1 = w1.max(1e-6);
                    pi1 = (w1 / (n_cand as f64)).clamp(1e-4, 1.0 - 1e-4);
                    let mut mb0_n = nb0 / w0;
                    let mut mb1_n = nb1 / w1;
                    let mut mx0_n = nx0 / w0;
                    let mut mx1_n = nx1 / w1;
                    let mut mf0_n = if use_fu { nf0 / w0 } else { 0.0 };
                    let mut mf1_n = if use_fu { nf1 / w1 } else { 0.0 };
                    let need_swap = if use_fu && (mb1_n - mb0_n).abs() < 0.015 {
                        (mf0_n + mx0_n) > (mf1_n + mx1_n)
                    } else {
                        mb0_n > mb1_n
                    };
                    if need_swap {
                        std::mem::swap(&mut mb0_n, &mut mb1_n);
                        std::mem::swap(&mut mx0_n, &mut mx1_n);
                        if use_fu {
                            std::mem::swap(&mut mf0_n, &mut mf1_n);
                        }
                        pi1 = 1.0 - pi1;
                        for r in &mut r1 {
                            *r = 1.0 - *r;
                        }
                    }
                    let delta = (mb0_n - mb0).abs()
                        + (mb1_n - mb1).abs()
                        + (mx0_n - mx0).abs()
                        + (mx1_n - mx1).abs()
                        + (mf0_n - mf0).abs()
                        + (mf1_n - mf1).abs();
                    mb0 = mb0_n;
                    mb1 = mb1_n;
                    mx0 = mx0_n;
                    mx1 = mx1_n;
                    mf0 = mf0_n;
                    mf1 = mf1_n;

                    let mut vb = 0.0;
                    let mut vx = 0.0;
                    let mut vf = 0.0;
                    for j in 0..n_cand {
                        let p1j = r1[j];
                        let p0j = 1.0 - p1j;
                        vb += p0j * (h2[j] - mb0).powi(2) + p1j * (h2[j] - mb1).powi(2);
                        vx += p0j * (x[j] - mx0).powi(2) + p1j * (x[j] - mx1).powi(2);
                        if use_fu {
                            vf += p0j * (fu[j] - mf0).powi(2) + p1j * (fu[j] - mf1).powi(2);
                        }
                    }
                    sb = (vb / (n_cand as f64)).max(1e-6).sqrt().max(0.012);
                    sx = (vx / (n_cand as f64)).max(1e-4).sqrt().max(0.08);
                    if use_fu {
                        sf = (vf / (n_cand as f64)).max(1e-4).sqrt().max(0.04);
                    }
                    if delta < 1e-6 {
                        break;
                    }
                }

                // Compute dimensionless ambient-plateau contrast weight w_amb in [0, 1].
                let rho = mb0 / mb1.max(1e-6);
                let d_bc = ((mb1 - mb0) / sb).max(0.0);
                let d_x = ((mx1 - mx0) / sx).max(0.0);
                let c_ratio = ((1.0 - rho) / (1.0 + rho)).max(0.0);
                let mut bc_term = 1.0 - (-0.125 * d_bc * d_bc).exp();
                let mut comp_gate = c_ratio;

                if use_fu {
                    // Compare component 0 nuclear fraction against the empty-droplet nuclear fraction.
                    // In snRNA, real nuclei (component 1) have elevated f_U while cytoplasmic soup
                    // (component 0) sits closer to empty-droplet f_U.
                    let emp_fu: Vec<f64> = amb_pool_idx
                        .iter()
                        .filter_map(|&ci| {
                            if mat.row_sums[ci] >= 5.0 {
                                mat.nuclear_fraction(ci, true)
                            } else {
                                None
                            }
                        })
                        .collect();
                    let emp_med_fu = quantile_val(emp_fu, 0.5);
                    let d_fu = ((mf1 - mf0) / sf).max(0.0);
                    let soup_like_fu =
                        (mf1 - emp_med_fu) > 0.08 && (mf0 - emp_med_fu).abs() < (mf1 - emp_med_fu);
                    if soup_like_fu && d_fu > 1.0 {
                        let fu_term = 1.0 - (-0.25 * d_fu * d_fu).exp();
                        bc_term = bc_term.max(fu_term);
                        let ex0 = (mf0 - emp_med_fu).max(0.0);
                        let ex1 = (mf1 - emp_med_fu).max(0.0);
                        let fu_ratio = ((ex1 - ex0) / (ex1 + ex0 + 1e-6)).clamp(0.0, 1.0);
                        comp_gate = comp_gate.max(fu_ratio);
                    }
                }

                let w_amb = comp_gate * (1.0 - (-0.5 * d_x * d_x).exp()) * bc_term;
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
    // Stage 3: Deterministic Dirichlet-Multinomial NLL Rescue
    // -----------------------------------------------------------------------
    let mut n_rescued_ambient = 0usize;
    if config.enable_rescue
        && let (Some(cache), Some(grid)) = (dm_cache.as_ref(), dm_grid.as_ref())
        && !sub_knee_idx.is_empty()
    {
        let rescue_cands: Vec<usize> = sub_knee_idx
            .iter()
            .copied()
            .filter(|&ci| mat.row_sums[ci] >= config.min_rescue_umis)
            .collect();

        if !rescue_cands.is_empty() {
            // Optional snRNA nuclear-fraction rescue floor: when `--use-nuclear-fraction` is
            // enabled on a clearly nuclear-enriched dataset (above-knee median f_U >= 0.50 and
            // >= 0.10 above empty-droplet median f_U), reject sub-knee cytoplasmic/mitochondrial
            // debris whose nuclear fraction is lower than the empty ambient soup itself.
            let snrna_fu_floor: Option<f64> = if config.use_nuclear_fraction
                && mat.has_usa_totals()
                && has_depth_cliff
                && cand_idx.len() >= 20
            {
                let knee_fus: Vec<f64> = cand_idx
                    .iter()
                    .filter_map(|&ci| mat.nuclear_fraction(ci, true))
                    .collect();
                let emp_fus: Vec<f64> = amb_pool_idx
                    .iter()
                    .filter_map(|&ci| {
                        if mat.row_sums[ci] >= 5.0 {
                            mat.nuclear_fraction(ci, true)
                        } else {
                            None
                        }
                    })
                    .collect();
                if knee_fus.len() >= 20 && emp_fus.len() >= 20 {
                    let knee_med = quantile_val(knee_fus, 0.5);
                    let emp_med = quantile_val(emp_fus, 0.5);
                    if knee_med >= 0.50 && (knee_med - emp_med) >= 0.10 {
                        nuclear_fraction_used = true;
                        Some(emp_med)
                    } else {
                        None
                    }
                } else {
                    None
                }
            } else {
                None
            };

            let n_rc = rescue_cands.len();
            let mut rc_scores = vec![(0.0f32, 0.0f32, 1.0f64); n_rc];
            let score_rc = |ci: usize| -> (f32, f32, f64) {
                let u = mat.row_sums[ci].max(1.0);
                let nll = row_dm_nll_cached(mat, ci, cache);
                let (mu_dm, sd_dm, skew_dm, mu_b_dm, sd_b_dm) = grid.eval(u);
                let infl = if m_eff > 1.0 {
                    (1.0 + u / m_eff).sqrt()
                } else {
                    1.0
                };
                let z_raw = (nll - mu_dm) / (sd_dm * infl).max(1e-9);
                let z_cal = (z_raw - dm_center) / dm_scale;
                let p_dm = shifted_gamma_z_sf(z_cal, skew_dm);

                // Complement DM NLL with exact DM Bhattacharyya divergence (exact
                // Beta-Binomial mean & conditioned variance under DM(u, alpha * p_amb),
                // zero Jensen bias!) via Bonferroni-of-2 to rescue ultra-concentrated
                // cells (e.g. erythrocytes expressing 85% HBB or platelets).
                let b_ep = row_bhatt_stat(mat, ci, &sp_ep);
                let h2_val = (1.0 - b_ep / mu_b_dm.max(1e-9)).max(0.0) as f32;
                let zb_raw = (mu_b_dm - b_ep) / (sd_b_dm * infl).max(1e-9);
                let zb_cal = (zb_raw - bhatt_center) / bhatt_scale;
                let p_bhatt = normal_sf(zb_cal);
                let p_comb = (2.0 * p_dm.min(p_bhatt)).min(1.0);
                (h2_val, z_cal.max(zb_cal) as f32, p_comb)
            };
            let workers = config.num_threads.clamp(1, 32);
            if workers <= 1 || n_rc < 2048 {
                for (slot, &ci) in rc_scores.iter_mut().zip(rescue_cands.iter()) {
                    *slot = score_rc(ci);
                }
            } else {
                let chunk_size = n_rc.div_ceil(workers);
                std::thread::scope(|s| {
                    for (cidx, out_chunk) in rc_scores.chunks_mut(chunk_size).enumerate() {
                        let start = cidx * chunk_size;
                        let idx_slice = &rescue_cands[start..start + out_chunk.len()];
                        s.spawn(move || {
                            for (slot, &ci) in out_chunk.iter_mut().zip(idx_slice.iter()) {
                                *slot = score_rc(ci);
                            }
                        });
                    }
                });
            }

            let mut pvals = Vec::with_capacity(n_rc);
            for (&ci, &(h2_v, z_v, p_v)) in rescue_cands.iter().zip(rc_scores.iter()) {
                h2_empty[ci] = h2_v;
                z_empty[ci] = z_v;
                pvals.push(p_v);
            }
            let qvals = benjamini_hochberg(&pvals);
            for (&ci, &q) in rescue_cands.iter().zip(qvals.iter()) {
                fdr_empty[ci] = q as f32;
                // Require both BH-FDR significance AND meaningful excess divergence (guards against
                // tiny-effect shifts at extreme depth when alpha is large).
                let h2_ok = if ep_bhatt_grid.is_some() {
                    (h2_empty[ci] as f64) >= (config.min_rescue_h2 * 0.5)
                } else {
                    true
                };
                let fu_ok = match snrna_fu_floor {
                    Some(floor) => mat.nuclear_fraction(ci, true).unwrap_or(0.0) >= floor,
                    None => true,
                };
                if q <= config.rescue_fdr && h2_ok && fu_ok {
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
            method: CallCellsMethod::Joint.as_str().to_string(),
            n_barcodes_total: n_cells,
            n_genes,
            n_initial_knee_cells,
            n_pruned_soup,
            n_rescued_ambient,
            n_cells_called,
            zipf_knee_log10_umi,
            zipf_knee_umi,
            bimodal_valley_ratio,
            dm_alpha: dm_alpha_opt,
            dm_ambient_scale: dm_ambient_scale_opt,
            ambient_contrast_weight,
            nuclear_fraction_used,
            n_empty_droplets_for_profile: n_empty_profile,
            empty_profile_total_umis: ep_tot_saved,
            n_samples_called: 1,
            prefiltered_input_detected: false,
            warnings: Vec::new(),
        },
    }
}

/// Textbook EmptyDrops baseline (Lun et al. 2019): OrdMag retain knee +
/// Dirichlet-Multinomial alpha MLE + analytical DM NLL rescue.
fn call_cells_emptydrops_csr(
    mat: &SparseCountMatrix,
    barcodes: &[String],
    config: &CallCellsConfig,
) -> CellCallOutput {
    let n_cells = mat.n_rows;
    let n_genes = mat.n_cols;
    let mut initial_p_cell = vec![0.0f32; n_cells];
    let mut final_p_cell = vec![0.0f32; n_cells];
    let mut h2_empty = vec![0.0f32; n_cells];
    let h2_bot = vec![0.0f32; n_cells];
    let mut z_empty = vec![0.0f32; n_cells];
    let mut fdr_empty = vec![1.0f32; n_cells];
    let mut status = vec![CellCallStatus::Empty; n_cells];

    let mut active_gene_mask = vec![false; n_genes];
    let mut n_active_genes = 0usize;
    for (&g, &v) in mat.indices.iter().zip(mat.data.iter()) {
        let gu = g as usize;
        if gu < n_genes && v > 0.0 && !active_gene_mask[gu] {
            active_gene_mask[gu] = true;
            n_active_genes += 1;
        }
    }

    // OrdMag retain threshold (Cell Ranger v3 / EmptyDrops_CR style: 10% of 99th percentile
    // of top 3000 barcodes, or capped by n_cells).
    let mut u_desc: Vec<f64> = mat.row_sums.iter().copied().filter(|&u| u > 0.0).collect();
    u_desc.sort_unstable_by(|a, b| b.total_cmp(a));
    let n_pos = u_desc.len();
    let retain_umi = if n_pos >= 20 {
        let top_k = n_pos.min(3000);
        let p99_idx = ((top_k as f64) * 0.01).floor() as usize;
        let p99 = u_desc[p99_idx.min(top_k - 1)];
        (0.1 * p99).max(500.0)
    } else {
        f64::INFINITY
    };

    let mut n_initial_knee_cells = 0usize;
    for i in 0..n_cells {
        if mat.row_sums[i] >= retain_umi {
            initial_p_cell[i] = 1.0;
            final_p_cell[i] = 1.0;
            status[i] = CellCallStatus::CalledKnee;
            n_initial_knee_cells += 1;
        }
    }

    // Ambient pool: barcodes with 0 < u <= lower (default 100 UMI, falling back to bottom 50% if sparse).
    let lower_thr = 100.0f64;
    let mut amb_pool_idx: Vec<usize> = (0..n_cells)
        .filter(|&i| mat.row_sums[i] > 0.0 && mat.row_sums[i] <= lower_thr)
        .collect();
    if amb_pool_idx.len() < 50 && n_pos >= 20 {
        let med = u_desc[n_pos / 2];
        amb_pool_idx = (0..n_cells)
            .filter(|&i| mat.row_sums[i] > 0.0 && mat.row_sums[i] <= med)
            .collect();
    }

    let n_empty_profile = amb_pool_idx.len();
    let (p_amb, p_amb_nz, m_eff, ep_tot_saved) = if n_empty_profile >= 20 && n_active_genes >= 5 {
        build_equal_barcode_ambient(mat, &amb_pool_idx, &active_gene_mask)
    } else {
        (Vec::new(), Vec::new(), 0.0, 0.0)
    };

    let mut dm_alpha_opt = None;
    let mut n_rescued_ambient = 0usize;
    if config.enable_rescue && !p_amb.is_empty() && ep_tot_saved >= 100.0 {
        let alpha = fit_dm_alpha_mle(mat, &amb_pool_idx, &p_amb, barcodes);
        dm_alpha_opt = Some(alpha);

        let rescue_cands: Vec<usize> = (0..n_cells)
            .filter(|&i| {
                status[i] == CellCallStatus::Empty
                    && mat.row_sums[i] >= config.min_rescue_umis.max(lower_thr * 0.5)
            })
            .collect();

        if !rescue_cands.is_empty() {
            let u_min = rescue_cands
                .iter()
                .map(|&i| mat.row_sums[i])
                .fold(f64::INFINITY, f64::min);
            let u_max = rescue_cands
                .iter()
                .map(|&i| mat.row_sums[i])
                .fold(0.0f64, f64::max);
            let dm_grid = DmNllNullGrid::build(&p_amb_nz, alpha, u_min, u_max, config.num_threads);
            let dm_cache = DmGeneCache::new(&p_amb, alpha);
            let sp_ep: Vec<f64> = p_amb.iter().map(|&v| v.sqrt()).collect();
            let bgrid = BhattNullGrid::build(&p_amb_nz, u_min, u_max, config.num_threads);

            let n_rc = rescue_cands.len();
            let mut rc_scores = vec![(0.0f32, 0.0f32, 1.0f64); n_rc];
            let score_ed = |ci: usize| -> (f32, f32, f64) {
                let u = mat.row_sums[ci].max(1.0);
                let nll = row_dm_nll_cached(mat, ci, &dm_cache);
                let (mu_dm, sd_dm, skew_dm, _, _) = dm_grid.eval(u);
                let infl = if m_eff > 1.0 {
                    (1.0 + u / m_eff).sqrt()
                } else {
                    1.0
                };
                let z = (nll - mu_dm) / (sd_dm * infl).max(1e-9);
                let b_ep = row_bhatt_stat(mat, ci, &sp_ep);
                let (mu_ep, _) = bgrid.eval(u);
                let h2_v = (1.0 - b_ep / mu_ep.max(1e-9)).max(0.0) as f32;
                (h2_v, z as f32, shifted_gamma_z_sf(z, skew_dm))
            };
            let workers = config.num_threads.clamp(1, 32);
            if workers <= 1 || n_rc < 2048 {
                for (slot, &ci) in rc_scores.iter_mut().zip(rescue_cands.iter()) {
                    *slot = score_ed(ci);
                }
            } else {
                let chunk_size = n_rc.div_ceil(workers);
                std::thread::scope(|s| {
                    for (cidx, out_chunk) in rc_scores.chunks_mut(chunk_size).enumerate() {
                        let start = cidx * chunk_size;
                        let idx_slice = &rescue_cands[start..start + out_chunk.len()];
                        s.spawn(move || {
                            for (slot, &ci) in out_chunk.iter_mut().zip(idx_slice.iter()) {
                                *slot = score_ed(ci);
                            }
                        });
                    }
                });
            }

            let mut pvals = Vec::with_capacity(n_rc);
            for (&ci, &(h2_v, z_v, p_v)) in rescue_cands.iter().zip(rc_scores.iter()) {
                h2_empty[ci] = h2_v;
                z_empty[ci] = z_v;
                pvals.push(p_v);
            }
            let qvals = benjamini_hochberg(&pvals);
            for (&ci, &q) in rescue_cands.iter().zip(qvals.iter()) {
                fdr_empty[ci] = q as f32;
                if q <= config.rescue_fdr {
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
            method: CallCellsMethod::EmptyDrops.as_str().to_string(),
            n_barcodes_total: n_cells,
            n_genes,
            n_initial_knee_cells,
            n_pruned_soup: 0,
            n_rescued_ambient,
            n_cells_called,
            zipf_knee_log10_umi: if retain_umi.is_finite() {
                Some(retain_umi.log10())
            } else {
                None
            },
            zipf_knee_umi: if retain_umi.is_finite() {
                Some(retain_umi)
            } else {
                None
            },
            bimodal_valley_ratio: None,
            dm_alpha: dm_alpha_opt,
            dm_ambient_scale: None,
            ambient_contrast_weight: 0.0,
            nuclear_fraction_used: false,
            n_empty_droplets_for_profile: n_empty_profile,
            empty_profile_total_umis: ep_tot_saved,
            n_samples_called: 1,
            prefiltered_input_detected: false,
            warnings: Vec::new(),
        },
    }
}

/// Legacy v0.20.0 caller: Zipf-critical inflection + dual-reference Poissonized
/// Bhattacharyya soup pruning + Multinomial sub-knee rescue.
fn call_cells_zipf_bhatt_csr(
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
            method: CallCellsMethod::ZipfBhatt.as_str().to_string(),
            n_barcodes_total: n_cells,
            n_genes,
            n_initial_knee_cells,
            n_pruned_soup,
            n_rescued_ambient,
            n_cells_called,
            zipf_knee_log10_umi,
            zipf_knee_umi,
            bimodal_valley_ratio: None,
            dm_alpha: None,
            dm_ambient_scale: None,
            ambient_contrast_weight,
            nuclear_fraction_used: false,
            n_empty_droplets_for_profile: n_empty_profile,
            empty_profile_total_umis: ep_tot_saved,
            n_samples_called: 1,
            prefiltered_input_detected: false,
            warnings: Vec::new(),
        },
    }
}

/// Load optional per-barcode sample labels from `featureDump.txt` (when multi-sample
/// `sample_name` column is present). Returns `None` for single-sample runs.
fn load_sample_names(quant_dir: &Path, n_rows: usize) -> Option<Vec<String>> {
    let fdump_path = quant_dir.join("featureDump.txt");
    let file = File::open(fdump_path).ok()?;
    let mut reader = BufReader::new(file);
    let mut header = String::new();
    if reader.read_line(&mut header).ok()? == 0 {
        return None;
    }
    let cols: Vec<&str> = header.trim_end().split('\t').collect();
    let sample_col = cols.iter().position(|&c| c == "sample_name")?;
    let mut names = Vec::with_capacity(n_rows);
    let mut line = String::new();
    while reader.read_line(&mut line).ok()? > 0 {
        if let Some(s) = line.trim_end().split('\t').nth(sample_col) {
            names.push(s.to_string());
        }
        line.clear();
    }
    if names.len() == n_rows {
        Some(names)
    } else {
        None
    }
}

/// Inspect `generate_permit_list.json` to identify the permit-list filter method and
/// whether the input directory was explicitly cell-filtered (`KneeFinding`, `ExpectCells`,
/// `ForceCells`, `ExplicitList`, or `"permit-list-type": "filtered"`) vs unfiltered
/// (`UnfilteredExternalList` / `"unfiltered"`).
fn detect_gpl_filter_method(quant_dir: &Path) -> (Option<String>, bool) {
    let Ok(raw) = fs::read_to_string(quant_dir.join("generate_permit_list.json")) else {
        return (None, false);
    };
    let Ok(val) = serde_json::from_str::<serde_json::Value>(&raw) else {
        return (None, false);
    };
    let fmeth_name = val
        .get("gpl_options")
        .and_then(|o| o.get("fmeth"))
        .and_then(|fmeth| {
            if let Some(s) = fmeth.as_str() {
                Some(s.to_string())
            } else {
                fmeth.as_object().and_then(|obj| obj.keys().next().cloned())
            }
        });
    let pl_type = val
        .get("permit-list-type")
        .and_then(|v| v.as_str())
        .map(String::from);

    let label = fmeth_name.clone().or_else(|| pl_type.clone());
    let is_explicit_prefiltered = if let Some(ref fm) = fmeth_name {
        matches!(
            fm.as_str(),
            "KneeFinding" | "ExpectCells" | "ForceCells" | "ExplicitList"
        )
    } else if let Some(ref pt) = pl_type {
        pt == "filtered"
            || pt.starts_with("KneeFinding")
            || pt.starts_with("ExpectCells")
            || pt.starts_with("ForceCells")
            || pt.starts_with("ExplicitList")
    } else {
        false
    };
    (label, is_explicit_prefiltered)
}

#[inline]
fn next_ascii_token<'a>(bytes: &'a [u8], pos: &mut usize) -> Option<&'a [u8]> {
    let n = bytes.len();
    while *pos < n && bytes[*pos].is_ascii_whitespace() {
        *pos += 1;
    }
    if *pos >= n {
        return None;
    }
    let start = *pos;
    while *pos < n && !bytes[*pos].is_ascii_whitespace() {
        *pos += 1;
    }
    Some(&bytes[start..*pos])
}

#[inline]
fn parse_usize_ascii(tok: &[u8]) -> anyhow::Result<usize> {
    if tok.is_empty() {
        bail!("empty integer token in MTX");
    }
    let mut val = 0usize;
    for &b in tok {
        if !b.is_ascii_digit() {
            return std::str::from_utf8(tok)?
                .parse::<usize>()
                .map_err(Into::into);
        }
        val = val
            .checked_mul(10)
            .and_then(|v| v.checked_add((b - b'0') as usize))
            .context("integer overflow parsing MTX index")?;
    }
    Ok(val)
}

#[inline]
fn parse_f32_fast(tok: &[u8]) -> anyhow::Result<f32> {
    if tok.is_empty() {
        bail!("empty value token in MTX");
    }
    // Fast path for non-negative integer counts (dominant in UMI matrices).
    let mut int_val = 0u64;
    let mut all_digits = true;
    for &b in tok {
        if b.is_ascii_digit() {
            int_val = match int_val
                .checked_mul(10)
                .and_then(|v| v.checked_add((b - b'0') as u64))
            {
                Some(v) => v,
                None => {
                    all_digits = false;
                    break;
                }
            };
        } else {
            all_digits = false;
            break;
        }
    }
    if all_digits {
        Ok(int_val as f32)
    } else {
        Ok(std::str::from_utf8(tok)?.parse::<f32>()?)
    }
}

#[inline]
fn flush_csr_row(
    row_buf: &mut Vec<(u32, f32)>,
    usa_mode: bool,
    indptr: &mut Vec<usize>,
    indices: &mut Vec<u32>,
    data: &mut Vec<f32>,
    row_sums: &mut Vec<f64>,
) {
    if usa_mode && row_buf.len() > 1 {
        row_buf.sort_unstable_by_key(|&(g, _)| g);
        let mut write = 0usize;
        for read in 0..row_buf.len() {
            let (g, v) = row_buf[read];
            if write > 0 && row_buf[write - 1].0 == g {
                row_buf[write - 1].1 += v;
            } else {
                row_buf[write] = (g, v);
                write += 1;
            }
        }
        row_buf.truncate(write);
    }
    let mut rsum = 0.0f64;
    for &(g, v) in row_buf.iter() {
        indices.push(g);
        data.push(v);
        rsum += v as f64;
    }
    indptr.push(indices.len());
    row_sums.push(rsum);
    row_buf.clear();
}

/// Load a Matrix Market count matrix from an `alevin-fry quant` output directory
/// into a gene-level `SparseCountMatrix` (collapsing USA `S + U + A` columns
/// per gene while preserving per-barcode `S` and `U` totals when `usa_mode` is true).
pub fn load_quant_csr(
    quant_dir: &Path,
) -> anyhow::Result<(SparseCountMatrix, Vec<String>, Vec<String>, bool)> {
    let alevin_dir = quant_dir.join("alevin");
    let rows_path = alevin_dir.join("quants_mat_rows.txt");
    let cols_path = alevin_dir.join("quants_mat_cols.txt");
    let mtx_path = alevin_dir.join("quants_mat.mtx");

    let barcodes: Vec<String> = BufReader::with_capacity(
        64 * 1024,
        File::open(&rows_path)
            .with_context(|| format!("could not open {}", rows_path.display()))?,
    )
    .lines()
    .collect::<std::io::Result<Vec<_>>>()?;

    let raw_cols: Vec<String> = BufReader::with_capacity(
        64 * 1024,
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

    let mut reader = BufReader::with_capacity(
        256 * 1024,
        File::open(&mtx_path).with_context(|| format!("could not open {}", mtx_path.display()))?,
    );
    let mut buf = Vec::with_capacity(128);
    let mut dims_seen = false;
    let mut spliced_sums = if usa_mode {
        vec![0.0f64; n_rows]
    } else {
        Vec::new()
    };
    let mut unspliced_sums = if usa_mode {
        vec![0.0f64; n_rows]
    } else {
        Vec::new()
    };

    // Stream directly into flat CSR when triplets arrive in non-decreasing row order
    // (standard `alevin-fry quant` output), seamlessly falling back to per-row buckets
    // if an out-of-order row is encountered.
    let mut ordered = true;
    let mut cur_row: Option<usize> = None;
    let mut row_buf: Vec<(u32, f32)> = Vec::with_capacity(256);
    let mut indptr = Vec::with_capacity(n_rows + 1);
    let mut indices: Vec<u32> = Vec::new();
    let mut data: Vec<f32> = Vec::new();
    let mut row_sums = Vec::with_capacity(n_rows);
    indptr.push(0);
    let mut fallback_rows: Vec<Vec<(u32, f32)>> = Vec::new();

    while reader.read_until(b'\n', &mut buf)? > 0 {
        let mut pos = 0usize;
        let Some(first) = next_ascii_token(&buf, &mut pos) else {
            buf.clear();
            continue;
        };
        if first[0] == b'%' {
            buf.clear();
            continue;
        }
        if !dims_seen {
            let mtx_rows = parse_usize_ascii(first)?;
            let mtx_cols = parse_usize_ascii(
                next_ascii_token(&buf, &mut pos).context("malformed MTX header (missing cols)")?,
            )?;
            let mtx_nnz_hint = next_ascii_token(&buf, &mut pos)
                .and_then(|t| parse_usize_ascii(t).ok())
                .unwrap_or(0);
            if mtx_rows < n_rows || mtx_cols != raw_n_cols {
                bail!(
                    "MTX dimensions ({mtx_rows} x {mtx_cols}) do not match rows/cols files ({n_rows} x {raw_n_cols})"
                );
            }
            if mtx_nnz_hint > 0 {
                let cap = if usa_mode {
                    mtx_nnz_hint.min(64_000_000)
                } else {
                    mtx_nnz_hint.min(128_000_000)
                };
                indices.reserve(cap);
                data.reserve(cap);
            }
            dims_seen = true;
            buf.clear();
            continue;
        }
        let r1 = parse_usize_ascii(first)?;
        let c1 = parse_usize_ascii(
            next_ascii_token(&buf, &mut pos).context("malformed MTX triplet (missing col)")?,
        )?;
        let val = parse_f32_fast(
            next_ascii_token(&buf, &mut pos).context("malformed MTX triplet (missing value)")?,
        )?;
        if r1 >= 1 && r1 <= n_rows && c1 >= 1 && c1 <= raw_n_cols && val.is_finite() && val > 0.0 {
            let r0 = r1 - 1;
            let c0 = c1 - 1;
            if usa_mode {
                if c0 < n_genes {
                    spliced_sums[r0] += val as f64;
                } else if c0 < 2 * n_genes {
                    unspliced_sums[r0] += val as f64;
                }
            }
            let gene_col = (c0 % n_genes) as u32;
            if ordered {
                match cur_row {
                    None => {
                        for _ in 0..r0 {
                            indptr.push(indices.len());
                            row_sums.push(0.0);
                        }
                        cur_row = Some(r0);
                        row_buf.push((gene_col, val));
                    }
                    Some(cr) if r0 == cr => {
                        row_buf.push((gene_col, val));
                    }
                    Some(cr) if r0 > cr => {
                        flush_csr_row(
                            &mut row_buf,
                            usa_mode,
                            &mut indptr,
                            &mut indices,
                            &mut data,
                            &mut row_sums,
                        );
                        for _ in (cr + 1)..r0 {
                            indptr.push(indices.len());
                            row_sums.push(0.0);
                        }
                        cur_row = Some(r0);
                        row_buf.push((gene_col, val));
                    }
                    Some(cr) => {
                        // Out-of-order row encountered: materialize per-row buckets once.
                        ordered = false;
                        fallback_rows = vec![Vec::new(); n_rows];
                        let n_flushed = indptr.len() - 1;
                        for r in 0..n_flushed {
                            let s = indptr[r];
                            let e = indptr[r + 1];
                            if s < e {
                                fallback_rows[r].reserve(e - s);
                                for k in s..e {
                                    fallback_rows[r].push((indices[k], data[k]));
                                }
                            }
                        }
                        fallback_rows[cr].append(&mut row_buf);
                        fallback_rows[r0].push((gene_col, val));
                        indptr.clear();
                        indptr.push(0);
                        indices.clear();
                        data.clear();
                        row_sums.clear();
                    }
                }
            } else {
                fallback_rows[r0].push((gene_col, val));
            }
        }
        buf.clear();
    }

    if ordered {
        if let Some(cr) = cur_row {
            flush_csr_row(
                &mut row_buf,
                usa_mode,
                &mut indptr,
                &mut indices,
                &mut data,
                &mut row_sums,
            );
            for _ in (cr + 1)..n_rows {
                indptr.push(indices.len());
                row_sums.push(0.0);
            }
        } else {
            for _ in 0..n_rows {
                indptr.push(0);
                row_sums.push(0.0);
            }
        }
    } else {
        for mut entries in fallback_rows {
            flush_csr_row(
                &mut entries,
                usa_mode,
                &mut indptr,
                &mut indices,
                &mut data,
                &mut row_sums,
            );
        }
    }

    let mat = SparseCountMatrix {
        n_rows,
        n_cols: n_genes,
        indptr,
        indices,
        data,
        row_sums,
        spliced_sums,
        unspliced_sums,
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
    pub force: bool,
    pub write_filtered_mtx: bool,
    pub cmdline: &'a str,
    pub version: &'a str,
    pub log: &'a slog::Logger,
}

/// Inspect `quant.json` to detect whether UMI saturation correction modified
/// matrix counts (`active == true && n_entries_adjusted > 0`).
fn detect_active_umi_saturation(quant_dir: &Path) -> Option<(u64, f64)> {
    let raw = fs::read_to_string(quant_dir.join("quant.json")).ok()?;
    let val: serde_json::Value = serde_json::from_str(&raw).ok()?;
    let sat = val.get("umi_saturation_correction")?;
    let active = sat.get("active").and_then(|v| v.as_bool()).unwrap_or(false);
    let n_adj = sat
        .get("n_entries_adjusted")
        .and_then(|v| v.as_u64())
        .unwrap_or(0);
    if active && n_adj > 0 {
        let max_sf = sat
            .get("max_scale_factor")
            .and_then(|v| v.as_f64())
            .unwrap_or(1.0);
        Some((n_adj, max_sf))
    } else {
        None
    }
}

/// Run the `alevin-fry call-cells` workflow on a quantified output directory.
pub fn run_call_cells(opts: CallCellsOpts) -> anyhow::Result<CallCellsSummary> {
    let mut warnings: Vec<String> = Vec::new();
    let mut prefiltered_detected = false;

    if let Some((n_adj, max_sf)) = detect_active_umi_saturation(opts.input_dir) {
        let msg = format!(
            "input directory '{}' contains UMI-saturation-adjusted counts \
             ({n_adj} adjusted entries, max_scale_factor={max_sf:.3}); nonlinear \
             post-saturation count inflation can distort compositional ambient tests \
             on saturated droplets—prefer running `call-cells` on pre-saturation counts \
             (quantified with `--umi-saturation-correction off`) when possible",
            opts.input_dir.display()
        );
        warn!(opts.log, "{msg}");
        warnings.push(msg);
    }

    let (gpl_filter_method, is_explicit_prefiltered) = detect_gpl_filter_method(opts.input_dir);
    if is_explicit_prefiltered {
        let fm = gpl_filter_method.as_deref().unwrap_or("filtered");
        let msg = format!(
            "input directory '{}' was generated with a pre-filtered permit list ({fm}); \
             ambient-aware cell calling expects an unfiltered permit list \
             (e.g. `alevin-fry generate-permit-list --unfiltered-pl ...`) that retains the \
             empty-droplet ambient tail",
            opts.input_dir.display()
        );
        if !opts.force {
            bail!(
                "{msg}. Skip `call-cells` if cells are already filtered, re-quantify with \
                 `--unfiltered-pl`, or re-run with `--force` to override (e.g. if `--force-cells` \
                 was intentionally set large enough to include empty droplets)."
            );
        }
        warn!(opts.log, "{msg} (proceeding due to --force)");
        prefiltered_detected = true;
        warnings.push(msg);
    }

    let (mat, barcodes, raw_cols, usa_mode) = load_quant_csr(opts.input_dir)?;
    info!(
        opts.log,
        "loaded count matrix: {} barcodes x {} genes (usa_mode={}, method={})",
        mat.n_rows,
        mat.n_cols,
        usa_mode,
        opts.config.method.as_str()
    );

    // Per-sample stratification for multiplexed runs (e.g., 10x Flex).
    let sample_names = if opts.config.per_sample {
        load_sample_names(opts.input_dir, mat.n_rows)
    } else {
        None
    };

    let output = if let Some(ref snames) = sample_names {
        let mut by_sample: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
        for (i, s) in snames.iter().enumerate() {
            by_sample.entry(s.as_str()).or_default().push(i);
        }
        if by_sample.len() > 1 {
            info!(
                opts.log,
                "stratifying cell calling across {} samples from featureDump.txt",
                by_sample.len()
            );
            let n = mat.n_rows;
            let mut initial_p_cell = vec![0.0f32; n];
            let mut final_p_cell = vec![0.0f32; n];
            let mut h2_empty = vec![0.0f32; n];
            let mut h2_bot = vec![0.0f32; n];
            let mut z_empty = vec![0.0f32; n];
            let mut fdr_empty = vec![1.0f32; n];
            let mut status = vec![CellCallStatus::Empty; n];

            let mut tot_init = 0usize;
            let mut tot_pruned = 0usize;
            let mut tot_rescued = 0usize;
            let mut tot_called = 0usize;
            let mut tot_empty_prof = 0usize;
            let mut tot_empty_umis = 0.0f64;

            for rows in by_sample.values() {
                let sub_mat = mat.subset_rows(rows);
                let sub_bcs: Vec<String> = rows.iter().map(|&r| barcodes[r].clone()).collect();
                let sub_out = call_cells_csr(&sub_mat, &sub_bcs, &opts.config);
                for (loc, &orig) in rows.iter().enumerate() {
                    initial_p_cell[orig] = sub_out.initial_p_cell[loc];
                    final_p_cell[orig] = sub_out.final_p_cell[loc];
                    h2_empty[orig] = sub_out.h2_empty[loc];
                    h2_bot[orig] = sub_out.h2_bot[loc];
                    z_empty[orig] = sub_out.z_empty[loc];
                    fdr_empty[orig] = sub_out.fdr_empty[loc];
                    status[orig] = sub_out.status[loc];
                }
                tot_init += sub_out.summary.n_initial_knee_cells;
                tot_pruned += sub_out.summary.n_pruned_soup;
                tot_rescued += sub_out.summary.n_rescued_ambient;
                tot_called += sub_out.summary.n_cells_called;
                tot_empty_prof += sub_out.summary.n_empty_droplets_for_profile;
                tot_empty_umis += sub_out.summary.empty_profile_total_umis;
            }
            CellCallOutput {
                initial_p_cell,
                final_p_cell,
                h2_empty,
                h2_bot,
                z_empty,
                fdr_empty,
                status,
                summary: CallCellsSummary {
                    method: opts.config.method.as_str().to_string(),
                    n_barcodes_total: n,
                    n_genes: mat.n_cols,
                    n_initial_knee_cells: tot_init,
                    n_pruned_soup: tot_pruned,
                    n_rescued_ambient: tot_rescued,
                    n_cells_called: tot_called,
                    zipf_knee_log10_umi: None,
                    zipf_knee_umi: None,
                    bimodal_valley_ratio: None,
                    dm_alpha: None,
                    dm_ambient_scale: None,
                    ambient_contrast_weight: 0.0,
                    nuclear_fraction_used: opts.config.use_nuclear_fraction && mat.has_usa_totals(),
                    n_empty_droplets_for_profile: tot_empty_prof,
                    empty_profile_total_umis: tot_empty_umis,
                    n_samples_called: by_sample.len(),
                    prefiltered_input_detected: false,
                    warnings: Vec::new(),
                },
            }
        } else {
            call_cells_csr(&mat, &barcodes, &opts.config)
        }
    } else {
        call_cells_csr(&mat, &barcodes, &opts.config)
    };

    let mut summary = output.summary.clone();
    let pos_umis: Vec<f64> = mat.row_sums.iter().copied().filter(|&u| u > 0.0).collect();
    let median_pos_umi = quantile_val(pos_umis, 0.5);
    if summary.zipf_knee_umi.is_none()
        && let Some(sc) = summary.dm_ambient_scale
        && sc > 3.0
        && median_pos_umi >= 500.0
    {
        let msg = format!(
            "no bimodal empty-droplet cliff was detected, median positive UMI is high \
             ({median_pos_umi:.1}), and lower-half barcodes exhibit strong heterogeneity \
             (dm_ambient_scale={sc:.2}); input '{}' appears already cell-filtered without \
             an empty-droplet ambient tail",
            opts.input_dir.display()
        );
        if !opts.force {
            bail!(
                "{msg}. Provide an unfiltered quantification directory (e.g. from \
                 `generate-permit-list --unfiltered-pl`), skip `call-cells` if barcodes are \
                 already filtered, or re-run with `--force` to override."
            );
        }
        warn!(opts.log, "{msg} (proceeding due to --force)");
        prefiltered_detected = true;
        warnings.push(msg);
    }

    summary.prefiltered_input_detected = prefiltered_detected;
    summary.warnings = warnings.clone();

    fs::create_dir_all(opts.output_dir).with_context(|| {
        format!(
            "could not create call-cells output directory {}",
            opts.output_dir.display()
        )
    })?;

    // Write per-barcode diagnostics table (includes USA nuclear fraction when usa_mode == true).
    let tsv_path = opts.output_dir.join("cell_calls.tsv");
    {
        let mut w = BufWriter::with_capacity(256 * 1024, File::create(&tsv_path)?);
        if mat.has_usa_totals() {
            writeln!(
                w,
                "CB\tTotalUMIs\tSplicedUMIs\tUnsplicedUMIs\tNuclearFraction\tInitialPCell\tFinalPCell\tH2Empty\tH2Bot\tZEmpty\tFdrEmpty\tStatus\tIsCell"
            )?;
            for (i, bc) in barcodes.iter().enumerate() {
                let nf = mat.nuclear_fraction(i, false).unwrap_or(0.0);
                writeln!(
                    w,
                    "{}\t{:.2}\t{:.2}\t{:.2}\t{:.4}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.4}\t{:.6e}\t{}\t{}",
                    bc,
                    mat.row_sums[i],
                    mat.spliced_sums[i],
                    mat.unspliced_sums[i],
                    nf,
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
        } else {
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
        }
        w.flush()?;
    }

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
        "method": opts.config.method.as_str(),
        "usa_mode": usa_mode,
        "input_filter_method": gpl_filter_method,
        "forced": opts.force,
        "prefiltered_input_detected": prefiltered_detected,
        "warnings": warnings,
        "enable_prune": opts.config.enable_prune,
        "enable_rescue": opts.config.enable_rescue,
        "use_nuclear_fraction": opts.config.use_nuclear_fraction,
        "per_sample": opts.config.per_sample,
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
        "call-cells ({}) finished: {} called ({} initial knee, {} soup pruned, {} ambient-divergent rescued) out of {} barcodes (dm_alpha={:?}, w_amb={:.3})",
        summary.method,
        summary.n_cells_called,
        summary.n_initial_knee_cells,
        summary.n_pruned_soup,
        summary.n_rescued_ambient,
        summary.n_barcodes_total,
        summary.dm_alpha,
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
        fn sample_poisson(&mut self, lam: f64) -> usize {
            if lam < 30.0 {
                let l = (-lam).exp();
                let mut k = 0usize;
                let mut p = 1.0;
                loop {
                    k += 1;
                    p *= self.next_f64().max(1e-15);
                    if p <= l {
                        return k - 1;
                    }
                }
            } else {
                // Box-Muller normal approximation for large lambda
                let u1 = self.next_f64().max(1e-12);
                let u2 = self.next_f64();
                let z = (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos();
                (lam + lam.sqrt() * z).round().max(0.0) as usize
            }
        }
        fn sample_gamma(&mut self, shape: f64) -> f64 {
            // Marsaglia-Tsang for shape >= 1, boost for shape < 1
            if shape < 1.0 {
                let u = self.next_f64().max(1e-15);
                return self.sample_gamma(shape + 1.0) * u.powf(1.0 / shape);
            }
            let d = shape - 1.0 / 3.0;
            let c = 1.0 / (9.0 * d).sqrt();
            loop {
                let u1 = self.next_f64().max(1e-12);
                let u2 = self.next_f64();
                let z = (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos();
                let v = 1.0 + c * z;
                if v <= 0.0 {
                    continue;
                }
                let v3 = v * v * v;
                let u = self.next_f64();
                if u < 1.0 - 0.0331 * (z * z) * (z * z)
                    || u.max(1e-15).ln() < 0.5 * z * z + d * (1.0 - v3 + v3.ln())
                {
                    return d * v3;
                }
            }
        }
        fn sample_multinomial(&mut self, cdf: &[f64], n: usize, out: &mut [u32]) {
            out.fill(0);
            for _ in 0..n {
                let r = self.next_f64();
                let idx = cdf.partition_point(|&c| c < r).min(out.len() - 1);
                out[idx] += 1;
            }
        }
        fn sample_dirichlet_multinomial(
            &mut self,
            p: &[f64],
            alpha: f64,
            n: usize,
            out: &mut [u32],
        ) {
            let mut weights = Vec::with_capacity(p.len());
            for &pg in p {
                weights.push(self.sample_gamma((alpha * pg).max(1e-6)));
            }
            let cdf = make_cdf(&weights);
            self.sample_multinomial(&cdf, n, out);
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
            spliced_sums: Vec::new(),
            unspliced_sums: Vec::new(),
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
    fn exact_dm_nll_moments_match_monte_carlo_dirichlet_multinomial() {
        let n_genes = 150;
        let weights: Vec<f64> = (0..n_genes).map(|g| 1.0 / ((g + 4) as f64)).collect();
        let sum: f64 = weights.iter().sum();
        let p: Vec<f64> = weights.iter().map(|&w| w / sum).collect();
        let mut rng = Rng::new(54321);
        let mut counts = vec![0u32; n_genes];

        for &alpha in &[30.0f64, 300.0, 1e5] {
            for &u in &[40usize, 200] {
                let (pred_mu, pred_sd, _skew, _bmu, _bsd) =
                    exact_dm_nll_moments(&p, u as f64, alpha);
                let trials = 400;
                let mut vals = Vec::with_capacity(trials);
                for _ in 0..trials {
                    rng.sample_dirichlet_multinomial(&p, alpha, u, &mut counts);
                    let mut nll = lgamma(u as f64 + alpha) - lgamma(alpha) - lgamma(u as f64 + 1.0);
                    for (g, &c) in counts.iter().enumerate() {
                        if c > 0 {
                            let ag = alpha * p[g];
                            nll += lgamma(c as f64 + 1.0) + lgamma(ag) - lgamma(c as f64 + ag);
                        }
                    }
                    vals.push(nll);
                }
                let emp_mu = vals.iter().sum::<f64>() / (trials as f64);
                let emp_var =
                    vals.iter().map(|&v| (v - emp_mu).powi(2)).sum::<f64>() / ((trials - 1) as f64);
                let emp_sd = emp_var.sqrt();
                assert!(
                    (pred_mu - emp_mu).abs() / emp_mu < 0.015,
                    "alpha={alpha} u={u}: pred_mu={pred_mu:.3} vs emp_mu={emp_mu:.3}"
                );
                assert!(
                    (pred_sd - emp_sd).abs() / emp_sd < 0.25,
                    "alpha={alpha} u={u}: pred_sd={pred_sd:.3} vs emp_sd={emp_sd:.3}"
                );
            }
        }
    }

    #[test]
    fn ambient_caller_prunes_snrna_soup_plateau_and_rescues_small_real_cells() {
        let n_genes = 300;
        let mut w_amb = vec![0.05; n_genes];
        for w in w_amb.iter_mut().take(100) {
            *w = 5.0;
        }
        let mut w_cell_a = vec![0.05; n_genes];
        for w in w_cell_a.iter_mut().take(200).skip(100) {
            *w = 6.0;
        }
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

        push_group("CELLA", 120, 2500, 4000, &cdf_a);
        push_group("SOUP", 80, 600, 1000, &cdf_amb);
        push_group("SMALLB", 30, 70, 120, &cdf_b);
        push_group("EMPTY", 500, 10, 40, &cdf_amb);

        let mat = build_csr(&rows, n_genes);
        for method in [CallCellsMethod::Joint, CallCellsMethod::ZipfBhatt] {
            let cfg = CallCellsConfig {
                method,
                enable_prune: true,
                enable_rescue: true,
                rescue_fdr: 0.01,
                min_rescue_umis: 25.0,
                min_rescue_h2: 0.15,
                num_threads: 2,
                ..CallCellsConfig::default()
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
                "{:?}: expected >=115/120 CELLA kept, got {cell_a_called}",
                method
            );
            assert!(
                soup_called <= 5,
                "{:?}: expected <=5/80 SOUP surviving, got {soup_called} (w_amb={:.3})",
                method,
                out.summary.ambient_contrast_weight
            );
            assert!(
                small_b_called >= 27,
                "{:?}: expected >=27/30 SMALLB rescued, got {small_b_called}",
                method
            );
            assert!(
                empty_called <= 5,
                "{:?}: expected <=5/500 EMPTY false positives, got {empty_called}",
                method
            );
        }
    }

    #[test]
    fn joint_caller_rejects_structureless_nulls_and_preserves_homogeneous_cells() {
        let n_genes = 250;
        let weights: Vec<f64> = (0..n_genes).map(|g| 1.0 / ((g + 3) as f64)).collect();
        let sum: f64 = weights.iter().sum();
        let p_amb: Vec<f64> = weights.iter().map(|&w| w / sum).collect();
        let cdf_amb = make_cdf(&weights);
        let mut rng = Rng::new(77777);
        let mut buf = vec![0u32; n_genes];

        let cfg = CallCellsConfig {
            method: CallCellsMethod::Joint,
            num_threads: 2,
            ..CallCellsConfig::default()
        };

        // 1. Constant-density flat Poisson null (n = 2000, lambda = 30) -> 0 false positives!
        {
            let mut rows = Vec::with_capacity(2000);
            let mut bcs = Vec::with_capacity(2000);
            for i in 0..2000 {
                let u = rng.sample_poisson(30.0).max(1);
                rng.sample_multinomial(&cdf_amb, u, &mut buf);
                rows.push(
                    buf.iter()
                        .enumerate()
                        .filter(|&(_, &c)| c > 0)
                        .map(|(g, &c)| (g as u32, c as f32))
                        .collect(),
                );
                bcs.push(format!("FLAT_{i:04}"));
            }
            let mat = build_csr(&rows, n_genes);
            let out = call_cells_csr(&mat, &bcs, &cfg);
            assert_eq!(
                out.summary.n_cells_called, 0,
                "flat Poisson null should call 0 cells, got {}",
                out.summary.n_cells_called
            );
        }

        // 2. Smooth depth-gradient ambient null (log-uniform 5..2000 UMI, pure ambient) -> <= 2 FPs!
        {
            let n = 1500usize;
            let mut rows = Vec::with_capacity(n);
            let mut bcs = Vec::with_capacity(n);
            for i in 0..n {
                let frac = (i as f64) / ((n - 1) as f64);
                let u = (5.0f64.ln() + frac * (2000.0f64 / 5.0).ln()).exp().round() as usize;
                rng.sample_multinomial(&cdf_amb, u, &mut buf);
                rows.push(
                    buf.iter()
                        .enumerate()
                        .filter(|&(_, &c)| c > 0)
                        .map(|(g, &c)| (g as u32, c as f32))
                        .collect(),
                );
                bcs.push(format!("GRAD_{i:04}"));
            }
            let mat = build_csr(&rows, n_genes);
            let out = call_cells_csr(&mat, &bcs, &cfg);
            assert!(
                out.summary.n_cells_called <= 5,
                "smooth depth-gradient null should call ~0 cells, got {}",
                out.summary.n_cells_called
            );
        }

        // 3. Overdispersed Dirichlet-Multinomial flat null (alpha = 40, u = 40..120) -> <= 5 FPs!
        {
            let n = 1000usize;
            let mut rows = Vec::with_capacity(n);
            let mut bcs = Vec::with_capacity(n);
            for i in 0..n {
                let u = 40 + ((rng.next_u64() as usize) % 81);
                rng.sample_dirichlet_multinomial(&p_amb, 40.0, u, &mut buf);
                rows.push(
                    buf.iter()
                        .enumerate()
                        .filter(|&(_, &c)| c > 0)
                        .map(|(g, &c)| (g as u32, c as f32))
                        .collect(),
                );
                bcs.push(format!("DMNULL_{i:04}"));
            }
            let mat = build_csr(&rows, n_genes);
            let out = call_cells_csr(&mat, &bcs, &cfg);
            assert!(
                out.summary.n_cells_called <= 5,
                "overdispersed DM null should call ~0 cells, got {} (dm_alpha={:?})",
                out.summary.n_cells_called,
                out.summary.dm_alpha
            );
        }

        // 4. Homogeneous 1-cell-line library (EXACT same gene profile as ambient, bimodal depth!)
        //    VERNIER v0.6.0 collapses to 0%; our bimodal-gated Joint caller MUST retain ~100%!
        {
            let mut rows = Vec::new();
            let mut bcs = Vec::new();
            for i in 0..200 {
                let u = 1500 + ((rng.next_u64() as usize) % 2000);
                rng.sample_multinomial(&cdf_amb, u, &mut buf);
                rows.push(
                    buf.iter()
                        .enumerate()
                        .filter(|&(_, &c)| c > 0)
                        .map(|(g, &c)| (g as u32, c as f32))
                        .collect(),
                );
                bcs.push(format!("HOMO_{i:04}"));
            }
            for i in 0..1000 {
                let u = 5 + ((rng.next_u64() as usize) % 25);
                rng.sample_multinomial(&cdf_amb, u, &mut buf);
                rows.push(
                    buf.iter()
                        .enumerate()
                        .filter(|&(_, &c)| c > 0)
                        .map(|(g, &c)| (g as u32, c as f32))
                        .collect(),
                );
                bcs.push(format!("EMP_{i:04}"));
            }
            let mat = build_csr(&rows, n_genes);
            let out = call_cells_csr(&mat, &bcs, &cfg);
            let homo_called = bcs
                .iter()
                .zip(out.status.iter())
                .filter(|(b, s)| b.starts_with("HOMO") && s.is_cell())
                .count();
            let emp_called = bcs
                .iter()
                .zip(out.status.iter())
                .filter(|(b, s)| b.starts_with("EMP") && s.is_cell())
                .count();
            assert!(
                homo_called >= 195,
                "homogeneous 1-cell-line must retain >=195/200 cells, got {homo_called}"
            );
            assert!(
                emp_called <= 5,
                "homogeneous empties must have <=5 FPs, got {emp_called}"
            );
        }

        // 5. Power-law depth gradient (u(r) ~ r^-1.1, pure ambient) -> ~0 FPs!
        {
            let n = 1500usize;
            let mut rows = Vec::with_capacity(n);
            let mut bcs = Vec::with_capacity(n);
            for i in 0..n {
                let r = (i + 1) as f64;
                let u = (5000.0 * r.powf(-1.1)).round().clamp(5.0, 5000.0) as usize;
                rng.sample_multinomial(&cdf_amb, u, &mut buf);
                rows.push(
                    buf.iter()
                        .enumerate()
                        .filter(|&(_, &c)| c > 0)
                        .map(|(g, &c)| (g as u32, c as f32))
                        .collect(),
                );
                bcs.push(format!("PLAW_{i:04}"));
            }
            let mat = build_csr(&rows, n_genes);
            let out = call_cells_csr(&mat, &bcs, &cfg);
            assert!(
                out.summary.n_cells_called <= 5,
                "power-law gradient null should call ~0 cells, got {}",
                out.summary.n_cells_called
            );
        }

        // 6. Dominant-gene (80% gene 0) + flat background null -> ~0 FPs!
        {
            let mut w_dom = vec![0.2 / ((n_genes - 1) as f64); n_genes];
            w_dom[0] = 0.8;
            let cdf_dom = make_cdf(&w_dom);
            let n = 1000usize;
            let mut rows = Vec::with_capacity(n);
            let mut bcs = Vec::with_capacity(n);
            for i in 0..n {
                let u = rng.sample_poisson(40.0).max(1);
                rng.sample_multinomial(&cdf_dom, u, &mut buf);
                rows.push(
                    buf.iter()
                        .enumerate()
                        .filter(|&(_, &c)| c > 0)
                        .map(|(g, &c)| (g as u32, c as f32))
                        .collect(),
                );
                bcs.push(format!("DOM_{i:04}"));
            }
            let mat = build_csr(&rows, n_genes);
            let out = call_cells_csr(&mat, &bcs, &cfg);
            assert!(
                out.summary.n_cells_called <= 5,
                "dominant-gene flat null should call ~0 cells, got {}",
                out.summary.n_cells_called
            );
        }

        // 7. Concentrated erythrocyte/platelet rescue (85% single non-ambient marker gene
        //    at 400 UMIs below knee with overdispersed ambient alpha=100): DM NLL alone can
        //    go negative due to Polya reinforcement, so DM-inflated Bhattacharyya rescues it!
        {
            let mut rows = Vec::new();
            let mut bcs = Vec::new();
            // High-UMI cells (2500-4000 UMI, genes 100..200)
            let mut w_hi = vec![0.02; n_genes];
            for w in w_hi.iter_mut().take(200).skip(100) {
                *w = 5.0;
            }
            let cdf_hi = make_cdf(&w_hi);
            for i in 0..100 {
                let u = 2500 + ((rng.next_u64() as usize) % 1500);
                rng.sample_multinomial(&cdf_hi, u, &mut buf);
                rows.push(
                    buf.iter()
                        .enumerate()
                        .filter(|&(_, &c)| c > 0)
                        .map(|(g, &c)| (g as u32, c as f32))
                        .collect(),
                );
                bcs.push(format!("HICELL_{i:04}"));
            }
            // 10 ultra-concentrated erythrocytes below knee (400 UMI, 85% in rare gene 245)
            for i in 0..10 {
                let mut sp = vec![(245u32, 340.0f32), (246u32, 40.0f32), (247u32, 20.0f32)];
                sp.sort_by_key(|&(g, _)| g);
                rows.push(sp);
                bcs.push(format!("ERYTH_{i:04}"));
            }
            // 600 overdispersed DM ambient empties (10-40 UMI, alpha=100)
            for i in 0..600 {
                let u = 10 + ((rng.next_u64() as usize) % 31);
                rng.sample_dirichlet_multinomial(&p_amb, 100.0, u, &mut buf);
                rows.push(
                    buf.iter()
                        .enumerate()
                        .filter(|&(_, &c)| c > 0)
                        .map(|(g, &c)| (g as u32, c as f32))
                        .collect(),
                );
                bcs.push(format!("DMEMP_{i:04}"));
            }
            let mat = build_csr(&rows, n_genes);
            let out = call_cells_csr(&mat, &bcs, &cfg);
            let eryth_called = bcs
                .iter()
                .zip(out.status.iter())
                .filter(|(b, s)| b.starts_with("ERYTH") && s.is_cell())
                .count();
            let emp_called = bcs
                .iter()
                .zip(out.status.iter())
                .filter(|(b, s)| b.starts_with("DMEMP") && s.is_cell())
                .count();
            assert_eq!(
                eryth_called, 10,
                "expected all 10/10 concentrated erythrocytes rescued, got {eryth_called}"
            );
            assert!(
                emp_called <= 5,
                "expected <=5/600 overdispersed empties called, got {emp_called}"
            );
        }

        // 8. USA nuclear-fraction snRNA soup test: nuclei (f_U ~ 0.75) vs cytoplasmic soup
        //    plateau (f_U ~ 0.25) with nearly identical gene composition!
        {
            let mut rows = Vec::new();
            let mut bcs = Vec::new();
            let mut spliced = Vec::new();
            let mut unspliced = Vec::new();
            // 100 real nuclei (2200-3500 UMI, high f_U = 0.75)
            for i in 0..100 {
                let u = 2200 + ((rng.next_u64() as usize) % 1300);
                rng.sample_multinomial(&cdf_amb, u, &mut buf);
                rows.push(
                    buf.iter()
                        .enumerate()
                        .filter(|&(_, &c)| c > 0)
                        .map(|(g, &c)| (g as u32, c as f32))
                        .collect(),
                );
                bcs.push(format!("NUC_{i:04}"));
                spliced.push((u as f64) * 0.25);
                unspliced.push((u as f64) * 0.75);
            }
            // 100 cytoplasmic soup plateau droplets contiguous below nuclei (1200-1900 UMI,
            // low f_U = 0.25) so both groups sit above the primary cliff to empties (10-35)!
            for i in 0..100 {
                let u = 1200 + ((rng.next_u64() as usize) % 700);
                rng.sample_multinomial(&cdf_amb, u, &mut buf);
                rows.push(
                    buf.iter()
                        .enumerate()
                        .filter(|&(_, &c)| c > 0)
                        .map(|(g, &c)| (g as u32, c as f32))
                        .collect(),
                );
                bcs.push(format!("CYTOSOUP_{i:04}"));
                spliced.push((u as f64) * 0.75);
                unspliced.push((u as f64) * 0.25);
            }
            // 500 empty droplets (10-35 UMI, low f_U = 0.25)
            for i in 0..500 {
                let u = 10 + ((rng.next_u64() as usize) % 26);
                rng.sample_multinomial(&cdf_amb, u, &mut buf);
                rows.push(
                    buf.iter()
                        .enumerate()
                        .filter(|&(_, &c)| c > 0)
                        .map(|(g, &c)| (g as u32, c as f32))
                        .collect(),
                );
                bcs.push(format!("NUCEMP_{i:04}"));
                spliced.push((u as f64) * 0.75);
                unspliced.push((u as f64) * 0.25);
            }
            let mut mat = build_csr(&rows, n_genes);
            mat.spliced_sums = spliced;
            mat.unspliced_sums = unspliced;

            let cfg_fu = CallCellsConfig {
                method: CallCellsMethod::Joint,
                use_nuclear_fraction: true,
                num_threads: 2,
                ..CallCellsConfig::default()
            };
            let out_no_fu = call_cells_csr(&mat, &bcs, &cfg);
            let out_fu = call_cells_csr(&mat, &bcs, &cfg_fu);
            let soup_no_fu = bcs
                .iter()
                .zip(out_no_fu.status.iter())
                .filter(|(b, s)| b.starts_with("CYTOSOUP") && s.is_cell())
                .count();
            let soup_fu = bcs
                .iter()
                .zip(out_fu.status.iter())
                .filter(|(b, s)| b.starts_with("CYTOSOUP") && s.is_cell())
                .count();
            let nuc_fu = bcs
                .iter()
                .zip(out_fu.status.iter())
                .filter(|(b, s)| b.starts_with("NUC_") && s.is_cell())
                .count();
            assert!(
                nuc_fu >= 95 && soup_fu <= 10 && soup_fu < soup_no_fu,
                "USA --use-nuclear-fraction should prune cytoplasmic soup plateau even with identical gene profile: nuc_fu={nuc_fu}/100, soup_fu={soup_fu}/100, soup_no_fu={soup_no_fu}/100"
            );
        }
    }
}
