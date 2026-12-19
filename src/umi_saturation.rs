/*
 * Copyright (c) 2020-2026 COMBINE-lab.
 *
 * This file is part of alevin-fry
 * (see https://www.github.com/COMBINE-lab/alevin-fry).
 *
 * License: 3-clause BSD, see https://opensource.org/licenses/BSD-3-Clause
 */

//! Short-UMI anisotropic cavity saturation inversion.
//!
//! When a sequencing chemistry uses a short UMI (e.g. 4–8 bp) or exhibits strong
//! per-position base composition bias, highly expressed genes suffer two coupled
//! sources of downward count compression:
//!
//! 1. **Exact birthday collisions** — multiple distinct molecules draw the same
//!    UMI sequence.
//! 2. **Hamming-1 over-collapse** — during error correction (`--umi-edit-dist 1`
//!    in `cr-like` or default `parsimony`), independent true molecules that
//!    happen to lie at Hamming distance 1 are erroneously merged into one.
//!
//! Following the top-down acyclic cavity formulation introduced by VERNIER, we
//! calibrate per-position deduplicated UMI base frequencies (yielding the
//! anisotropic effective space $M_{\text{eff}} = \prod_j (1 / p_{2,j})$ and
//! effective Hamming-1 degree $k_{\text{nb}} = \sum_j (1 - p_{2,j}) / p_{2,j}$)
//! and the empirical single-molecule PCR read-count PMF $P_C$ from a lightweight
//! streaming pre-scan of the collated RAD file, compute the forward expectation
//! curve $E[U(\lambda)]$ via Panjer recursion + model-matched cavity survival,
//! and invert observed UMI counts per cell via a monotone 256-point lookup table.

use anyhow::Context;
use libradicl::chunk::Chunk;
use libradicl::codec::{ChunkCodec, decompress_payload};
use libradicl::header::RadPrelude;
use libradicl::record::{
    CollatableMappedRecord, ConvertiblePrimitiveInteger, MappedRecord, RecordContext,
    UmiTaggedRecord,
};
use serde::Serialize;
use std::fmt;
use std::fs::File;
use std::io::{BufReader, Read};
use std::path::Path;
use std::str::FromStr;

/// Maximum single-molecule PCR read count tracked in the empirical histogram.
pub const CALIB_MAX_PCR_COUNT: usize = 64;
/// Maximum UMI length supported by the 2-bit `u64` packing.
pub const MAX_UMI_LEN: usize = 32;
/// Default number of cells sampled in the fast calibration pre-scan.
pub const CALIB_MAX_CELLS: usize = 256;
/// Stop the calibration pre-scan early once this many deduplicated `(gene, UMI)`
/// molecules have been accumulated.
pub const CALIB_TARGET_MOLECULES: u64 = 50_000;
/// Maximum UMI length at which `Auto` mode automatically engages correction even
/// if the sampled cells do not contain ultra-high-count genes.
pub const AUTO_SHORT_UMI_LEN: usize = 8;
/// Collision-pressure threshold (`max_gene_u * factor / m_eff`) above which
/// `Auto` mode engages on longer UMIs (`ulen > 8`), corresponding to >= 1%
/// expected saturation bias on the highest-expressed gene.
pub const AUTO_PRESSURE_THRESH: f64 = 1e-2;

/// User-facing mode for UMI saturation correction during `alevin-fry quant`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum UmiSaturationMode {
    /// Disabled (default; preserves exact historical output).
    #[default]
    Off,
    /// Automatically engage when `umi_len <= 8` or calibration detects
    /// non-trivial collision pressure (`max_u * k_nb / m_eff > 1e-3`).
    Auto,
    /// Always calibrate and invert whenever `ulen` is available.
    On,
}

impl fmt::Display for UmiSaturationMode {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Off => f.write_str("off"),
            Self::Auto => f.write_str("auto"),
            Self::On => f.write_str("on"),
        }
    }
}

impl FromStr for UmiSaturationMode {
    type Err = &'static str;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.to_ascii_lowercase().as_str() {
            "off" => Ok(Self::Off),
            "auto" => Ok(Self::Auto),
            "on" => Ok(Self::On),
            _ => Err("expected one of: off, auto, on"),
        }
    }
}

/// Forward UMI collapse model matched to the active `alevin-fry` resolution
/// strategy.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum UmiCollapseModel {
    /// Exact UMI deduplication only (`cr-like`/`cr-like-em` with
    /// `--umi-edit-dist 0`, `parsimony*` with `--umi-edit-dist 0`, `trivial`).
    ExactOnly,
    /// Cell Ranger 1-hop Hamming-1 collapse (`cr-like`/`cr-like-em` with
    /// `--umi-edit-dist 1`), where a UMI redirects to its highest `(count, umi)`
    /// Hamming-1 neighbor.
    CellRangerEdit1,
    /// Parsimony PUG Hamming-1 collapse (`parsimony*` with default
    /// `--umi-edit-dist 1`), where edges are directed for `>= 2x` count ratio
    /// and bidirected otherwise, and connected components are covered by
    /// arborescences.
    ParsimonyEdit1,
    /// Strict directional star-collapse (`r(c) = max(2, 2c - 1)`), matching
    /// VERNIER / UMI-tools directional collapse.
    Directional2x,
}

/// Empirical UMI composition and single-molecule PCR amplification statistics
/// collected during the calibration pre-scan.
#[derive(Debug, Clone)]
pub struct UmiCalibStats {
    pub umi_len: usize,
    pub pos_cnt: [[u64; 4]; MAX_UMI_LEN],
    pub pos_tot: [u64; MAX_UMI_LEN],
    /// Single-molecule PCR read-count histogram collected from unsaturated genes
    /// (`u_gene < 0.05 * 4^L`), avoiding bias from already-collided UMI slots.
    pub pcr_unsat: [u64; CALIB_MAX_PCR_COUNT + 1],
    /// Fallback PCR read-count histogram across all observed `(gene, UMI)` pairs.
    pub pcr_all: [u64; CALIB_MAX_PCR_COUNT + 1],
    /// Largest single-gene distinct UMI count observed during calibration.
    pub max_gene_u: usize,
    /// Number of cells scanned during calibration.
    pub cells_sampled: usize,
    /// Number of deduplicated `(gene, UMI)` molecules scanned during calibration.
    pub molecules_sampled: u64,
}

impl UmiCalibStats {
    pub fn new(umi_len: usize) -> Self {
        Self {
            umi_len: umi_len.min(MAX_UMI_LEN),
            pos_cnt: [[0; 4]; MAX_UMI_LEN],
            pos_tot: [0; MAX_UMI_LEN],
            pcr_unsat: [0; CALIB_MAX_PCR_COUNT + 1],
            pcr_all: [0; CALIB_MAX_PCR_COUNT + 1],
            max_gene_u: 0,
            cells_sampled: 0,
            molecules_sampled: 0,
        }
    }

    /// Record a single deduplicated `(gene, UMI)` molecule with `read_count`
    /// supporting reads, where `gene_is_unsat` indicates the parent gene's
    /// distinct UMI count is well below saturation.
    #[inline]
    pub fn observe_molecule(&mut self, umi: u64, read_count: u32, gene_is_unsat: bool) {
        for j in 0..self.umi_len {
            let base = ((umi >> (2 * j)) & 0x3) as usize;
            self.pos_cnt[j][base] += 1;
            self.pos_tot[j] += 1;
        }
        let c = (read_count as usize).clamp(1, CALIB_MAX_PCR_COUNT);
        self.pcr_all[c] += 1;
        if gene_is_unsat {
            self.pcr_unsat[c] += 1;
        }
        self.molecules_sampled += 1;
    }

    /// Compute per-position base probabilities `(p_A, p_C, p_G, p_T)`, effective
    /// anisotropic UMI space `M_eff = prod_j (1 / p_{2,j})`, and effective
    /// Hamming-1 collision degree `k_nb = sum_j (1 - p_{2,j}) / p_{2,j}`.
    ///
    /// Falls back to uniform base frequencies `(4^L, 3L)` if fewer than 20
    /// molecules were observed at any position.
    pub fn anisotropic_params(&self) -> (f64, f64, Vec<[f64; 4]>) {
        let l = self.umi_len.max(1);
        let uniform_m = 4.0f64.powi(l as i32);
        let uniform_k = 3.0 * (l as f64);
        let mut probs = vec![[0.25f64; 4]; l];

        let mut pm = 1.0f64;
        let mut pknb = 0.0f64;
        for (j, slot) in probs.iter_mut().enumerate().take(l) {
            if self.pos_tot[j] < 20 {
                return (uniform_m, uniform_k, vec![[0.25f64; 4]; l]);
            }
            let inv_t = 1.0 / (self.pos_tot[j] as f64);
            let mut p2 = 0.0f64;
            for (b, slot_b) in slot.iter_mut().enumerate() {
                let pb = (self.pos_cnt[j][b] as f64) * inv_t;
                *slot_b = pb;
                p2 += pb * pb;
            }
            if !p2.is_finite() || p2 <= 0.0 {
                return (uniform_m, uniform_k, vec![[0.25f64; 4]; l]);
            }
            pm *= 1.0 / p2;
            pknb += (1.0 - p2) / p2;
        }
        if pm.is_finite() && pm > 1.0 && pknb.is_finite() && pknb >= 0.0 {
            (pm, pknb, probs)
        } else {
            (uniform_m, uniform_k, vec![[0.25f64; 4]; l])
        }
    }

    /// Return the active single-molecule PCR read-count histogram, preferring
    /// unsaturated genes when at least 50 unsaturated molecules were observed.
    pub fn active_pcr_hist(&self) -> &[u64; CALIB_MAX_PCR_COUNT + 1] {
        let n_unsat: u64 = self.pcr_unsat[1..].iter().sum();
        if n_unsat >= 50 {
            &self.pcr_unsat
        } else {
            &self.pcr_all
        }
    }
}

/// Fitted monotone cavity saturation inverter.
#[derive(Debug, Clone)]
pub struct CavityInverter {
    pub model: UmiCollapseModel,
    pub umi_len: usize,
    pub m_eff: f64,
    pub k_nb: f64,
    pub u_peak: f64,
    pub n_peak: f64,
    u_tab: Vec<f64>,
    n_tab: Vec<f64>,
}

/// Metadata summary serialized into `quant.json`.
#[derive(Debug, Clone, Serialize)]
pub struct UmiSaturationSummary {
    pub mode: UmiSaturationMode,
    pub active: bool,
    pub model: Option<UmiCollapseModel>,
    pub umi_len: usize,
    pub cells_sampled: usize,
    pub molecules_sampled: u64,
    pub m_eff: Option<f64>,
    pub k_nb: Option<f64>,
    pub u_peak: Option<f64>,
    pub n_peak: Option<f64>,
    pub n_entries_adjusted: u64,
    pub max_scale_factor: f64,
    pub n_oversaturated_entries: u64,
}

/// 4-point Gauss-Legendre quadrature nodes and weights on `[0, 1]`.
const GL4_NODES: [f64; 4] = [
    0.06943184420297371,
    0.33000947820757187,
    0.6699905217924281,
    0.9305681557970262,
];
const GL4_WEIGHTS: [f64; 4] = [
    0.17392742256872693,
    0.3260725774312731,
    0.3260725774312731,
    0.17392742256872693,
];

/// Compressed word-probability bin `(weight, p_word, p_neighbor_avg)` where
/// `weight` is the number of UMI sequences in the bin, `p_word` is their mean
/// per-molecule probability $p(w) = \prod_j p_{j,w_j}$, and `p_neighbor_avg` is
/// the mean per-neighbor probability $\frac{1}{3L}\sum_{w' \in \mathcal{N}_1(w)} p(w')$.
#[derive(Debug, Clone, Copy)]
struct WordProbBin {
    weight: f64,
    p_word: f64,
    p_nb_avg: f64,
}

/// Compute the compressed distribution of UMI word probabilities and mean
/// Hamming-1 neighbor probabilities across all $4^L$ words via log-binned
/// convolution. Exact (collapses to 1 bin) for uniform bases and accurate to
/// `< 1e-3` across arbitrary per-position GC/AT bias in microseconds.
fn word_prob_distribution(pos_probs: &[[f64; 4]], max_bins: usize) -> Vec<WordProbBin> {
    let deg_geom = (3.0 * (pos_probs.len().max(1) as f64)).max(1.0);
    // Track (weight, p_word, m_sum) where m_sum = sum_j (1 - p_{j,w_j}) / p_{j,w_j}.
    let mut dist: Vec<(f64, f64, f64)> = vec![(1.0, 1.0, 0.0)];
    let mut next: Vec<(f64, f64, f64)> = Vec::with_capacity(max_bins * 4);

    for probs in pos_probs {
        next.clear();
        for &(w, p, m) in &dist {
            for &pb in probs {
                if pb > 0.0 {
                    next.push((w, p * pb, m + (1.0 - pb) / pb));
                }
            }
        }
        next.sort_unstable_by(|a, b| a.1.total_cmp(&b.1));

        // Merge identical probabilities (within relative 1e-12), keeping uniform
        // and symmetric distributions exact in minimal bins.
        dist.clear();
        for &(w, p, m) in &next {
            if let Some(last) = dist.last_mut()
                && (p - last.1).abs() <= 1e-12 * last.1.max(1e-300)
                && (m - last.2).abs() <= 1e-12 * last.2.max(1.0)
            {
                let new_w = last.0 + w;
                last.1 = (last.0 * last.1 + w * p) / new_w;
                last.2 = (last.0 * last.2 + w * m) / new_w;
                last.0 = new_w;
                continue;
            }
            dist.push((w, p, m));
        }

        // If still more than max_bins, re-bin uniformly in log(p).
        if dist.len() > max_bins {
            let log_lo = dist.first().unwrap().1.max(1e-300).ln();
            let log_hi = dist.last().unwrap().1.max(1e-300).ln();
            let span = (log_hi - log_lo).max(1e-12);
            let mut bin_w = vec![0.0f64; max_bins];
            let mut bin_wp = vec![0.0f64; max_bins];
            let mut bin_wpm = vec![0.0f64; max_bins];
            for &(w, p, m) in &dist {
                let frac = (p.max(1e-300).ln() - log_lo) / span;
                let idx = ((frac * ((max_bins - 1) as f64)).round() as usize).min(max_bins - 1);
                bin_w[idx] += w;
                bin_wp[idx] += w * p;
                bin_wpm[idx] += w * p * m;
            }
            dist.clear();
            for i in 0..max_bins {
                if bin_w[i] > 0.0 {
                    let mean_p = bin_wp[i] / bin_w[i];
                    let mean_m = if bin_wp[i] > 0.0 {
                        bin_wpm[i] / bin_wp[i]
                    } else {
                        deg_geom
                    };
                    dist.push((bin_w[i], mean_p, mean_m));
                }
            }
        }
    }

    dist.into_iter()
        .map(|(weight, p_word, m_sum)| WordProbBin {
            weight,
            p_word,
            p_nb_avg: p_word * m_sum / deg_geom,
        })
        .collect()
}

impl CavityInverter {
    /// Fit a saturation inverter from calibration statistics for the requested
    /// collapse model. Returns `None` if calibration lacks enough signal or the
    /// UMI space is degenerate (`m_eff <= 16.0`).
    pub fn fit(stats: &UmiCalibStats, model: UmiCollapseModel) -> Option<Self> {
        let umi_len = stats.umi_len;
        if umi_len == 0 {
            return None;
        }
        let (m_eff, k_nb, pos_probs) = stats.anisotropic_params();
        if m_eff <= 16.0 {
            return None;
        }

        match model {
            UmiCollapseModel::ExactOnly => Self::fit_exact_only(umi_len, m_eff, k_nb, &pos_probs),
            UmiCollapseModel::CellRangerEdit1
            | UmiCollapseModel::ParsimonyEdit1
            | UmiCollapseModel::Directional2x => {
                let hist = stats.active_pcr_hist();
                Self::fit_cavity(model, umi_len, m_eff, k_nb, &pos_probs, hist)
            }
        }
    }

    /// Exact anisotropic birthday-collision model for `ExactOnly` deduplication
    /// (`E[U(n)] = sum_w (1 - exp(-n * p(w)))`).
    fn fit_exact_only(
        umi_len: usize,
        m_eff: f64,
        k_nb: f64,
        pos_probs: &[[f64; 4]],
    ) -> Option<Self> {
        let word_dist = word_prob_distribution(pos_probs, 128);
        let m_active: f64 = word_dist.iter().map(|b| b.weight).sum();
        if m_active <= 16.0 {
            return None;
        }
        let eval_eu = |n: f64| -> f64 {
            if n <= 0.0 {
                return 0.0;
            }
            let mut acc = 0.0f64;
            for b in &word_dist {
                // -(-n*p).exp_m1() is accurate for arbitrarily small n*p.
                acc += b.weight * (-((-n * b.p_word).exp_m1()));
            }
            acc
        };

        // Upper ceiling at 99% of active UMI space (or n = 8 * m_active), where
        // exact inversion starts becoming ill-conditioned.
        let target_u = 0.99 * m_active;
        let mut n_hi = m_eff.max(16.0);
        while eval_eu(n_hi) < target_u && n_hi < 64.0 * m_active {
            n_hi *= 2.0;
        }
        let u_peak = eval_eu(n_hi);
        let n_peak = n_hi;
        if u_peak <= 0.0 {
            return None;
        }

        const N_PTS: usize = 256;
        let mut u_tab = Vec::with_capacity(N_PTS + 2);
        let mut n_tab = Vec::with_capacity(N_PTS + 2);
        u_tab.push(0.0);
        n_tab.push(0.0);

        let n_min = 0.5f64.min(n_peak * 0.5);
        let log_min = n_min.max(1e-12).ln();
        let log_max = n_peak.max(n_min * 1.0001).ln();
        for i in 0..N_PTS {
            let frac = (i as f64) / ((N_PTS - 1) as f64);
            let n = (log_min + frac * (log_max - log_min)).exp();
            let eu = eval_eu(n);
            if eu > *u_tab.last().unwrap() {
                u_tab.push(eu);
                n_tab.push(n);
            }
        }
        if *u_tab.last().unwrap() < u_peak {
            u_tab.push(u_peak);
            n_tab.push(n_peak);
        }
        if u_tab.len() < 2 {
            return None;
        }

        Some(Self {
            model: UmiCollapseModel::ExactOnly,
            umi_len,
            m_eff,
            k_nb,
            u_peak,
            n_peak,
            u_tab,
            n_tab,
        })
    }

    /// Panjer compound-Poisson + heterogeneous anisotropic cavity model for
    /// Hamming-1 collapse strategies (`CellRangerEdit1`, `ParsimonyEdit1`,
    /// `Directional2x`).
    fn fit_cavity(
        model: UmiCollapseModel,
        umi_len: usize,
        m_eff: f64,
        k_nb: f64,
        pos_probs: &[[f64; 4]],
        pcr_hist: &[u64; CALIB_MAX_PCR_COUNT + 1],
    ) -> Option<Self> {
        let mut tot_h: u64 = 0;
        let mut k_max: usize = 0;
        for (c, &cnt) in pcr_hist.iter().enumerate().skip(1) {
            tot_h += cnt;
            if cnt > 0 {
                k_max = c;
            }
        }
        if tot_h < 20 || k_max == 0 {
            return None;
        }

        let inv_th = 1.0 / (tot_h as f64);
        // Compact nonzero (j, j * P_C(j)) pairs for fast inner Panjer convolution.
        let mut nonzero_pc: Vec<(usize, f64)> = Vec::with_capacity(k_max);
        for (c, &cnt) in pcr_hist.iter().enumerate().take(k_max + 1).skip(1) {
            if cnt > 0 {
                nonzero_pc.push((c, (c as f64) * (cnt as f64) * inv_th));
            }
        }

        // Exact heterogeneous word-probability bins (collapses to 1 bin for
        // uniform bases, <= 8 bins for biased UMIs).
        let word_bins = word_prob_distribution(pos_probs, 8);
        let c_max = (k_max * 8).clamp(64, 512);
        let deg_geom = (3.0 * (umi_len as f64)).max(1.0);
        let deg_m1 = (deg_geom - 1.0).max(0.0);

        let mut p_self = vec![0.0f64; c_max + 1];
        let mut p_nb = vec![0.0f64; c_max + 1];
        let mut s_surv = vec![0.0f64; c_max + 2];
        let mut p_gt = vec![0.0f64; c_max + 2];
        let mut p_lt = vec![0.0f64; c_max + 2];
        let mut p_pref = vec![0.0f64; c_max + 1];

        // Panjer recursion with early stopping once remaining tail mass < 1e-12.
        // Returns `(c_eff, tail_above)` where `out[c_eff+1..=c_max]` are 0.
        let panjer_pmf = |lam: f64, out: &mut [f64]| -> (usize, f64) {
            out[0] = (-lam.min(100.0)).exp();
            let mut csum = out[0];
            let mut c_eff = 0usize;
            for c in 1..=c_max {
                let mut acc = 0.0f64;
                for &(j, j_pj) in &nonzero_pc {
                    if j > c {
                        break;
                    }
                    acc += j_pj * out[c - j];
                }
                let v = (lam / (c as f64)) * acc;
                out[c] = v;
                csum += v;
                c_eff = c;
                if csum >= 1.0 - 1e-12 && c >= k_max {
                    break;
                }
            }
            (c_eff, (1.0 - csum).max(0.0))
        };

        let mut eval_eu = |n_mols: f64| -> f64 {
            if n_mols <= 0.0 {
                return 0.0;
            }
            let mut expected_u = 0.0f64;
            for bin in &word_bins {
                let lam_self = n_mols * bin.p_word;
                if lam_self <= 1e-18 {
                    continue;
                }
                let lam_nb = n_mols * bin.p_nb_avg;
                let (cs_eff, tail_self) = panjer_pmf(lam_self, &mut p_self);
                let same_rate = (lam_nb - lam_self).abs() <= 1e-12 * lam_self.max(1e-18);
                let (cn_eff, tail_nb) = if same_rate {
                    p_nb[..=cs_eff].copy_from_slice(&p_self[..=cs_eff]);
                    (cs_eff, tail_self)
                } else {
                    panjer_pmf(lam_nb, &mut p_nb)
                };
                let c_top = cs_eff.max(cn_eff);
                if cs_eff < c_top {
                    p_self[cs_eff + 1..=c_top].fill(0.0);
                }
                if cn_eff < c_top {
                    p_nb[cn_eff + 1..=c_top].fill(0.0);
                }

                let bin_surv_prob = match model {
                    UmiCollapseModel::Directional2x => {
                        s_surv[c_top + 1] = tail_nb;
                        for c in (1..=c_top).rev() {
                            let r = (2 * c - 1).max(2);
                            let tail = if r <= c_top {
                                s_surv[r]
                            } else {
                                s_surv[c_top + 1]
                            };
                            let q_hit = tail.clamp(0.0, 1.0);
                            let surv = (1.0 - q_hit).powf(deg_geom);
                            s_surv[c] = s_surv[c + 1] + p_nb[c] * surv;
                        }
                        if same_rate {
                            s_surv[1]
                        } else {
                            let mut tot = tail_self;
                            for (c, &ps) in p_self.iter().enumerate().take(cs_eff + 1).skip(1) {
                                if ps <= 1e-18 {
                                    continue;
                                }
                                let r = (2 * c - 1).max(2);
                                let tail = if r <= c_top {
                                    s_surv[r]
                                } else {
                                    s_surv[c_top + 1]
                                };
                                let q_hit = tail.clamp(0.0, 1.0);
                                tot += ps * (1.0 - q_hit).powf(deg_geom);
                            }
                            tot
                        }
                    }
                    UmiCollapseModel::CellRangerEdit1 => {
                        p_gt[c_top + 1] = tail_nb;
                        for c in (1..=c_top).rev() {
                            p_gt[c] = p_gt[c + 1] + p_nb[c];
                        }
                        p_lt[0] = 0.0;
                        p_lt[1] = 0.0;
                        for c in 2..=c_top {
                            p_lt[c] = p_lt[c - 1] + p_nb[c - 1];
                        }

                        let mut total_surv = tail_self;
                        for (c, &ps) in p_self.iter().enumerate().take(cs_eff + 1).skip(1) {
                            if ps <= 1e-18 {
                                continue;
                            }
                            let p_nb_c = p_nb[c];
                            let above = p_gt[c + 1];
                            let below = p_lt[c];
                            let mut surv_c = 0.0f64;
                            for q in 0..4 {
                                let t = GL4_NODES[q];
                                let w = GL4_WEIGHTS[q];
                                let p_higher = (above + (1.0 - t) * p_nb_c).clamp(0.0, 1.0);
                                let q_miss = (1.0 - p_higher).max(0.0);
                                let q_miss_m1 = q_miss.powf(deg_m1);
                                let r_max = q_miss_m1 * q_miss;
                                let p_lower = (below + t * p_nb_c).clamp(0.0, 1.0);
                                let p_in = (p_lower * q_miss_m1).clamp(0.0, 1.0);
                                let s_ct =
                                    r_max + (1.0 - r_max) * (1.0 - (1.0 - p_in).powf(deg_m1));
                                surv_c += w * s_ct;
                            }
                            total_surv += ps * surv_c;
                        }
                        total_surv
                    }
                    UmiCollapseModel::ParsimonyEdit1 => {
                        p_gt[c_top + 1] = tail_nb;
                        for c in (1..=c_top).rev() {
                            p_gt[c] = p_gt[c + 1] + p_nb[c];
                        }
                        p_pref[0] = 0.0;
                        for c in 1..=c_top {
                            p_pref[c] = p_pref[c - 1] + p_nb[c];
                        }

                        let mut total_surv = tail_self;
                        for (c, &ps) in p_self.iter().enumerate().take(cs_eff + 1).skip(1) {
                            if ps <= 1e-18 {
                                continue;
                            }
                            let p_nb_c = p_nb[c];
                            let above = p_gt[c + 1];
                            let min_bidir = (c / 2) + 1;
                            let bidir_strict_below = if min_bidir < c {
                                (p_pref[c - 1] - p_pref[min_bidir - 1]).max(0.0)
                            } else {
                                0.0
                            };
                            let mut surv_c = 0.0f64;
                            for q in 0..4 {
                                let t = GL4_NODES[q];
                                let w = GL4_WEIGHTS[q];
                                let p_above = (above + (1.0 - t) * p_nb_c).clamp(0.0, 1.0);
                                let p_bidir_below =
                                    (bidir_strict_below + t * p_nb_c).clamp(0.0, 1.0);
                                let mut q_ext = p_above;
                                if p_bidir_below > 1e-15 {
                                    for _ in 0..10 {
                                        let q_hit = q_ext.clamp(0.0, 1.0);
                                        let next_q = p_above
                                            + p_bidir_below * (1.0 - (1.0 - q_hit).powf(deg_m1));
                                        let diff = (next_q - q_ext).abs();
                                        q_ext = next_q;
                                        if diff < 1e-10 {
                                            break;
                                        }
                                    }
                                }
                                let surv = (1.0 - q_ext.clamp(0.0, 1.0)).powf(deg_geom);
                                surv_c += w * surv;
                            }
                            total_surv += ps * surv_c;
                        }
                        total_surv
                    }
                    UmiCollapseModel::ExactOnly => unreachable!(),
                };
                expected_u += bin.weight * bin_surv_prob;
            }
            expected_u
        };

        // Golden-section search for the unimodal peak log(lam_peak) in [-10, 2.5].
        let mut lo = -10.0f64;
        let mut hi = 2.5f64;
        const PHI: f64 = 0.6180339887498949;
        let mut x1 = hi - PHI * (hi - lo);
        let mut x2 = lo + PHI * (hi - lo);
        let mut f1 = eval_eu(x1.exp() * m_eff);
        let mut f2 = eval_eu(x2.exp() * m_eff);
        for _ in 0..28 {
            if f1 < f2 {
                lo = x1;
                x1 = x2;
                f1 = f2;
                x2 = lo + PHI * (hi - lo);
                f2 = eval_eu(x2.exp() * m_eff);
            } else {
                hi = x2;
                x2 = x1;
                f2 = f1;
                x1 = hi - PHI * (hi - lo);
                f1 = eval_eu(x1.exp() * m_eff);
            }
        }
        let lam_peak = (0.5 * (lo + hi)).exp();
        let n_peak = lam_peak * m_eff;
        let u_peak = eval_eu(n_peak);
        if !u_peak.is_finite() || u_peak <= 0.0 {
            return None;
        }

        const N_PTS: usize = 128;
        let mut u_tab = Vec::with_capacity(N_PTS + 2);
        let mut n_tab = Vec::with_capacity(N_PTS + 2);
        u_tab.push(0.0);
        n_tab.push(0.0);
        // Geometric grid starting at <= 0.5 molecules (below u = 1) so the
        // correction vanishes smoothly as u -> 0 without linear-interpolation
        // inflation on sparse 10–12 bp UMIs.
        let lam_min = (lam_peak * 0.5).min(0.5 / m_eff);
        let log_min = lam_min.max(1e-18).ln();
        let log_max = lam_peak.max(lam_min * 1.0001).ln();
        for i in 0..N_PTS {
            let frac = (i as f64) / ((N_PTS - 1) as f64);
            let lam = (log_min + frac * (log_max - log_min)).exp();
            let n_mols = lam * m_eff;
            let eu = eval_eu(n_mols);
            if eu > *u_tab.last().unwrap() {
                u_tab.push(eu);
                n_tab.push(n_mols);
            }
        }
        if *u_tab.last().unwrap() < u_peak {
            u_tab.push(u_peak);
            n_tab.push(n_peak);
        }
        if u_tab.len() < 2 {
            return None;
        }

        Some(Self {
            model,
            umi_len,
            m_eff,
            k_nb,
            u_peak,
            n_peak,
            u_tab,
            n_tab,
        })
    }

    /// Invert an observed collapsed UMI count `u` to the estimated pre-collision
    /// molecule count `(u_corr, oversaturated)`.
    #[inline]
    pub fn invert(&self, u: f64) -> (f64, bool) {
        if u <= 0.0 || self.u_tab.len() < 2 {
            return (u, false);
        }
        let u_max = *self.u_tab.last().unwrap();
        if u >= u_max {
            return (*self.n_tab.last().unwrap(), true);
        }
        let hi = self.u_tab.partition_point(|&x| x <= u);
        if hi == 0 {
            return (u, false);
        }
        let lo = hi - 1;
        let du = self.u_tab[hi] - self.u_tab[lo];
        if du <= 1e-18 {
            return (self.n_tab[lo], false);
        }
        let alpha = (u - self.u_tab[lo]) / du;
        (
            self.n_tab[lo] + alpha * (self.n_tab[hi] - self.n_tab[lo]),
            false,
        )
    }

    /// Apply saturation inversion in-place to a single cell's sparse count vector.
    ///
    /// - In non-USA mode (`usa_gene_count = None`), each feature entry is inverted
    ///   directly.
    /// - In USA mode (`usa_gene_count = Some(G)`), `expressed_ind` is strictly
    ///   sorted with spliced entries in `[0, G)`, unspliced in `[G, 2G)`, and
    ///   ambiguous in `[2G, 3G)`. We perform a zero-allocation, zero-hashing
    ///   3-way sorted sweep over the 3 contiguous slices to invert each gene's
    ///   total `S + U + A` and scale `(S, U, A)` proportionally.
    ///
    /// Returns updated `(sum_umi, max_umi, n_oversaturated, n_adjusted, max_scale)`.
    pub fn apply_to_cell_counts(
        &self,
        expressed_ind: &[usize],
        expressed_vec: &mut [f32],
        usa_gene_count: Option<usize>,
    ) -> (f32, f32, u64, u64, f64) {
        let mut n_over = 0u64;
        let mut n_adj = 0u64;
        let mut max_scale = 1.0f64;
        let mut sum_umi = 0.0f32;
        let mut max_umi = 0.0f32;

        if let Some(g_stride) = usa_gene_count {
            let u_start = expressed_ind.partition_point(|&i| i < g_stride);
            let a_start = u_start + expressed_ind[u_start..].partition_point(|&i| i < 2 * g_stride);
            let n = expressed_ind.len();
            let (mut ps, mut pu, mut pa) = (0usize, u_start, a_start);

            while ps < u_start || pu < a_start || pa < n {
                let gs = if ps < u_start {
                    expressed_ind[ps]
                } else {
                    usize::MAX
                };
                let gu = if pu < a_start {
                    expressed_ind[pu] - g_stride
                } else {
                    usize::MAX
                };
                let ga = if pa < n {
                    expressed_ind[pa] - 2 * g_stride
                } else {
                    usize::MAX
                };
                let g = gs.min(gu).min(ga);

                let mut u_tot = 0.0f64;
                if gs == g {
                    u_tot += expressed_vec[ps] as f64;
                }
                if gu == g {
                    u_tot += expressed_vec[pu] as f64;
                }
                if ga == g {
                    u_tot += expressed_vec[pa] as f64;
                }

                let (u_corr, ov) = self.invert(u_tot);
                if ov {
                    n_over += 1;
                }
                let scale = if u_tot > 1e-12 { u_corr / u_tot } else { 1.0 };
                let do_scale = (u_corr - u_tot).abs() >= 1e-3 * u_tot.max(1.0);
                if do_scale {
                    n_adj += 1;
                    if scale > max_scale {
                        max_scale = scale;
                    }
                }

                if gs == g {
                    if do_scale {
                        expressed_vec[ps] = ((expressed_vec[ps] as f64) * scale) as f32;
                    }
                    let v = expressed_vec[ps];
                    sum_umi += v;
                    if v > max_umi {
                        max_umi = v;
                    }
                    ps += 1;
                }
                if gu == g {
                    if do_scale {
                        expressed_vec[pu] = ((expressed_vec[pu] as f64) * scale) as f32;
                    }
                    let v = expressed_vec[pu];
                    sum_umi += v;
                    if v > max_umi {
                        max_umi = v;
                    }
                    pu += 1;
                }
                if ga == g {
                    if do_scale {
                        expressed_vec[pa] = ((expressed_vec[pa] as f64) * scale) as f32;
                    }
                    let v = expressed_vec[pa];
                    sum_umi += v;
                    if v > max_umi {
                        max_umi = v;
                    }
                    pa += 1;
                }
            }
            (sum_umi, max_umi, n_over, n_adj, max_scale)
        } else {
            for val in expressed_vec.iter_mut() {
                let u = *val as f64;
                let (u_corr, ov) = self.invert(u);
                if ov {
                    n_over += 1;
                }
                let do_scale = (u_corr - u).abs() >= 1e-3 * u.max(1.0);
                if do_scale {
                    n_adj += 1;
                    if u > 1e-12 {
                        let scale = u_corr / u;
                        if scale > max_scale {
                            max_scale = scale;
                        }
                    }
                    *val = u_corr as f32;
                }
                sum_umi += *val;
                if *val > max_umi {
                    max_umi = *val;
                }
            }
            (sum_umi, max_umi, n_over, n_adj, max_scale)
        }
    }
}

/// Accumulate calibration statistics from a single cell's read slice.
fn accumulate_cell_calib<R>(
    reads: &[R],
    tid_to_gid: &[u32],
    usa_mode: bool,
    umi_len: usize,
    stats: &mut UmiCalibStats,
    gene_umi_pairs: &mut Vec<(u32, u64)>,
) where
    R: MappedRecord + UmiTaggedRecord,
{
    if reads.is_empty() {
        return;
    }
    gene_umi_pairs.clear();
    for rec in reads {
        let refs = rec.refs();
        if refs.is_empty() {
            continue;
        }
        // Only use gene-unambiguous reads for clean single-gene UMI calibration.
        let mut first_gene: Option<u32> = None;
        let mut unique_gene = true;
        for &tid in refs {
            let raw_g = tid_to_gid[tid as usize];
            let g = if usa_mode { raw_g >> 1 } else { raw_g };
            match first_gene {
                None => first_gene = Some(g),
                Some(prev) if prev == g => {}
                Some(_) => {
                    unique_gene = false;
                    break;
                }
            }
        }
        if unique_gene && let Some(g) = first_gene {
            gene_umi_pairs.push((g, rec.umi()));
        }
    }
    if gene_umi_pairs.is_empty() {
        return;
    }
    gene_umi_pairs.sort_unstable();

    let unsat_thresh = ((0.05 * 4.0f64.powi(umi_len.min(16) as i32)).max(2.0)) as usize;
    let mut i = 0usize;
    let n = gene_umi_pairs.len();
    while i < n {
        let g = gene_umi_pairs[i].0;
        let mut j = i;
        let mut n_distinct_umis = 0usize;
        while j < n && gene_umi_pairs[j].0 == g {
            let u = gene_umi_pairs[j].1;
            n_distinct_umis += 1;
            while j < n && gene_umi_pairs[j].0 == g && gene_umi_pairs[j].1 == u {
                j += 1;
            }
        }
        if n_distinct_umis > stats.max_gene_u {
            stats.max_gene_u = n_distinct_umis;
        }
        let gene_is_unsat = n_distinct_umis <= unsat_thresh;
        let mut k = i;
        while k < j {
            let u = gene_umi_pairs[k].1;
            let start_k = k;
            while k < j && gene_umi_pairs[k].1 == u {
                k += 1;
            }
            let read_count = (k - start_k) as u32;
            stats.observe_molecule(u, read_count, gene_is_unsat);
        }
        i = j;
    }
    stats.cells_sampled += 1;
}

/// Perform a lightweight pre-scan over the first `CALIB_MAX_CELLS` chunks (up to
/// `CALIB_TARGET_MOLECULES` deduplicated molecules) of a collated RAD file to
/// calibrate anisotropic UMI base frequencies and the single-molecule PCR
/// read-count distribution.
pub fn calibrate_from_rad_file<B, R>(
    rad_path: &Path,
    codec: ChunkCodec,
    tid_to_gid: &[u32],
    usa_mode: bool,
    umi_len: usize,
) -> anyhow::Result<UmiCalibStats>
where
    B: ConvertiblePrimitiveInteger,
    u64: From<B>,
    R: MappedRecord + CollatableMappedRecord<B> + UmiTaggedRecord,
    <R as MappedRecord>::ParsingContext: RecordContext,
{
    let file = File::open(rad_path).with_context(|| {
        format!(
            "could not open {} for UMI saturation calibration",
            rad_path.display()
        )
    })?;
    let mut reader = BufReader::new(file);
    let prelude = RadPrelude::from_bytes(&mut reader)
        .context("could not read RAD prelude during UMI saturation calibration")?;
    let _file_tags = prelude
        .file_tags
        .parse_tags_from_bytes(&mut reader)
        .context("could not read file tags during UMI saturation calibration")?;
    let record_context = prelude
        .get_record_context_prefer_roles::<<R as MappedRecord>::ParsingContext>()
        .map_err(|e| anyhow::anyhow!("could not get record context for calibration: {e}"))?;

    let mut stats = UmiCalibStats::new(umi_len);
    let mut gene_umi_pairs: Vec<(u32, u64)> = Vec::new();
    let max_chunks = (prelude.hdr.num_chunks as usize).min(CALIB_MAX_CELLS);
    let mut hdr_buf = [0u8; 8];
    let mut payload_buf: Vec<u8> = Vec::new();
    let mut chunk_buf: Vec<u8> = Vec::new();

    for _ in 0..max_chunks {
        if stats.molecules_sampled >= CALIB_TARGET_MOLECULES {
            break;
        }
        if let Err(e) = reader.read_exact(&mut hdr_buf) {
            if e.kind() == std::io::ErrorKind::UnexpectedEof {
                break;
            }
            return Err(e.into());
        }
        let disk_nbytes =
            u32::from_le_bytes([hdr_buf[0], hdr_buf[1], hdr_buf[2], hdr_buf[3]]) as usize;
        if disk_nbytes < 8 {
            break;
        }
        let payload_len = disk_nbytes - 8;
        payload_buf.resize(payload_len, 0);
        reader.read_exact(&mut payload_buf)?;

        let chunk = if codec == ChunkCodec::None {
            chunk_buf.clear();
            chunk_buf.extend_from_slice(&hdr_buf);
            chunk_buf.extend_from_slice(&payload_buf);
            Chunk::<R>::from_bytes(&mut chunk_buf.as_slice(), &record_context)
        } else {
            let decompressed = decompress_payload(codec, &payload_buf)
                .context("failed decompressing chunk during UMI saturation calibration")?;
            let nb = (decompressed.len() + 8) as u32;
            chunk_buf.clear();
            chunk_buf.extend_from_slice(&nb.to_le_bytes());
            chunk_buf.extend_from_slice(&hdr_buf[4..8]);
            chunk_buf.extend_from_slice(&decompressed);
            Chunk::<R>::from_bytes(&mut chunk_buf.as_slice(), &record_context)
        };

        accumulate_cell_calib(
            &chunk.reads,
            tid_to_gid,
            usa_mode,
            umi_len,
            &mut stats,
            &mut gene_umi_pairs,
        );
    }

    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eq_class::{EqMap, EqMapType};
    use crate::pugutils;
    use crate::utils::{BasicEqClassPayload, EqClassPayload};
    use libradicl::chunk::Chunk;
    use libradicl::record::AlevinFryReadRecord;
    use std::collections::HashMap;

    /// Simple deterministic SplitMix64 PRNG for reproducible Monte Carlo tests.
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
        /// Sample a geometric PCR read count `>= 1` with mean `mean_reads`.
        fn sample_pcr(&mut self, mean_reads: f64) -> u32 {
            let p = (1.0 / mean_reads).clamp(0.05, 1.0);
            let u = self.next_f64().max(1e-15);
            let k = (u.ln() / (1.0 - p).max(1e-15).ln()).floor() as u32 + 1;
            k.min(CALIB_MAX_PCR_COUNT as u32)
        }
        /// Sample an L-bp UMI from per-position base probabilities.
        fn sample_umi(&mut self, pos_probs: &[[f64; 4]]) -> u64 {
            let mut umi = 0u64;
            for (j, probs) in pos_probs.iter().enumerate() {
                let r = self.next_f64();
                let mut acc = 0.0;
                let mut base = 3u64;
                for (b, &pb) in probs.iter().enumerate() {
                    acc += pb;
                    if r < acc {
                        base = b as u64;
                        break;
                    }
                }
                umi |= base << (2 * j);
            }
            umi
        }
    }

    fn build_calib(rng: &mut Rng, pos_probs: &[[f64; 4]], mean_reads: f64) -> UmiCalibStats {
        let mut stats = UmiCalibStats::new(pos_probs.len());
        for _ in 0..20_000 {
            let umi = rng.sample_umi(pos_probs);
            let rc = rng.sample_pcr(mean_reads);
            stats.observe_molecule(umi, rc, true);
        }
        stats
    }

    fn simulate_directional_2x(umi_counts: &[(u64, u32)], umi_len: usize) -> usize {
        let mut map: HashMap<u64, u32> = HashMap::with_capacity(umi_counts.len());
        for &(u, c) in umi_counts {
            *map.entry(u).or_insert(0) += c;
        }
        let mut items: Vec<(u64, u32)> = map.into_iter().collect();
        items.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| b.0.cmp(&a.0)));
        let mut survivors: HashMap<u64, u32> = HashMap::new();
        for (u, c) in items {
            let thresh = (2 * c - 1).max(2);
            let mut collapsed = false;
            'outer: for pos in 0..umi_len {
                for x in 1u64..=3 {
                    let nb = u ^ (x << (2 * pos));
                    if let Some(&sc) = survivors.get(&nb)
                        && sc >= thresh
                    {
                        collapsed = true;
                        break 'outer;
                    }
                }
            }
            if !collapsed {
                survivors.insert(u, c);
            }
        }
        survivors.len()
    }

    fn simulate_cr_edit1(umi_counts: &[(u64, u32)], umi_len: usize) -> usize {
        let mut map: HashMap<u64, u32> = HashMap::with_capacity(umi_counts.len());
        for &(u, c) in umi_counts {
            *map.entry(u).or_insert(0) += c;
        }
        let mut v: Vec<(u64, u32, u32)> = map.into_iter().map(|(u, c)| (u, 0u32, c)).collect();
        let mut cs = pugutils::CorrScratch::default();
        pugutils::correct_umis_cellranger(&mut v, umi_len as u32, false, &mut cs, None);
        v.len()
    }

    fn simulate_parsimony_edit1(umi_counts: &[(u64, u32)]) -> usize {
        let log = slog::Logger::root(slog::Discard, slog::o!());
        let mut reads = Vec::new();
        for &(u, c) in umi_counts {
            for _ in 0..c {
                reads.push(AlevinFryReadRecord {
                    bc: 1,
                    umi: u,
                    dirs: vec![true],
                    refs: vec![0],
                });
            }
        }
        let mut chunk = Chunk {
            nbytes: 0,
            nrec: reads.len() as u32,
            reads,
        };
        let mut eq_map = EqMap::new(1, EqMapType::TranscriptLevel, false);
        eq_map.init_from_chunk(&mut chunk);
        let g = pugutils::extract_graph(&eq_map, false, &log);
        let s = ahash::RandomState::with_seeds(1, 2, 3, 4);
        let tid_to_gid = vec![0u32];
        let mut gene_eqc: HashMap<Vec<u32>, BasicEqClassPayload, ahash::RandomState> =
            HashMap::with_hasher(s.clone());
        pugutils::get_num_molecules::<BasicEqClassPayload>(
            &g,
            &eq_map,
            &tid_to_gid,
            &mut gene_eqc,
            &s,
            10_000,
            None,
            &log,
        );
        gene_eqc.values().map(|p| p.count() as usize).sum()
    }

    #[test]
    fn exact_only_uniform_and_anisotropic_short_umi_recovery() {
        let mut rng = Rng::new(42);
        // 6 bp UMI: 4^6 = 4096 uniform, ~1682 effective under 70% AT bias
        let biased_probs = vec![[0.35, 0.15, 0.15, 0.35]; 6];
        let stats = build_calib(&mut rng, &biased_probs, 3.0);
        let inv = CavityInverter::fit(&stats, UmiCollapseModel::ExactOnly).unwrap();
        assert!(
            inv.m_eff < 2000.0 && inv.m_eff > 1400.0,
            "m_eff={}",
            inv.m_eff
        );

        for &true_n in &[50usize, 200, 500, 1500, 3000] {
            let trials = 40;
            let mut sum_raw = 0.0;
            let mut sum_corr = 0.0;
            for _ in 0..trials {
                let mut seen: HashMap<u64, u32> = HashMap::new();
                for _ in 0..true_n {
                    let u = rng.sample_umi(&biased_probs);
                    *seen.entry(u).or_insert(0) += 1;
                }
                let raw = seen.len() as f64;
                let (corr, _) = inv.invert(raw);
                sum_raw += raw;
                sum_corr += corr;
            }
            let mean_raw = sum_raw / (trials as f64);
            let mean_corr = sum_corr / (trials as f64);
            let raw_err = (mean_raw - true_n as f64).abs() / (true_n as f64);
            let corr_err = (mean_corr - true_n as f64).abs() / (true_n as f64);
            assert!(
                corr_err < 0.03,
                "ExactOnly anisotropic L=6 N={true_n}: mean_raw={mean_raw:.1} (err={:.1}%), mean_corr={mean_corr:.1} (err={:.1}%)",
                raw_err * 100.0,
                corr_err * 100.0
            );
            if true_n >= 200 {
                assert!(corr_err < raw_err * 0.25);
            }
        }
    }

    #[test]
    fn directional_2x_cavity_recovery_short_umi() {
        let mut rng = Rng::new(101);
        for (label, probs) in [
            ("uniform", vec![[0.25, 0.25, 0.25, 0.25]; 6]),
            ("70%AT", vec![[0.35, 0.15, 0.15, 0.35]; 6]),
        ] {
            let stats = build_calib(&mut rng, &probs, 4.0);
            let inv = CavityInverter::fit(&stats, UmiCollapseModel::Directional2x).unwrap();

            for &true_n in &[50usize, 150, 300] {
                let trials = 30;
                let mut sum_raw = 0.0;
                let mut sum_corr = 0.0;
                for _ in 0..trials {
                    let mols: Vec<(u64, u32)> = (0..true_n)
                        .map(|_| (rng.sample_umi(&probs), rng.sample_pcr(4.0)))
                        .collect();
                    let raw = simulate_directional_2x(&mols, 6) as f64;
                    let (corr, _) = inv.invert(raw);
                    sum_raw += raw;
                    sum_corr += corr;
                }
                let mean_raw = sum_raw / (trials as f64);
                let mean_corr = sum_corr / (trials as f64);
                let raw_err = (mean_raw - true_n as f64).abs() / (true_n as f64);
                let corr_err = (mean_corr - true_n as f64).abs() / (true_n as f64);
                assert!(
                    corr_err < 0.05 && corr_err < raw_err * 0.25,
                    "Directional2x {label} L=6 N={true_n}: mean_raw={mean_raw:.1} (err={:.1}%), mean_corr={mean_corr:.1} (err={:.1}%)",
                    raw_err * 100.0,
                    corr_err * 100.0
                );
            }
        }
    }

    #[test]
    fn cellranger_edit1_cavity_matches_real_correct_umis_cellranger() {
        let mut rng = Rng::new(202);
        for (label, probs) in [
            ("uniform", vec![[0.25, 0.25, 0.25, 0.25]; 6]),
            ("70%AT", vec![[0.35, 0.15, 0.15, 0.35]; 6]),
        ] {
            let stats = build_calib(&mut rng, &probs, 4.0);
            let inv = CavityInverter::fit(&stats, UmiCollapseModel::CellRangerEdit1).unwrap();

            for &true_n in &[50usize, 150, 300] {
                let trials = 30;
                let mut sum_raw = 0.0;
                let mut sum_corr = 0.0;
                for _ in 0..trials {
                    let mols: Vec<(u64, u32)> = (0..true_n)
                        .map(|_| (rng.sample_umi(&probs), rng.sample_pcr(4.0)))
                        .collect();
                    let raw = simulate_cr_edit1(&mols, 6) as f64;
                    let (corr, _) = inv.invert(raw);
                    sum_raw += raw;
                    sum_corr += corr;
                }
                let mean_raw = sum_raw / (trials as f64);
                let mean_corr = sum_corr / (trials as f64);
                let raw_err = (mean_raw - true_n as f64).abs() / (true_n as f64);
                let corr_err = (mean_corr - true_n as f64).abs() / (true_n as f64);
                assert!(
                    corr_err < 0.05 && corr_err < raw_err * 0.25,
                    "CellRangerEdit1 {label} L=6 N={true_n}: mean_raw={mean_raw:.1} (err={:.1}%), mean_corr={mean_corr:.1} (err={:.1}%)",
                    raw_err * 100.0,
                    corr_err * 100.0
                );
            }
        }
    }

    #[test]
    fn parsimony_edit1_cavity_matches_real_pug_resolution() {
        let mut rng = Rng::new(303);
        for (label, probs) in [
            ("uniform", vec![[0.25, 0.25, 0.25, 0.25]; 6]),
            ("70%AT", vec![[0.35, 0.15, 0.15, 0.35]; 6]),
        ] {
            let stats = build_calib(&mut rng, &probs, 4.0);
            let inv = CavityInverter::fit(&stats, UmiCollapseModel::ParsimonyEdit1).unwrap();

            for &true_n in &[40usize, 100, 160] {
                let trials = 25;
                let mut sum_raw = 0.0;
                let mut sum_corr = 0.0;
                for _ in 0..trials {
                    let mols: Vec<(u64, u32)> = (0..true_n)
                        .map(|_| (rng.sample_umi(&probs), rng.sample_pcr(4.0)))
                        .collect();
                    let raw = simulate_parsimony_edit1(&mols) as f64;
                    let (corr, _) = inv.invert(raw);
                    sum_raw += raw;
                    sum_corr += corr;
                }
                let mean_raw = sum_raw / (trials as f64);
                let mean_corr = sum_corr / (trials as f64);
                let raw_err = (mean_raw - true_n as f64).abs() / (true_n as f64);
                let corr_err = (mean_corr - true_n as f64).abs() / (true_n as f64);
                assert!(
                    corr_err < 0.06 && corr_err < raw_err * 0.30,
                    "ParsimonyEdit1 {label} L=6 N={true_n}: mean_raw={mean_raw:.1} (err={:.1}%), mean_corr={mean_corr:.1} (err={:.1}%)",
                    raw_err * 100.0,
                    corr_err * 100.0
                );
            }
        }
    }

    #[test]
    fn long_12bp_umi_is_near_identity() {
        let mut rng = Rng::new(777);
        let probs = vec![[0.25, 0.25, 0.25, 0.25]; 12];
        let stats = build_calib(&mut rng, &probs, 3.0);
        for model in [
            UmiCollapseModel::ExactOnly,
            UmiCollapseModel::CellRangerEdit1,
            UmiCollapseModel::ParsimonyEdit1,
            UmiCollapseModel::Directional2x,
        ] {
            let inv = CavityInverter::fit(&stats, model).unwrap();
            for &u in &[1.0f64, 5.0, 50.0, 500.0] {
                let (corr, ov) = inv.invert(u);
                assert!(!ov);
                let rel = (corr - u).abs() / u;
                assert!(
                    rel < 1e-3,
                    "12bp UMI {model:?} u={u}: corr={corr} (rel={rel:.6})"
                );
            }
        }
    }

    #[test]
    fn usa_mode_scales_s_u_a_proportionally() {
        let mut rng = Rng::new(999);
        let probs = vec![[0.25, 0.25, 0.25, 0.25]; 6];
        let stats = build_calib(&mut rng, &probs, 3.0);
        let inv = CavityInverter::fit(&stats, UmiCollapseModel::ExactOnly).unwrap();

        // 10 genes in USA mode -> stride = 10: S in 0..10, U in 10..20, A in 20..30.
        // Gene 3 has S=600, U=300, A=100 -> total=1000.
        let ind = vec![3usize, 13, 23];
        let mut vals = vec![600.0f32, 300.0, 100.0];
        let (sum_u, max_u, ov, adj, max_sc) = inv.apply_to_cell_counts(&ind, &mut vals, Some(10));
        let (expected_tot, _) = inv.invert(1000.0);
        assert_eq!(ov, 0);
        assert_eq!(adj, 1);
        assert!(max_sc > 1.10);
        assert!(expected_tot > 1100.0);
        assert!((sum_u as f64 - expected_tot).abs() < 1e-2);
        assert!((max_u as f64 - expected_tot * 0.6).abs() < 1e-2);
        assert!((vals[0] / vals[1] - 2.0).abs() < 1e-4);
        assert!((vals[1] / vals[2] - 3.0).abs() < 1e-4);
    }
}
