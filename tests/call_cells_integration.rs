//! End-to-end integration test for `alevin-fry call-cells` on a USA-mode MTX
//! directory with high-UMI true cells, an snRNA-style ambient-soup plateau,
//! small ambient-divergent real cells below the knee, and empty droplets.

use alevin_fry::call_cells::{CallCellsConfig, CallCellsOpts, run_call_cells};
use std::fs::{self, File};
use std::io::Write;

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
}

fn make_cdf(weights: &[f64]) -> Vec<f64> {
    let s: f64 = weights.iter().sum();
    let mut acc = 0.0;
    weights
        .iter()
        .map(|&w| {
            acc += w / s;
            acc
        })
        .collect()
}

#[test]
fn call_cells_usa_mtx_roundtrip_prunes_soup_and_rescues_small_cells() -> anyhow::Result<()> {
    let tmp = tempfile::tempdir()?;
    let quant_dir = tmp.path().join("quant");
    let alevin_dir = quant_dir.join("alevin");
    fs::create_dir_all(&alevin_dir)?;

    let n_genes = 150usize;
    let raw_cols = n_genes * 3; // USA mode: S, U, A

    let mut w_amb = vec![0.05; n_genes];
    for w in w_amb.iter_mut().take(50) {
        *w = 6.0;
    }
    let mut w_a = vec![0.05; n_genes];
    for w in w_a.iter_mut().take(100).skip(50) {
        *w = 6.0;
    }
    let mut w_b = vec![0.02; n_genes];
    for w in w_b.iter_mut().skip(100) {
        *w = 8.0;
    }
    let cdf_amb = make_cdf(&w_amb);
    let cdf_a = make_cdf(&w_a);
    let cdf_b = make_cdf(&w_b);

    let mut rng = Rng::new(2026);
    let mut barcodes = Vec::new();
    let mut triplets: Vec<(usize, usize, f32)> = Vec::new();
    let mut counts = vec![0u32; n_genes];

    let mut push_group = |prefix: &str, n_bcs: usize, u_lo: usize, u_hi: usize, cdf: &[f64]| {
        for i in 0..n_bcs {
            let row_1 = barcodes.len() + 1;
            barcodes.push(format!("{prefix}_{i:04}"));
            let u = u_lo + ((rng.next_u64() as usize) % (u_hi - u_lo + 1));
            counts.fill(0);
            for _ in 0..u {
                let r = rng.next_f64();
                let g = cdf.partition_point(|&c| c < r).min(n_genes - 1);
                counts[g] += 1;
            }
            for (g, &c) in counts.iter().enumerate() {
                if c > 0 {
                    // Split across S and U columns to verify USA column collapsing.
                    let s_part = (c as f32) * 0.7;
                    let u_part = (c as f32) * 0.3;
                    triplets.push((row_1, g + 1, s_part));
                    triplets.push((row_1, n_genes + g + 1, u_part));
                }
            }
        }
    };

    // Cells (1800-3000) + high-UMI snRNA soup plateau (1000-1500) sit above the
    // sharp cliff to empty droplets (10-35), so Stage 1 pulls both above the
    // initial knee, Stage 2 prunes the soup plateau, and Stage 3 rescues SMALLB.
    push_group("CELLA", 80, 1800, 3000, &cdf_a);
    push_group("SOUP", 60, 1000, 1500, &cdf_amb);
    push_group("SMALLB", 25, 60, 100, &cdf_b);
    push_group("EMPTY", 300, 10, 35, &cdf_amb);

    fs::write(
        quant_dir.join("quant.json"),
        r#"{"usa_mode": true, "num_genes": 450}"#,
    )?;
    {
        let mut f = File::create(alevin_dir.join("quants_mat_rows.txt"))?;
        for bc in &barcodes {
            writeln!(f, "{bc}")?;
        }
    }
    {
        let mut f = File::create(alevin_dir.join("quants_mat_cols.txt"))?;
        for g in 0..n_genes {
            writeln!(f, "G{g}")?;
        }
        for g in 0..n_genes {
            writeln!(f, "G{g}-U")?;
        }
        for g in 0..n_genes {
            writeln!(f, "G{g}-A")?;
        }
    }
    {
        let mut f = File::create(alevin_dir.join("quants_mat.mtx"))?;
        writeln!(f, "%%MatrixMarket matrix coordinate real general")?;
        writeln!(f, "{} {} {}", barcodes.len(), raw_cols, triplets.len())?;
        for (r, c, v) in &triplets {
            writeln!(f, "{r} {c} {v}")?;
        }
    }

    let out_dir = tmp.path().join("called");
    let log = slog::Logger::root(slog::Discard, slog::o!());
    let summary = run_call_cells(CallCellsOpts {
        input_dir: &quant_dir,
        output_dir: &out_dir,
        config: CallCellsConfig {
            num_threads: 2,
            ..Default::default()
        },
        force: false,
        write_filtered_mtx: true,
        cmdline: "test",
        version: env!("CARGO_PKG_VERSION"),
        log: &log,
    })?;

    assert!(summary.n_pruned_soup >= 50, "summary={summary:?}");
    assert!(summary.n_rescued_ambient >= 20, "summary={summary:?}");
    assert!(!summary.prefiltered_input_detected);
    assert!(summary.warnings.is_empty());

    let called_bcs: Vec<String> = fs::read_to_string(out_dir.join("called_barcodes.txt"))?
        .lines()
        .map(String::from)
        .collect();
    assert_eq!(called_bcs.len(), summary.n_cells_called);

    let filt_rows: Vec<String> = fs::read_to_string(out_dir.join("alevin/quants_mat_rows.txt"))?
        .lines()
        .map(String::from)
        .collect();
    let filt_cols: Vec<String> = fs::read_to_string(out_dir.join("alevin/quants_mat_cols.txt"))?
        .lines()
        .map(String::from)
        .collect();
    assert_eq!(filt_rows, called_bcs);
    assert_eq!(filt_cols.len(), raw_cols); // Full USA columns preserved!
    assert!(out_dir.join("cell_calls.tsv").exists());
    assert!(out_dir.join("call_cells.json").exists());

    // Verify pre-filtered permit-list safeguard: fails without --force, succeeds with --force
    // and propagates diagnostic warnings into call_cells.json.
    fs::write(
        quant_dir.join("generate_permit_list.json"),
        r#"{"permit-list-type": "filtered", "gpl_options": {"fmeth": "KneeFinding"}}"#,
    )?;
    let rejected_dir = tmp.path().join("rejected");
    let err = run_call_cells(CallCellsOpts {
        input_dir: &quant_dir,
        output_dir: &rejected_dir,
        config: CallCellsConfig {
            num_threads: 2,
            ..Default::default()
        },
        force: false,
        write_filtered_mtx: false,
        cmdline: "test",
        version: env!("CARGO_PKG_VERSION"),
        log: &log,
    })
    .expect_err("pre-filtered input must fail without --force");
    let err_msg = format!("{err}");
    assert!(
        err_msg.contains("pre-filtered") && err_msg.contains("--force"),
        "unexpected error message: {err_msg}"
    );
    assert!(!rejected_dir.exists());

    let forced_dir = tmp.path().join("forced");
    let forced_summary = run_call_cells(CallCellsOpts {
        input_dir: &quant_dir,
        output_dir: &forced_dir,
        config: CallCellsConfig {
            num_threads: 2,
            ..Default::default()
        },
        force: true,
        write_filtered_mtx: false,
        cmdline: "test",
        version: env!("CARGO_PKG_VERSION"),
        log: &log,
    })?;
    assert!(forced_summary.prefiltered_input_detected);
    assert!(!forced_summary.warnings.is_empty());
    let json_val: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(forced_dir.join("call_cells.json"))?)?;
    assert_eq!(json_val["forced"], true);
    assert_eq!(json_val["prefiltered_input_detected"], true);
    assert!(
        json_val["warnings"]
            .as_array()
            .is_some_and(|arr| !arr.is_empty()),
        "expected warnings in call_cells.json: {json_val}"
    );

    // Verify active UMI-saturation warning propagation + non-finite MTX guard.
    fs::remove_file(quant_dir.join("generate_permit_list.json"))?;
    fs::write(
        quant_dir.join("quant.json"),
        r#"{"usa_mode": true, "num_genes": 450, "umi_saturation_correction": {"active": true, "n_entries_adjusted": 42, "max_scale_factor": 1.35}}"#,
    )?;
    {
        let mut f = File::create(alevin_dir.join("quants_mat.mtx"))?;
        writeln!(f, "%%MatrixMarket matrix coordinate real general")?;
        writeln!(f, "{} {} {}", barcodes.len(), raw_cols, triplets.len() + 2)?;
        writeln!(f, "1 1 inf")?;
        writeln!(f, "1 2 NaN")?;
        for (r, c, v) in &triplets {
            writeln!(f, "{r} {c} {v}")?;
        }
    }
    let sat_dir = tmp.path().join("sat_warn");
    let sat_summary = run_call_cells(CallCellsOpts {
        input_dir: &quant_dir,
        output_dir: &sat_dir,
        config: CallCellsConfig {
            num_threads: 2,
            ..Default::default()
        },
        force: false,
        write_filtered_mtx: false,
        cmdline: "test",
        version: env!("CARGO_PKG_VERSION"),
        log: &log,
    })?;
    assert_eq!(sat_summary.n_cells_called, summary.n_cells_called);
    assert!(
        sat_summary
            .warnings
            .iter()
            .any(|w| w.contains("UMI-saturation-adjusted") && w.contains("1.350")),
        "expected UMI saturation warning, got: {:?}",
        sat_summary.warnings
    );

    Ok(())
}
