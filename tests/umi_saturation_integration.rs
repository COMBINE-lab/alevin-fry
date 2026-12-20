//! End-to-end integration tests for `--umi-saturation-correction` in `quant`.

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::Write;
use std::path::Path;

use alevin_fry::prog_opts::QuantOpts;
use alevin_fry::quant::{ResolutionStrategy, SplicedAmbiguityModel, quantify};
use alevin_fry::umi_saturation::UmiSaturationMode;
use libradicl::chunk::Chunk;
use libradicl::header::{RadHeader, RadPrelude, SpecVersion};
use libradicl::rad_types::{
    RadIntId, RadType, TagDesc, TagMap, TagSection, TagSectionLabel, TagValue,
};
use libradicl::record::{AlevinFryReadRecord, AlevinFryRecordContext, RecordContext};
use libradicl::writers::RadFileWriter;

const BC_LEN: u16 = 16;
const UMI_LEN: u16 = 6;
const NUM_GENES: usize = 32;
const NUM_CELLS: usize = 48;
const TRUE_HIGH_MOLS: usize = 160;
const TRUE_LOW_MOLS: usize = 4;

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
    fn sample_pcr(&mut self, mean_reads: f64) -> u32 {
        let p = (1.0 / mean_reads).clamp(0.05, 1.0);
        let u = self.next_f64().max(1e-15);
        ((u.ln() / (1.0 - p).max(1e-15).ln()).floor() as u32 + 1).min(64)
    }
    fn sample_umi(&mut self, probs: &[f64; 4], len: usize) -> u64 {
        let mut umi = 0u64;
        for j in 0..len {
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

/// Write a synthetic collated RAD input directory with `NUM_CELLS` cells, each
/// having `TRUE_HIGH_MOLS` molecules on gene 0 (strong saturation at L=6) and
/// `TRUE_LOW_MOLS` molecules on genes 1..NUM_GENES (unsaturated calibration
/// pool), using 70% AT-biased 6-bp UMIs and geometric PCR amplification.
fn create_short_umi_collated_dir(dir: &Path) -> anyhow::Result<std::path::PathBuf> {
    fs::create_dir_all(dir)?;
    let ref_names: Vec<String> = (0..NUM_GENES).map(|i| format!("txp_{i}")).collect();
    let hdr = RadHeader {
        version: SpecVersion::current(),
        is_paired: 0,
        ref_count: NUM_GENES as u64,
        ref_names,
        num_chunks: 0,
    };

    let mut file_tags = TagSection::new_with_label(TagSectionLabel::FileTags);
    file_tags.add_tag_desc(TagDesc::new("cblen", RadType::Int(RadIntId::U16)));
    file_tags.add_tag_desc(TagDesc::new("ulen", RadType::Int(RadIntId::U16)));

    let mut read_tags = TagSection::new_with_label(TagSectionLabel::ReadTags);
    read_tags.add_tag_desc(TagDesc::new("b", RadType::Int(RadIntId::U32)));
    read_tags.add_tag_desc(TagDesc::new("u", RadType::Int(RadIntId::U32)));

    let mut aln_tags = TagSection::new_with_label(TagSectionLabel::AlignmentTags);
    aln_tags.add_tag_desc(TagDesc::new(
        "compressed_ori_refid",
        RadType::Int(RadIntId::U32),
    ));

    let prelude = RadPrelude::from_header_and_tag_sections(hdr, file_tags, read_tags, aln_tags);
    let mut file_tag_map = TagMap::with_keyset(&prelude.file_tags.tags);
    file_tag_map.add(TagValue::U16(BC_LEN));
    file_tag_map.add(TagValue::U16(UMI_LEN));

    let ctx = AlevinFryRecordContext::get_context_from_tag_section(
        &prelude.file_tags,
        &prelude.read_tags,
        &prelude.aln_tags,
    )?;

    let rad_path = dir.join("map.collated.rad");
    let mut fw = RadFileWriter::new(File::create(&rad_path)?, &prelude, &file_tag_map)?;

    let mut rng = Rng::new(20261218);
    let biased_probs = [0.35, 0.15, 0.15, 0.35];

    for cell_idx in 0..NUM_CELLS {
        let bc = ((cell_idx as u64 + 1).wrapping_mul(2654435761)) & ((1u64 << (2 * BC_LEN)) - 1);
        let mut reads = Vec::new();

        // Gene 0: high expression (heavily saturated at 6-bp 70% AT UMI)
        for _ in 0..TRUE_HIGH_MOLS {
            let umi = rng.sample_umi(&biased_probs, UMI_LEN as usize);
            let rc = rng.sample_pcr(4.0);
            for _ in 0..rc {
                reads.push(AlevinFryReadRecord {
                    bc,
                    umi,
                    dirs: vec![true],
                    refs: vec![0],
                });
            }
        }
        // Genes 1..NUM_GENES: low expression (unsaturated calibration signal)
        for g in 1..NUM_GENES {
            for _ in 0..TRUE_LOW_MOLS {
                let umi = rng.sample_umi(&biased_probs, UMI_LEN as usize);
                let rc = rng.sample_pcr(4.0);
                for _ in 0..rc {
                    reads.push(AlevinFryReadRecord {
                        bc,
                        umi,
                        dirs: vec![true],
                        refs: vec![g as u32],
                    });
                }
            }
        }
        let chunk = Chunk::<AlevinFryReadRecord> {
            nbytes: 0,
            nrec: reads.len() as u32,
            reads,
        };
        fw.write_chunk(&chunk, &ctx)?;
    }
    fw.finalize()?;

    // Minimal generate_permit_list.json and collate.json so quant accepts the directory.
    fs::write(
        dir.join("generate_permit_list.json"),
        r#"{"velo_mode": false}"#,
    )?;
    fs::write(dir.join("collate.json"), r#"{"compressed_output": false}"#)?;

    let tg_map_path = dir.join("tg_map.tsv");
    let mut tg = File::create(&tg_map_path)?;
    for i in 0..NUM_GENES {
        writeln!(tg, "txp_{i}\tgene_{i}")?;
    }
    Ok(tg_map_path)
}

fn read_mtx_gene0_mean(out_dir: &Path) -> (f64, HashMap<usize, f64>) {
    let cols: Vec<String> = fs::read_to_string(out_dir.join("alevin/quants_mat_cols.txt"))
        .unwrap()
        .lines()
        .map(String::from)
        .collect();
    let gene0_col = cols.iter().position(|c| c == "gene_0").unwrap() + 1; // 1-based MTX

    let mtx = fs::read_to_string(out_dir.join("alevin/quants_mat.mtx")).unwrap();
    let mut lines = mtx.lines().filter(|l| !l.starts_with('%'));
    let _header = lines.next().unwrap();
    let mut row_sums: HashMap<usize, f64> = HashMap::new();
    let mut gene0_vals = Vec::new();
    for line in lines {
        let mut parts = line.split_whitespace();
        let row: usize = parts.next().unwrap().parse().unwrap();
        let col: usize = parts.next().unwrap().parse().unwrap();
        let val: f64 = parts.next().unwrap().parse().unwrap();
        *row_sums.entry(row).or_insert(0.0) += val;
        if col == gene0_col {
            gene0_vals.push(val);
        }
    }
    let mean = gene0_vals.iter().sum::<f64>() / (gene0_vals.len() as f64);
    (mean, row_sums)
}

fn read_feature_dump_dedup_sums(out_dir: &Path) -> Vec<f64> {
    fs::read_to_string(out_dir.join("featureDump.txt"))
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| l.split('\t').nth(3).unwrap().parse::<f64>().unwrap())
        .collect()
}

#[test]
fn short_umi_quant_recovers_saturated_gene_counts_end_to_end() -> anyhow::Result<()> {
    let tmp = tempfile::tempdir()?;
    let input_dir = tmp.path().join("collated");
    let tg_map = create_short_umi_collated_dir(&input_dir)?;
    let log = slog::Logger::root(slog::Discard, slog::o!());

    // 1. cr-like-em with --umi-edit-dist 1: off vs auto (should engage on L=6)
    let out_cr_off = tmp.path().join("out_cr_off");
    let out_cr_auto = tmp.path().join("out_cr_auto");
    for (out_dir, mode) in [
        (&out_cr_off, UmiSaturationMode::Off),
        (&out_cr_auto, UmiSaturationMode::Auto),
    ] {
        let opts = QuantOpts::builder()
            .input_dir(&input_dir)
            .tg_map(&tg_map)
            .output_dir(out_dir)
            .num_threads(2)
            .num_bootstraps(0)
            .init_uniform(false)
            .summary_stat(false)
            .dump_eq(false)
            .resolution(ResolutionStrategy::CellRangerLikeEm)
            .pug_exact_umi(false)
            .crlike_umi_edit(1)
            .umi_saturation_mode(mode)
            .sa_model(SplicedAmbiguityModel::WinnerTakeAll)
            .small_thresh(0)
            .large_graph_thresh(1000)
            .filter_list(None)
            .cmdline("test")
            .version(env!("CARGO_PKG_VERSION"))
            .log(&log)
            .build();
        quantify(opts)?;
    }

    let (raw_mean, _) = read_mtx_gene0_mean(&out_cr_off);
    let (corr_mean, corr_row_sums) = read_mtx_gene0_mean(&out_cr_auto);
    let raw_rel_err = (raw_mean - TRUE_HIGH_MOLS as f64).abs() / (TRUE_HIGH_MOLS as f64);
    let corr_rel_err = (corr_mean - TRUE_HIGH_MOLS as f64).abs() / (TRUE_HIGH_MOLS as f64);

    assert!(
        raw_rel_err > 0.25,
        "expected strong raw saturation compression on 6bp 70% AT UMI, got raw_mean={raw_mean:.1}"
    );
    assert!(
        corr_rel_err < 0.06,
        "expected <6% error after cavity inversion, got raw_mean={raw_mean:.1} -> corr_mean={corr_mean:.1} (true={TRUE_HIGH_MOLS})"
    );

    // Check quant.json metadata and featureDump.txt consistency.
    let qjson: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out_cr_auto.join("quant.json"))?)?;
    let sat = &qjson["umi_saturation_correction"];
    assert_eq!(sat["active"], serde_json::json!(true));
    assert_eq!(sat["mode"], serde_json::json!("auto"));
    assert_eq!(sat["model"], serde_json::json!("cell-ranger-edit1"));
    assert_eq!(sat["umi_len"], serde_json::json!(6));

    let fd_sums = read_feature_dump_dedup_sums(&out_cr_auto);
    assert_eq!(fd_sums.len(), NUM_CELLS);
    for (idx, &fd_sum) in fd_sums.iter().enumerate() {
        let mtx_sum = corr_row_sums[&(idx + 1)];
        assert!(
            (fd_sum - mtx_sum).abs() < 1e-2,
            "row {} featureDump sum {fd_sum} != mtx row sum {mtx_sum}",
            idx + 1
        );
    }

    // 2. parsimony (default edit-1 PUG): off vs on
    let out_p_off = tmp.path().join("out_p_off");
    let out_p_on = tmp.path().join("out_p_on");
    for (out_dir, mode) in [
        (&out_p_off, UmiSaturationMode::Off),
        (&out_p_on, UmiSaturationMode::On),
    ] {
        let opts = QuantOpts::builder()
            .input_dir(&input_dir)
            .tg_map(&tg_map)
            .output_dir(out_dir)
            .num_threads(2)
            .num_bootstraps(0)
            .init_uniform(false)
            .summary_stat(false)
            .dump_eq(false)
            .resolution(ResolutionStrategy::Parsimony)
            .pug_exact_umi(false)
            .crlike_umi_edit(0)
            .umi_saturation_mode(mode)
            .sa_model(SplicedAmbiguityModel::WinnerTakeAll)
            .small_thresh(0)
            .large_graph_thresh(1000)
            .filter_list(None)
            .cmdline("test")
            .version(env!("CARGO_PKG_VERSION"))
            .log(&log)
            .build();
        quantify(opts)?;
    }

    let (p_raw_mean, _) = read_mtx_gene0_mean(&out_p_off);
    let (p_corr_mean, _) = read_mtx_gene0_mean(&out_p_on);
    let p_raw_err = (p_raw_mean - TRUE_HIGH_MOLS as f64).abs() / (TRUE_HIGH_MOLS as f64);
    let p_corr_err = (p_corr_mean - TRUE_HIGH_MOLS as f64).abs() / (TRUE_HIGH_MOLS as f64);
    assert!(
        p_raw_err > 0.35,
        "expected strong raw parsimony saturation compression, got {p_raw_mean:.1}"
    );
    assert!(
        p_corr_err < 0.07,
        "expected <7% parsimony error after cavity inversion, got raw={p_raw_mean:.1} -> corr={p_corr_mean:.1} (true={TRUE_HIGH_MOLS})"
    );

    Ok(())
}
