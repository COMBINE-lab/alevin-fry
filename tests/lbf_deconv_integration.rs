//! End-to-end integration tests for whitelist-free shared-(target, UMI) LBF
//! barcode deconvolution (`--cell-bc-correction molecule-lbf`).

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::BufReader;
use std::path::Path;

use alevin_fry::cellfilter::{CellFilterMethod, generate_permit_list};
use alevin_fry::collate::collate_with_memory_limit;
use alevin_fry::correction_plan::{CORRECTION_PLAN_FILENAME, CorrectionPlan};
use alevin_fry::prog_opts::{CellBarcodeCorrectionStrategy, GenPermitListOpts};
use bio_types::strand::Strand;
use libradicl::chunk::Chunk;
use libradicl::codec::ChunkCodec;
use libradicl::header::{RadHeader, RadPrelude, SpecVersion};
use libradicl::rad_types::{
    RadIntId, RadType, TagDesc, TagMap, TagSection, TagSectionLabel, TagValue,
};
use libradicl::record::{AlevinFryReadRecord, AlevinFryRecordContext, RecordContext};
use libradicl::writers::RadFileWriter;

const BC_LEN: u16 = 16;
const UMI_LEN: u16 = 12;
const NUM_REFS: u32 = 500;

/// Construct a synthetic uncollated `map.rad` testing all 4 deconvolution regimes:
/// - `P1` (1000 reads), `P2` (1200 reads), `P3` (900 reads): true high-count parents
/// - `C_err` (15 reads, Hamming-1 from `P1`, shares 10/10 molecules with `P1`): rescued -> `P1`
/// - `C_ghost` (80 reads, Hamming-1 from `P1`, shares 40/40 molecules with `P1`): collapsed -> `P1`
/// - `C_real` (40 reads, Hamming-1 from `P2`, shares 0/40 molecules with `P2`): NEVER merged into `P2`
/// - `C_ambig` (12 reads, Hamming-1 from BOTH `P1` and `P2`, shares 6/6 molecules ONLY with `P1`):
///   rescued -> `P1` (even though `P2` has more reads!)
struct FixtureBarcodes {
    p1: u64,
    p2: u64,
    p3: u64,
    c_err: u64,
    c_ghost: u64,
    c_real: u64,
    c_ambig: u64,
}

fn create_lbf_fixture_rad(rad_dir: &Path) -> anyhow::Result<FixtureBarcodes> {
    fs::create_dir_all(rad_dir)?;
    let ref_names: Vec<String> = (0..NUM_REFS).map(|i| format!("txp_{i}")).collect();
    let hdr = RadHeader {
        version: SpecVersion::current(),
        is_paired: 0,
        ref_count: NUM_REFS as u64,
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

    // Packed 16-bp barcodes (lowest 2 bits = pos 0, next 2 bits = pos 1, etc.)
    let p1: u64 = 0b00_00_00_00; // AAAA...
    let p2: u64 = 0b00_00_01_01; // CCAA... (Hamming-2 from P1)
    let p3: u64 = 0b11_11_11_11; // TTTT... (distant)
    let c_ambig: u64 = 0b00_00_00_01; // CAAA... (Hamming-1 from BOTH P1 and P2!)
    let c_err: u64 = 0b00_00_00_10; // GAAA... (Hamming-1 from P1 only)
    let c_ghost: u64 = 0b00_00_00_11; // TAAA... (Hamming-1 from P1 only)
    let c_real: u64 = 0b00_00_01_10; // GCAA... (Hamming-1 from P2 only)

    let umi_mask = (1u64 << (2 * UMI_LEN)) - 1;
    let make_umi =
        |seed: u64| -> u64 { seed.wrapping_mul(6364136223846793005).wrapping_add(1) & umi_mask };

    let mut reads = Vec::new();
    let mut push_reads = |bc: u64, start_mol: u64, n_mols: usize, reads_per_mol: usize| {
        for m in 0..n_mols {
            let mol_id = start_mol + (m as u64);
            let ref_id = (mol_id % (NUM_REFS as u64)) as u32;
            let umi = make_umi(mol_id + 100);
            for _ in 0..reads_per_mol {
                reads.push(AlevinFryReadRecord {
                    bc,
                    umi,
                    dirs: vec![true],
                    refs: vec![ref_id],
                });
            }
        }
    };

    // P1: 500 distinct molecules (mol_id 0..500), 2 reads each = 1000 reads
    push_reads(p1, 0, 500, 2);
    // P2: 600 distinct molecules (mol_id 10_000..10_600), 2 reads each = 1200 reads
    push_reads(p2, 10_000, 600, 2);
    // P3: 450 distinct molecules (mol_id 20_000..20_450), 2 reads each = 900 reads
    push_reads(p3, 20_000, 450, 2);

    // C_err: 15 reads sharing mol_id 0..15 with P1
    push_reads(c_err, 0, 15, 1);
    // C_ghost: 80 reads (40 molecules x 2 reads) sharing mol_id 100..140 with P1
    push_reads(c_ghost, 100, 40, 2);
    // C_ambig: 12 reads (6 molecules x 2 reads) sharing mol_id 200..206 with P1 ONLY
    push_reads(c_ambig, 200, 6, 2);
    // C_real: 40 reads (40 molecules x 1 read) with completely disjoint mol_id 50_000..50_040
    push_reads(c_real, 50_000, 40, 1);

    let rad_path = rad_dir.join("map.rad");
    let mut fw = RadFileWriter::new(File::create(&rad_path)?, &prelude, &file_tag_map)?;
    // Write in multiple chunks to exercise parallel chunk readers.
    for slice in reads.chunks(256) {
        let chunk = Chunk::<AlevinFryReadRecord> {
            nbytes: 0,
            nrec: slice.len() as u32,
            reads: slice.to_vec(),
        };
        fw.write_chunk(&chunk, &ctx)?;
    }
    fw.finalize()?;

    Ok(FixtureBarcodes {
        p1,
        p2,
        p3,
        c_err,
        c_ghost,
        c_real,
        c_ambig,
    })
}

fn load_permit_map(gpl_dir: &Path) -> HashMap<u64, u64> {
    let f = File::open(gpl_dir.join("permit_map.bin")).unwrap();
    bincode::deserialize_from(BufReader::new(f)).unwrap()
}

#[test]
fn lbf_rescues_shared_molecule_children_and_protects_independent_edit1_cell() -> anyhow::Result<()>
{
    let tmp = tempfile::tempdir()?;
    let rad_dir = tmp.path().join("rad");
    let fx = create_lbf_fixture_rad(&rad_dir)?;
    let log = slog::Logger::root(slog::Discard, slog::o!());

    // 1. Compare unique vs molecule-lbf under --force-cells 3:
    //    - `unique` drops C_ambig, keeps C_ghost? No, top 3 are P2(1200), P1(1000), P3(900),
    //      and `unique` FALSELY MERGES independent real cell C_real into P2!
    //    - `molecule-lbf` rescues C_err, C_ghost, AND C_ambig -> P1, and DOES NOT falsely merge C_real -> P2!
    let out_unique_3 = tmp.path().join("gpl_unique_3");
    let out_lbf_3 = tmp.path().join("gpl_lbf_3");

    for (out_dir, strat) in [
        (&out_unique_3, CellBarcodeCorrectionStrategy::Unique),
        (&out_lbf_3, CellBarcodeCorrectionStrategy::MoleculeLbf),
    ] {
        let opts = GenPermitListOpts::builder()
            .input_dir(&rad_dir)
            .output_dir(out_dir)
            .fmeth(CellFilterMethod::ForceCells(3))
            .expected_ori(Strand::Forward)
            .velo_mode(false)
            .threads(2)
            .cmdline("test")
            .version(env!("CARGO_PKG_VERSION"))
            .log(&log)
            .cell_bc_correction(strat)
            .build();
        generate_permit_list(opts)?;
    }

    let pm_unique_3 = load_permit_map(&out_unique_3);
    // Baseline `unique` falsely merges C_real -> P2 and drops ambiguous C_ambig.
    assert_eq!(pm_unique_3.get(&fx.c_real), Some(&fx.p2));
    assert_eq!(pm_unique_3.get(&fx.c_ambig), None);

    let pm_lbf_3 = load_permit_map(&out_lbf_3);
    // `molecule-lbf` rescues C_err, C_ghost, and ambiguous C_ambig -> P1,
    // and PROTECTS independent cell C_real from falsely merging into P2!
    assert_eq!(pm_lbf_3.get(&fx.p1), Some(&fx.p1));
    assert_eq!(pm_lbf_3.get(&fx.p2), Some(&fx.p2));
    assert_eq!(pm_lbf_3.get(&fx.p3), Some(&fx.p3));
    assert_eq!(pm_lbf_3.get(&fx.c_err), Some(&fx.p1));
    assert_eq!(pm_lbf_3.get(&fx.c_ghost), Some(&fx.p1));
    assert_eq!(pm_lbf_3.get(&fx.c_ambig), Some(&fx.p1));
    assert_eq!(pm_lbf_3.get(&fx.c_real), None);

    // 2. Under --force-cells 4:
    //    - `unique` gives the 4th cell slot to ghost error barcode C_ghost (80 reads)
    //      and falsely merges real cell C_real (40 reads) into P2!
    //    - `molecule-lbf` collapses C_ghost -> P1 BEFORE cell selection, so the 4th
    //      retained cell slot goes to the true independent cell C_real!
    let out_lbf_4 = tmp.path().join("gpl_lbf_4");
    let opts_4 = GenPermitListOpts::builder()
        .input_dir(&rad_dir)
        .output_dir(&out_lbf_4)
        .fmeth(CellFilterMethod::ForceCells(4))
        .expected_ori(Strand::Forward)
        .velo_mode(false)
        .threads(2)
        .cmdline("test")
        .version(env!("CARGO_PKG_VERSION"))
        .log(&log)
        .cell_bc_correction(CellBarcodeCorrectionStrategy::MoleculeLbf)
        .build();
    generate_permit_list(opts_4)?;

    let pm_lbf_4 = load_permit_map(&out_lbf_4);
    assert_eq!(pm_lbf_4.get(&fx.c_real), Some(&fx.c_real));
    assert_eq!(pm_lbf_4.get(&fx.c_ghost), Some(&fx.p1));
    assert_eq!(pm_lbf_4.get(&fx.c_ambig), Some(&fx.p1));
    assert_eq!(pm_lbf_4.get(&fx.c_err), Some(&fx.p1));

    // Verify correction_plan.bin validates and flows cleanly through `collate`.
    let plan = CorrectionPlan::read_from(&out_lbf_4.join(CORRECTION_PLAN_FILENAME))?;
    assert_eq!(plan.cell_scopes.len(), 1);
    assert_eq!(plan.cell_scopes[0].corrections.len(), 7);

    let gpl_json: serde_json::Value = serde_json::from_str(&fs::read_to_string(
        out_lbf_4.join("generate_permit_list.json"),
    )?)?;
    assert_eq!(gpl_json["lbf_deconvolution"]["merged_barcodes"], 3);
    assert_eq!(
        gpl_json["lbf_deconvolution"]["merged_with_shared_molecules"],
        3
    );
    assert_eq!(gpl_json["lbf_deconvolution"]["merged_prior_only"], 0);
    assert_eq!(gpl_json["lbf_deconvolution"]["ambiguous_resolved"], 2);
    assert_eq!(gpl_json["lbf_deconvolution"]["rejected_edit1_barcodes"], 1);
    assert_eq!(
        gpl_json["lbf_deconvolution"]["rejected_zero_overlap_multi_mol"],
        1
    );

    collate_with_memory_limit(
        &out_lbf_4,
        &rad_dir,
        2,
        1_000_000,
        Some(512 << 20),
        ChunkCodec::None,
        "test",
        env!("CARGO_PKG_VERSION"),
        &log,
    )?;
    assert!(out_lbf_4.join("map.collated.rad").exists());

    // 3. Reject molecule-lbf with an external unfiltered whitelist.
    let wl_path = tmp.path().join("wl.txt");
    fs::write(&wl_path, "AAAAAAAAAAAAAAAA\n")?;
    let out_bad = tmp.path().join("gpl_bad");
    let bad_opts = GenPermitListOpts::builder()
        .input_dir(&rad_dir)
        .output_dir(&out_bad)
        .fmeth(CellFilterMethod::UnfilteredExternalList(wl_path, 1))
        .expected_ori(Strand::Forward)
        .velo_mode(false)
        .threads(2)
        .cmdline("test")
        .version(env!("CARGO_PKG_VERSION"))
        .log(&log)
        .cell_bc_correction(CellBarcodeCorrectionStrategy::MoleculeLbf)
        .build();
    let err = generate_permit_list(bad_opts).unwrap_err();
    assert!(
        err.to_string().contains("whitelist-free"),
        "unexpected error: {err}"
    );

    Ok(())
}
