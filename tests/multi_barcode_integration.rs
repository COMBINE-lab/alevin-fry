//! Integration tests for the multi-barcode (10x Flex) pipeline.
//!
//! These tests create synthetic multi-barcode RAD files programmatically,
//! then exercise the generate-permit-list → collate → quant pipeline.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufReader, BufWriter, Write};
use std::path::Path;

use libradicl::chunk::Chunk;
use libradicl::codec::ChunkCodec;
use libradicl::collation::CollationManifest;
use libradicl::header::{RadHeader, RadPrelude};
use libradicl::rad_types::{
    RadIntId, RadType, TagDesc, TagMap, TagSection, TagSectionLabel, TagValue,
};
use libradicl::record::{MultiBarcodeReadRecord, MultiBarcodeRecordContext, RecordContext};
use libradicl::writers::RadFileWriter;
use smallvec::smallvec;

// -----------------------------------------------------------------------
// Synthetic RAD file builder
// -----------------------------------------------------------------------

/// Number of reference targets in test data
const NUM_REFS: u64 = 10;
// The real version: quant rejects multi-sample collations written before 0.15.0.
const TEST_VERSION: &str = env!("CARGO_PKG_VERSION");
/// Sample barcode length (bases)
const SAMPLE_BC_LEN: u16 = 8;
/// Cell barcode length (bases)
const CELL_BC_LEN: u16 = 16;
/// UMI length (bases)
const UMI_LEN: u16 = 12;

/// Simple deterministic barcode generator from an index.
fn make_packed_bc(idx: u64, len: u16) -> u64 {
    // Use low bits, masked to the barcode length
    let mask = (1u64 << (2 * len as u64)) - 1;
    // Mix the index a bit so different barcodes don't collide trivially
    idx.wrapping_mul(2654435761) & mask
}

/// Build a multi-barcode RadPrelude and TagMap for test RAD files.
fn make_multi_bc_prelude() -> (RadPrelude, TagMap) {
    let mut ref_names = Vec::new();
    for i in 0..NUM_REFS {
        ref_names.push(format!("gene_{}", i));
    }

    let hdr = RadHeader {
        version: libradicl::header::SpecVersion::Legacy,
        is_paired: 0,
        ref_count: NUM_REFS,
        ref_names,
        num_chunks: 0, // backpatched by RadFileWriter
    };

    // File-level tags: num_barcodes, b0len, b1len, ulen, known_rad_type
    let mut file_tags = TagSection::new_with_label(TagSectionLabel::FileTags);
    file_tags.add_tag_desc(TagDesc::new(
        "num_barcodes".to_string(),
        RadType::Int(RadIntId::U16),
    ));
    file_tags.add_tag_desc(TagDesc::new(
        "b0len".to_string(),
        RadType::Int(RadIntId::U16),
    ));
    file_tags.add_tag_desc(TagDesc::new(
        "b1len".to_string(),
        RadType::Int(RadIntId::U16),
    ));
    file_tags.add_tag_desc(TagDesc::new(
        "ulen".to_string(),
        RadType::Int(RadIntId::U16),
    ));
    file_tags.add_tag_desc(TagDesc::new("known_rad_type".to_string(), RadType::String));

    // Read-level tags: b0 (sample), b1 (cell), u (UMI)
    let mut read_tags = TagSection::new_with_label(TagSectionLabel::ReadTags);
    read_tags.add_tag_desc(TagDesc::new("b0".to_string(), RadType::Int(RadIntId::U32)));
    read_tags.add_tag_desc(TagDesc::new("b1".to_string(), RadType::Int(RadIntId::U32)));
    read_tags.add_tag_desc(TagDesc::new("u".to_string(), RadType::Int(RadIntId::U32)));

    // Alignment-level tags
    let mut aln_tags = TagSection::new_with_label(TagSectionLabel::AlignmentTags);
    aln_tags.add_tag_desc(TagDesc::new(
        "compressed_ori_refid".to_string(),
        RadType::Int(RadIntId::U32),
    ));

    let prelude = RadPrelude {
        hdr,
        file_tags,
        read_tags,
        aln_tags,
    };

    // File-level tag values
    let mut file_tag_map = TagMap::with_keyset(&prelude.file_tags.tags);
    file_tag_map.add(TagValue::U16(2)); // num_barcodes
    file_tag_map.add(TagValue::U16(SAMPLE_BC_LEN)); // b0len
    file_tag_map.add(TagValue::U16(CELL_BC_LEN)); // b1len
    file_tag_map.add(TagValue::U16(UMI_LEN)); // ulen
    file_tag_map.add(TagValue::String("sc_rna_multi_bc".to_string())); // known_rad_type

    (prelude, file_tag_map)
}

/// Create a synthetic multi-barcode RAD file.
///
/// Creates `num_samples` samples, each with `cells_per_sample` cells,
/// each with `reads_per_cell` reads. All reads map to a single reference.
fn create_synthetic_multi_bc_rad(
    path: &Path,
    num_samples: usize,
    cells_per_sample: usize,
    reads_per_cell: usize,
    sample_barcodes: &[u64],
) -> anyhow::Result<MultiBarcodeRecordContext> {
    create_synthetic_multi_bc_rad_with_shared_cells(
        path,
        num_samples,
        cells_per_sample,
        reads_per_cell,
        sample_barcodes,
        false,
    )
}

/// Create a synthetic multi-barcode RAD file with optional shared cell barcodes across samples.
fn create_synthetic_multi_bc_rad_with_shared_cells(
    path: &Path,
    num_samples: usize,
    cells_per_sample: usize,
    reads_per_cell: usize,
    sample_barcodes: &[u64],
    share_cell_barcodes_across_samples: bool,
) -> anyhow::Result<MultiBarcodeRecordContext> {
    let (prelude, file_tag_map) = make_multi_bc_prelude();

    let ctx = MultiBarcodeRecordContext::get_context_from_tag_section(
        &prelude.file_tags,
        &prelude.read_tags,
        &prelude.aln_tags,
    )?;

    let file = File::create(path)?;
    let mut fw = RadFileWriter::new(file, &prelude, &file_tag_map)?;

    // Generate chunks. Each chunk contains all reads for one cell.
    // We interleave samples so records are NOT pre-sorted by sample.
    for cell_idx in 0..cells_per_sample {
        for (sample_idx, sample_bc) in sample_barcodes
            .iter()
            .copied()
            .enumerate()
            .take(num_samples)
        {
            let cell_seed = if share_cell_barcodes_across_samples {
                cell_idx as u64
            } else {
                (sample_idx * 1000 + cell_idx) as u64
            };
            let cell_bc = make_packed_bc(cell_seed, CELL_BC_LEN);

            let mut reads = Vec::with_capacity(reads_per_cell);
            for read_idx in 0..reads_per_cell {
                let umi = make_packed_bc(
                    (sample_idx * 100000 + cell_idx * 100 + read_idx) as u64,
                    UMI_LEN,
                );
                let ref_id = (read_idx % NUM_REFS as usize) as u32;
                reads.push(MultiBarcodeReadRecord {
                    barcodes: smallvec![sample_bc, cell_bc],
                    umi,
                    dirs: vec![true],
                    refs: vec![ref_id],
                });
            }

            let chunk = Chunk::<MultiBarcodeReadRecord> {
                nbytes: 0, // computed by write_chunk
                nrec: reads.len() as u32,
                reads,
            };
            fw.write_chunk(&chunk, &ctx)?;
        }
    }

    fw.finalize()?;
    Ok(ctx)
}

/// Write a sample barcode list file (one nucleotide sequence per line).
fn write_sample_bc_list(path: &Path, barcodes: &[u64], bc_len: u16) -> anyhow::Result<()> {
    let mut f = BufWriter::new(File::create(path)?);
    for &bc in barcodes {
        // Convert packed barcode back to nucleotide string
        let seq = packed_to_nuc(bc, bc_len as usize);
        writeln!(f, "{}", seq)?;
    }
    Ok(())
}

fn write_named_sample_bc_list(
    path: &Path,
    entries: &[(&str, u64)],
    bc_len: u16,
) -> anyhow::Result<()> {
    let mut f = BufWriter::new(File::create(path)?);
    for (name, bc) in entries {
        let seq = packed_to_nuc(*bc, bc_len as usize);
        writeln!(f, "{}\t{}", seq, name)?;
    }
    Ok(())
}

/// Write a transcript-to-gene map: one line per reference target, formatted by
/// the caller. The three maps the tests need differ only in that line.
fn write_tg_map_with<F: Fn(usize) -> String>(path: &Path, line: F) -> anyhow::Result<()> {
    let mut f = BufWriter::new(File::create(path)?);
    for i in 0..NUM_REFS as usize {
        writeln!(f, "{}", line(i))?;
    }
    Ok(())
}

fn write_tg_map(path: &Path) -> anyhow::Result<()> {
    write_tg_map_with(path, |i| format!("gene_{i}\tgene_{i}"))
}

fn make_test_logger() -> slog::Logger {
    let decorator = slog_term::PlainDecorator::new(slog_term::TestStdoutWriter);
    let drain = slog_term::CompactFormat::new(decorator).build();
    let drain = std::sync::Mutex::new(drain);
    let drain = slog::Fuse::new(drain);
    slog::Logger::root(drain, slog::o!())
}

/// Parse `featureDump.txt` using its downstream-facing ten-column schema.
///
/// This deliberately checks both row width and numeric field types. A missing
/// `sample_name` field would shift the remaining columns and fail this parser,
/// matching the compatibility guarantee that these integration tests need to
/// enforce without depending on a particular dataframe implementation.
fn parse_feature_dump_with_typed_schema(path: &Path) -> std::collections::HashSet<String> {
    const EXPECTED_HEADER: [&str; 10] = [
        "CB",
        "sample_name",
        "CorrectedReads",
        "MappedReads",
        "DeduplicatedReads",
        "MappingRate",
        "DedupRate",
        "MeanByMax",
        "NumGenesExpressed",
        "NumGenesOverMean",
    ];

    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .has_headers(true)
        .flexible(false)
        .from_path(path)
        .expect("featureDump.txt must open as tab-separated data");

    let header = reader
        .headers()
        .expect("featureDump.txt must contain a valid header");
    assert_eq!(
        header.iter().collect::<Vec<_>>(),
        EXPECTED_HEADER,
        "featureDump.txt header does not match the downstream schema"
    );

    let mut sample_names = std::collections::HashSet::new();
    for result in reader.records() {
        let record = result.expect("featureDump.txt rows must have exactly ten fields");
        assert_eq!(record.len(), EXPECTED_HEADER.len());
        assert!(!record[0].is_empty(), "CB must be a non-empty string");
        assert!(
            !record[1].is_empty(),
            "sample_name must be a non-empty string"
        );

        record[2]
            .parse::<u64>()
            .expect("CorrectedReads must be an unsigned integer");
        record[3]
            .parse::<u64>()
            .expect("MappedReads must be an unsigned integer");
        for (index, name) in [
            (4, "DeduplicatedReads"),
            (5, "MappingRate"),
            (6, "DedupRate"),
            (7, "MeanByMax"),
        ] {
            record[index]
                .parse::<f64>()
                .unwrap_or_else(|_| panic!("{name} must be numeric"));
        }
        record[8]
            .parse::<u64>()
            .expect("NumGenesExpressed must be an unsigned integer");
        record[9]
            .parse::<u64>()
            .expect("NumGenesOverMean must be an unsigned integer");

        sample_names.insert(record[1].to_owned());
    }

    sample_names
}

/// Convert a 2-bit packed barcode to a nucleotide string.
fn packed_to_nuc(packed: u64, len: usize) -> String {
    let bases = ['A', 'C', 'G', 'T'];
    let mut s = String::with_capacity(len);
    for i in 0..len {
        let shift = 2 * (len - 1 - i);
        let code = ((packed >> shift) & 3) as usize;
        s.push(bases[code]);
    }
    s
}

// -----------------------------------------------------------------------
// Tests
// -----------------------------------------------------------------------

/// Test that we can create and read back a synthetic multi-barcode RAD file.
#[test]
fn test_synthetic_rad_roundtrip() {
    let tmp = tempfile::tempdir().unwrap();
    let rad_path = tmp.path().join("map.rad");

    let sample_bcs = vec![
        make_packed_bc(100, SAMPLE_BC_LEN),
        make_packed_bc(200, SAMPLE_BC_LEN),
    ];
    let num_samples = 2;
    let cells_per_sample = 3;
    let reads_per_cell = 5;

    let ctx = create_synthetic_multi_bc_rad(
        &rad_path,
        num_samples,
        cells_per_sample,
        reads_per_cell,
        &sample_bcs,
    )
    .unwrap();

    // Read it back
    let file = File::open(&rad_path).unwrap();
    let mut reader = BufReader::new(file);
    let prelude = RadPrelude::from_bytes(&mut reader).unwrap();
    let file_tag_map = prelude
        .file_tags
        .parse_tags_from_bytes(&mut reader)
        .unwrap();

    // Verify header
    let expected_chunks = (num_samples * cells_per_sample) as u64;
    assert_eq!(prelude.hdr.num_chunks, expected_chunks);
    assert_eq!(prelude.hdr.ref_count, NUM_REFS);

    // Verify file tags
    let num_bc: u16 = file_tag_map
        .get("num_barcodes")
        .unwrap()
        .try_into()
        .unwrap();
    assert_eq!(num_bc, 2);
    let b0len: u16 = file_tag_map.get("b0len").unwrap().try_into().unwrap();
    assert_eq!(b0len, SAMPLE_BC_LEN);
    let b1len: u16 = file_tag_map.get("b1len").unwrap().try_into().unwrap();
    assert_eq!(b1len, CELL_BC_LEN);

    // Read all chunks and verify record counts
    let mut total_reads = 0u64;
    let mut sample_bc_counts: HashMap<u64, u64> = HashMap::new();
    for _ in 0..expected_chunks {
        let c = Chunk::<MultiBarcodeReadRecord>::from_bytes(&mut reader, &ctx);
        assert_eq!(c.nrec, reads_per_cell as u32);
        for read in &c.reads {
            total_reads += 1;
            let sample_bc = read.barcodes[0];
            *sample_bc_counts.entry(sample_bc).or_insert(0) += 1;
        }
    }

    assert_eq!(
        total_reads,
        (num_samples * cells_per_sample * reads_per_cell) as u64,
    );
    // Each sample should have cells_per_sample * reads_per_cell reads
    for &bc in &sample_bcs {
        assert_eq!(
            *sample_bc_counts.get(&bc).unwrap_or(&0),
            (cells_per_sample * reads_per_cell) as u64,
        );
    }
}

/// Test the generate-permit-list step for multi-barcode data.
#[test]
fn test_multi_bc_generate_permit_list() {
    use alevin_fry::cellfilter::{CellFilterMethod, generate_permit_list};
    use alevin_fry::prog_opts::{GenPermitListOpts, SampleCorrectionMode};
    use bio_types::strand::Strand;

    let tmp = tempfile::tempdir().unwrap();
    let rad_dir = tmp.path().join("rad");
    std::fs::create_dir_all(&rad_dir).unwrap();
    let output_dir = tmp.path().join("output");
    std::fs::create_dir_all(&output_dir).unwrap();

    let sample_bcs = vec![
        make_packed_bc(100, SAMPLE_BC_LEN),
        make_packed_bc(200, SAMPLE_BC_LEN),
    ];
    let num_samples = 2;
    let cells_per_sample = 5;
    let reads_per_cell = 10;

    // Create RAD file
    let rad_path = rad_dir.join("map.rad");
    create_synthetic_multi_bc_rad(
        &rad_path,
        num_samples,
        cells_per_sample,
        reads_per_cell,
        &sample_bcs,
    )
    .unwrap();

    // Write sample barcode list
    let sample_list_path = tmp.path().join("sample_barcodes.txt");
    write_sample_bc_list(&sample_list_path, &sample_bcs, SAMPLE_BC_LEN).unwrap();

    // Setup logger
    let log = make_test_logger();

    // Run generate-permit-list
    let gpl_opts = GenPermitListOpts::builder()
        .input_dir(&rad_dir)
        .output_dir(&output_dir)
        .fmeth(CellFilterMethod::ForceCells(cells_per_sample))
        .expected_ori(Strand::Unknown)
        .version("test")
        .threads(1)
        .velo_mode(false)
        .cmdline("test")
        .log(&log)
        .sample_bc_list(Some(sample_list_path))
        .sample_names(None)
        .sample_correction_mode(SampleCorrectionMode::Exact)
        .build();

    let total_cells = generate_permit_list(gpl_opts).unwrap();
    assert!(
        total_cells > 0,
        "expected at least some cells to be retained"
    );

    // Verify outputs
    assert!(output_dir.join("sample_permit_map.bin").exists());
    assert!(output_dir.join("sample_info.json").exists());
    assert!(output_dir.join("generate_permit_list.json").exists());

    // Check sample_info.json
    let info_file = File::open(output_dir.join("sample_info.json")).unwrap();
    let info: serde_json::Value = serde_json::from_reader(info_file).unwrap();
    assert_eq!(info["num_samples"].as_u64().unwrap(), num_samples as u64);
    assert_eq!(info["num_barcodes"].as_u64().unwrap(), 2);
    assert!(info["matched_reads"].as_u64().unwrap() > 0);

    // Check per-sample permit maps exist
    let samples = info["samples"].as_array().unwrap();
    for entry in samples {
        let name = entry["name"].as_str().unwrap();
        let sample_dir = output_dir.join(format!("sample_{}", name));
        // At least one sample should have permit maps
        if entry["num_cells"].as_u64().unwrap() > 0 {
            assert!(
                sample_dir.join("permit_map.bin").exists(),
                "permit_map.bin should exist for sample {} with cells",
                name
            );
            assert!(
                sample_dir.join("permit_freq.bin").exists(),
                "permit_freq.bin should exist for sample {} with cells",
                name
            );
        }
    }
}

#[test]
fn sample_frequency_defers_only_ambiguous_pairs_and_collation_replays_decision() {
    use alevin_fry::barcode_correction::BarcodeNeighborhood;
    use alevin_fry::cellfilter::{CellFilterMethod, generate_permit_list};
    use alevin_fry::collate::collate;
    use alevin_fry::correction_plan::CorrectionPlan;
    use alevin_fry::prog_opts::{GenPermitListOpts, SampleCorrectionMode};
    use bio_types::strand::Strand;

    let tmp = tempfile::tempdir().unwrap();
    let rad_dir = tmp.path().join("rad");
    let output_dir = tmp.path().join("output");
    std::fs::create_dir_all(&rad_dir).unwrap();
    std::fs::create_dir_all(&output_dir).unwrap();

    // Raw sample 1 is one substitution from both retained samples 0 and 2.
    // Frozen exact priors (100 versus 1, with pseudocount one) make sample 0
    // exceed the 97.5% threshold, so its ten pairs must be deferred then
    // replayed into sample 0.
    let retained_samples = [0_u64, 2_u64];
    let ambiguous_sample = 1_u64;
    let rejected_sample = 5_u64;
    let cell = make_packed_bc(17, CELL_BC_LEN);
    let (prelude, file_tag_map) = make_multi_bc_prelude();
    let context = MultiBarcodeRecordContext::get_context_from_tag_section(
        &prelude.file_tags,
        &prelude.read_tags,
        &prelude.aln_tags,
    )
    .unwrap();
    let file = File::create(rad_dir.join("map.rad")).unwrap();
    let mut writer = RadFileWriter::new(file, &prelude, &file_tag_map).unwrap();
    for (sample, count) in [
        (retained_samples[0], 100),
        (retained_samples[1], 1),
        (ambiguous_sample, 10),
        (rejected_sample, 5),
    ] {
        let reads = (0..count)
            .map(|umi| MultiBarcodeReadRecord {
                barcodes: smallvec![sample, cell],
                umi,
                dirs: vec![true],
                refs: vec![0],
            })
            .collect::<Vec<_>>();
        writer
            .write_chunk(
                &Chunk::<MultiBarcodeReadRecord> {
                    nbytes: 0,
                    nrec: count as u32,
                    reads,
                },
                &context,
            )
            .unwrap();
    }
    writer.finalize().unwrap();

    let sample_list = tmp.path().join("samples.txt");
    write_sample_bc_list(&sample_list, &retained_samples, SAMPLE_BC_LEN).unwrap();
    let log = make_test_logger();
    let opts = GenPermitListOpts::builder()
        .input_dir(&rad_dir)
        .output_dir(&output_dir)
        .fmeth(CellFilterMethod::ForceCells(1))
        .expected_ori(Strand::Unknown)
        .version(TEST_VERSION)
        .threads(2)
        .velo_mode(false)
        .cmdline("test")
        .log(&log)
        .sample_bc_list(Some(sample_list))
        .sample_names(None)
        .sample_correction_mode(SampleCorrectionMode::Frequency)
        .sample_bc_neighborhood(BarcodeNeighborhood::HammingOne)
        .build();
    assert_eq!(generate_permit_list(opts).unwrap(), 2);

    let info: serde_json::Value =
        serde_json::from_reader(File::open(output_dir.join("sample_info.json")).unwrap()).unwrap();
    assert_eq!(info["sample_routing"]["exact"], 101);
    assert_eq!(info["sample_routing"]["deferred"], 10);
    assert_eq!(info["sample_routing"]["deferred_accepted"], 10);
    assert_eq!(info["sample_routing"]["deferred_rejected"], 0);
    assert_eq!(info["sample_routing"]["immediate_rejected"], 5);
    assert!(info["sample_routing"]["spill_runs"].as_u64().unwrap() >= 1);
    assert_eq!(info["matched_reads"], 111);
    assert_eq!(info["unmatched_reads"], 5);

    let plan = CorrectionPlan::read_from(&output_dir.join("correction_plan.bin")).unwrap();
    assert!(plan.sample_corrections.iter().any(|entry| {
        entry.observed == ambiguous_sample && entry.corrected == retained_samples[0]
    }));
    assert!(std::fs::read_dir(&output_dir).unwrap().all(|entry| {
        !entry
            .unwrap()
            .file_name()
            .to_string_lossy()
            .contains(".af-correction-")
    }));

    collate(
        output_dir.clone(),
        &rad_dir,
        2,
        1_000,
        ChunkCodec::None,
        "test",
        TEST_VERSION,
        &log,
    )
    .unwrap();
    let manifest =
        CollationManifest::read_from_file(&output_dir.join("collation_manifest.bin")).unwrap();
    assert_eq!(manifest.sample_groups.len(), 2);
    assert_eq!(
        manifest
            .sample_groups
            .iter()
            .find(|group| group.key == retained_samples[0])
            .unwrap()
            .num_records,
        110
    );
    assert_eq!(
        manifest
            .sample_groups
            .iter()
            .find(|group| group.key == retained_samples[1])
            .unwrap()
            .num_records,
        1
    );
}

#[test]
fn filtered_multi_metadata_preserves_exact_reads_and_plan_is_thread_invariant() {
    use alevin_fry::cellfilter::{CellFilterMethod, generate_permit_list};
    use alevin_fry::correction_plan::CorrectionPlan;
    use alevin_fry::prog_opts::{GenPermitListOpts, SampleCorrectionMode};
    use bio_types::strand::Strand;

    let tmp = tempfile::tempdir().unwrap();
    let rad_dir = tmp.path().join("rad");
    std::fs::create_dir_all(&rad_dir).unwrap();

    let sample = 0_u64;
    let retained_cell = 0_u64;
    let rescued_cell = 1_u64;
    let (prelude, file_tag_map) = make_multi_bc_prelude();
    let context = MultiBarcodeRecordContext::get_context_from_tag_section(
        &prelude.file_tags,
        &prelude.read_tags,
        &prelude.aln_tags,
    )
    .unwrap();
    let file = File::create(rad_dir.join("map.rad")).unwrap();
    let mut writer = RadFileWriter::new(file, &prelude, &file_tag_map).unwrap();
    for (cell, count) in [(retained_cell, 10_u32), (rescued_cell, 3_u32)] {
        let reads = (0..count)
            .map(|umi| MultiBarcodeReadRecord {
                barcodes: smallvec![sample, cell],
                umi: u64::from(umi),
                dirs: vec![true],
                refs: vec![0],
            })
            .collect();
        writer
            .write_chunk(
                &Chunk::<MultiBarcodeReadRecord> {
                    nbytes: 0,
                    nrec: count,
                    reads,
                },
                &context,
            )
            .unwrap();
    }
    writer.finalize().unwrap();

    let sample_list = tmp.path().join("samples.txt");
    write_sample_bc_list(&sample_list, &[sample], SAMPLE_BC_LEN).unwrap();
    let log = make_test_logger();
    let mut plan_bytes = Vec::new();
    for threads in [2, 3] {
        let output_dir = tmp.path().join(format!("output-{threads}"));
        let opts = GenPermitListOpts::builder()
            .input_dir(&rad_dir)
            .output_dir(&output_dir)
            .fmeth(CellFilterMethod::ForceCells(1))
            .expected_ori(Strand::Unknown)
            .version(TEST_VERSION)
            .threads(threads)
            .velo_mode(false)
            .cmdline("test")
            .log(&log)
            .sample_bc_list(Some(sample_list.clone()))
            .sample_names(None)
            .sample_correction_mode(SampleCorrectionMode::Exact)
            .build();
        assert_eq!(generate_permit_list(opts).unwrap(), 1);

        let info: serde_json::Value =
            serde_json::from_reader(File::open(output_dir.join("sample_info.json")).unwrap())
                .unwrap();
        assert_eq!(info["samples"][0]["num_reads"], 10);
        assert_eq!(info["samples"][0]["collatable_reads"], 13);

        let plan = CorrectionPlan::read_from(&output_dir.join("correction_plan.bin")).unwrap();
        assert_eq!(plan.cell_scopes[0].corrections.len(), 2);
        plan_bytes.push(std::fs::read(output_dir.join("correction_plan.bin")).unwrap());
    }
    assert_eq!(plan_bytes[0], plan_bytes[1]);
}

/// Run `generate-permit-list` on a two-sample synthetic RAD, returning the
/// scratch directory along with its `rad` and permit-list output directories.
fn two_sample_permit_list() -> (tempfile::TempDir, std::path::PathBuf, std::path::PathBuf) {
    use alevin_fry::cellfilter::{CellFilterMethod, generate_permit_list};
    use alevin_fry::prog_opts::{GenPermitListOpts, SampleCorrectionMode};
    use bio_types::strand::Strand;

    let tmp = tempfile::tempdir().unwrap();
    let rad_dir = tmp.path().join("rad");
    std::fs::create_dir_all(&rad_dir).unwrap();
    let output_dir = tmp.path().join("output");

    let sample_bcs = vec![
        make_packed_bc(100, SAMPLE_BC_LEN),
        make_packed_bc(200, SAMPLE_BC_LEN),
    ];
    let sample_entries = [("sample_a", sample_bcs[0]), ("sample_b", sample_bcs[1])];
    create_synthetic_multi_bc_rad_with_shared_cells(
        &rad_dir.join("map.rad"),
        sample_bcs.len(),
        4,
        8,
        &sample_bcs,
        true,
    )
    .unwrap();
    let sample_list_path = tmp.path().join("sample_barcodes.tsv");
    write_named_sample_bc_list(&sample_list_path, &sample_entries, SAMPLE_BC_LEN).unwrap();

    let log = make_test_logger();
    let gpl_opts = GenPermitListOpts::builder()
        .input_dir(&rad_dir)
        .output_dir(&output_dir)
        .fmeth(CellFilterMethod::ForceCells(4))
        .expected_ori(Strand::Unknown)
        .version(TEST_VERSION)
        .threads(2)
        .velo_mode(false)
        .cmdline("test")
        .log(&log)
        .sample_bc_list(Some(sample_list_path))
        .sample_names(None)
        .sample_correction_mode(SampleCorrectionMode::Exact)
        .build();
    generate_permit_list(gpl_opts).unwrap();
    (tmp, rad_dir, output_dir)
}

/// Collate a permit-list directory that is expected to be rejected, returning
/// the error message.
fn collate_error(output_dir: &Path, rad_dir: &Path) -> String {
    let err = alevin_fry::collate::collate(
        output_dir.to_path_buf(),
        rad_dir,
        2,
        1_000,
        ChunkCodec::None,
        "test",
        TEST_VERSION,
        &make_test_logger(),
    )
    .expect_err("collate should reject this permit-list directory");
    format!("{err:#}")
}

#[test]
fn test_multi_bc_collate_rejects_missing_sample_permit_freq() {
    let (_tmp, rad_dir, output_dir) = two_sample_permit_list();
    let freq_path = output_dir.join("sample_sample_b").join("permit_freq.bin");
    std::fs::remove_file(&freq_path).unwrap();

    let message = collate_error(&output_dir, &rad_dir);
    assert!(
        message.contains(&freq_path.display().to_string()),
        "error should name the missing file: {message}"
    );
}

#[test]
fn test_multi_bc_collate_rejects_permit_list_with_no_cells() {
    let (_tmp, rad_dir, output_dir) = two_sample_permit_list();
    // What generate-permit-list records when it skips every sample: zero cells
    // and no per-sample permit files.
    let info_path = output_dir.join("sample_info.json");
    let mut info: serde_json::Value =
        serde_json::from_reader(File::open(&info_path).unwrap()).unwrap();
    for sample in info["samples"].as_array_mut().unwrap() {
        sample["num_cells"] = 0.into();
        let name = sample["name"].as_str().unwrap();
        std::fs::remove_dir_all(output_dir.join(format!("sample_{name}"))).unwrap();
    }
    serde_json::to_writer(File::create(&info_path).unwrap(), &info).unwrap();

    let message = collate_error(&output_dir, &rad_dir);
    assert!(
        message.contains("no cell barcodes") && message.contains(&output_dir.display().to_string()),
        "error should say which directory holds no cells: {message}"
    );
}

#[test]
fn test_multi_bc_collate_rejects_newer_sample_permit_freq_version() {
    let (_tmp, rad_dir, output_dir) = two_sample_permit_list();
    let freq_path = output_dir.join("sample_sample_a").join("permit_freq.bin");
    let mut bytes = std::fs::read(&freq_path).unwrap();
    let newer = 2_u64; // one past the current permit file version
    bytes[..8].copy_from_slice(&newer.to_le_bytes());
    std::fs::write(&freq_path, bytes).unwrap();

    let message = collate_error(&output_dir, &rad_dir);
    assert!(
        message.contains(&format!("version {newer}")),
        "error should report the unsupported version: {message}"
    );
}

#[test]
fn test_multi_bc_collate_and_quant_preserve_sample_cell_identity() {
    use alevin_fry::cellfilter::{CellFilterMethod, generate_permit_list};
    use alevin_fry::collate::collate;
    use alevin_fry::prog_opts::{GenPermitListOpts, QuantOpts, SampleCorrectionMode};
    use alevin_fry::quant::{ResolutionStrategy, SplicedAmbiguityModel, quantify};
    use bio_types::strand::Strand;
    use std::collections::HashSet;

    let tmp = tempfile::tempdir().unwrap();
    let rad_dir = tmp.path().join("rad");
    std::fs::create_dir_all(&rad_dir).unwrap();
    let output_dir = tmp.path().join("output");
    std::fs::create_dir_all(&output_dir).unwrap();
    let quant_dir = tmp.path().join("quant");

    let sample_bcs = vec![
        make_packed_bc(100, SAMPLE_BC_LEN),
        make_packed_bc(200, SAMPLE_BC_LEN),
    ];
    let sample_entries = [("sample_a", sample_bcs[0]), ("sample_b", sample_bcs[1])];
    let num_samples = sample_bcs.len();
    let cells_per_sample = 4;
    let reads_per_cell = 8;

    let rad_path = rad_dir.join("map.rad");
    create_synthetic_multi_bc_rad_with_shared_cells(
        &rad_path,
        num_samples,
        cells_per_sample,
        reads_per_cell,
        &sample_bcs,
        true,
    )
    .unwrap();

    let sample_list_path = tmp.path().join("sample_barcodes.tsv");
    write_named_sample_bc_list(&sample_list_path, &sample_entries, SAMPLE_BC_LEN).unwrap();

    let tg_map_path = tmp.path().join("tg_map.tsv");
    write_tg_map(&tg_map_path).unwrap();

    let log = make_test_logger();
    let gpl_opts = GenPermitListOpts::builder()
        .input_dir(&rad_dir)
        .output_dir(&output_dir)
        .fmeth(CellFilterMethod::ForceCells(cells_per_sample))
        .expected_ori(Strand::Unknown)
        .version(TEST_VERSION)
        .threads(2)
        .velo_mode(false)
        .cmdline("test")
        .log(&log)
        .sample_bc_list(Some(sample_list_path))
        .sample_names(None)
        .sample_correction_mode(SampleCorrectionMode::Exact)
        .build();
    let total_cells = generate_permit_list(gpl_opts).unwrap();
    assert_eq!(total_cells, (num_samples * cells_per_sample) as u64);

    // Older GPL outputs predate correction_plan.bin. Collation must retain
    // its documented Hamming-1 Unique compatibility path for those outputs.
    std::fs::remove_file(output_dir.join("correction_plan.bin")).unwrap();

    collate(
        output_dir.clone(),
        &rad_dir,
        2,
        1_000,
        ChunkCodec::None,
        "test",
        TEST_VERSION,
        &log,
    )
    .unwrap();

    let collated_path = output_dir.join("map.collated.rad");
    let collated_file = File::open(&collated_path).unwrap();
    let mut collated_reader = BufReader::new(collated_file);
    let collated_prelude = RadPrelude::from_bytes(&mut collated_reader).unwrap();
    let _collated_ftm = collated_prelude
        .file_tags
        .parse_tags_from_bytes(&mut collated_reader)
        .unwrap();
    assert_eq!(
        collated_prelude.hdr.num_chunks,
        (num_samples * cells_per_sample) as u64
    );
    let collated_context = collated_prelude
        .get_record_context::<MultiBarcodeRecordContext>()
        .unwrap();
    let manifest =
        CollationManifest::read_from_file(&output_dir.join("collation_manifest.bin")).unwrap();
    let mut chunk_index = 0_u64;
    for (sample_ordinal, group) in manifest.sample_groups.iter().enumerate() {
        assert_eq!(group.chunk_start, chunk_index);
        for _ in 0..group.num_chunks {
            let chunk = Chunk::<MultiBarcodeReadRecord>::from_bytes(
                &mut collated_reader,
                &collated_context,
            );
            assert!(
                chunk
                    .reads
                    .iter()
                    .all(|record| record.barcodes[0] == sample_ordinal as u64),
                "sample chunks are not physically contiguous"
            );
            chunk_index += 1;
        }
    }
    assert_eq!(chunk_index, collated_prelude.hdr.num_chunks);

    let quant_opts = QuantOpts::builder()
        .input_dir(&output_dir)
        .tg_map(&tg_map_path)
        .output_dir(&quant_dir)
        .num_threads(2)
        .num_bootstraps(0)
        .init_uniform(false)
        .summary_stat(false)
        .dump_eq(false)
        .resolution(ResolutionStrategy::Trivial)
        .pug_exact_umi(false)
        .sa_model(SplicedAmbiguityModel::WinnerTakeAll)
        .small_thresh(0)
        .large_graph_thresh(0)
        .filter_list(None)
        .cmdline("test")
        .version(TEST_VERSION)
        .log(&log)
        .build();
    quantify(quant_opts).unwrap();

    let rows =
        std::fs::read_to_string(quant_dir.join("alevin").join("quants_mat_rows.txt")).unwrap();
    let row_labels: Vec<&str> = rows.lines().collect();
    let unique_rows: HashSet<&str> = row_labels.iter().copied().collect();
    assert_eq!(row_labels.len(), num_samples * cells_per_sample);
    assert_eq!(unique_rows.len(), row_labels.len());
    assert!(row_labels.iter().any(|r| r.starts_with("sample_a_")));
    assert!(row_labels.iter().any(|r| r.starts_with("sample_b_")));
}

#[test]
/// `--dump-molecules` under `quant-probe`: the resolver's labels are
/// reference targets, so the molecule table must
/// project them onto genes as the gene matrix does. With two probes per gene,
/// labelling by target id indexed past the gene names and failed.
fn test_flex_dump_molecules_reports_genes_matching_the_matrix() {
    use alevin_fry::cellfilter::{CellFilterMethod, generate_permit_list};
    use alevin_fry::collate::collate;
    use alevin_fry::prog_opts::{GenPermitListOpts, QuantOpts, SampleCorrectionMode};
    use alevin_fry::quant::{ResolutionStrategy, SplicedAmbiguityModel, quantify};
    use bio_types::strand::Strand;

    let tmp = tempfile::tempdir().unwrap();
    let rad_dir = tmp.path().join("rad");
    std::fs::create_dir_all(&rad_dir).unwrap();
    let output_dir = tmp.path().join("output");
    std::fs::create_dir_all(&output_dir).unwrap();
    let quant_dir = tmp.path().join("quant");

    let sample_bcs = vec![
        make_packed_bc(100, SAMPLE_BC_LEN),
        make_packed_bc(200, SAMPLE_BC_LEN),
    ];
    let sample_entries = [("sample_a", sample_bcs[0]), ("sample_b", sample_bcs[1])];
    let num_samples = sample_bcs.len();
    let cells_per_sample = 4;
    let reads_per_cell = 8;

    let rad_path = rad_dir.join("map.rad");
    create_synthetic_multi_bc_rad_with_shared_cells(
        &rad_path,
        num_samples,
        cells_per_sample,
        reads_per_cell,
        &sample_bcs,
        true,
    )
    .unwrap();

    let sample_list_path = tmp.path().join("sample_barcodes.tsv");
    write_named_sample_bc_list(&sample_list_path, &sample_entries, SAMPLE_BC_LEN).unwrap();

    let tg_map_path = tmp.path().join("tg_map.tsv");
    {
        // two probes (reference targets) per gene
        let mut f = BufWriter::new(File::create(&tg_map_path).unwrap());
        for i in 0..NUM_REFS {
            writeln!(f, "gene_{}\tG{}", i, i / 2).unwrap();
        }
    }

    let log = make_test_logger();
    let gpl_opts = GenPermitListOpts::builder()
        .input_dir(&rad_dir)
        .output_dir(&output_dir)
        .fmeth(CellFilterMethod::ForceCells(cells_per_sample))
        .expected_ori(Strand::Unknown)
        .version(TEST_VERSION)
        .threads(2)
        .velo_mode(false)
        .cmdline("test")
        .log(&log)
        .sample_bc_list(Some(sample_list_path))
        .sample_names(None)
        .sample_correction_mode(SampleCorrectionMode::Exact)
        .build();
    let total_cells = generate_permit_list(gpl_opts).unwrap();
    assert_eq!(total_cells, (num_samples * cells_per_sample) as u64);

    // Older GPL outputs predate correction_plan.bin. Collation must retain
    // its documented Hamming-1 Unique compatibility path for those outputs.
    std::fs::remove_file(output_dir.join("correction_plan.bin")).unwrap();

    collate(
        output_dir.clone(),
        &rad_dir,
        2,
        1_000,
        ChunkCodec::None,
        "test",
        TEST_VERSION,
        &log,
    )
    .unwrap();

    let quant_opts = QuantOpts::builder()
        .input_dir(&output_dir)
        .tg_map(&tg_map_path)
        .output_dir(&quant_dir)
        .num_threads(2)
        .num_bootstraps(0)
        .init_uniform(false)
        .summary_stat(false)
        .dump_eq(false)
        .resolution(ResolutionStrategy::Trivial)
        .pug_exact_umi(false)
        .sa_model(SplicedAmbiguityModel::WinnerTakeAll)
        .small_thresh(0)
        .large_graph_thresh(0)
        .filter_list(None)
        .dump_molecules(true)
        .probe_level(true)
        .cmdline("test")
        .version(TEST_VERSION)
        .log(&log)
        .build();
    quantify(quant_opts).unwrap();

    // Assigned molecules per gene, from the table, equal the matrix column sums.
    use arrow_array::cast::AsArray;
    use arrow_array::types::Int32Type;
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
    let alevin = quant_dir.join("alevin");
    let genes: Vec<String> = std::fs::read_to_string(alevin.join("quants_mat_cols.txt"))
        .unwrap()
        .lines()
        .map(str::to_string)
        .collect();
    let mut from_matrix = vec![0f64; genes.len()];
    let mtx = std::fs::read_to_string(alevin.join("quants_mat.mtx")).unwrap();
    for line in mtx.lines().filter(|l| !l.starts_with('%')).skip(1) {
        let v: Vec<&str> = line.split_whitespace().collect();
        from_matrix[v[1].parse::<usize>().unwrap() - 1] += v[2].parse::<f64>().unwrap();
    }
    let reader = ParquetRecordBatchReaderBuilder::try_new(
        File::open(alevin.join("molecules.parquet")).unwrap(),
    )
    .unwrap()
    .build()
    .unwrap();
    let mut from_table = vec![0f64; genes.len()];
    for batch in reader.map(Result::unwrap) {
        let feature = batch
            .column_by_name("feature")
            .unwrap()
            .as_dictionary::<Int32Type>();
        let names = feature.values().as_string::<i32>();
        let status = batch
            .column_by_name("status")
            .unwrap()
            .as_dictionary::<Int32Type>();
        let statuses = status.values().as_string::<i32>();
        for row in 0..batch.num_rows() {
            if statuses.value(status.keys().value(row) as usize) != "assigned" {
                continue;
            }
            let name = names.value(feature.keys().value(row) as usize);
            from_table[genes.iter().position(|g| g == name).unwrap()] += 1.0;
        }
    }
    assert!(from_matrix.iter().sum::<f64>() > 0.0);
    assert_eq!(from_table, from_matrix);
}

/// Regression test for COMBINE-lab/simpleaf#195.
///
/// The bug: collate.rs used to write the *sparse plate index* `sample_idx`
/// (a position in the chemistry's full sample-BC list, e.g. 0..384 for 10x
/// Flex v2) into each record's `barcodes[0]`.  But quant.rs builds a
/// *densely packed* `sample_names: Vec<String>` of length = number of
/// present samples and indexes that Vec directly with `barcodes[0]`.  When
/// the wells actually used in a run don't occupy contiguous positions
/// 0..N, the high sidxs miss the dense Vec, `sample_name` becomes None,
/// the row is written with 9 fields instead of 10, and downstream Polars
/// parsing in af-anndata infers `sample_name` as Int64 and crashes on
/// the first real string value.
///
/// This test wires up a sample BC list with **8 entries** but generates
/// reads for only positions **{0, 3, 7}** (non-contiguous), then runs the
/// full generate_permit_list → collate → quantify pipeline and asserts
/// three invariant families:
///
/// 1. Field-shape: every row of featureDump.txt has exactly 10 fields.
/// 2. Identity: all three expected sample names appear in
///    quants_mat_rows.txt.
/// 3. Typed-schema compatibility: all ten columns parse with their downstream
///    string and numeric types, and `sample_name` contains exactly the three
///    expected values.
#[test]
fn test_multi_bc_quant_handles_sparse_sample_positions() {
    use alevin_fry::cellfilter::{CellFilterMethod, generate_permit_list};
    use alevin_fry::collate::collate;
    use alevin_fry::prog_opts::{GenPermitListOpts, QuantOpts, SampleCorrectionMode};
    use alevin_fry::quant::{ResolutionStrategy, SplicedAmbiguityModel, quantify};
    use bio_types::strand::Strand;
    use std::collections::HashSet;

    let tmp = tempfile::tempdir().unwrap();
    let rad_dir = tmp.path().join("rad");
    std::fs::create_dir_all(&rad_dir).unwrap();
    let output_dir = tmp.path().join("output");
    std::fs::create_dir_all(&output_dir).unwrap();
    let quant_dir = tmp.path().join("quant");

    // 8-entry "plate" — only positions {0, 3, 7} will actually have reads,
    // mimicking a user-multiplexed run on a small subset of chemistry wells.
    let all_bcs: Vec<u64> = (0..8u64)
        .map(|i| make_packed_bc(100 + i * 37, SAMPLE_BC_LEN))
        .collect();
    let names: Vec<String> = (0..8).map(|i| format!("sample_{:02}", i)).collect();
    let sample_entries: Vec<(&str, u64)> = names
        .iter()
        .map(|s| s.as_str())
        .zip(all_bcs.iter().copied())
        .collect();

    // Positions used for the synthetic reads.  These MUST be non-contiguous
    // and include at least one value > num_present_samples - 1 (here, > 2)
    // to actually trigger the bug.
    let used_positions: [usize; 3] = [0, 3, 7];
    let used_bcs: Vec<u64> = used_positions.iter().map(|&p| all_bcs[p]).collect();
    let expected_sample_names: HashSet<String> =
        used_positions.iter().map(|&p| names[p].clone()).collect();
    let num_used = used_bcs.len();
    let cells_per_sample = 4;
    let reads_per_cell = 8;

    // RAD records exist only for the used positions' BCs.
    let rad_path = rad_dir.join("map.rad");
    create_synthetic_multi_bc_rad_with_shared_cells(
        &rad_path,
        num_used,
        cells_per_sample,
        reads_per_cell,
        &used_bcs,
        true,
    )
    .unwrap();

    // Sample BC list includes ALL 8 entries — generate_permit_list will
    // iterate over the full plate, find reads only for positions 0/3/7,
    // and emit sample_info.json with sparse coverage.
    let sample_list_path = tmp.path().join("sample_barcodes.tsv");
    write_named_sample_bc_list(&sample_list_path, &sample_entries, SAMPLE_BC_LEN).unwrap();

    let tg_map_path = tmp.path().join("tg_map.tsv");
    write_tg_map(&tg_map_path).unwrap();

    let log = make_test_logger();
    let gpl_opts = GenPermitListOpts::builder()
        .input_dir(&rad_dir)
        .output_dir(&output_dir)
        .fmeth(CellFilterMethod::ForceCells(cells_per_sample))
        .expected_ori(Strand::Unknown)
        .version(TEST_VERSION)
        .threads(2)
        .velo_mode(false)
        .cmdline("test")
        .log(&log)
        .sample_bc_list(Some(sample_list_path))
        .sample_names(None)
        .sample_correction_mode(SampleCorrectionMode::Exact)
        .build();
    let total_cells = generate_permit_list(gpl_opts).unwrap();
    assert_eq!(total_cells, (num_used * cells_per_sample) as u64);

    collate(
        output_dir.clone(),
        &rad_dir,
        2,
        1_000,
        ChunkCodec::None,
        "test",
        TEST_VERSION,
        &log,
    )
    .unwrap();

    let quant_opts = QuantOpts::builder()
        .input_dir(&output_dir)
        .tg_map(&tg_map_path)
        .output_dir(&quant_dir)
        .num_threads(2)
        .num_bootstraps(0)
        .init_uniform(false)
        .summary_stat(false)
        .dump_eq(false)
        .resolution(ResolutionStrategy::Trivial)
        .pug_exact_umi(false)
        .sa_model(SplicedAmbiguityModel::WinnerTakeAll)
        .small_thresh(0)
        .large_graph_thresh(0)
        .filter_list(None)
        .cmdline("test")
        .version(TEST_VERSION)
        .log(&log)
        .build();
    quantify(quant_opts).unwrap();

    // ---- Assertion family 1: field-shape ----
    // Every featureDump.txt row (including header) must have 10 tab-separated
    // fields.  Pre-fix, ~2/3 of rows had 9 fields.
    let feat_dump_path = quant_dir.join("featureDump.txt");
    let feat_dump_text = std::fs::read_to_string(&feat_dump_path).unwrap();
    let mut field_counts: HashSet<usize> = HashSet::new();
    let mut total_data_rows = 0usize;
    for (i, line) in feat_dump_text.lines().enumerate() {
        let nf = line.split('\t').count();
        field_counts.insert(nf);
        if i > 0 {
            total_data_rows += 1;
        }
    }
    assert_eq!(
        field_counts,
        HashSet::from([10]),
        "featureDump.txt has rows with non-10 field counts (field counts seen: {:?})",
        field_counts
    );
    assert_eq!(
        total_data_rows,
        num_used * cells_per_sample,
        "expected {} featureDump rows, found {}",
        num_used * cells_per_sample,
        total_data_rows
    );

    // ---- Assertion family 2: identity (row labels match expected samples) ----
    let rows =
        std::fs::read_to_string(quant_dir.join("alevin").join("quants_mat_rows.txt")).unwrap();
    let row_labels: Vec<&str> = rows.lines().collect();
    assert_eq!(row_labels.len(), num_used * cells_per_sample);
    for n in &expected_sample_names {
        let prefix = format!("{}_", n);
        assert!(
            row_labels.iter().any(|r| r.starts_with(&prefix)),
            "no rows in quants_mat_rows.txt prefixed with {:?} (rows: {:?})",
            prefix,
            row_labels
        );
    }

    // ---- Assertion family 3: typed downstream-schema compatibility ----
    let observed_names = parse_feature_dump_with_typed_schema(&feat_dump_path);
    assert_eq!(
        observed_names, expected_sample_names,
        "sample_name values mismatch — expected {:?}, got {:?}",
        expected_sample_names, observed_names
    );
}

/// End-to-end Flex v2 smoke test for issue #195 against real subset data.
///
/// This test is `#[ignore]` by default — it requires pre-staged inputs
/// (a mapped multi-barcode RAD directory, the cached Flex v2 sample BC
/// list, and a t2g map).  Run it with:
///
/// ```text
/// AF_TEST_FLEXV2_RAD=/path/to/rad_dir \
/// AF_TEST_FLEXV2_SAMPLE_BC_LIST=/path/to/737K-flex-v2.txt \
/// AF_TEST_FLEXV2_TG_MAP=/path/to/t2g.tsv \
/// cargo test -p alevin-fry --test multi_barcode_integration -- \
///     --ignored flexv2_real_data --nocapture
/// ```
///
/// Staging the RAD directory (one-time, outside this test):
/// 1. Subset the Flex v2 FASTQs (e.g. with `zcat | head -n 4000000`) so
///    only reads from a small number of wells appear.  The fastest way is
///    to use a sample of `/scratch2/rob/read_data/10x_flexv2/`.
/// 2. Run `simpleaf workflow` (or piscem directly) to produce a
///    multi-barcode `map.rad` against a Flex v2 index.
/// 3. Point AF_TEST_FLEXV2_RAD at the directory containing that map.rad.
///
/// The test does NOT hard-code which wells are present — it reads
/// sample_info.json after generate_permit_list to learn which wells got
/// non-zero reads, then asserts those wells all appear as sample_name
/// values in featureDump.txt.  Bug pre-fix: only the *first* such well
/// appears; this test fails with a "missing sample names" assertion.
#[test]
#[ignore]
fn test_multi_bc_quant_flexv2_real_data() {
    use alevin_fry::cellfilter::{CellFilterMethod, generate_permit_list};
    use alevin_fry::collate::collate;
    use alevin_fry::prog_opts::{
        GenPermitListOpts, QuantOpts, SampleBarcodeOri, SampleCorrectionMode,
    };
    use alevin_fry::quant::{ResolutionStrategy, SplicedAmbiguityModel, quantify};
    use bio_types::strand::Strand;
    use std::collections::HashSet;
    use std::path::PathBuf;

    let rad_dir = match std::env::var("AF_TEST_FLEXV2_RAD") {
        Ok(v) => PathBuf::from(v),
        Err(_) => {
            eprintln!(
                "Skipping flexv2_real_data: AF_TEST_FLEXV2_RAD unset \
                 (point it at a pre-staged Flex v2 map.rad directory)"
            );
            return;
        }
    };
    let sample_bc_list = match std::env::var("AF_TEST_FLEXV2_SAMPLE_BC_LIST") {
        Ok(v) => PathBuf::from(v),
        Err(_) => {
            eprintln!("Skipping flexv2_real_data: AF_TEST_FLEXV2_SAMPLE_BC_LIST unset");
            return;
        }
    };
    let tg_map_path = match std::env::var("AF_TEST_FLEXV2_TG_MAP") {
        Ok(v) => PathBuf::from(v),
        Err(_) => {
            eprintln!("Skipping flexv2_real_data: AF_TEST_FLEXV2_TG_MAP unset");
            return;
        }
    };
    if !rad_dir.join("map.rad").exists() {
        eprintln!(
            "Skipping flexv2_real_data: {} does not contain map.rad",
            rad_dir.display()
        );
        return;
    }
    // 10x Flex v2 sample barcodes appear reverse-complemented relative to the
    // published whitelist, so the orientation must be "reverse" for that
    // chemistry.  Controlled by an env var (default "forward") so the test
    // also works for forward-orientation chemistries.
    let sample_bc_ori = match std::env::var("AF_TEST_FLEXV2_SAMPLE_BC_ORI")
        .unwrap_or_else(|_| "forward".to_string())
        .to_ascii_lowercase()
        .as_str()
    {
        "reverse" | "rc" => SampleBarcodeOri::Reverse,
        _ => SampleBarcodeOri::Forward,
    };

    let tmp = tempfile::tempdir().unwrap();
    let output_dir = tmp.path().join("output");
    std::fs::create_dir_all(&output_dir).unwrap();
    let quant_dir = tmp.path().join("quant");

    let log = make_test_logger();
    let gpl_opts = GenPermitListOpts::builder()
        .input_dir(&rad_dir)
        .output_dir(&output_dir)
        // ForceCells with a generous cap — the data drives the actual count.
        .fmeth(CellFilterMethod::ForceCells(10_000))
        .expected_ori(Strand::Unknown)
        .version(TEST_VERSION)
        .threads(4)
        .velo_mode(false)
        .cmdline("test_flexv2_real_data")
        .log(&log)
        .sample_bc_list(Some(sample_bc_list))
        .sample_names(None)
        .sample_correction_mode(SampleCorrectionMode::Exact)
        .sample_bc_ori(sample_bc_ori)
        .build();
    generate_permit_list(gpl_opts).expect("generate_permit_list failed");

    // Discover the wells that actually have reads from sample_info.json.
    // For #195 to manifest, the cached BC list must contain entries for
    // wells the data does NOT use — typical for the 384-entry Flex v2 file.
    let sample_info: serde_json::Value =
        serde_json::from_reader(std::fs::File::open(output_dir.join("sample_info.json")).unwrap())
            .unwrap();
    let expected_sample_names: HashSet<String> = sample_info["samples"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|e| e["num_reads"].as_u64().unwrap_or(0) > 0)
        .map(|e| e["name"].as_str().unwrap().to_string())
        .collect();
    eprintln!(
        "Flexv2 real-data test: {} wells have reads ({:?})",
        expected_sample_names.len(),
        expected_sample_names
    );
    assert!(
        !expected_sample_names.is_empty(),
        "no wells with reads — the input RAD likely has no sample matches",
    );

    collate(
        output_dir.clone(),
        &rad_dir,
        4,
        100_000,
        ChunkCodec::None,
        "test_flexv2_real_data",
        TEST_VERSION,
        &log,
    )
    .expect("collate failed");

    let quant_opts = QuantOpts::builder()
        .input_dir(&output_dir)
        .tg_map(&tg_map_path)
        .output_dir(&quant_dir)
        .num_threads(4)
        .num_bootstraps(0)
        .init_uniform(false)
        .summary_stat(false)
        .dump_eq(false)
        .resolution(ResolutionStrategy::CellRangerLike)
        .pug_exact_umi(false)
        .sa_model(SplicedAmbiguityModel::WinnerTakeAll)
        .small_thresh(0)
        .large_graph_thresh(0)
        .filter_list(None)
        .cmdline("test_flexv2_real_data")
        .version(TEST_VERSION)
        .log(&log)
        .build();
    quantify(quant_opts).expect("quantify failed");

    // ---- Assertion family 1: field-shape ----
    let feat_dump_path = quant_dir.join("featureDump.txt");
    let feat_dump_text = std::fs::read_to_string(&feat_dump_path).unwrap();
    let mut field_counts: HashSet<usize> = HashSet::new();
    for line in feat_dump_text.lines() {
        field_counts.insert(line.split('\t').count());
    }
    assert_eq!(
        field_counts,
        HashSet::from([10]),
        "featureDump.txt has mixed-width rows (field counts: {:?})",
        field_counts
    );

    // ---- Assertion family 2: identity ----
    // Every well that had reads in sample_info.json should appear as a
    // row prefix in quants_mat_rows.txt (multi-sample naming is
    // "{sample_name}_{cell_barcode}").
    let rows =
        std::fs::read_to_string(quant_dir.join("alevin").join("quants_mat_rows.txt")).unwrap();
    let row_labels: Vec<&str> = rows.lines().collect();
    for n in &expected_sample_names {
        let prefix = format!("{}_", n);
        assert!(
            row_labels.iter().any(|r| r.starts_with(&prefix)),
            "no rows in quants_mat_rows.txt prefixed with {:?} \
             (sample present in sample_info.json with non-zero reads)",
            prefix
        );
    }

    // ---- Assertion family 3: typed downstream-schema compatibility ----
    let observed = parse_feature_dump_with_typed_schema(&feat_dump_path);
    assert_eq!(
        observed, expected_sample_names,
        "featureDump.txt sample_name values do not match sample_info.json non-zero wells"
    );
}

/// Test the collation manifest roundtrip.
#[test]
fn test_collation_manifest_roundtrip() {
    use libradicl::collation::{CollationManifest, SampleGroup};

    let tmp = tempfile::tempdir().unwrap();
    let manifest_path = tmp.path().join("collation_manifest.bin");

    let mut manifest = CollationManifest::new(vec!["sample".to_string(), "cell".to_string()]);
    manifest.add_sample_group(SampleGroup {
        key: 0x1234,
        name: Some("sample_A".to_string()),
        chunk_start: 0,
        num_chunks: 100,
        num_records: 50000,
    });
    manifest.add_sample_group(SampleGroup {
        key: 0x5678,
        name: Some("sample_B".to_string()),
        chunk_start: 100,
        num_chunks: 80,
        num_records: 40000,
    });

    manifest.write_to_file(&manifest_path).unwrap();

    let restored = CollationManifest::read_from_file(&manifest_path).unwrap();
    assert_eq!(restored.levels.len(), 2);
    assert_eq!(restored.sample_groups.len(), 2);
    assert_eq!(restored.sample_groups[0].name, Some("sample_A".to_string()));
    assert_eq!(restored.sample_groups[1].num_chunks, 80);
    assert_eq!(restored.total_chunks(), 180);
    assert_eq!(restored.total_records(), 90000);
}

/// Test reading from the real Flex RAD file (if available)
#[test]
fn test_read_real_flex_rad() {
    let rad_path = std::path::Path::new("flex_data/map_output3/map.rad");
    if !rad_path.exists() {
        eprintln!("Skipping test_read_real_flex_rad: RAD file not found");
        return;
    }

    let f = std::fs::File::open(rad_path).unwrap();
    let mut reader = std::io::BufReader::new(f);

    let prelude = libradicl::header::RadPrelude::from_bytes(&mut reader).unwrap();
    let _ftm = prelude
        .file_tags
        .parse_tags_from_bytes(&mut reader)
        .unwrap();

    let ctx = prelude
        .get_record_context::<libradicl::record::MultiBarcodeRecordContext>()
        .unwrap();
    eprintln!("Context: {:?}", ctx);

    // Read first chunk
    let chunk = libradicl::chunk::Chunk::<MultiBarcodeReadRecord>::from_bytes(&mut reader, &ctx);
    eprintln!(
        "Chunk: nbytes={}, nrec={}, reads.len()={}",
        chunk.nbytes,
        chunk.nrec,
        chunk.reads.len()
    );

    assert!(chunk.nrec > 0, "First chunk should have records");
    assert_eq!(
        chunk.reads.len(),
        chunk.nrec as usize,
        "reads.len() should match nrec"
    );

    let r = &chunk.reads[0];
    eprintln!(
        "First read: barcodes={:?}, umi={}, refs={:?}",
        r.barcodes.as_slice(),
        r.umi,
        r.refs
    );
    assert_eq!(
        r.barcodes.len(),
        2,
        "Should have 2 barcodes (sample + cell)"
    );
}

/// Build a RAD in which every cell is *tiny* and every UMI is gene-ambiguous.
///
/// Each read carries two references belonging to different genes, so no UMI in
/// the file can ever be assigned to a single gene. `cr-like` must therefore
/// discard all of them, while an EM strategy must spread the mass fractionally.
/// That difference is the whole point of the test, and it only shows up if the
/// requested resolution strategy is actually the one that runs.
fn create_ambiguous_tiny_cell_rad(
    path: &Path,
    num_cells: usize,
    reads_per_cell: usize,
    sample_bc: u64,
) -> anyhow::Result<MultiBarcodeRecordContext> {
    let (prelude, file_tag_map) = make_multi_bc_prelude();
    let ctx = MultiBarcodeRecordContext::get_context_from_tag_section(
        &prelude.file_tags,
        &prelude.read_tags,
        &prelude.aln_tags,
    )?;

    let file = File::create(path)?;
    let mut fw = RadFileWriter::new(file, &prelude, &file_tag_map)?;

    for cell_idx in 0..num_cells {
        let cell_bc = make_packed_bc(cell_idx as u64, CELL_BC_LEN);
        let mut reads = Vec::with_capacity(reads_per_cell);
        for read_idx in 0..reads_per_cell {
            let umi = make_packed_bc((cell_idx * 100 + read_idx) as u64, UMI_LEN);
            // two distinct genes per read => permanently gene-ambiguous UMI
            let r1 = (read_idx % NUM_REFS as usize) as u32;
            let r2 = ((read_idx + 1) % NUM_REFS as usize) as u32;
            reads.push(MultiBarcodeReadRecord {
                barcodes: smallvec![sample_bc, cell_bc],
                umi,
                dirs: vec![true, true],
                refs: vec![r1, r2],
            });
        }
        let chunk = Chunk::<MultiBarcodeReadRecord> {
            nbytes: 0,
            nrec: reads.len() as u32,
            reads,
        };
        fw.write_chunk(&chunk, &ctx)?;
    }
    fw.finalize()?;
    Ok(ctx)
}

/// The tiny-cell fast path must only ever stand in for `cr-like`.
///
/// Regression test for the case where cells below `--small-thresh` were
/// resolved by the fast path regardless of `--resolution`, so `parsimony-em`
/// silently produced `cr-like` output for them and gene-ambiguous UMIs were
/// discarded instead of being spread by EM.
///
/// Asserts three things, on cells small enough to take the fast path:
///   1. the fast path is actually taken by default, and says so in quant.json;
///   2. `--small-thresh 0` turns it off;
///   3. with it off, `parsimony-em` recovers UMI mass that the fast path drops
///      -- i.e. the strategy the user asked for is the one that ran.
#[test]
fn tiny_cell_fast_path_does_not_override_requested_resolution() {
    use alevin_fry::cellfilter::{CellFilterMethod, generate_permit_list};
    use alevin_fry::collate::collate;
    use alevin_fry::prog_opts::{GenPermitListOpts, QuantOpts, SampleCorrectionMode};
    use alevin_fry::quant::{ResolutionStrategy, SplicedAmbiguityModel, quantify};
    use bio_types::strand::Strand;

    let tmp = tempfile::tempdir().unwrap();
    let rad_dir = tmp.path().join("rad");
    std::fs::create_dir_all(&rad_dir).unwrap();
    let output_dir = tmp.path().join("output");
    std::fs::create_dir_all(&output_dir).unwrap();

    let sample_bc = make_packed_bc(100, SAMPLE_BC_LEN);
    let sample_entries = [("sample_a", sample_bc)];
    let num_cells = 4;
    // Comfortably below the default --small-thresh of 100.
    let reads_per_cell = 8;

    create_ambiguous_tiny_cell_rad(
        &rad_dir.join("map.rad"),
        num_cells,
        reads_per_cell,
        sample_bc,
    )
    .unwrap();

    let sample_list_path = tmp.path().join("sample_barcodes.tsv");
    write_named_sample_bc_list(&sample_list_path, &sample_entries, SAMPLE_BC_LEN).unwrap();
    let tg_map_path = tmp.path().join("tg_map.tsv");
    write_tg_map(&tg_map_path).unwrap();

    let log = make_test_logger();
    let gpl_opts = GenPermitListOpts::builder()
        .input_dir(&rad_dir)
        .output_dir(&output_dir)
        .fmeth(CellFilterMethod::ForceCells(num_cells))
        .expected_ori(Strand::Unknown)
        .version(TEST_VERSION)
        .threads(2)
        .velo_mode(false)
        .cmdline("test")
        .log(&log)
        .sample_bc_list(Some(sample_list_path))
        .sample_names(None)
        .sample_correction_mode(SampleCorrectionMode::Exact)
        .build();
    generate_permit_list(gpl_opts).unwrap();

    collate(
        output_dir.clone(),
        &rad_dir,
        2,
        1_000,
        ChunkCodec::None,
        "test",
        TEST_VERSION,
        &log,
    )
    .unwrap();

    // Run quant once per (resolution, small_thresh) combination and return
    // (total UMI mass, number of cells that took the tiny-cell path).
    let run = |name: &str, res: ResolutionStrategy, small_thresh: usize| -> (f64, usize) {
        let quant_dir = tmp.path().join(name);
        let quant_opts = QuantOpts::builder()
            .input_dir(&output_dir)
            .tg_map(&tg_map_path)
            .output_dir(&quant_dir)
            .num_threads(2)
            .num_bootstraps(0)
            .init_uniform(false)
            .summary_stat(false)
            .dump_eq(false)
            .resolution(res)
            .pug_exact_umi(false)
            .sa_model(SplicedAmbiguityModel::WinnerTakeAll)
            .small_thresh(small_thresh)
            .large_graph_thresh(0)
            .filter_list(None)
            .cmdline("test")
            .version(TEST_VERSION)
            .log(&log)
            .build();
        quantify(quant_opts).unwrap();

        let mtx = std::fs::read_to_string(quant_dir.join("alevin").join("quants_mat.mtx")).unwrap();
        let mass: f64 = mtx
            .lines()
            .filter(|l| !l.starts_with('%'))
            .skip(1) // dimension line
            .filter_map(|l| l.split_whitespace().nth(2))
            .filter_map(|v| v.parse::<f64>().ok())
            .sum();

        let meta: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(quant_dir.join("quant.json")).unwrap())
                .unwrap();
        let tiny = meta["num_tiny_cell_resolved"].as_u64().unwrap() as usize;
        assert_eq!(
            meta["tiny_cell_resolved_cell_numbers"]
                .as_array()
                .unwrap()
                .len(),
            tiny,
            "the cell-number list and the count must agree"
        );
        assert_eq!(
            meta["quant_options"]["small_thresh"].as_u64().unwrap() as usize,
            small_thresh,
            "quant.json must record the threshold that was actually used"
        );
        (mass, tiny)
    };

    let (crlike_mass, crlike_tiny) = run("q_crlike", ResolutionStrategy::CellRangerLike, 100);
    let (em_fast_mass, em_fast_tiny) = run("q_em_fast", ResolutionStrategy::ParsimonyEm, 100);
    let (em_full_mass, em_full_tiny) = run("q_em_full", ResolutionStrategy::ParsimonyEm, 0);

    // 1. the fast path is taken by default, for every one of these tiny cells
    assert_eq!(
        crlike_tiny, num_cells,
        "all cells are below the threshold, so all should take the fast path"
    );
    assert_eq!(em_fast_tiny, num_cells);

    // 2. --small-thresh 0 disables it
    assert_eq!(
        em_full_tiny, 0,
        "--small-thresh 0 must resolve every cell with the requested strategy"
    );

    // 3. every UMI here is gene-ambiguous, so cr-like discards them all while
    //    EM spreads them -- but only when EM is the code that actually runs.
    assert_eq!(
        crlike_mass, 0.0,
        "cr-like must discard gene-ambiguous UMIs entirely"
    );
    assert!(
        em_full_mass > 0.0,
        "parsimony-em must assign fractional mass to ambiguous UMIs, got {}",
        em_full_mass
    );
    assert!(
        em_full_mass > em_fast_mass,
        "the fast path drops mass that the requested strategy would keep \
         (fast={}, full={}); if these are equal the fast path has silently \
         substituted cr-like for the requested strategy",
        em_fast_mass,
        em_full_mass
    );
}

// -----------------------------------------------------------------------
// Probe-level (Flex) quantification
// -----------------------------------------------------------------------

/// One probe-level input, built per test: a synthetic multi-barcode RAD taken
/// through generate-permit-list and collate. Nothing in the directory says the
/// targets are probes -- that is requested per run, by `probe_level`.
struct FlexFixture {
    _tmp: tempfile::TempDir,
    input_dir: std::path::PathBuf,
    /// Groups the ten reference targets into four genes, so summing the probe
    /// matrix by gene is a real reduction rather than a relabelling.
    tg_map: std::path::PathBuf,
    /// The same grouping in the 3-column (USA) form.
    usa_tg_map: std::path::PathBuf,
    log: slog::Logger,
}

/// Four genes over ten targets: gene_0..2 -> G0, gene_3..5 -> G1, gene_6..8 -> G2, gene_9 -> G3.
const FLEX_NUM_GENES: usize = 4;

fn flex_gene_of(target: usize) -> usize {
    target / 3
}

fn write_grouped_tg_map(path: &Path) -> anyhow::Result<()> {
    write_tg_map_with(path, |i| format!("gene_{i}\tG{}", flex_gene_of(i)))
}

fn write_usa_tg_map(path: &Path) -> anyhow::Result<()> {
    write_tg_map_with(path, |i| {
        let status = if i % 2 == 0 { "S" } else { "U" };
        format!("gene_{i}\tG{}\t{status}", flex_gene_of(i))
    })
}

/// Every read maps to exactly one probe: two reads per probe per cell.
fn build_flex_fixture() -> FlexFixture {
    build_flex_fixture_from(|path, sample_bcs, cells_per_sample| {
        create_synthetic_multi_bc_rad(
            path,
            sample_bcs.len(),
            cells_per_sample,
            2 * NUM_REFS as usize,
            sample_bcs,
        )
        .map(|_| ())
    })
}

/// Reads that map to *two* probes, so the probe axis and the gene axis disagree.
fn build_multi_probe_fixture() -> FlexFixture {
    build_flex_fixture_from(create_multi_probe_rad)
}

fn build_flex_fixture_from<F>(write_rad: F) -> FlexFixture
where
    F: FnOnce(&Path, &[u64], usize) -> anyhow::Result<()>,
{
    build_flex_fixture_with(2, 3, write_rad)
}

/// A fixture over `num_samples` samples of `cells_per_sample` cells, whose RAD
/// `write_rad` writes, taken through generate-permit-list and collate.
fn build_flex_fixture_with<F>(
    num_samples: u64,
    cells_per_sample: usize,
    write_rad: F,
) -> FlexFixture
where
    F: FnOnce(&Path, &[u64], usize) -> anyhow::Result<()>,
{
    use alevin_fry::cellfilter::{CellFilterMethod, generate_permit_list};
    use alevin_fry::collate::collate;
    use alevin_fry::prog_opts::{GenPermitListOpts, SampleCorrectionMode};
    use bio_types::strand::Strand;

    let tmp = tempfile::tempdir().unwrap();
    let rad_dir = tmp.path().join("rad");
    std::fs::create_dir_all(&rad_dir).unwrap();
    let input_dir = tmp.path().join("gpl");
    std::fs::create_dir_all(&input_dir).unwrap();

    let sample_bcs: Vec<u64> = (1..=num_samples)
        .map(|s| make_packed_bc(100 * s, SAMPLE_BC_LEN))
        .collect();
    write_rad(&rad_dir.join("map.rad"), &sample_bcs, cells_per_sample).unwrap();

    let sample_list_path = tmp.path().join("sample_barcodes.txt");
    write_sample_bc_list(&sample_list_path, &sample_bcs, SAMPLE_BC_LEN).unwrap();
    let tg_map = tmp.path().join("grouped_tg_map.tsv");
    write_grouped_tg_map(&tg_map).unwrap();
    let usa_tg_map = tmp.path().join("usa_tg_map.tsv");
    write_usa_tg_map(&usa_tg_map).unwrap();

    let log = make_test_logger();
    let gpl_opts = GenPermitListOpts::builder()
        .input_dir(&rad_dir)
        .output_dir(&input_dir)
        .fmeth(CellFilterMethod::ForceCells(cells_per_sample))
        .expected_ori(Strand::Unknown)
        .version(TEST_VERSION)
        .threads(2)
        .velo_mode(false)
        .cmdline("test")
        .log(&log)
        .sample_bc_list(Some(sample_list_path))
        .sample_names(None)
        .sample_correction_mode(SampleCorrectionMode::Exact)
        .build();
    generate_permit_list(gpl_opts).unwrap();

    collate(
        input_dir.clone(),
        &rad_dir,
        2,
        1_000,
        ChunkCodec::None,
        "test",
        TEST_VERSION,
        &log,
    )
    .unwrap();

    FlexFixture {
        _tmp: tmp,
        input_dir,
        tg_map,
        usa_tg_map,
        log,
    }
}

/// One block of the multi-probe pattern: eight UMIs per cell, four of them
/// mapping to two probes at once.
///
/// | UMI maps to | probe axis | gene axis |
/// |---|---|---|
/// | `[0]`, `[1]`, `[3]`, `[9]` | one probe each | one gene each |
/// | `[0, 1]`, `[1, 2]` | ambiguous (two probes of **G0**) | unambiguous, **G0** |
/// | `[0, 3]`, `[6, 9]` | ambiguous (two genes) | ambiguous (two genes) |
///
/// The middle row is the whole point: those UMIs are a single gene's molecules
/// that the probe axis can no longer attribute to a single feature.
const MULTI_PROBE_PATTERN: [&[u32]; 8] =
    [&[0], &[1], &[3], &[9], &[0, 1], &[1, 2], &[0, 3], &[6, 9]];
/// Twice, so a cell carries more reads than `--min-reads` would ever ask for.
const MULTI_PROBE_BLOCKS: usize = 2;

fn create_multi_probe_rad(
    path: &Path,
    sample_barcodes: &[u64],
    cells_per_sample: usize,
) -> anyhow::Result<()> {
    let (prelude, file_tag_map) = make_multi_bc_prelude();
    let ctx = MultiBarcodeRecordContext::get_context_from_tag_section(
        &prelude.file_tags,
        &prelude.read_tags,
        &prelude.aln_tags,
    )?;
    let mut fw = RadFileWriter::new(File::create(path)?, &prelude, &file_tag_map)?;

    for cell_idx in 0..cells_per_sample {
        for (sample_idx, sample_bc) in sample_barcodes.iter().copied().enumerate() {
            let cell_bc = make_packed_bc((sample_idx * 1000 + cell_idx) as u64, CELL_BC_LEN);
            let mut reads = Vec::new();
            for block in 0..MULTI_PROBE_BLOCKS {
                for (i, refs) in MULTI_PROBE_PATTERN.iter().enumerate() {
                    // distinct per read: each read is its own molecule
                    let umi = make_packed_bc(
                        (sample_idx * 100000 + cell_idx * 1000 + block * 100 + i) as u64,
                        UMI_LEN,
                    );
                    reads.push(MultiBarcodeReadRecord {
                        barcodes: smallvec![sample_bc, cell_bc],
                        umi,
                        dirs: vec![true; refs.len()],
                        refs: refs.to_vec(),
                    });
                }
            }
            let chunk = Chunk::<MultiBarcodeReadRecord> {
                nbytes: 0,
                nrec: reads.len() as u32,
                reads,
            };
            fw.write_chunk(&chunk, &ctx)?;
        }
    }
    fw.finalize()?;
    Ok(())
}

/// One worker, so a cell's row index is reproducible and two runs are directly
/// comparable; `small_thresh` picks between the full resolver and the tiny-cell
/// fast path, both of which reach the probe-to-gene summation.
#[allow(clippy::too_many_arguments)]
fn run_flex_quant(
    fx: &FlexFixture,
    output_dir: &std::path::PathBuf,
    tg_map: &std::path::PathBuf,
    resolution: alevin_fry::quant::ResolutionStrategy,
    probe_mtx: bool,
    num_bootstraps: u32,
    dump_eq: bool,
    small_thresh: usize,
) -> anyhow::Result<()> {
    run_flex_quant_axis(
        fx,
        true,
        output_dir,
        tg_map,
        resolution,
        probe_mtx,
        num_bootstraps,
        dump_eq,
        small_thresh,
    )
}

/// The same run on either axis over the same input directory and the same
/// collated RAD: `probe_level` is the only thing that differs, so a difference
/// between two runs is the axis and only the axis.
#[allow(clippy::too_many_arguments)]
fn run_flex_quant_axis(
    fx: &FlexFixture,
    probe_level: bool,
    output_dir: &std::path::PathBuf,
    tg_map: &std::path::PathBuf,
    resolution: alevin_fry::quant::ResolutionStrategy,
    probe_mtx: bool,
    num_bootstraps: u32,
    dump_eq: bool,
    small_thresh: usize,
) -> anyhow::Result<()> {
    use alevin_fry::prog_opts::QuantOpts;
    use alevin_fry::quant::{SplicedAmbiguityModel, quantify};

    let quant_opts = QuantOpts::builder()
        .input_dir(&fx.input_dir)
        .tg_map(tg_map)
        .output_dir(output_dir)
        .num_threads(1)
        .num_bootstraps(num_bootstraps)
        .init_uniform(false)
        .summary_stat(num_bootstraps > 0)
        .dump_eq(dump_eq)
        .resolution(resolution)
        .probe_level(probe_level)
        .probe_mtx(probe_mtx)
        .pug_exact_umi(false)
        .sa_model(SplicedAmbiguityModel::WinnerTakeAll)
        .small_thresh(small_thresh)
        .large_graph_thresh(0)
        .filter_list(None)
        .cmdline("test")
        .version(TEST_VERSION)
        .log(&fx.log)
        .build();
    quantify(quant_opts)
}

/// Entries of a matrix-market coordinate file, as (row, column, value).
fn read_mtx(path: &Path) -> (usize, usize, Vec<(usize, usize, f64)>) {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('%'));
    let dims: Vec<usize> = lines
        .next()
        .expect("matrix market file has no dimension line")
        .split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect();
    let entries = lines
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            (
                f[0].parse::<usize>().unwrap(),
                f[1].parse::<usize>().unwrap(),
                f[2].parse::<f64>().unwrap(),
            )
        })
        .collect();
    (dims[0], dims[1], entries)
}

/// A matrix keyed by barcode rather than by row number. The RAD reader is
/// parallel, so which cell lands in row 0 varies between runs even with one
/// worker; only the labels make two runs comparable.
fn dense_by_barcode(
    dir: &Path,
    mtx: &str,
    rows_file: &str,
    cols: usize,
) -> HashMap<String, Vec<f64>> {
    let labels: Vec<String> = std::fs::read_to_string(dir.join(rows_file))
        .unwrap()
        .lines()
        .map(str::to_owned)
        .collect();
    let (nrow, ncol, entries) = read_mtx(&dir.join(mtx));
    assert_eq!(
        (nrow, ncol),
        (labels.len(), cols),
        "{mtx} has unexpected dimensions"
    );
    let mut out: HashMap<String, Vec<f64>> = labels
        .iter()
        .map(|b| (b.clone(), vec![0.0; cols]))
        .collect();
    assert_eq!(out.len(), labels.len(), "duplicate barcodes in {rows_file}");
    for (r, c, v) in entries {
        out.get_mut(&labels[r - 1]).unwrap()[c - 1] += v;
    }
    out
}

/// The probe matrix of a run, summed by gene and keyed by barcode.
fn probe_mtx_summed_by_gene(dir: &Path) -> HashMap<String, Vec<f64>> {
    dense_by_barcode(
        dir,
        "probe_quants_mat.mtx",
        "probe_quants_mat_rows.txt",
        NUM_REFS as usize,
    )
    .into_iter()
    .map(|(bc, probes)| {
        let mut genes = vec![0.0; FLEX_NUM_GENES];
        for (target, v) in probes.into_iter().enumerate() {
            genes[flex_gene_of(target)] += v;
        }
        (bc, genes)
    })
    .collect()
}

/// featureDump.txt keyed by its barcode column, for the same reason.
fn feature_dump_by_barcode(output_dir: &Path) -> HashMap<String, String> {
    let text = std::fs::read_to_string(output_dir.join("featureDump.txt")).unwrap();
    let mut lines = text.lines();
    let header = lines.next().expect("featureDump.txt is empty").to_owned();
    let mut out = HashMap::new();
    out.insert("#header".to_string(), header);
    for line in lines.filter(|l| !l.trim().is_empty()) {
        let (bc, rest) = line
            .split_once('\t')
            .expect("featureDump row has one field");
        assert!(
            out.insert(bc.to_string(), rest.to_string()).is_none(),
            "duplicate barcode in featureDump.txt"
        );
    }
    out
}

#[test]
fn flex_gene_matrix_is_the_probe_matrix_summed_by_gene() {
    use alevin_fry::quant::ResolutionStrategy;

    // Both routes into the summation: the full resolver and the tiny-cell fast path.
    for small_thresh in [0usize, 1_000usize] {
        let fx = build_flex_fixture();
        let gene_only = fx.input_dir.parent().unwrap().join("gene_only");
        let with_probe = fx.input_dir.parent().unwrap().join("with_probe");

        run_flex_quant(
            &fx,
            &gene_only,
            &fx.tg_map,
            ResolutionStrategy::CellRangerLike,
            false,
            0,
            false,
            small_thresh,
        )
        .unwrap();
        run_flex_quant(
            &fx,
            &with_probe,
            &fx.tg_map,
            ResolutionStrategy::CellRangerLike,
            true,
            0,
            false,
            small_thresh,
        )
        .unwrap();

        let gene_dir = gene_only.join("alevin");
        let probe_dir = with_probe.join("alevin");

        // The gene matrix is written either way, and asking for the probe matrix
        // does not change it or anything taken from it.
        assert_eq!(
            std::fs::read(gene_dir.join("quants_mat_cols.txt")).unwrap(),
            std::fs::read(probe_dir.join("quants_mat_cols.txt")).unwrap(),
        );
        let gene_without = dense_by_barcode(
            &gene_dir,
            "quants_mat.mtx",
            "quants_mat_rows.txt",
            FLEX_NUM_GENES,
        );
        let gene_with = dense_by_barcode(
            &probe_dir,
            "quants_mat.mtx",
            "quants_mat_rows.txt",
            FLEX_NUM_GENES,
        );
        assert_eq!(
            gene_without, gene_with,
            "the gene matrix differs when --probe-mtx is requested (small_thresh {small_thresh})"
        );
        assert_eq!(
            feature_dump_by_barcode(&gene_only),
            feature_dump_by_barcode(&with_probe),
            "featureDump.txt differs when --probe-mtx is requested"
        );

        // Without the flag there is no probe matrix at all.
        for name in [
            "probe_quants_mat.mtx",
            "probe_quants_mat_cols.txt",
            "probe_quants_mat_rows.txt",
        ] {
            assert!(
                !gene_dir.join(name).exists(),
                "{name} was written without --probe-mtx"
            );
            assert!(
                probe_dir.join(name).exists(),
                "{name} is missing with --probe-mtx"
            );
        }

        // Each matrix loads from its own triple, and the row labels agree.
        assert_eq!(
            std::fs::read_to_string(probe_dir.join("probe_quants_mat_rows.txt")).unwrap(),
            std::fs::read_to_string(probe_dir.join("quants_mat_rows.txt")).unwrap(),
        );
        let probe_cols: Vec<String> =
            std::fs::read_to_string(probe_dir.join("probe_quants_mat_cols.txt"))
                .unwrap()
                .lines()
                .map(str::to_owned)
                .collect();
        let expected_cols: Vec<String> = (0..NUM_REFS).map(|i| format!("gene_{}", i)).collect();
        assert_eq!(
            probe_cols, expected_cols,
            "probe columns in reference order"
        );
        let gene_cols: Vec<String> = std::fs::read_to_string(gene_dir.join("quants_mat_cols.txt"))
            .unwrap()
            .lines()
            .map(str::to_owned)
            .collect();
        assert_eq!(gene_cols.len(), FLEX_NUM_GENES);

        // The claim the feature rests on: the gene matrix is that probe matrix
        // summed by gene, entry for entry.
        assert_eq!(
            probe_mtx_summed_by_gene(&probe_dir),
            gene_with,
            "gene matrix is not the probe matrix summed by gene (small_thresh {small_thresh})"
        );
        assert!(
            gene_with.values().flatten().any(|&v| v > 0.0),
            "the fixture produced no counts, so the comparison is vacuous"
        );
    }
}

/// What the probe axis actually changes, on reads that map to two probes.
///
/// With every read on a single probe, "the gene matrix is the probe matrix summed
/// by gene" holds trivially and the two axes agree. These reads are the case that
/// separates them: a UMI claimed by two probes of *one* gene is ambiguous per
/// probe and unambiguous per gene.
///
/// Per cell the fixture lays down 16 UMIs (see `MULTI_PROBE_PATTERN`), of which 4
/// map to two probes of G0 and 4 to two genes. So, per cell:
///
/// * `cr-like` discards an ambiguous UMI, and on the probe axis that now includes
///   the four single-gene ones: G0 counts 4 instead of 8.
/// * `cr-like-em` spreads it instead, and since both probes belong to G0 the gene
///   total comes back whole: 16 UMIs are counted on either axis.
#[test]
fn probe_axis_differs_from_the_gene_axis_on_reads_that_hit_two_probes() {
    use alevin_fry::quant::ResolutionStrategy;

    // genes are [G0, G1, G2, G3]; see flex_gene_of
    const CR_LIKE_PROBE_AXIS: [f64; FLEX_NUM_GENES] = [4.0, 2.0, 0.0, 2.0];
    const CR_LIKE_GENE_AXIS: [f64; FLEX_NUM_GENES] = [8.0, 2.0, 0.0, 2.0];
    const EM_TOTAL: f64 = 16.0;
    /// The EM stops at a convergence tolerance, so it conserves mass only to
    /// within it (16 comes out as 15.9936 here). This is loose enough not to
    /// chase that and still an order of magnitude tighter than a molecule
    /// gained or lost, which would move a total by at least 0.5.
    const TOL: f64 = 0.05;

    let fx = build_multi_probe_fixture();
    let dir = fx.input_dir.parent().unwrap();

    // cr-like, both routes into the summation: the full resolver and the fast path
    for small_thresh in [0usize, 1_000usize] {
        let probe_axis = dir.join(format!("cr_probe_{small_thresh}"));
        let gene_axis = dir.join(format!("cr_gene_{small_thresh}"));
        run_flex_quant(
            &fx,
            &probe_axis,
            &fx.tg_map,
            ResolutionStrategy::CellRangerLike,
            true,
            0,
            false,
            small_thresh,
        )
        .unwrap();
        run_flex_quant_axis(
            &fx,
            false,
            &gene_axis,
            &fx.tg_map,
            ResolutionStrategy::CellRangerLike,
            false,
            0,
            false,
            small_thresh,
        )
        .unwrap();

        let probe = dense_by_barcode(
            &probe_axis.join("alevin"),
            "quants_mat.mtx",
            "quants_mat_rows.txt",
            FLEX_NUM_GENES,
        );
        let gene = dense_by_barcode(
            &gene_axis.join("alevin"),
            "quants_mat.mtx",
            "quants_mat_rows.txt",
            FLEX_NUM_GENES,
        );
        assert_eq!(
            probe.len(),
            gene.len(),
            "the two axes quantified different cells"
        );
        for (bc, counts) in &probe {
            assert_eq!(
                counts[..],
                CR_LIKE_PROBE_AXIS[..],
                "probe axis, cr-like, small_thresh {small_thresh}, cell {bc}"
            );
            assert_eq!(
                gene[bc][..],
                CR_LIKE_GENE_AXIS[..],
                "gene axis, cr-like, small_thresh {small_thresh}, cell {bc}"
            );
            // the difference is the four single-gene cross-probe UMIs, and only those
            assert!(
                counts[0] < gene[bc][0],
                "the probe axis should lose G0 molecules that the gene axis keeps"
            );
        }
        // and the summation still holds where it is no longer trivial
        assert_eq!(
            probe,
            probe_mtx_summed_by_gene(&probe_axis.join("alevin")),
            "gene matrix != probe matrix summed by gene (cr-like, small_thresh {small_thresh})"
        );
    }

    // cr-like-em, fast path off so the requested strategy is the one that runs
    let probe_axis = dir.join("em_probe");
    let gene_axis = dir.join("em_gene");
    run_flex_quant(
        &fx,
        &probe_axis,
        &fx.tg_map,
        ResolutionStrategy::CellRangerLikeEm,
        true,
        0,
        false,
        0,
    )
    .unwrap();
    run_flex_quant_axis(
        &fx,
        false,
        &gene_axis,
        &fx.tg_map,
        ResolutionStrategy::CellRangerLikeEm,
        false,
        0,
        false,
        0,
    )
    .unwrap();

    let probe = dense_by_barcode(
        &probe_axis.join("alevin"),
        "quants_mat.mtx",
        "quants_mat_rows.txt",
        FLEX_NUM_GENES,
    );
    let gene = dense_by_barcode(
        &gene_axis.join("alevin"),
        "quants_mat.mtx",
        "quants_mat_rows.txt",
        FLEX_NUM_GENES,
    );
    let summed = probe_mtx_summed_by_gene(&probe_axis.join("alevin"));
    for (bc, counts) in &probe {
        let on_gene_axis = &gene[bc];
        for (axis, c) in [("probe", counts), ("gene", on_gene_axis)] {
            // the EM keeps every molecule, on either axis
            assert!(
                (c.iter().sum::<f64>() - EM_TOTAL).abs() < TOL,
                "{axis} axis, cr-like-em, cell {bc}: total {:?}",
                c.iter().sum::<f64>()
            );
            // a UMI two probes of G0 claim stays inside G0, so what G0 loses to
            // ambiguity under cr-like is recovered here
            assert!(
                c[0] >= CR_LIKE_GENE_AXIS[0] - TOL,
                "{axis} axis, cr-like-em, cell {bc}: G0 is {}, expected at least {}",
                c[0],
                CR_LIKE_GENE_AXIS[0]
            );
            // the two-gene UMIs are spread within their pair and nowhere else
            assert!(
                (c[0] + c[1] - 12.0).abs() < TOL,
                "{axis} axis, cell {bc}: G0+G1"
            );
            assert!(
                (c[2] + c[3] - 4.0).abs() < TOL,
                "{axis} axis, cell {bc}: G2+G3"
            );
        }
        for (g, (a, b)) in counts.iter().zip(summed[bc].iter()).enumerate() {
            assert!(
                (a - b).abs() < TOL,
                "gene matrix != probe matrix summed by gene (cr-like-em, cell {bc}, gene {g}): {a} vs {b}"
            );
        }
    }
}

#[test]
fn flex_equivalence_classes_are_keyed_by_probe() {
    use alevin_fry::quant::ResolutionStrategy;
    use std::io::BufRead;

    let fx = build_flex_fixture();
    let out = fx.input_dir.parent().unwrap().join("dump_eq");
    run_flex_quant(
        &fx,
        &out,
        &fx.tg_map,
        ResolutionStrategy::CellRangerLike,
        false,
        0,
        true,
        0,
    )
    .unwrap();

    let path = out.join("alevin").join("gene_eqclass.txt.gz");
    let reader = std::io::BufReader::new(flate2::read::GzDecoder::new(File::open(path).unwrap()));
    let first = reader.lines().next().unwrap().unwrap();
    // The file's first line is its feature count. On the probe axis that is the
    // number of probes, not the four genes the matrix has.
    assert_eq!(first.trim().parse::<usize>().unwrap(), NUM_REFS as usize);

    // The ids are probe ids, so the probe names are written to name them, in
    // reference order, even without --probe-mtx; the rest of the probe-matrix
    // triple is not.
    let alevin = out.join("alevin");
    let probe_cols: Vec<String> = std::fs::read_to_string(alevin.join("probe_quants_mat_cols.txt"))
        .expect("-d at probe level should write probe_quants_mat_cols.txt")
        .lines()
        .map(str::to_owned)
        .collect();
    let expected: Vec<String> = (0..NUM_REFS).map(|i| format!("gene_{i}")).collect();
    assert_eq!(probe_cols, expected);
    for name in ["probe_quants_mat.mtx", "probe_quants_mat_rows.txt"] {
        assert!(
            !alevin.join(name).exists(),
            "{name} was written without --probe-mtx"
        );
    }
}

/// `--probe-mtx` is the probe matrix the gene matrix was summed from, so it only
/// means anything on the probe axis. The CLI cannot produce this combination --
/// the flag is only defined on `quant-probe` -- but the library API can, and a
/// request that cannot be honoured is refused rather than silently dropped.
#[test]
fn probe_mtx_requires_the_probe_axis() {
    use alevin_fry::quant::ResolutionStrategy;

    let fx = build_flex_fixture();
    let dir = fx.input_dir.parent().unwrap();

    let refused = dir.join("gene_axis_probe_mtx");
    let error = run_flex_quant_axis(
        &fx,
        false,
        &refused,
        &fx.tg_map,
        ResolutionStrategy::CellRangerLike,
        true,
        0,
        false,
        0,
    )
    .expect_err("--probe-mtx without the probe axis should be an error")
    .to_string();
    assert!(
        error.contains("requires probe-level quantification"),
        "unexpected error: {error}"
    );

    // Without the flag the same input quantifies on the gene axis as always.
    let accepted = dir.join("gene_axis_default");
    run_flex_quant_axis(
        &fx,
        false,
        &accepted,
        &fx.tg_map,
        ResolutionStrategy::CellRangerLike,
        false,
        0,
        false,
        0,
    )
    .unwrap();
    assert!(
        !accepted
            .join("alevin")
            .join("probe_quants_mat.mtx")
            .exists()
    );
}

#[test]
fn flex_rejects_what_cannot_resolve_per_probe() {
    use alevin_fry::quant::ResolutionStrategy;

    let fx = build_flex_fixture();

    for (resolution, name, counterpart) in [
        (
            ResolutionStrategy::ParsimonyGene,
            "parsimony-gene",
            "parsimony",
        ),
        (
            ResolutionStrategy::ParsimonyGeneEm,
            "parsimony-gene-em",
            "parsimony-em",
        ),
    ] {
        let out = fx.input_dir.parent().unwrap().join(name);
        let error = run_flex_quant(&fx, &out, &fx.tg_map, resolution, false, 0, false, 0)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains(&format!("--resolution {name} is not supported")),
            "unexpected error: {error}"
        );
        assert!(
            error.contains(&format!("Use --resolution {counterpart} instead")),
            "the error should name the counterpart: {error}"
        );
    }

    // A bootstrap is refused rather than dropped: the replicates would report the
    // uncertainty of an allocation the probe axis barely makes.
    let boot = fx.input_dir.parent().unwrap().join("bootstrap");
    let error = run_flex_quant(
        &fx,
        &boot,
        &fx.tg_map,
        ResolutionStrategy::CellRangerLikeEm,
        false,
        20,
        false,
        0,
    )
    .unwrap_err()
    .to_string();
    assert!(
        error.contains("--num-bootstraps is not supported with probe-level quantification"),
        "unexpected error: {error}"
    );
    assert!(
        !boot.join("alevin").join("bootstraps_mean.mtx").exists(),
        "a rejected run must not leave bootstrap matrices behind"
    );

    // A 3-column tg-map asks for USA mode. In a probe set the status column is
    // whether the probe spans an exon-exon junction, not the splicing state of a
    // molecule, so the USA layers would be mislabelled rather than merely unused.
    let usa = fx.input_dir.parent().unwrap().join("usa");
    let error = run_flex_quant(
        &fx,
        &usa,
        &fx.usa_tg_map,
        ResolutionStrategy::CellRangerLike,
        false,
        0,
        false,
        0,
    )
    .unwrap_err()
    .to_string();
    assert!(
        error.contains("3-column (target, gene, status) tg-map is not supported"),
        "unexpected error: {error}"
    );

    // ... and only on the probe axis: the same map on the gene axis is ordinary
    // USA-mode quantification, which this change does not touch.
    let usa_gene = fx.input_dir.parent().unwrap().join("usa_gene_axis");
    run_flex_quant_axis(
        &fx,
        false,
        &usa_gene,
        &fx.usa_tg_map,
        ResolutionStrategy::CellRangerLike,
        false,
        0,
        false,
        0,
    )
    .expect("a 3-column tg-map on the gene axis is USA mode as always");
    assert!(usa_gene.join("alevin").join("quants_mat.mtx").exists());
}

/// featureDump.txt describes the gene matrix, so at probe level its per-cell
/// statistics are taken after the probes are summed into genes.
///
/// Under cr-like each cell of the multi-probe fixture keeps the probes
/// gene_0, gene_1, gene_3 and gene_9 with 2 UMIs each, i.e. G0 = 4, G1 = 2 and
/// G3 = 2. Per gene that is 3 expressed features, mean 8/3, max 4 and one above
/// the mean; per probe it would be 4 features, mean 2, max 2 and none above it.
#[test]
fn flex_feature_dump_counts_genes_not_probes() {
    use alevin_fry::quant::ResolutionStrategy;

    let fx = build_multi_probe_fixture();
    for small_thresh in [0usize, 1_000usize] {
        let out = fx
            .input_dir
            .parent()
            .unwrap()
            .join(format!("fd_{small_thresh}"));
        run_flex_quant(
            &fx,
            &out,
            &fx.tg_map,
            ResolutionStrategy::CellRangerLike,
            false,
            0,
            false,
            small_thresh,
        )
        .unwrap();
        let dump = feature_dump_by_barcode(&out);
        let header: Vec<&str> = dump["#header"].split('\t').skip(1).collect();
        let col = |name: &str| header.iter().position(|h| *h == name).unwrap();
        let rows: Vec<&String> = dump
            .iter()
            .filter(|(bc, _)| *bc != "#header")
            .map(|(_, row)| row)
            .collect();
        assert_eq!(rows.len(), 6, "every cell should be quantified");
        for row in rows {
            let fields: Vec<&str> = row.split('\t').collect();
            let num = |name: &str| fields[col(name)].parse::<f64>().unwrap();
            assert_eq!(num("DeduplicatedReads"), 8.0, "small_thresh {small_thresh}");
            assert_eq!(num("NumGenesExpressed"), 3.0, "small_thresh {small_thresh}");
            assert_eq!(num("NumGenesOverMean"), 1.0, "small_thresh {small_thresh}");
            assert!(
                (num("MeanByMax") - 2.0 / 3.0).abs() < 1e-5,
                "MeanByMax {} (small_thresh {small_thresh})",
                num("MeanByMax")
            );
        }
    }
}

/// trivial and the parsimony strategies also resolve per probe and sum into
/// genes. Every read of the fixture has its own UMI and no two of a cell's UMIs
/// are within Hamming distance 1, so the UMI graph has no edges and these runs
/// pin the per-probe treatment of a read compatible with two probes of G0:
/// trivial and parsimony discard it, as cr-like does, where the gene axis
/// counts it for G0; parsimony-em apportions it within G0, as cr-like-em does.
#[test]
fn flex_trivial_and_parsimony_resolve_per_probe() {
    use alevin_fry::quant::ResolutionStrategy;

    let fx = build_multi_probe_fixture();
    let dir = fx.input_dir.parent().unwrap();
    let gene_matrix = |out: &Path| {
        dense_by_barcode(
            &out.join("alevin"),
            "quants_mat.mtx",
            "quants_mat_rows.txt",
            FLEX_NUM_GENES,
        )
    };
    for (resolution, name) in [
        (ResolutionStrategy::Trivial, "trivial"),
        (ResolutionStrategy::Parsimony, "parsimony"),
        (ResolutionStrategy::ParsimonyEm, "parsimony-em"),
    ] {
        let probe_out = dir.join(format!("{name}_probe"));
        let gene_out = dir.join(format!("{name}_gene"));
        run_flex_quant(&fx, &probe_out, &fx.tg_map, resolution, true, 0, false, 0).unwrap();
        run_flex_quant_axis(
            &fx, false, &gene_out, &fx.tg_map, resolution, false, 0, false, 0,
        )
        .unwrap();
        let probe = gene_matrix(&probe_out);
        let gene = gene_matrix(&gene_out);
        assert_eq!(probe.len(), 6, "{name}: every cell should be quantified");
        assert_eq!(
            probe.len(),
            gene.len(),
            "{name}: the axes quantified different cells"
        );

        let summed = probe_mtx_summed_by_gene(&probe_out.join("alevin"));
        for (bc, counts) in &probe {
            for (g, (a, b)) in counts.iter().zip(summed[bc].iter()).enumerate() {
                assert!(
                    (a - b).abs() < 0.05,
                    "{name}: gene matrix != probe matrix summed by gene (cell {bc}, gene {g}): {a} vs {b}"
                );
            }
            match resolution {
                ResolutionStrategy::Trivial | ResolutionStrategy::Parsimony => {
                    assert_eq!(
                        counts[..],
                        [4.0, 2.0, 0.0, 2.0],
                        "{name} probe axis, cell {bc}"
                    );
                    assert_eq!(
                        gene[bc][..],
                        [8.0, 2.0, 0.0, 2.0],
                        "{name} gene axis, cell {bc}"
                    );
                }
                // as for cr-like-em in
                // probe_axis_differs_from_the_gene_axis_on_reads_that_hit_two_probes:
                // a UMI two probes of G0 claim stays inside G0, and the two-gene UMIs
                // are spread within their pair
                _ => {
                    for (axis, c) in [("probe", counts), ("gene", &gene[bc])] {
                        assert!(
                            (c.iter().sum::<f64>() - 16.0).abs() < 0.05,
                            "{name} {axis} axis, cell {bc}: total of {c:?}"
                        );
                        assert!(
                            c[0] >= 8.0 - 0.05,
                            "{name} {axis} axis, cell {bc}: G0 of {c:?}"
                        );
                        assert!(
                            (c[0] + c[1] - 12.0).abs() < 0.05,
                            "{name} {axis} axis, cell {bc}"
                        );
                        assert!(
                            (c[2] + c[3] - 4.0).abs() < 0.05,
                            "{name} {axis} axis, cell {bc}"
                        );
                    }
                }
            }
        }
    }
}

/// `quant-probe` counts the reads compatible with two or more targets of one
/// gene, which a probe set seldom produces and a transcriptome mostly does, and
/// records the number in quant.json; `quant` does not count them.
///
/// In the multi-probe fixture the reads on [0, 1] and [1, 2] are such reads (two
/// targets of G0), the reads on [0, 3] and [6, 9] are not (two genes): 4 of each
/// cell's 16 reads, 24 over its 6 cells.
#[test]
fn quant_probe_counts_reads_on_two_targets_of_one_gene() {
    use alevin_fry::quant::ResolutionStrategy;

    let recorded = |fx: &FlexFixture, probe_level: bool, name: &str| {
        let out = fx.input_dir.parent().unwrap().join(name);
        run_flex_quant_axis(
            fx,
            probe_level,
            &out,
            &fx.tg_map,
            ResolutionStrategy::CellRangerLike,
            false,
            0,
            false,
            0,
        )
        .unwrap();
        let json: serde_json::Value =
            serde_json::from_reader(File::open(out.join("quant.json")).unwrap()).unwrap();
        json["num_same_gene_multimapping_reads"].clone()
    };

    let multi = build_multi_probe_fixture();
    assert_eq!(recorded(&multi, true, "multi_probe"), serde_json::json!(24));
    assert!(recorded(&multi, false, "multi_gene").is_null());

    let single = build_flex_fixture();
    assert_eq!(
        recorded(&single, true, "single_probe"),
        serde_json::json!(0)
    );
}

/// The warning fires above 10% of reads: on the multi-probe fixture, 25% of reads
/// are on two targets of one gene; on the single-probe fixture, none are.
#[test]
fn quant_probe_warns_when_the_reference_does_not_look_like_a_probe_set() {
    let stderr_of = |fx: &FlexFixture, name: &str| {
        let out = fx.input_dir.parent().unwrap().join(name);
        let output = std::process::Command::new(env!("CARGO_BIN_EXE_alevin-fry"))
            .arg("quant-probe")
            .arg("-i")
            .arg(&fx.input_dir)
            .arg("-m")
            .arg(&fx.tg_map)
            .arg("-o")
            .arg(&out)
            .args(["-t", "2", "-r", "cr-like"])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
        assert!(output.status.success(), "{stderr}");
        stderr
    };
    // only the warning says this; the info line below the threshold does not
    let warning = "If this is a transcriptome, quantify it with `quant` instead.";

    let stderr = stderr_of(&build_multi_probe_fixture(), "multi_probe");
    assert!(stderr.contains(warning), "{stderr}");
    assert!(stderr.contains("25.0% of reads (24 of 96)"), "{stderr}");

    let stderr = stderr_of(&build_flex_fixture(), "single_probe");
    assert!(!stderr.contains(warning), "{stderr}");
}

/// `-r` ignores case on both subcommands. Upper case used to panic: `quant-probe`
/// converted the value case-sensitively, and on both subcommands the defaults
/// that depend on the strategy (--umi-edit-dist, --large-graph-thresh) were
/// matched against the text as typed, so a strategy not in lower case had no
/// --umi-edit-dist, and with one given, `-r PARSIMONY` got a large-graph
/// threshold of 0 rather than 1000.
#[test]
fn resolution_ignores_case() {
    let fx = build_flex_fixture();
    for (sub, axis) in [("quant", "gene"), ("quant-probe", "probe")] {
        for (typed, strategy, large_graph) in [
            ("CR-LIKE", "CellRangerLike", 0),
            ("Parsimony", "Parsimony", 1000),
        ] {
            let out = fx
                .input_dir
                .parent()
                .unwrap()
                .join(format!("{sub}_{typed}"));
            let output = std::process::Command::new(env!("CARGO_BIN_EXE_alevin-fry"))
                .arg(sub)
                .arg("-i")
                .arg(&fx.input_dir)
                .arg("-m")
                .arg(&fx.tg_map)
                .arg("-o")
                .arg(&out)
                .args(["-t", "2", "-r", typed])
                .output()
                .unwrap();
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert!(output.status.success(), "{sub} -r {typed}: {stderr}");
            let json: serde_json::Value =
                serde_json::from_reader(File::open(out.join("quant.json")).unwrap()).unwrap();
            assert_eq!(json["resolution_strategy"], strategy, "{sub} -r {typed}");
            assert_eq!(json["feature_axis"], axis, "{sub} -r {typed}");
            // --umi-edit-dist defaults to 0 for cr-like and to 1 for parsimony,
            // where 1 means the PUG is not exact
            let opts = &json["quant_options"];
            assert_eq!(opts["pug_exact_umi"], false, "{sub} -r {typed}");
            assert_eq!(opts["crlike_umi_edit"], 0, "{sub} -r {typed}");
            assert_eq!(
                opts["large_graph_thresh"], large_graph,
                "{sub} -r {typed}: --large-graph-thresh default"
            );
        }
    }
}

// -----------------------------------------------------------------------
// Ties between probes of one gene
// -----------------------------------------------------------------------

/// A one-sample multi-barcode RAD built from explicit reads, one `(umi, ref)`
/// pair per read, so a UMI can be given reads on several probes. The other
/// writers give every read its own UMI, which no feature axis can tell apart.
fn create_multi_bc_rad_from_reads(
    path: &Path,
    sample_bc: u64,
    cells: &[(u64, Vec<(u64, u32)>)],
) -> anyhow::Result<()> {
    let (prelude, file_tag_map) = make_multi_bc_prelude();
    let ctx = MultiBarcodeRecordContext::get_context_from_tag_section(
        &prelude.file_tags,
        &prelude.read_tags,
        &prelude.aln_tags,
    )?;
    let file = File::create(path)?;
    let mut fw = RadFileWriter::new(file, &prelude, &file_tag_map)?;
    for (cell_bc, cell_reads) in cells {
        let reads: Vec<MultiBarcodeReadRecord> = cell_reads
            .iter()
            .map(|&(umi, ref_id)| MultiBarcodeReadRecord {
                barcodes: smallvec![sample_bc, *cell_bc],
                umi,
                dirs: vec![true],
                refs: vec![ref_id],
            })
            .collect();
        let chunk = Chunk::<MultiBarcodeReadRecord> {
            nbytes: 0, // computed by write_chunk
            nrec: reads.len() as u32,
            reads,
        };
        fw.write_chunk(&chunk, &ctx)?;
    }
    fw.finalize()?;
    Ok(())
}

/// Cells in the tie fixture.
const TIE_CELLS: usize = 2;

/// Each cell holds two UMIs on probes gene_0 and gene_1, which both belong to
/// G0: U1 has one read on each probe (a tie between probes), U2 has two reads
/// on gene_0 and one on gene_1 (no tie).
fn build_tie_fixture() -> FlexFixture {
    let u1 = make_packed_bc(11, UMI_LEN);
    let u2 = make_packed_bc(22, UMI_LEN);
    build_flex_fixture_with(1, TIE_CELLS, |path, sample_bcs, _| {
        let cells: Vec<(u64, Vec<(u64, u32)>)> = (0..TIE_CELLS as u64)
            .map(|c| {
                (
                    make_packed_bc(c + 1, CELL_BC_LEN),
                    vec![(u1, 0), (u1, 1), (u2, 0), (u2, 0), (u2, 1)],
                )
            })
            .collect();
        create_multi_bc_rad_from_reads(path, sample_bcs[0], &cells)
    })
}

/// The gene matrix of a tie-fixture run, one row per cell.
fn tie_gene_rows(out: &Path) -> Vec<Vec<f64>> {
    let rows: Vec<Vec<f64>> = dense_by_barcode(
        &out.join("alevin"),
        "quants_mat.mtx",
        "quants_mat_rows.txt",
        FLEX_NUM_GENES,
    )
    .into_values()
    .collect();
    assert_eq!(rows.len(), TIE_CELLS, "every cell should be quantified");
    rows
}

/// A UMI whose reads tie between two probes of one gene is discarded per probe
/// under cr-like, where `quant` counts it once for the gene; a UMI whose reads
/// favour one probe goes to that probe. No other Flex fixture separates the two
/// axes this way: the synthetic writers give every read its own UMI.
#[test]
fn flex_ties_between_probes_of_one_gene_are_resolved_per_probe() {
    use alevin_fry::quant::ResolutionStrategy;

    let fx = build_tie_fixture();
    let dir = fx.input_dir.parent().unwrap();

    // Both routes into cr-like resolution: the full resolver and the tiny-cell
    // fast path, which applies cr-like rules.
    for small_thresh in [0usize, 1_000usize] {
        // Per probe: U1 ties between gene_0 and gene_1 and is discarded, U2 goes
        // to gene_0, so G0 counts 1.
        let probe_out = dir.join(format!("probe_{small_thresh}"));
        run_flex_quant(
            &fx,
            &probe_out,
            &fx.tg_map,
            ResolutionStrategy::CellRangerLike,
            true,
            0,
            false,
            small_thresh,
        )
        .unwrap();
        for row in tie_gene_rows(&probe_out) {
            assert_eq!(
                row,
                vec![1.0, 0.0, 0.0, 0.0],
                "probe level, small_thresh {small_thresh}"
            );
        }
        for probes in dense_by_barcode(
            &probe_out.join("alevin"),
            "probe_quants_mat.mtx",
            "probe_quants_mat_rows.txt",
            NUM_REFS as usize,
        )
        .into_values()
        {
            assert_eq!(probes[..2], [1.0, 0.0], "U2 should go to gene_0 alone");
        }

        // Per gene: both UMIs are unambiguous for G0, which counts 2.
        let gene_out = dir.join(format!("gene_{small_thresh}"));
        run_flex_quant_axis(
            &fx,
            false,
            &gene_out,
            &fx.tg_map,
            ResolutionStrategy::CellRangerLike,
            false,
            0,
            false,
            small_thresh,
        )
        .unwrap();
        for row in tie_gene_rows(&gene_out) {
            assert_eq!(
                row,
                vec![2.0, 0.0, 0.0, 0.0],
                "gene level, small_thresh {small_thresh}"
            );
        }
    }

    // trivial deduplicates each feature's UMIs separately. Per probe, U1 and U2
    // each have reads on both probes and count once on each: G0 counts 4, where
    // the gene axis merges them and counts 2. (The fast path applies cr-like
    // rules instead, so only the full resolver shows this.)
    for (probe_level, expected) in [(true, 4.0), (false, 2.0)] {
        let out = dir.join(format!("trivial_{probe_level}"));
        run_flex_quant_axis(
            &fx,
            probe_level,
            &out,
            &fx.tg_map,
            ResolutionStrategy::Trivial,
            false,
            0,
            false,
            0,
        )
        .unwrap();
        for row in tie_gene_rows(&out) {
            assert_eq!(
                row,
                vec![expected, 0.0, 0.0, 0.0],
                "trivial, probe level {probe_level}"
            );
        }
    }

    // The EM apportions U1 between its probes instead of discarding it, so it
    // still counts for G0. Only the full resolver runs the EM; the result is
    // approximate because a probe's tiny leftover share is truncated.
    let em = dir.join("probe_em");
    run_flex_quant(
        &fx,
        &em,
        &fx.tg_map,
        ResolutionStrategy::CellRangerLikeEm,
        false,
        0,
        false,
        0,
    )
    .unwrap();
    for row in tie_gene_rows(&em) {
        assert!(
            (row[0] - 2.0).abs() < 0.05 && row[1..] == [0.0, 0.0, 0.0],
            "probe level, cr-like-em: {row:?}"
        );
    }
}

/// `infer` names its output's columns with the quants_mat_cols.txt beside the
/// equivalence classes. After `quant -d` the class ids index those gene names;
/// after `quant-probe -d` they index probe_quants_mat_cols.txt instead, and
/// `infer` refuses them rather than write a probe matrix labelled with gene names.
#[test]
fn infer_refuses_probe_level_equivalence_classes() {
    use std::io::BufRead;

    let fx = build_multi_probe_fixture();
    let root = fx.input_dir.parent().unwrap().to_path_buf();
    let num_lines = |path: &Path| std::fs::read_to_string(path).unwrap().lines().count();
    let num_features = |dir: &Path| {
        let eqc =
            flate2::read::GzDecoder::new(File::open(dir.join("gene_eqclass.txt.gz")).unwrap());
        let mut first = String::new();
        BufReader::new(eqc).read_line(&mut first).unwrap();
        first.trim().parse::<usize>().unwrap()
    };
    let quant = |subcommand: &str| {
        let out = root.join(subcommand);
        let output = std::process::Command::new(env!("CARGO_BIN_EXE_alevin-fry"))
            .arg(subcommand)
            .arg("-i")
            .arg(&fx.input_dir)
            .arg("-m")
            .arg(&fx.tg_map)
            .arg("-o")
            .arg(&out)
            .args(["-t", "2", "-r", "cr-like", "-d"])
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        out.join("alevin")
    };

    // The invariant the check rests on, on each axis.
    let gene_dir = quant("quant");
    assert_eq!(num_features(&gene_dir), FLEX_NUM_GENES);
    assert_eq!(
        num_lines(&gene_dir.join("quants_mat_cols.txt")),
        FLEX_NUM_GENES
    );
    let probe_dir = quant("quant-probe");
    let num_probes = num_features(&probe_dir);
    assert_ne!(num_probes, FLEX_NUM_GENES);
    assert_eq!(
        num_lines(&probe_dir.join("probe_quants_mat_cols.txt")),
        num_probes
    );
    assert_eq!(
        num_lines(&probe_dir.join("quants_mat_cols.txt")),
        FLEX_NUM_GENES
    );

    let inferred = root.join("inferred");
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_alevin-fry"))
        .arg("infer")
        .arg("-c")
        .arg(probe_dir.join("geqc_counts.mtx"))
        .arg("-e")
        .arg(probe_dir.join("gene_eqclass.txt.gz"))
        .arg("-o")
        .arg(&inferred)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "{stderr}");
    assert!(stderr.contains("`quant-probe -d`"), "{stderr}");
    assert!(!inferred.exists(), "infer wrote output before refusing");
}
