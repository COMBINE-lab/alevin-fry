/*
 * Copyright (c) 2020-2024 COMBINE-lab.
 *
 * This file is part of alevin-fry
 * (see https://www.github.com/COMBINE-lab/alevin-fry).
 *
 * License: 3-clause BSD, see https://opensource.org/licenses/BSD-3-Clause
 */

use anyhow::Context;
use indicatif::{ProgressBar, ProgressDrawTarget, ProgressStyle};

#[allow(unused_imports)]
use slog::{crit, info, warn};

use needletail::bitkmer::*;
use num_format::{Locale, ToFormattedString};
use serde::Serialize;
use serde_json::json;
use std::collections::{HashMap, HashSet};
use std::fs;
use std::fs::File;
use std::io::Write;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom};
use std::str::FromStr;
use std::string::ToString;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;

use libradicl::collation::CollationManifest;
use libradicl::header::RadPrelude;
use libradicl::rad_types::TagMap;
use libradicl::record::{
    AlevinFryReadRecord, AlevinFryReadRecordWithPosition, CollatableMappedRecord,
    CollatableRecordHeader, ConvertiblePrimitiveInteger, KnownSize, MappedRecord,
    MultiBarcodeReadRecord, MultiBarcodeRecordContext, RecordContext, ScLongReadRecord,
    UmiTaggedRecord,
};

use std::fmt;
//use std::ptr;

use flate2::Compression;
use flate2::write::GzEncoder;

use crate::em::{
    EmInitType, EmSubsetScratch, SparseCellCounts, em_optimize_long_read,
    em_optimize_subset_with_scratch, run_bootstrap_with_scratch,
};
use crate::eq_class::{EqMap, EqMapType, IndexedEqList};
use crate::matrix_market::{MATRIX_BUFFER_CAPACITY, MatrixBatch, MatrixMarketWriter};
use crate::molecules::{
    CellMolecules, FeatureLabeler, MOLECULE_TABLE_NAME, MoleculeBatch, MoleculeTableWriter,
};
use crate::prog_opts::QuantOpts;
use crate::umi_saturation::{
    AUTO_PRESSURE_THRESH, AUTO_SHORT_UMI_LEN, CavityInverter, UmiCollapseModel, UmiSaturationMode,
    UmiSaturationSummary, calibrate_from_rad_file,
};

/// Shared closure that extracts a sample index from a record.
type SampleIdxExtractor<R> = Arc<dyn Fn(&R) -> usize + Send + Sync>;
use crate::pugutils;
use crate::utils as afutils;
use crate::utils::{
    BasicEqClassPayload, EqClassPayload, KnownRecordType, LongReadEqClassPayload,
    OptionalAlignmentExtras,
};

#[derive(PartialEq, Eq, Debug, Default, Clone, Copy, Serialize)]
pub enum SplicedAmbiguityModel {
    PreferAmbiguity,
    #[default]
    WinnerTakeAll,
}

// Implement the trait
impl FromStr for SplicedAmbiguityModel {
    type Err = &'static str;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "prefer-ambig" => Ok(SplicedAmbiguityModel::PreferAmbiguity),
            "winner-take-all" => Ok(SplicedAmbiguityModel::WinnerTakeAll),
            _ => Err("no match"),
        }
    }
}

#[derive(PartialEq, Eq, Debug, Default, Clone, Copy, Serialize)]
pub enum ResolutionStrategy {
    Trivial,
    #[default]
    CellRangerLike,
    CellRangerLikeEm,
    ParsimonyEm,
    Parsimony,
    ParsimonyGeneEm,
    ParsimonyGene,
}

impl fmt::Display for ResolutionStrategy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:?}", self)
    }
}

// Implement the trait
impl FromStr for ResolutionStrategy {
    type Err = &'static str;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "trivial" => Ok(ResolutionStrategy::Trivial),
            "cr-like" => Ok(ResolutionStrategy::CellRangerLike),
            "cr-like-em" => Ok(ResolutionStrategy::CellRangerLikeEm),
            "parsimony-em" => Ok(ResolutionStrategy::ParsimonyEm),
            "parsimony" => Ok(ResolutionStrategy::Parsimony),
            "parsimony-gene" => Ok(ResolutionStrategy::ParsimonyGene),
            "parsimony-gene-em" => Ok(ResolutionStrategy::ParsimonyGeneEm),
            _ => Err("no match"),
        }
    }
}

/// Bootstrap output configuration.
///
/// Bootstrap summary statistics (mean and variance across replicates) are
/// written as sparse MTX files: `bootstraps_mean.mtx` and `bootstraps_var.mtx`,
/// with the same dimensions as the main count matrix (cells × genes).
///
/// When `--summary-stat` is NOT set, the full per-replicate counts are computed
/// but currently only the summary stats are written. Full per-replicate output
/// will be supported via HDF5/AnnData layers in a future release, which
/// provides efficient storage for the 3D (cells × genes × replicates) array
/// via chunked, compressed datasets in `.h5ad` format.
struct BootstrapHelper {
    summary_stat: bool,
    mean: MatrixBatch,
    variance: MatrixBatch,
}

struct BootstrapOutput {
    mean: Mutex<MatrixMarketWriter<File>>,
    variance: Mutex<MatrixMarketWriter<File>>,
}

impl BootstrapHelper {
    fn new(summary_stat: bool) -> Self {
        Self {
            summary_stat,
            mean: MatrixBatch::default(),
            variance: MatrixBatch::default(),
        }
    }

    fn record_cell(
        &mut self,
        row_index: usize,
        bootstraps: &[Vec<f32>],
        output: &BootstrapOutput,
    ) -> std::io::Result<()> {
        if bootstraps.is_empty() {
            return Ok(());
        }
        if self.summary_stat {
            if bootstraps.len() != 2 {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    "bootstrap summary must contain mean and variance",
                ));
            }
            for (col, &val) in bootstraps[0].iter().enumerate() {
                if val != 0.0 {
                    self.mean.push(row_index, col, val, &output.mean)?;
                }
            }
            for (col, &val) in bootstraps[1].iter().enumerate() {
                if val != 0.0 {
                    self.variance.push(row_index, col, val, &output.variance)?;
                }
            }
        } else {
            let n = bootstraps.len() as f32;
            for col in 0..bootstraps[0].len() {
                let mean = bootstraps.iter().map(|b| b[col]).sum::<f32>() / n;
                if mean != 0.0 {
                    self.mean.push(row_index, col, mean, &output.mean)?;
                    let variance = bootstraps
                        .iter()
                        .map(|b| {
                            let d = b[col] - mean;
                            d * d
                        })
                        .sum::<f32>()
                        / (n - 1.0).max(1.0);
                    if variance != 0.0 {
                        self.variance
                            .push(row_index, col, variance, &output.variance)?;
                    }
                }
            }
        }
        Ok(())
    }

    fn flush(&mut self, output: &BootstrapOutput) -> std::io::Result<()> {
        self.mean.flush(&output.mean)?;
        self.variance.flush(&output.variance)
    }
}

struct QuantOutputInfo {
    barcode_file: BufWriter<fs::File>,
    feature_file: BufWriter<fs::File>,
    row_index: usize,
}

struct EqcMap {
    // the *global* gene-level equivalence class map
    global_eqc: HashMap<Vec<u32>, u64, ahash::RandomState>,
    // the list of equivalence classes (and corresponding umi count)
    // that occurs in each cell.
    cell_level_count: Vec<(u64, u32)>,
    // a vector of tuples that contains pairs of the form
    // (row offset, number of equivalence classes in this cell)
    cell_offset: Vec<(usize, usize)>,
}

/// The probe matrix writer: present only when resolving at probe level and
/// `--probe-mtx` asked for that matrix.
fn probe_writer(
    probe_level_out: &Option<ProbeLevelOutput>,
) -> Option<&Arc<Mutex<MatrixMarketWriter<File>>>> {
    probe_level_out
        .as_ref()
        .and_then(|probe| probe.writer.as_ref())
}

/// Back-fill a streamed matrix's header with the nonzero count it ended up
/// with, which each matrix this command writes needs once, after the workers
/// have joined.
fn finish_matrix(out: &Mutex<MatrixMarketWriter<File>>, what: &str) -> anyhow::Result<u64> {
    out.lock()
        .map_err(|_| anyhow::anyhow!("{} output lock was poisoned", what))?
        .finish()
        .with_context(|| format!("could not finalize {}", what))
}

/// Write the labels beside a matrix, one per line: its columns, or its rows.
fn write_label_file<S: AsRef<str>>(
    path: &std::path::Path,
    labels: impl IntoIterator<Item = S>,
    what: &str,
) -> anyhow::Result<()> {
    let file = File::create(path).with_context(|| format!("could not create {} output", what))?;
    let mut writer = BufWriter::new(file);
    for label in labels {
        writeln!(writer, "{}", label.as_ref())?;
    }
    writer
        .flush()
        .with_context(|| format!("could not flush {}", what))
}

fn write_eqc_counts(
    eqid_map_lock: &Arc<Mutex<EqcMap>>,
    num_genes: usize,
    usa_mode: bool,
    output_path: &std::path::Path,
    log: &slog::Logger,
) -> anyhow::Result<bool> {
    let eqmap_deref = eqid_map_lock.lock();
    let geqmap = eqmap_deref.unwrap();
    let num_eqclasses = geqmap.global_eqc.len();

    info!(
        log,
        "Writing gene-level equivalence class with {:?} classes",
        geqmap.global_eqc.len()
    );

    // the sparse matrix that will hold the equivalence class counts
    let mut eqmat = sprs::TriMatI::<f32, u32>::with_capacity(
        (geqmap.cell_offset.len(), num_eqclasses), // cells x eq-classes
        geqmap.cell_level_count.len(),             // num non-zero entries
    );

    // fill in the matrix
    let mut global_offset = 0usize;
    for (row_index, num_cell_eqs) in geqmap.cell_offset.iter() {
        let slice = global_offset..(global_offset + num_cell_eqs);
        for (eqid, umi_count) in geqmap.cell_level_count[slice].iter() {
            eqmat.add_triplet(*row_index, *eqid as usize, *umi_count as f32);
        }
        global_offset += num_cell_eqs;
    }

    // and write it to file.
    let mtx_path = output_path.join("geqc_counts.mtx");
    sprs::io::write_matrix_market(mtx_path, &eqmat).context("could not write geqc_counts.mtx")?;

    // write the sets of genes that define each eqc
    let gn_eq_path = output_path.join("gene_eqclass.txt.gz");
    let mut gn_eq_writer = BufWriter::new(GzEncoder::new(
        fs::File::create(gn_eq_path).unwrap(),
        Compression::default(),
    ));

    // number of genes
    gn_eq_writer
        .write_all(format!("{}\n", num_genes).as_bytes())
        .context("could not write to gene_eqclass.txt.gz")?;

    // number of classes
    gn_eq_writer
        .write_all(format!("{}\n", num_eqclasses).as_bytes())
        .context("could not write to gene_eqclass.txt.gz")?;

    // each line describes a class in terms of
    // the tab-separated tokens
    // g_1 g_2 ... g_k eqid

    if usa_mode {
        // if we are running in USA mode, then:
        // spliced (even) IDs get divided by 2
        // and odd IDs get divided by 2 and added to the
        // unspliced offset.

        // offset for unspliced gene ids
        let unspliced_offset = (num_genes / 3) as u32;
        // offset for ambiguous gene ids
        let ambig_offset = 2 * unspliced_offset;
        // to hold the gene labels as we write them.
        let mut gl;

        // if we are running the *standard* mode, then the gene_id
        // mapping is unaltered
        for (gene_list, eqid) in geqmap.global_eqc.iter() {
            // strategy for peeking ahead as needed derived from
            // https://sts10.github.io/2020/10/06/peeking-the-pivot.html
            let mut peekable_arr = gene_list.iter().peekable();
            // get the current gene label
            while let Some(cg) = peekable_arr.next() {
                // get the next gene label in the eq class
                if let Some(ng) = peekable_arr.peek() {
                    // if the gene label belongs to the same gene
                    // then it must be splicing ambiguous (because exact
                    // duplicate IDs can't occur in eq class labels).
                    if afutils::same_gene(*cg, **ng, true) {
                        gl = (cg >> 1) + ambig_offset;
                        gn_eq_writer
                            .write_all(format!("{}\t", gl).as_bytes())
                            .expect("could not write to gene_eqclass.txt.gz");
                        // we covered the next element here, so skip it in the
                        // next iteration.
                        peekable_arr.next();
                        continue;
                    }
                }
                // either the next element does *not* belong to the same
                // gene, or there is no next element.  In either case, deal
                // with this gene label individually.
                if afutils::is_spliced(*cg) {
                    gl = cg >> 1;
                } else {
                    gl = (cg >> 1) + unspliced_offset;
                }
                gn_eq_writer
                    .write_all(format!("{}\t", gl).as_bytes())
                    .context("could not write to gene_eqclass.txt.gz")?;
            }
            gn_eq_writer
                .write_all(format!("{}\n", eqid).as_bytes())
                .context("could not write to gene_eqclass.txt.gz")?;
        }
    } else {
        // if we are running the *standard* mode, then the gene_id
        // mapping is unaltered
        for (gene_list, eqid) in geqmap.global_eqc.iter() {
            for g in gene_list.iter() {
                gn_eq_writer
                    .write_all(format!("{}\t", g).as_bytes())
                    .context("could not write to gene_eqclass.txt.gz")?;
            }
            gn_eq_writer
                .write_all(format!("{}\n", eqid).as_bytes())
                .context("could not write to gene_eqclass.txt.gz")?;
        }
    }
    Ok(true)
}

// TODO: see if we'd rather pass an structure
// with these options
pub fn quantify(quant_opts: QuantOpts) -> anyhow::Result<()> {
    let parent = std::path::Path::new(quant_opts.input_dir);
    let log = quant_opts.log;

    // Confirm collate ran (and surface a clear error if not).
    let collate_md_file =
        File::open(parent.join("collate.json")).context("could not open the collate.json file.")?;
    let _collate_md: serde_json::Value = serde_json::from_reader(&collate_md_file)?;

    // Pick the reader by which collated file exists. A `.sz` sidecar is the
    // legacy whole-file Snappy stream (pre-per-chunk-codec output, and the
    // temp-collate fallback), which must be decoded as one stream up front.
    // Otherwise `map.collated.rad` is read directly: it is either uncompressed
    // or per-chunk-codec compressed, and in the latter case the codec is
    // recorded in a file tag and decompressed transparently by the chunk
    // readers — so the raw file is what they expect.
    let sz_path = parent.join("map.collated.rad.sz");
    if sz_path.exists() {
        let i_file = File::open(&sz_path).context("run collate before quant")?;
        let br = BufReader::new(snap::read::FrameDecoder::new(&i_file));

        info!(
            log,
            "quantifying from compressed (whole-file) collated RAD file {:?}", i_file
        );

        do_quantify_dispatch(br, quant_opts)
    } else {
        let i_file =
            File::open(parent.join("map.collated.rad")).context("run collate before quant")?;
        let br = BufReader::new(&i_file);

        info!(log, "quantifying from collated RAD file {:?}", i_file);

        do_quantify_dispatch(br, quant_opts)
    }
}

/// First release whose multi-barcode collation stores the manifest ordinal of
/// each record's sample in `barcodes[0]`; earlier releases stored the sparse
/// plate index, which quant would map to the wrong sample name (see
/// COMBINE-lab/simpleaf#195).
const FIRST_ORDINAL_SAMPLE_COLLATE: (u64, u64, u64) = (0, 15, 0);

/// Refuse a multi-barcode collation written before sample indices became
/// manifest ordinals. A collation without a readable version is accepted.
fn ensure_ordinal_sample_indices(collate_json: &std::path::Path) -> anyhow::Result<()> {
    let Ok(file) = File::open(collate_json) else {
        return Ok(());
    };
    let md: serde_json::Value =
        serde_json::from_reader(BufReader::new(file)).context("could not parse collate.json")?;
    let Some(version) = md.get("version_str").and_then(|v| v.as_str()) else {
        return Ok(());
    };
    let Some(parsed) = parse_release_version(version) else {
        return Ok(());
    };
    let (a, b, c) = FIRST_ORDINAL_SAMPLE_COLLATE;
    anyhow::ensure!(
        parsed >= FIRST_ORDINAL_SAMPLE_COLLATE,
        "this multi-sample collation was written by alevin-fry {version}, which recorded plate positions rather than sample ordinals, so cells would be assigned to the wrong samples; re-run `alevin-fry collate` with alevin-fry {a}.{b}.{c} or later"
    );
    Ok(())
}

/// Parse the leading `major.minor.patch` of a version string.
fn parse_release_version(version: &str) -> Option<(u64, u64, u64)> {
    let mut parts = version
        .split(|c: char| !c.is_ascii_digit())
        .filter(|p| !p.is_empty())
        .map(|p| p.parse::<u64>().ok());
    Some((parts.next()??, parts.next()??, parts.next()??))
}

struct WorkerConfig {
    resolution: ResolutionStrategy,
    usa_mode: bool,
    usa_offsets: Option<(usize, usize)>,
    em_init_type: EmInitType,
    large_graph_thresh: usize,
    pug_exact_umi: bool,
    /// cr-like Hamming-1 UMI correction level (0 = off).
    crlike_umi_edit: u32,
    /// UMI length in bases (RAD "ulen" tag); caps the Hamming-1 neighbour scan.
    umi_len: u32,
    sa_model: SplicedAmbiguityModel,
    num_bootstraps: u32,
    init_uniform: bool,
    summary_stat: bool,
    dump_eq: bool,
    /// Number of features the resolver works over: one per probe when resolving
    /// at probe level, one per gene otherwise.
    num_features: usize,
    /// Width of the resolver's axis: `num_features`, or three slots per gene in
    /// USA mode.
    feature_rows: usize,
    /// Width of the gene matrix, i.e. of the axis actually written out. Equals
    /// `feature_rows` unless we resolve at probe level, where the gene matrix is
    /// the per-gene sum of what the resolver produced.
    gene_rows: usize,
    barcode_len: u16,
    /// Cells with fewer than this many records take the tiny-cell fast path.
    /// Set from `--small-thresh`; 0 disables the fast path entirely.
    tiny_cell_thresh: usize,
}

/// The axis the resolver works on, and how it relates to the gene matrix.
///
/// On the gene axis the two are the same thing. At probe level the resolver is
/// handed an identity map, so every reference target is its own feature and the
/// equivalence classes come out probe-keyed; the gene matrix is then the
/// per-gene sum of what the resolver produced, and the real transcript -> gene
/// map is demoted to the projection that takes that sum.
struct FeatureAxis {
    /// The map the resolver projects a record's targets through.
    resolver_map: Arc<Vec<u32>>,
    /// Width of the resolver's axis, and so of the probe matrix when one is
    /// written.
    rows: usize,
    /// Number of features on that axis, i.e. `rows` outside USA mode.
    features: usize,
    /// Set iff resolving at probe level: target -> gene, the projection into the
    /// gene matrix.
    target_to_gene: Option<Arc<Vec<u32>>>,
}

impl FeatureAxis {
    /// Resolve per gene: the resolver's own projection lands in the gene matrix,
    /// so nothing is summed afterwards.
    fn genes(tid_to_gid: Arc<Vec<u32>>, num_rows: usize, num_genes: usize) -> Self {
        Self {
            resolver_map: tid_to_gid,
            rows: num_rows,
            features: num_genes,
            target_to_gene: None,
        }
    }

    /// Resolve per reference target, then sum each gene's targets.
    fn probes(tid_to_gid: Arc<Vec<u32>>, ref_count: usize) -> Self {
        Self {
            resolver_map: Arc::new((0..ref_count as u32).collect()),
            rows: ref_count,
            features: ref_count,
            target_to_gene: Some(tid_to_gid),
        }
    }
}

/// Probe-level resolution: the target -> gene projection table used to sum a
/// cell's target counts into genes, which is always needed, and the target x cell
/// matrix writer, which exists only when `--probe-mtx` asked for that matrix (its
/// rows are shared with `matrix_out`).
#[derive(Clone)]
struct ProbeLevelOutput {
    target_to_gene: Arc<Vec<u32>>,
    writer: Option<Arc<Mutex<MatrixMarketWriter<File>>>>,
    /// Reads compatible with two or more targets of one gene; see
    /// [`count_same_gene_multimapping`].
    same_gene_reads: Arc<AtomicU64>,
}

/// Above this share of reads compatible with several targets of one gene,
/// `quant-probe` warns that the reference does not look like a probe set.
///
/// A probe set's probes are designed not to overlap, so on probe data such reads
/// are rare; on a transcriptome, where most reads are compatible with several
/// isoforms of their gene, they are the bulk.
const SAME_GENE_MULTIMAPPING_WARN_FRAC: f64 = 0.10;

/// The number of `reads` compatible with two or more targets of one gene.
///
/// At probe level these are the reads whose UMIs per-target resolution can split
/// between targets of one gene: `cr-like` drops such a UMI when its reads do not
/// single out one target, where `quant` counts it once for the gene. A probe set
/// produces few of them; a transcriptome, many. `pairs` is scratch space.
fn count_same_gene_multimapping<R: MappedRecord>(
    reads: &[R],
    target_to_gene: &[u32],
    pairs: &mut Vec<(u32, u32)>,
) -> u64 {
    let mut n = 0u64;
    for read in reads {
        let refs = read.refs();
        if refs.len() < 2 {
            continue;
        }
        pairs.clear();
        pairs.extend(refs.iter().map(|&t| (target_to_gene[t as usize], t)));
        pairs.sort_unstable();
        // a target listed twice is still one target
        pairs.dedup();
        if pairs.windows(2).any(|w| w[0].0 == w[1].0) {
            n += 1;
        }
    }
    n
}

struct WorkerSharedState<R: MappedRecord> {
    /// This worker's own drain-safe view of the producer's meta-chunk queue.
    /// One per thread: `MetaChunkStream::next` takes `&mut self`, and sharing a
    /// single stream behind a lock would serialize the consumers.
    chunks: libradicl::readers::MetaChunkStream<R>,
    tid_to_gid: Arc<Vec<u32>>,
    bcout: Arc<Mutex<QuantOutputInfo>>,
    /// Streaming count-matrix writer. Guarded by its own mutex (separate from
    /// `bcout`) so appending a cell's entries never lengthens the barcode/
    /// feature critical section, and vice-versa.
    matrix_out: Arc<Mutex<MatrixMarketWriter<File>>>,
    bootstrap_out: Option<Arc<BootstrapOutput>>,
    /// Set iff resolving at probe level; see [`ProbeLevelOutput`].
    probe_level_out: Option<ProbeLevelOutput>,
    output_failed: Arc<AtomicBool>,
    eqid_map_lock: Arc<Mutex<EqcMap>>,
    alt_res_cells: Arc<Mutex<Vec<u64>>>,
    empty_resolved_cells: Arc<Mutex<Vec<u64>>>,
    /// Cells resolved by the tiny-cell fast path. Recorded because that path
    /// applies `cr-like` semantics regardless of the requested `-r`, so which
    /// cells took it is part of how the output should be interpreted.
    tiny_cell_resolved_cells: Arc<Mutex<Vec<u64>>>,
    unmapped_count: Arc<libradicl::unmapped::CollatedUnmappedCounts>,
    /// Sample names indexed by sample index. None for single-barcode.
    sample_names: Option<Arc<Vec<String>>>,
    /// Extracts the sample index from a record. None for single-barcode types.
    sample_idx_extractor: Option<SampleIdxExtractor<R>>,
    /// The molecule table, with `--dump-molecules`.
    molecule_out: Option<Arc<MoleculeTableWriter>>,
    /// Fitted UMI saturation cavity inverter, if active.
    umi_inverter: Option<Arc<CavityInverter>>,
    /// Total count of cell-gene entries clamped at the saturation ceiling.
    oversaturated_entries: Arc<AtomicU64>,
    /// Total count of cell-gene entries adjusted by > 0.01%.
    adjusted_entries: Arc<AtomicU64>,
    /// Maximum per-entry scale factor observed across workers (`f64::to_bits`).
    max_scale_bits: Arc<AtomicU64>,
}

/// Default threshold (in number of records) below which a cell uses the fast
/// path that avoids HashMap-based equivalence class construction entirely.
///
/// This is the default for `--small-thresh`, not a hard-coded limit; the
/// resolved value is carried by the worker configuration's
/// `tiny_cell_thresh` field. The fast path implements `cr-like`
/// winner-take-all semantics, so it is only taken when those semantics are
/// what was asked for.
pub const DEFAULT_SMALL_CELL_FAST_THRESHOLD: usize = 100;

/// Sparse fast path for quantifying small cells without any HashMap or dense
/// vector overhead.
///
/// Implements the same cr-like (winner-take-all) UMI resolution as
/// `resolve_num_molecules_crlike_from_vec` in pugutils, but outputs sparse
/// `(slot_index, umi)` pairs in sorted order so the caller can extract counts
/// via run-length counting — avoiding both O(num_genes) dense vector zeroing
/// and the O(num_genes) scan to find non-zero entries.
///
/// For each read, all transcripts are projected to gene IDs (with dedup).
/// For each UMI, gene votes are tallied across all reads. If there is a
/// unique gene with the maximum vote count, that UMI is attributed to that
/// gene. Tied UMIs (multi-gene) are discarded in non-USA mode.
///
/// In USA mode, tied UMIs undergo splicing-aware resolution matching the
/// logic in `extract_counts`: same-gene S+U → ambiguous slot, cross-gene
/// prefer-spliced, etc. The output indices are USA slot offsets (spliced,
/// unspliced, or ambiguous) rather than raw gene IDs.
fn quantify_small_cell_sparse<B, R>(
    chunk: &mut libradicl::chunk::Chunk<R>,
    tid_to_gid: &[u32],
    usa_mode: bool,
    num_rows: usize, // num_genes in non-USA, 3*num_genes in USA
    // Output: sorted (slot_index, umi) pairs for resolved UMIs
    gene_umi_buf: &mut Vec<(u32, u64)>,
    // Reusable scratch buffer for (umi, gene, count) triplets
    umi_gene_triplets: &mut Vec<(u64, u32, u32)>,
    // With `--dump-molecules`, every UMI and its winning gene(s)
    mut mols: Option<&mut CellMolecules>,
) where
    B: ConvertiblePrimitiveInteger,
    u64: From<B>,
    R: MappedRecord + CollatableMappedRecord<B> + KnownSize + UmiTaggedRecord + 'static,
{
    gene_umi_buf.clear();
    umi_gene_triplets.clear();

    // Phase 1: For each read, project transcript refs to gene IDs (deduped)
    // and emit (umi, gene, 1) triplets — same as get_num_molecules_cell_ranger_like_small.
    for read in &chunk.reads {
        let umi = read.umi();
        let refs = read.refs();

        // Collect unique gene IDs for this read's reference set.
        // Use a small inline approach: for most reads the gene set is 1-3 genes.
        let first_ref = refs.first().copied().unwrap_or(0) as usize;
        if refs.is_empty() {
            continue;
        }
        let first_gid = tid_to_gid[first_ref];
        let mut is_single_gene = true;
        // Check if all refs map to the same gene (common case)
        for &ref_id in &refs[1..] {
            if tid_to_gid[ref_id as usize] != first_gid {
                is_single_gene = false;
                break;
            }
        }
        if is_single_gene {
            umi_gene_triplets.push((umi, first_gid, 1));
        } else {
            // Multi-gene read: collect unique gene IDs
            // For < 100 reads, this branch is rare and the allocation is tiny
            let mut gset: smallvec::SmallVec<[u32; 4]> =
                refs.iter().map(|&tid| tid_to_gid[tid as usize]).collect();
            gset.sort_unstable();
            gset.dedup();
            for &g in &gset {
                umi_gene_triplets.push((umi, g, 1));
            }
        }
    }

    if umi_gene_triplets.is_empty() {
        return;
    }

    // USA mode slot offsets
    let unspliced_offset = if usa_mode { num_rows / 3 } else { 0 };
    let ambig_offset = if usa_mode { 2 * unspliced_offset } else { 0 };

    // Map a raw USA gene ID to its output slot index.
    // In non-USA mode, the gene ID is used directly.
    let to_slot = |gid: u32| -> u32 {
        if !usa_mode {
            gid
        } else if afutils::is_spliced(gid) {
            gid >> 1
        } else {
            (unspliced_offset as u32) + (gid >> 1)
        }
    };

    // Phase 2: cr-like resolution — same algorithm as
    // resolve_num_molecules_crlike_from_vec in pugutils.
    // Sort by (umi, gene, count).
    umi_gene_triplets.sort_unstable();

    let mut curr_umi = umi_gene_triplets[0].0;
    let mut curr_gn = umi_gene_triplets[0].1;
    let mut max_count = 0u32;
    let mut count_aggr = 0u32;
    // Track the full set of best genes (needed for USA splicing resolution)
    let mut best_genes: smallvec::SmallVec<[u32; 4]> = smallvec::smallvec![curr_gn];

    // Commit a resolved UMI to gene_umi_buf. For single-winner UMIs,
    // maps to slot and pushes. For multi-gene ties in USA mode, applies
    // splicing-aware resolution matching extract_counts in utils.rs.
    let mut commit_umi =
        |best: &smallvec::SmallVec<[u32; 4]>, umi: u64, reads: u32, buf: &mut Vec<(u32, u64)>| {
            if let Some(m) = mols.as_deref_mut() {
                m.push(umi, best, reads, 1);
            }
            match best.len() {
                0 => {}
                1 => {
                    buf.push((to_slot(best[0]), umi));
                }
                _ if !usa_mode => {
                    // Non-USA: multi-gene tie → discard
                }
                2 => {
                    // USA: same logic as extract_counts len==2
                    let (g1, g2) = (best[0], best[1]);
                    if afutils::same_gene(g1, g2, true) {
                        // S+U of same gene → ambiguous slot
                        buf.push(((ambig_offset as u32) + (g1 >> 1), umi));
                    } else {
                        // Different genes: prefer spliced
                        match (afutils::is_spliced(g1), afutils::is_spliced(g2)) {
                            (true, false) => buf.push(((g1 >> 1), umi)),
                            (false, true) => buf.push(((g2 >> 1), umi)),
                            _ => {} // both spliced or both unspliced → discard
                        }
                    }
                }
                n if n <= 10 => {
                    // USA: same logic as extract_counts len==3..10
                    // Find spliced genes
                    let mut spliced_iter = best.iter().filter(|&&x| afutils::is_spliced(x));
                    if let Some(&first_spliced) = spliced_iter.next() {
                        if spliced_iter.next().is_some() {
                            // 2+ spliced genes → gene-ambiguous, discard
                        } else {
                            // Exactly 1 spliced gene. Check if its unspliced
                            // counterpart is also in the set.
                            let has_unspliced_partner = best.iter().any(|&g| {
                                g != first_spliced && afutils::same_gene(first_spliced, g, true)
                            });
                            if has_unspliced_partner {
                                buf.push(((ambig_offset as u32) + (first_spliced >> 1), umi));
                            } else {
                                buf.push(((first_spliced >> 1), umi));
                            }
                        }
                    }
                    // No spliced genes at all → discard
                }
                _ => {} // >10 labels → discard
            }
        };

    for idx in 0..umi_gene_triplets.len() {
        let (umi, gn, ct) = umi_gene_triplets[idx];

        if umi != curr_umi {
            // Commit previous UMI
            commit_umi(&best_genes, curr_umi, max_count, gene_umi_buf);

            // Reset for new UMI
            curr_umi = umi;
            curr_gn = gn;
            count_aggr = ct;
            max_count = ct;
            best_genes.clear();
            best_genes.push(gn);
        } else {
            // Same UMI
            if gn == curr_gn {
                count_aggr += ct;
            } else {
                count_aggr = ct;
                curr_gn = gn;
            }

            use std::cmp::Ordering;
            match count_aggr.cmp(&max_count) {
                Ordering::Greater => {
                    max_count = count_aggr;
                    match &best_genes[..] {
                        [x] if *x == gn => {}
                        _ => {
                            best_genes.clear();
                            best_genes.push(gn);
                        }
                    }
                }
                Ordering::Equal => {
                    best_genes.push(gn);
                }
                Ordering::Less => {}
            }
        }

        // Commit last UMI
        if idx == umi_gene_triplets.len() - 1 {
            commit_umi(&best_genes, curr_umi, max_count, gene_umi_buf);
        }
    }

    // Sort output by (slot, umi) for the caller's run-length counting
    gene_umi_buf.sort_unstable();
}

fn run_worker_thread<B, R, P>(
    _worker_num: usize,
    config: WorkerConfig,
    shared: WorkerSharedState<R>,
    log: slog::Logger,
    num_eq_targets: u32,
    eq_map_type: EqMapType,
) -> anyhow::Result<usize>
where
    B: ConvertiblePrimitiveInteger,
    u64: From<B>,
    R: MappedRecord
        + CollatableMappedRecord<B>
        + KnownSize
        + UmiTaggedRecord
        + OptionalAlignmentExtras
        + 'static,
    <R as MappedRecord>::ParsingContext: RecordContext,
    <R as MappedRecord>::ParsingContext: Clone,
    <R as MappedRecord>::ParsingContext: Send,
    P: EqClassPayload,
{
    // these can be created once and cleared after processing
    // each cell.
    let mut unique_evidence = vec![false; config.feature_rows];
    let mut no_ambiguity = vec![false; config.feature_rows];
    // Lazily allocated on the first subset-EM or bootstrap call, then reused
    // for every subsequent cell handled by this worker.
    let mut em_scratch = EmSubsetScratch::default();
    let mut eq_map = EqMap::new(num_eq_targets, eq_map_type, P::HAS_PROBS);
    // These buffers are worker-local and retained across cells, so let them
    // grow to the largest actually expressed cell instead of reserving the
    // complete global gene axis in every worker up front.
    let mut expressed_vec = Vec::<f32>::new();
    let mut expressed_ind = Vec::<usize>::new();
    // Batches are bounded independently of cell size and formatted off-lock.
    use std::fmt::Write as _;
    let mut matrix_batch = MatrixBatch::default();
    let mut boot_helper = BootstrapHelper::new(config.summary_stat);
    let mut barcode_buf = String::new();
    let mut feature_buf = String::new();
    let mut output_error = None;
    // Reusable buffers for the small-cell sparse fast path
    let mut gene_umi_buf: Vec<(u32, u64)> = Vec::new();
    let mut umi_gene_triplets: Vec<(u64, u32, u32)> = Vec::new();
    // With `--dump-molecules`: this cell's molecules, and this worker's
    // buffered rows of the molecule table.
    let mut cell_mols = CellMolecules::default();
    let mut mol_batch = shared.molecule_out.clone().map(MoleculeBatch::new);
    let dump_molecules = mol_batch.is_some();
    // Probe-level resolution only: this cell's target-axis entries, held back
    // for the target matrix while the gene matrix is written from their sum,
    // plus the dense accumulator and touched-index list used to take that sum.
    let mut probe_ind = Vec::<usize>::new();
    let mut probe_vec = Vec::<f32>::new();
    let mut gene_acc = Vec::<f32>::new();
    let mut gene_touched = Vec::<usize>::new();
    let mut probe_batch = MatrixBatch::default();
    let mut same_gene_reads = 0u64;
    let mut same_gene_scratch = Vec::<(u32, u32)>::new();
    let mut local_oversaturated = 0u64;
    let mut local_adjusted = 0u64;
    let mut local_max_scale = 1.0f64;

    // the variable we will use to bind the *cell-specific* gene-level
    // equivalence class table.
    // Make gene-level eqclasses.
    // This is a map of gene ids to the count of
    // _de-duplicated_ reads observed for that set of genes.
    // For every gene set (label) of length 1, these are gene
    // unique reads.  Standard scRNA-seq counting results
    // can be obtained by simply discarding all equivalence
    // classes of size greater than 1, and probabilistic results
    // will attempt to resolve gene multi-mapping reads by
    // running an EM algorithm.
    let s = ahash::RandomState::with_seeds(2u64, 7u64, 1u64, 8u64);
    let mut gene_eqc: HashMap<Vec<u32>, P, ahash::RandomState> = HashMap::with_hasher(s);

    // If we are operating in USA-mode with an EM capable resolution
    // method, we'll use (re-use) these variables to hold the USA-mode
    // equivalence class information.
    let mut idx_eq_list = IndexedEqList::new();
    let mut eq_id_count = Vec::<(u32, u32)>::new();

    // Reusable working buffers for the cr-like resolvers, carried across cells
    // to avoid a fresh allocation per cell / per equivalence class.
    let mut crlike_scratch = pugutils::CrLikeScratch::default();
    // This cell's counts when its resolver works over the cell's own features
    // (every path but the USA-mode and long-read EMs); see `SparseCellCounts`.
    let mut cell_counts = SparseCellCounts::default();

    let mut local_nrec = 0usize;
    // Drain MetaChunks until the producer is done and the queue is empty.
    // Moved out of `shared` so the iterator can be advanced by value; the
    // remaining fields of `shared` stay usable inside the loop.
    let chunks = shared.chunks;
    for meta_chunk in chunks {
        // Continue consuming queued chunks after an output failure. Returning
        // immediately could leave the producer blocked on its bounded queue.
        if shared.output_failed.load(Ordering::Relaxed) {
            continue;
        }
        let first_cell_in_chunk = meta_chunk.first_chunk_index;
        for (cn, mut c) in meta_chunk.iter().enumerate() {
            if shared.output_failed.load(Ordering::Relaxed) {
                break;
            }
            let cell_num = first_cell_in_chunk + cn;
            cell_mols.clear();

            let nbytes = c.nbytes;
            let nrec = c.nrec;
            local_nrec += nrec as usize;
            if let Some(probe) = &shared.probe_level_out {
                same_gene_reads += count_same_gene_multimapping(
                    &c.reads,
                    &probe.target_to_gene,
                    &mut same_gene_scratch,
                );
            }

            if c.reads.is_empty() {
                warn!(
                    log,
                    "Discovered empty chunk; should not happen! cell_num = {}, nbytes = {}, nrec = {}",
                    cell_num,
                    nbytes,
                    nrec
                );
            }

            // TODO: Clean up the expect() and merge with the check above
            // the expect shouldn't happen, but the message is redundant with
            // the above.  Plus, this would panic if it actually occurred.
            let first_rec = c.reads.first().expect("chunk with no reads");
            let bc = first_rec.collate_key();
            // For multi-barcode records, extract the sample index
            // from the first record (stored in barcodes[0] by the
            // scatter phase) for direct Vec lookup of the sample name.
            let sample_idx_from_rec: Option<usize> = shared
                .sample_idx_extractor
                .as_ref()
                .map(|ext| ext(first_rec));

            // The structures we'll need to hold our output for this
            // cell.
            // Dense counts, from the resolvers that still produce them (the
            // USA-mode EM and the long-read EM). Otherwise the cell is resolved
            // into `cell_counts`, and `counts` is only built for bootstrapping.
            let mut counts: Vec<f32> = Vec::new();
            let mut sparse_counts = false;
            let mut alt_resolution = false;
            let mut max_umi = 0.0f32;
            let mut sum_umi = 0.0f32;
            let mut num_expr: u32 = 0;

            let mut bootstraps: Vec<Vec<f32>> = Vec::new();

            // Fast path for very small cells: bypass all HashMap-based
            // equivalence class machinery. Directly compute gene counts
            // via sorted Vec dedup, and build the sparse output
            // (expressed_vec/expressed_ind) directly — avoiding both the
            // O(num_genes) dense counts vector allocation AND the
            // O(num_genes) scan to extract non-zero entries.
            // The fast path resolves UMIs with winner-take-all semantics and
            // mirrors `extract_counts`. That is exactly the `cr-like` policy,
            // and it is applied to tiny cells regardless of the requested `-r`
            // -- a deliberate optimization, since cells this small carry almost
            // no information and their ambiguous UMIs are noise either way.
            // Which cells took it is recorded in quant.json so the choice is
            // visible rather than implicit.
            //
            // The one combination it cannot stand in for is the
            // prefer-ambiguity splicing model, which resolves splicing-
            // ambiguous UMIs differently; there we fall through to the
            // general path rather than silently substituting a policy.
            let tiny_cell_eligible = config.sa_model == SplicedAmbiguityModel::WinnerTakeAll;
            let used_fast_path;
            if tiny_cell_eligible && c.reads.len() < config.tiny_cell_thresh {
                used_fast_path = true;
                quantify_small_cell_sparse::<B, R>(
                    &mut c,
                    &shared.tid_to_gid,
                    config.usa_mode,
                    config.feature_rows,
                    &mut gene_umi_buf,
                    &mut umi_gene_triplets,
                    dump_molecules.then_some(&mut cell_mols),
                );
                // gene_umi_buf is now sorted and deduped (gene_id, umi) pairs.
                // Build expressed_vec/expressed_ind by run-length counting genes.
                expressed_vec.clear();
                expressed_ind.clear();
                let mut sum_umi_local = 0.0f32;
                let mut max_umi_local = 0.0f32;
                if !gene_umi_buf.is_empty() {
                    let mut cur_gene = gene_umi_buf[0].0;
                    let mut cur_count = 0u32;
                    for &(gid, _) in gene_umi_buf.iter() {
                        if gid == cur_gene {
                            cur_count += 1;
                        } else {
                            // emit previous gene
                            let c = cur_count as f32;
                            expressed_ind.push(cur_gene as usize);
                            expressed_vec.push(c);
                            sum_umi_local += c;
                            if c > max_umi_local {
                                max_umi_local = c;
                            }
                            cur_gene = gid;
                            cur_count = 1;
                        }
                    }
                    // emit last gene
                    let c = cur_count as f32;
                    expressed_ind.push(cur_gene as usize);
                    expressed_vec.push(c);
                    sum_umi_local += c;
                    if c > max_umi_local {
                        max_umi_local = c;
                    }
                }
                // Set the output variables that the rest of the function expects
                max_umi = max_umi_local;
                sum_umi = sum_umi_local;
                num_expr = expressed_vec.len() as u32;
            } else
            // Original path for larger cells
            {
                used_fast_path = false;
                let non_trivial = true; // all cells here bypassed the tiny-cell fast path
                if non_trivial {
                    // TODO: some testing was done, but see if there is a better way to set this value.
                    let small_cell = c.reads.len() <= 250;

                    // TODO: Is there an easy / clean way to have similar
                    // optimized code paths for other resolution methods?

                    match config.resolution {
                        ResolutionStrategy::CellRangerLike
                        | ResolutionStrategy::CellRangerLikeEm => {
                            if small_cell {
                                pugutils::get_num_molecules_cell_ranger_like_small::<B, R, P>(
                                    &mut c,
                                    &shared.tid_to_gid,
                                    config.num_features,
                                    &mut gene_eqc,
                                    config.sa_model,
                                    &mut crlike_scratch,
                                    config.crlike_umi_edit,
                                    config.umi_len,
                                    config.resolution == ResolutionStrategy::CellRangerLike,
                                    dump_molecules.then_some(&mut cell_mols),
                                    &log,
                                );
                            } else {
                                eq_map.init_from_chunk::<R>(&mut c);
                                pugutils::get_num_molecules_cell_ranger_like(
                                    &eq_map,
                                    &shared.tid_to_gid,
                                    config.num_features,
                                    &mut gene_eqc,
                                    config.sa_model,
                                    &mut crlike_scratch,
                                    config.crlike_umi_edit,
                                    config.umi_len,
                                    config.resolution == ResolutionStrategy::CellRangerLike,
                                    dump_molecules.then_some(&mut cell_mols),
                                    &log,
                                );
                                eq_map.clear();
                            }
                            let only_unique =
                                config.resolution == ResolutionStrategy::CellRangerLike;

                            // NOTE: This configuration seems overly complicated
                            // see if we can simplify it.
                            match (config.usa_mode, only_unique) {
                                (true, true) => {
                                    // USA mode, only gene-unqique reads
                                    afutils::extract_counts_sparse(
                                        &gene_eqc,
                                        config.feature_rows,
                                        &mut cell_counts,
                                    );
                                    sparse_counts = true;
                                }
                                (true, false) => {
                                    // USA mode, use EM
                                    afutils::extract_usa_eqmap(
                                        &gene_eqc,
                                        config.feature_rows,
                                        &mut idx_eq_list,
                                        &mut eq_id_count,
                                    );
                                    counts = em_optimize_subset_with_scratch(
                                        &idx_eq_list,
                                        &eq_id_count,
                                        &mut unique_evidence,
                                        &mut no_ambiguity,
                                        config.em_init_type,
                                        config.feature_rows,
                                        only_unique,
                                        config.usa_offsets,
                                        &log,
                                        &mut em_scratch,
                                    );
                                }
                                (false, _) => {
                                    // not USA-mode
                                    if only_unique {
                                        cell_counts.unique_counts(&gene_eqc, config.num_features);
                                    } else {
                                        cell_counts.em(
                                            &gene_eqc,
                                            config.em_init_type,
                                            config.num_features,
                                        );
                                    }
                                    sparse_counts = true;
                                }
                            }
                        }
                        ResolutionStrategy::Trivial => {
                            eq_map.init_from_chunk(&mut c);
                            pugutils::get_num_molecules_trivial_discard_all_ambig(
                                &eq_map,
                                &shared.tid_to_gid,
                                config.num_features,
                                &mut cell_counts,
                                dump_molecules.then_some(&mut cell_mols),
                                &log,
                            );
                            sparse_counts = true;
                            eq_map.clear();
                        }
                        ResolutionStrategy::Parsimony
                        | ResolutionStrategy::ParsimonyEm
                        | ResolutionStrategy::ParsimonyGene
                        | ResolutionStrategy::ParsimonyGeneEm => {
                            if (config.resolution == ResolutionStrategy::ParsimonyGene)
                                || (config.resolution == ResolutionStrategy::ParsimonyGeneEm)
                            {
                                eq_map.init_from_chunk_gene_level(&mut c, &shared.tid_to_gid);
                            } else {
                                //eprintln!("before the init from chunk");
                                eq_map.init_from_chunk(&mut c);
                                //eprintln!("after the init from chunk");
                            }

                            let g = pugutils::extract_graph(&eq_map, config.pug_exact_umi, &log);
                            // for the PUG resolution algorithm, set the hasher
                            // that will be used based on the cell barcode.
                            let s = ahash::RandomState::with_seeds(bc.into(), 7u64, 1u64, 8u64);
                            let pug_stats = pugutils::get_num_molecules::<P>(
                                &g,
                                &eq_map,
                                &shared.tid_to_gid,
                                &mut gene_eqc,
                                &s,
                                config.large_graph_thresh,
                                dump_molecules.then_some(&mut cell_mols),
                                &log,
                            );
                            alt_resolution = pug_stats.used_alternative_strategy; // alt_res;
                            eq_map.clear();

                            let only_unique = (config.resolution == ResolutionStrategy::Parsimony)
                                || (config.resolution == ResolutionStrategy::ParsimonyGene);

                            // NOTE: This configuration seems overly complicated
                            // see if we can simplify it.
                            match (config.usa_mode, only_unique, P::HAS_PROBS) {
                                (true, true, _) => {
                                    // USA mode, only gene-unqique reads
                                    afutils::extract_counts_sparse(
                                        &gene_eqc,
                                        config.feature_rows,
                                        &mut cell_counts,
                                    );
                                    sparse_counts = true;
                                }
                                (true, false, _) => {
                                    // USA mode, use EM
                                    afutils::extract_usa_eqmap(
                                        &gene_eqc,
                                        config.feature_rows,
                                        &mut idx_eq_list,
                                        &mut eq_id_count,
                                    );
                                    counts = em_optimize_subset_with_scratch(
                                        &idx_eq_list,
                                        &eq_id_count,
                                        &mut unique_evidence,
                                        &mut no_ambiguity,
                                        config.em_init_type,
                                        config.feature_rows,
                                        only_unique,
                                        config.usa_offsets,
                                        &log,
                                        &mut em_scratch,
                                    );
                                }
                                (false, _, false) => {
                                    // not USA-mode
                                    if only_unique {
                                        cell_counts.unique_counts(&gene_eqc, config.num_features);
                                    } else {
                                        cell_counts.em(
                                            &gene_eqc,
                                            config.em_init_type,
                                            config.num_features,
                                        );
                                    }
                                    sparse_counts = true;
                                }
                                (false, _, true) => {
                                    // not USA-mode
                                    counts = em_optimize_long_read(
                                        &gene_eqc,
                                        &mut unique_evidence,
                                        &mut no_ambiguity,
                                        config.em_init_type,
                                        config.num_features,
                                        only_unique,
                                        &log,
                                    );
                                }
                            }
                        }
                    }

                    if config.num_bootstraps > 0 {
                        if sparse_counts {
                            counts = cell_counts.to_dense();
                        }
                        bootstraps = run_bootstrap_with_scratch(
                            &gene_eqc,
                            config.num_bootstraps,
                            &counts,
                            config.init_uniform,
                            config.summary_stat,
                            &log,
                            &mut em_scratch,
                        );
                    }

                    // clear our local variables
                    // eq_map.clear();

                    // Only the dense resolvers set these. Nothing in quant
                    // reads them, but they are cleared for the next cell.
                    if !sparse_counts {
                        unique_evidence.fill(false);
                        no_ambiguity.fill(false);
                    }

                    // done clearing
                } else {
                    // very small number of reads, avoid data structure
                    // overhead and resolve looking at the actual records
                    pugutils::get_num_molecules_cell_ranger_like_small(
                        &mut c,
                        &shared.tid_to_gid,
                        config.num_features,
                        &mut gene_eqc,
                        config.sa_model,
                        &mut crlike_scratch,
                        config.crlike_umi_edit,
                        config.umi_len,
                        config.resolution == ResolutionStrategy::CellRangerLike,
                        dump_molecules.then_some(&mut cell_mols),
                        &log,
                    );
                    // USA-mode
                    if config.usa_mode {
                        // here, just like for non-USA mode,
                        // we substitute EM with uniform allocation in
                        // this special case
                        match config.resolution {
                            ResolutionStrategy::CellRangerLike
                            | ResolutionStrategy::Parsimony
                            | ResolutionStrategy::ParsimonyGene => {
                                counts = afutils::extract_counts(&gene_eqc, config.feature_rows);
                            }
                            ResolutionStrategy::CellRangerLikeEm
                            | ResolutionStrategy::ParsimonyEm
                            | ResolutionStrategy::ParsimonyGeneEm => {
                                counts = afutils::extract_counts_mm_uniform(
                                    &gene_eqc,
                                    config.feature_rows,
                                );
                            }
                            _ => {
                                counts = vec![0f32; config.num_features];
                                warn!(
                                    log,
                                    "Should not reach here, only cr-like, cr-like-em, parsimony(-gene) and parsimony(-gene)-em are supported in USA-mode."
                                );
                            }
                        }
                    } else {
                        // non USA-mode
                        counts = vec![0f32; config.num_features];
                        for (k, payload) in gene_eqc.iter() {
                            let v = payload.count();
                            if k.len() == 1 {
                                counts[*k.first().unwrap() as usize] += v as f32;
                            } else {
                                match config.resolution {
                                    ResolutionStrategy::CellRangerLikeEm
                                    | ResolutionStrategy::ParsimonyEm => {
                                        let contrib = 1.0 / (k.len() as f32);
                                        for g in k.iter() {
                                            counts[*g as usize] += contrib;
                                        }
                                    }
                                    _ => {
                                        // otherwise discard gene multimappers
                                    }
                                }
                            }
                        }
                    }
                    // if the user requested bootstraps
                    // NOTE: we check that the specified resolution method
                    // is conceptually compatible with bootstrapping before
                    // invoking `quant`, so we don't bother checking that
                    // here.
                    if config.num_bootstraps > 0 {
                        // TODO: should issue a warning here,
                        // bootstrapping doesn't make sense for
                        // unfiltered data.
                        if config.summary_stat {
                            // sample mean = quant
                            bootstraps.push(counts.clone());
                            // sample var = 0
                            bootstraps.push(vec![0f32; config.num_features]);
                        } else {
                            // no variation
                            for _ in 0..config.num_bootstraps {
                                bootstraps.push(counts.clone());
                            }
                        }
                    } // if the user requested bootstraps
                } // end of else branch for trivial size cells
            } // end of else block for non-fast-path cells

            if alt_resolution {
                shared.alt_res_cells.lock().unwrap().push(cell_num as u64);
            }

            if used_fast_path {
                shared
                    .tiny_cell_resolved_cells
                    .lock()
                    .unwrap()
                    .push(cell_num as u64);
            }

            //
            // featuresStream << "\t" << numRawReads
            //   << "\t" << numMappedReads
            //
            // For fast-path cells, max_umi/sum_umi/num_expr/expressed_*
            // are already computed sparsely above. Otherwise, extract them
            // from `cell_counts` or, after a dense resolver, from `counts`.
            if sparse_counts {
                (max_umi, sum_umi) =
                    cell_counts.write_nonzero(&mut expressed_ind, &mut expressed_vec);
                num_expr = expressed_vec.len() as u32;
            } else if !used_fast_path {
                let mut max_umi_local = 0.0f32;
                let mut sum_umi_local = 0.0f32;
                expressed_vec.clear();
                expressed_ind.clear();

                for (gn, c) in counts.iter().enumerate() {
                    max_umi_local = if *c > max_umi_local {
                        *c
                    } else {
                        max_umi_local
                    };
                    sum_umi_local += *c;
                    if *c > 0.0 {
                        num_expr += 1;
                        expressed_vec.push(*c);
                        expressed_ind.push(gn);
                    }
                }
                max_umi = max_umi_local;
                sum_umi = sum_umi_local;
            }

            // At probe level the cell has just been resolved on the target
            // axis, by whichever path it took. Hold those entries back for the
            // target matrix and sum them into genes: from here on the gene
            // matrix, and every per-cell statistic taken from it, is that sum.
            // `sum_umi` is invariant under the sum; `max_umi` and `num_expr`
            // are not, so they are recomputed rather than carried over.
            if let Some(probe) = &shared.probe_level_out {
                let target_to_gene = &probe.target_to_gene;
                std::mem::swap(&mut probe_ind, &mut expressed_ind);
                std::mem::swap(&mut probe_vec, &mut expressed_vec);
                gene_acc.resize(config.gene_rows, 0.0);
                gene_touched.clear();
                for (&ti, &v) in probe_ind.iter().zip(probe_vec.iter()) {
                    let g = target_to_gene[ti] as usize;
                    if gene_acc[g] == 0.0 {
                        gene_touched.push(g);
                    }
                    gene_acc[g] += v;
                }
                // a row's entries stay in increasing column order
                gene_touched.sort_unstable();
                expressed_ind.clear();
                expressed_vec.clear();
                max_umi = 0.0;
                sum_umi = 0.0;
                for &g in gene_touched.iter() {
                    // taking the value also clears the accumulator for the
                    // next cell, so it is never zeroed in full
                    let c = std::mem::replace(&mut gene_acc[g], 0.0);
                    expressed_ind.push(g);
                    expressed_vec.push(c);
                    sum_umi += c;
                    if c > max_umi {
                        max_umi = c;
                    }
                }
                num_expr = expressed_vec.len() as u32;
            }

            if num_expr == 0 {
                shared
                    .empty_resolved_cells
                    .lock()
                    .unwrap()
                    .push(cell_num as u64);
            } else if let Some(inverter) = &shared.umi_inverter {
                let usa_gene_count = if config.usa_mode {
                    Some(config.gene_rows / 3)
                } else {
                    None
                };
                let (new_sum, new_max, n_over, n_adj, cell_max_scale) = inverter
                    .apply_to_cell_counts(&expressed_ind, &mut expressed_vec, usa_gene_count);
                sum_umi = new_sum;
                max_umi = new_max;
                local_oversaturated += n_over;
                local_adjusted += n_adj;
                if cell_max_scale > local_max_scale {
                    local_max_scale = cell_max_scale;
                }
            }

            let num_mapped = nrec;
            let dedup_rate = sum_umi / num_mapped as f32;

            let bcint = bc.into();
            let num_unmapped = shared.unmapped_count.get_single(bcint);

            let mapping_rate = num_mapped as f32 / (num_mapped + num_unmapped) as f32;

            // mean of the "expressed" genes
            let mean_expr = sum_umi / num_expr as f32;
            // number of genes with expression > expressed mean
            let num_genes_over_mean = expressed_vec
                .iter()
                .fold(0u32, |acc, x| if x > &mean_expr { acc + 1u32 } else { acc });
            // expressed mean / max expression
            let mean_by_max = mean_expr / max_umi;

            // Decode and format both auxiliary rows before taking the shared
            // lock. Only row allocation and paired appends must be serialized.
            let bc_bytes = bitmer_to_bytes((bc.into(), config.barcode_len as u8));
            let bc_str = unsafe { std::str::from_utf8_unchecked(&bc_bytes) };
            // Every multi-sample record must name a sample in the manifest; an
            // index outside it would otherwise drop the sample_name field and
            // misalign this featureDump.txt row.
            let sample_name = match (sample_idx_from_rec, shared.sample_names.as_ref()) {
                (Some(si), Some(names)) => match names.get(si) {
                    Some(name) => Some(name.as_str()),
                    None => {
                        output_error = Some(anyhow::anyhow!(
                            "cell {} has sample index {}, but collation_manifest.bin names only {} samples; re-run `alevin-fry collate` on this input",
                            bc_str,
                            si,
                            names.len()
                        ));
                        shared.output_failed.store(true, Ordering::Relaxed);
                        break;
                    }
                },
                _ => None,
            };
            barcode_buf.clear();
            feature_buf.clear();
            if let Some(sn) = sample_name {
                writeln!(barcode_buf, "{}_{}", sn, bc_str).unwrap();
                write!(feature_buf, "{}\t{}\t", bc_str, sn).unwrap();
            } else {
                writeln!(barcode_buf, "{}", bc_str).unwrap();
                write!(feature_buf, "{}\t", bc_str).unwrap();
            }
            writeln!(
                feature_buf,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                num_mapped + num_unmapped,
                num_mapped,
                sum_umi,
                mapping_rate,
                dedup_rate,
                mean_by_max,
                num_expr,
                num_genes_over_mean
            )
            .unwrap();

            let cell_output = (|| -> anyhow::Result<usize> {
                let row_index = {
                    let mut writer = shared
                        .bcout
                        .lock()
                        .map_err(|_| anyhow::anyhow!("barcode/feature output lock was poisoned"))?;
                    let row_index = writer.row_index;
                    writer
                        .barcode_file
                        .write_all(barcode_buf.as_bytes())
                        .context("could not write barcode output")?;
                    writer
                        .feature_file
                        .write_all(feature_buf.as_bytes())
                        .context("could not write feature output")?;
                    writer.row_index += 1;
                    row_index
                };
                for (&ind, &val) in expressed_ind.iter().zip(expressed_vec.iter()) {
                    matrix_batch
                        .push(row_index, ind, val, &shared.matrix_out)
                        .context("could not write count matrix")?;
                }
                if let Some(probe_out) = probe_writer(&shared.probe_level_out) {
                    for (&ind, &val) in probe_ind.iter().zip(probe_vec.iter()) {
                        probe_batch
                            .push(row_index, ind, val, probe_out)
                            .context("could not write probe count matrix")?;
                    }
                }
                if let Some(output) = &shared.bootstrap_out {
                    boot_helper
                        .record_cell(row_index, &bootstraps, output)
                        .context("could not write bootstrap matrices")?;
                }
                if let Some(batch) = mol_batch.as_mut() {
                    // The tiny-cell fast path is winner-take-all whatever `-r` is.
                    let em = !used_fast_path
                        && matches!(
                            config.resolution,
                            ResolutionStrategy::CellRangerLikeEm
                                | ResolutionStrategy::ParsimonyEm
                                | ResolutionStrategy::ParsimonyGeneEm
                        );
                    batch
                        .add_cell(bc_str, sample_idx_from_rec, &cell_mols, em)
                        .context("could not write molecule table")?;
                }
                Ok(row_index)
            })();
            let row_index = match cell_output {
                Ok(row_index) => row_index,
                Err(error) => {
                    output_error = Some(error);
                    shared.output_failed.store(true, Ordering::Relaxed);
                    break;
                }
            };

            // if we are dumping the equivalence class output, fill in
            // the in-memory representation here.
            if config.dump_eq {
                let eqmap_deref = shared.eqid_map_lock.lock();
                let geqmap = &mut *eqmap_deref.unwrap();
                // the next available global id for a gene-level
                // equivalence class
                let mut next_id = geqmap.global_eqc.len() as u64;
                for (labels, payload) in gene_eqc.iter() {
                    let count = payload.count();
                    let mut found = true;
                    match geqmap.global_eqc.get(labels) {
                        Some(eqid) => {
                            geqmap.cell_level_count.push((*eqid, count));
                        }
                        None => {
                            found = false;
                            geqmap.cell_level_count.push((next_id, count));
                        }
                    }
                    if !found {
                        geqmap.global_eqc.insert(labels.clone(), next_id);
                        next_id += 1;
                    }
                }
                //let bc_mer: BitKmer = (bc, bclen as u8);
                geqmap.cell_offset.push((row_index, gene_eqc.len()));
            }
            // Reset the gene eqc map only if it was used (i.e., NOT the fast path).
            // Fast-path cells never touch gene_eqc, so clearing it is pure waste —
            // and the O(capacity) clear was the 95% bottleneck when processing
            // millions of tiny cells. Keyed off `used_fast_path` rather than
            // re-deriving it from the threshold, so the two can never disagree.
            if !used_fast_path {
                if gene_eqc.capacity() > 256 {
                    gene_eqc = HashMap::with_hasher(ahash::RandomState::with_seeds(
                        2u64, 7u64, 1u64, 8u64,
                    ));
                } else {
                    gene_eqc.clear();
                }
            }
        } // for all cells in this meta chunk
    } // for each meta chunk
    if !shared.output_failed.load(Ordering::Relaxed) {
        let flush_output = (|| -> anyhow::Result<()> {
            matrix_batch
                .flush(&shared.matrix_out)
                .context("could not flush count matrix batch")?;
            if let Some(probe_out) = probe_writer(&shared.probe_level_out) {
                probe_batch
                    .flush(probe_out)
                    .context("could not flush probe count matrix batch")?;
            }
            if let Some(output) = &shared.bootstrap_out {
                boot_helper
                    .flush(output)
                    .context("could not flush bootstrap batches")?;
            }
            if let Some(batch) = mol_batch.as_mut() {
                batch.flush().context("could not flush molecule table")?;
            }
            Ok(())
        })();
        if let Err(error) = flush_output {
            output_error = Some(error);
            shared.output_failed.store(true, Ordering::Relaxed);
        }
    }
    if let Some(probe) = &shared.probe_level_out {
        probe
            .same_gene_reads
            .fetch_add(same_gene_reads, Ordering::Relaxed);
    }
    if local_oversaturated > 0 {
        shared
            .oversaturated_entries
            .fetch_add(local_oversaturated, Ordering::Relaxed);
    }
    if local_adjusted > 0 {
        shared
            .adjusted_entries
            .fetch_add(local_adjusted, Ordering::Relaxed);
    }
    if local_max_scale > 1.0 {
        let mut cur = shared.max_scale_bits.load(Ordering::Relaxed);
        while local_max_scale > f64::from_bits(cur) {
            match shared.max_scale_bits.compare_exchange_weak(
                cur,
                local_max_scale.to_bits(),
                Ordering::Relaxed,
                Ordering::Relaxed,
            ) {
                Ok(_) => break,
                Err(actual) => cur = actual,
            }
        }
    }
    match output_error {
        Some(error) => Err(error),
        None => Ok(local_nrec),
    }
}

// ==========================================================================
// Parallel RAD reader.
//
// `quant` reads the collated RAD with a single producer thread that frames
// chunks into the shared consumer work-queue. When the collated RAD is read
// *cold* (working set exceeds RAM, evicting the RAD before quant), that single
// producer starves the EM consumers. When collate wrote a chunk-offset sidecar
// (`map.collated.rad.chunkidx`), N filler threads instead read disjoint chunk
// ranges into the SAME queue; consumers are unchanged. Auto-engages on the
// sidecar and falls back to the single reader when it is absent, mismatched, or
// fails to load — so default behavior is unchanged when no index exists.
//
// The sidecar records on-disk chunk offsets (framing sizes, compressed when a
// codec is applied). Each filler materializes chunks in the uncompressed layout
// the consumers parse: verbatim for uncompressed RADs, or decompressing each
// chunk's payload with the file's `ChunkCodec` (producer-side, matching the
// stock reader) for per-chunk-compressed RADs. Only the legacy whole-file `.sz`
// stream is excluded — it is not chunk-seekable and takes the `.sz` reader path.
// ==========================================================================

/// Meta-chunk buffer size for the parallel reader. Must match libradicl's
/// internal fill buffer (`readers.rs`); a follow-up should expose it from
/// libradicl as a `pub const` so the two cannot silently drift.
const RAD_META_CHUNK_BUFSIZE: usize = 524_208;

/// Default parallel RAD reader count when a sidecar is present. ~4 is the
/// measured sweet spot (the read becomes compute-bound once consumers are fed).
/// `AF_RAD_READERS` overrides it; set 1 to force the single-reader path.
const DEFAULT_RAD_READERS: usize = 4;

/// Read the chunk-offset sidecar: `(num_chunks, offsets)` with `num_chunks + 1`
/// absolute byte offsets (`offsets[i]` = chunk i header; last = EOF).
fn load_chunkidx(idx_path: &std::path::Path) -> anyhow::Result<(usize, Vec<u64>)> {
    let mut f = BufReader::new(File::open(idx_path)?);
    let mut b8 = [0u8; 8];
    f.read_exact(&mut b8)?;
    let num_chunks = u64::from_le_bytes(b8) as usize;
    let mut offsets = Vec::with_capacity(num_chunks + 1);
    for _ in 0..(num_chunks + 1) {
        f.read_exact(&mut b8)?;
        offsets.push(u64::from_le_bytes(b8));
    }
    Ok((num_chunks, offsets))
}

/// Load and validate the sidecar before trusting its byte ranges: the chunk
/// count must match the RAD header, and the final offset must equal the RAD
/// file length (guards against a stale sidecar left by an earlier collate).
fn load_and_validate_chunkidx(
    idx_path: &std::path::Path,
    rad_path: &std::path::Path,
    hdr_num_chunks: u64,
) -> anyhow::Result<(usize, Vec<u64>)> {
    let (num_chunks, offsets) = load_chunkidx(idx_path)?;
    if num_chunks != hdr_num_chunks as usize {
        anyhow::bail!("chunk index count ({num_chunks}) != RAD header ({hdr_num_chunks})");
    }
    let file_len = std::fs::metadata(rad_path)?.len();
    match offsets.last() {
        Some(&last) if last == file_len => Ok((num_chunks, offsets)),
        Some(&last) => {
            anyhow::bail!("chunk index is stale: end offset {last} != RAD length {file_len}")
        }
        None => anyhow::bail!("chunk index is empty"),
    }
}

/// One filler thread: read chunks `[lo, hi)` from `start_off`, packing them into
/// `MetaChunk`s onto the shared queue. Each chunk is materialized in the
/// uncompressed on-disk layout (`[nbytes][nrec][records]`) the consumers parse:
/// for [`ChunkCodec::None`](libradicl::codec::ChunkCodec) the on-disk bytes are
/// copied verbatim; for a per-chunk codec the record payload is decompressed
/// here (producer-side, exactly as the stock reader does) and the chunk header's
/// `nbytes` is rewritten to the decompressed size. `MetaChunk` boundaries are a
/// batching detail and do not affect the records parsed. Never touches the done
/// flag (the coordinator owns it).
#[allow(clippy::too_many_arguments)]
fn fill_range<R>(
    rad_path: &std::path::Path,
    start_off: u64,
    lo: usize,
    hi: usize,
    offsets: &[u64],
    codec: libradicl::codec::ChunkCodec,
    record_context: &<R as MappedRecord>::ParsingContext,
    queue: &crossbeam_queue::ArrayQueue<libradicl::readers::MetaChunk<R>>,
    pbar: &ProgressBar,
) -> anyhow::Result<()>
where
    R: MappedRecord,
    <R as MappedRecord>::ParsingContext: RecordContext + Clone,
{
    use libradicl::codec::ChunkCodec;
    let mut br = BufReader::new(File::open(rad_path)?);
    br.seek(SeekFrom::Start(start_off))?;
    let mut buf = vec![0u8; RAD_META_CHUNK_BUFSIZE];
    let mut scratch: Vec<u8> = Vec::new(); // on-disk (compressed) chunk bytes when codec != None
    let mut cbytes = 0u32;
    let mut crec = 0u32;
    let mut chunks_in_meta = 0usize;
    let mut first_chunk = lo;
    for chunk_idx in lo..hi {
        let disk_nbytes = (offsets[chunk_idx + 1] - offsets[chunk_idx]) as usize;
        let boffset = cbytes as usize;
        // Materialize this chunk into `buf` at `boffset` in the uncompressed
        // layout, returning its (uncompressed) framing size.
        let dec_nbytes: usize = if codec == ChunkCodec::None {
            if boffset + disk_nbytes > buf.len() {
                buf.resize(boffset + disk_nbytes, 0);
            }
            br.read_exact(&mut buf[boffset..boffset + disk_nbytes])
                .with_context(|| format!("failed reading chunk {chunk_idx}; RAD truncated?"))?;
            disk_nbytes
        } else {
            scratch.resize(disk_nbytes, 0);
            br.read_exact(&mut scratch)
                .with_context(|| format!("failed reading chunk {chunk_idx}; RAD truncated?"))?;
            let records = libradicl::codec::decompress_payload(codec, &scratch[8..disk_nbytes])
                .with_context(|| format!("failed decompressing chunk {chunk_idx}"))?;
            let nb = records.len() + 8;
            if boffset + nb > buf.len() {
                buf.resize(boffset + nb, 0);
            }
            buf[boffset..boffset + 4].copy_from_slice(&(nb as u32).to_le_bytes());
            buf[boffset + 4..boffset + 8].copy_from_slice(&scratch[4..8]); // nrec, verbatim
            buf[boffset + 8..boffset + nb].copy_from_slice(&records);
            nb
        };
        let nrec = u32::from_le_bytes([
            buf[boffset + 4],
            buf[boffset + 5],
            buf[boffset + 6],
            buf[boffset + 7],
        ]);
        chunks_in_meta += 1;
        cbytes += dec_nbytes as u32;
        crec += nrec;
        let is_last = chunk_idx + 1 == hi;
        if is_last || cbytes as usize >= RAD_META_CHUNK_BUFSIZE {
            let mut mc = libradicl::readers::MetaChunk::<R>::new(
                first_chunk,
                chunks_in_meta,
                cbytes,
                crec,
                record_context.clone(),
                buf.clone(),
            );
            while let Err(t) = queue.push(mc) {
                mc = t;
                while queue.is_full() {
                    std::thread::yield_now();
                }
            }
            pbar.inc(chunks_in_meta as u64);
            first_chunk += chunks_in_meta;
            chunks_in_meta = 0;
            cbytes = 0;
            crec = 0;
            buf.resize(RAD_META_CHUNK_BUFSIZE, 0);
        }
    }
    Ok(())
}

/// Coordinator: split `num_chunks` into `num_readers` byte-balanced ranges on
/// chunk boundaries, spawn one filler per range, and set the done flag exactly
/// once after all fillers finish (on every exit path, including panic) — only
/// from here, never from a filler (which would strand the others).
#[allow(clippy::too_many_arguments)]
fn parallel_fill_from_index<R>(
    rad_path: &std::path::Path,
    num_chunks: usize,
    offsets: &[u64],
    num_readers: usize,
    prelude: &RadPrelude,
    codec: libradicl::codec::ChunkCodec,
    queue: std::sync::Arc<crossbeam_queue::ArrayQueue<libradicl::readers::MetaChunk<R>>>,
    done_var: std::sync::Arc<AtomicBool>,
    pbar: &ProgressBar,
) -> anyhow::Result<()>
where
    R: MappedRecord,
    <R as MappedRecord>::ParsingContext: RecordContext + Clone + Send,
{
    struct DoneGuard(std::sync::Arc<AtomicBool>);
    impl Drop for DoneGuard {
        fn drop(&mut self) {
            self.0.store(true, Ordering::SeqCst);
        }
    }
    let _done_guard = DoneGuard(done_var);

    let total = offsets[num_chunks] - offsets[0];
    let mut bounds: Vec<usize> = Vec::with_capacity(num_readers + 1);
    bounds.push(0);
    for p in 1..num_readers {
        let target = offsets[0] + (total * p as u64) / (num_readers as u64);
        let c = offsets.partition_point(|&o| o < target).min(num_chunks);
        bounds.push(c);
    }
    bounds.push(num_chunks);

    // Prefer the collated RAD's declared tag roles (#64) so a role-annotated file
    // whose tags use non-conventional names still quantifies; falls back to the
    // b/b0/u name bridge for un-annotated (legacy) files.
    let record_context = prelude
        .get_record_context_prefer_roles::<<R as MappedRecord>::ParsingContext>()
        .map_err(|e| anyhow::anyhow!("could not get record context: {e}"))?;

    std::thread::scope(|s| {
        let mut handles = Vec::new();
        for p in 0..num_readers {
            let lo = bounds[p];
            let hi = bounds[p + 1];
            if lo >= hi {
                continue;
            }
            let start_off = offsets[lo];
            let q = queue.clone();
            let pbar_ref = &*pbar;
            let rc = record_context.clone();
            handles.push(s.spawn(move || {
                fill_range::<R>(
                    rad_path, start_off, lo, hi, offsets, codec, &rc, &q, pbar_ref,
                )
            }));
        }
        let mut first_err: Option<anyhow::Error> = None;
        for h in handles {
            match h.join() {
                Ok(Ok(())) => {}
                Ok(Err(e)) if first_err.is_none() => first_err = Some(e),
                Ok(Err(_)) => {}
                Err(_) if first_err.is_none() => {
                    first_err = Some(anyhow::anyhow!("RAD filler thread panicked"))
                }
                Err(_) => {}
            }
        }
        match first_err {
            Some(e) => Err(e),
            None => Ok(()),
        }
    })
}

pub(crate) fn do_quantify<T: BufRead, B, R, P>(
    mut br: T,
    quant_opts: QuantOpts,
    prelude: RadPrelude,
    file_tag_map: TagMap,
    sample_bc_extractor: Option<SampleIdxExtractor<R>>,
) -> anyhow::Result<()>
where
    B: ConvertiblePrimitiveInteger,
    u64: From<B>,
    R: MappedRecord
        + CollatableMappedRecord<B>
        + KnownSize
        + UmiTaggedRecord
        + OptionalAlignmentExtras
        + 'static,
    <R as MappedRecord>::ParsingContext: RecordContext,
    <R as MappedRecord>::ParsingContext: Clone,
    <R as MappedRecord>::ParsingContext: Send,
    P: EqClassPayload,
{
    let parent = std::path::Path::new(quant_opts.input_dir);
    // Load collation manifest if present (multi-barcode data).
    // Build a lookup from cell_num (chunk index) → sample index,
    // plus a list of sample names. This is used to write sample-prefixed
    // barcodes and the sample_name column in featureDump.txt directly
    // during quantification, avoiding a non-deterministic post-processing step.
    let manifest_path = parent.join("collation_manifest.bin");
    // For multi-barcode data, build a Vec of sample names indexed by sample index.
    // The collation stores the integer sample index in barcodes[0] of each record,
    // so quant reads it directly and indexes into this Vec — no HashMap needed.
    let sample_names = if manifest_path.exists() {
        ensure_ordinal_sample_indices(&parent.join("collate.json"))?;
        let manifest = CollationManifest::read_from_file(&manifest_path)?;
        let names: Vec<String> = manifest
            .sample_groups
            .iter()
            .map(|g| {
                g.name
                    .as_deref()
                    .unwrap_or(&format!("{:x}", g.key))
                    .to_string()
            })
            .collect();
        Some(Arc::new(names))
    } else {
        None
    };

    let init_uniform = quant_opts.init_uniform;
    let summary_stat = quant_opts.summary_stat;
    let dump_eq = quant_opts.dump_eq;
    let dump_molecules = quant_opts.dump_molecules;
    let resolution = quant_opts.resolution;
    let pug_exact_umi = quant_opts.pug_exact_umi;
    let crlike_umi_edit = quant_opts.crlike_umi_edit;
    let umi_saturation_mode = quant_opts.umi_saturation_mode;
    let mut sa_model = quant_opts.sa_model;
    // When the cr-like UMI correction is on, DISABLE the tiny-cell fast path by
    // forcing the threshold to 0, so every cell is resolved by the cr-like resolver
    // (which runs correct_umis_cellranger) instead of quantify_small_cell_sparse,
    // which exact-dedups and would bypass the correction. Announced below (not silent).
    let tiny_cell_thresh = if crlike_umi_edit > 0 {
        0
    } else {
        quant_opts.small_thresh
    };
    let large_graph_thresh = quant_opts.large_graph_thresh;
    let filter_list = quant_opts.filter_list;
    let log = quant_opts.log;
    // The tiny-cell fast-path override above changes a user-visible flag; announce it
    // (mirroring the sa-model reset log) so --small-thresh is not silently ignored
    // when the cr-like UMI correction is on.
    if crlike_umi_edit > 0 && quant_opts.small_thresh != 0 {
        info!(
            log,
            "cr-like UMI correction (--umi-edit-dist {}) is enabled, so the tiny-cell fast path (--small-thresh {}) is disabled (threshold forced to 0); every cell is resolved by the corrected cr-like resolver.",
            crlike_umi_edit,
            quant_opts.small_thresh
        );
    }
    let num_threads = quant_opts.num_threads;
    let num_bootstraps = quant_opts.num_bootstraps;

    let hdr = &prelude.hdr;
    // in the collated rad file, we have 1 cell per chunk.
    // we make this value `mut` since, if we have a non-empty
    // filter list, the number of cells will be dictated by
    // it's length.
    let mut num_cells = hdr.num_chunks;

    info!(
        log,
        "paired : {:?}, ref_count : {}, num_chunks : {}",
        hdr.is_paired != 0,
        hdr.ref_count.to_formatted_string(&Locale::en),
        hdr.num_chunks.to_formatted_string(&Locale::en)
    );

    // now that we have the header, parse and convert the
    // tgmap.

    // first, build a hash of each transcript to it's index
    let rnhasher = ahash::RandomState::with_seeds(2u64, 7u64, 1u64, 8u64);
    let mut rname_to_id: HashMap<String, u32, ahash::RandomState> =
        HashMap::with_capacity_and_hasher(hdr.ref_count as usize, rnhasher);
    for (i, n) in hdr.ref_names.iter().enumerate() {
        rname_to_id.insert(n.clone(), i as u32);
    }
    //println!("{:?}", hdr.ref_names);

    // will hold the unique gene names in the order they are encountered
    let mut gene_names: Vec<String> = Vec::with_capacity((hdr.ref_count / 2) as usize);
    let gnhasher = ahash::RandomState::with_seeds(2u64, 7u64, 1u64, 8u64);
    let mut gene_name_to_id: HashMap<String, u32, ahash::RandomState> =
        HashMap::with_hasher(gnhasher);

    let usa_mode;
    let tid_to_gid;
    // parse the tg-map; this is expected to be a 2-column
    // tsv file if we are dealing with one status of transcript
    // e.g. just spliced, or 3-column tsv if we are dealing with
    // both spliced and unspliced.  The type will be automatically
    // determined.
    match afutils::parse_tg_map(
        quant_opts.tg_map,
        hdr.ref_count as usize,
        &rname_to_id,
        &mut gene_names,
        &mut gene_name_to_id,
    ) {
        Ok((v, us)) => {
            tid_to_gid = v;
            usa_mode = us;
            if usa_mode {
                // The Cell Ranger-style Hamming-1 UMI correction
                // (correct_umis_cellranger) operates on raw gene ids. In USA mode
                // those ids are spliced/unspliced/ambiguous variants, so a
                // per-(cell, gene-variant) correction is not the Cell Ranger
                // operation and can silently drop molecules (a UMI with one spliced
                // and one unspliced read of the same gene reads as a tie -> both
                // low-support -> dropped). usa_mode is auto-detected from a 3-column
                // tg-map, so the main.rs prefer-ambiguity guard does not catch the
                // default winner-take-all USA invocation; fail loud here.
                if crlike_umi_edit >= 1 {
                    anyhow::bail!(
                        "--umi-edit-dist 1 (cr-like Hamming-1 UMI correction) is not supported in USA mode (a spliced+unspliced tg-map); it is only meaningful for a spliced-only reference"
                    );
                }
                match resolution {
                    ResolutionStrategy::Parsimony
                    | ResolutionStrategy::ParsimonyEm
                    | ResolutionStrategy::ParsimonyGene
                    | ResolutionStrategy::ParsimonyGeneEm => {
                        info!(
                            log,
                            "currently USA-mode (all-in-one unspliced/spliced/ambiguous) analysis using parsimony(-gene) or parsimony(-gene)-em resolution is EXPERIMENTAL."
                        );
                    }
                    _ => {}
                }
            } else {
                // the SplicedAmbiguityModel of PreferAmbiguity only makes sense when we are
                // operating `usa_mode`, so if the user has set that here, inform them
                // it will be changed back to winner-take-all
                match sa_model {
                    SplicedAmbiguityModel::WinnerTakeAll => {}
                    _ => {
                        info!(
                            log,
                            "When not operating in USA-mode (all-in-one unspliced/spliced/ambiguous), the SplicedAmbiguityModel will be ignored."
                        );
                        sa_model = SplicedAmbiguityModel::WinnerTakeAll;
                    }
                }
            }
        }
        Err(e) => {
            return Err(e);
        }
    }

    // The feature axis is requested, never inferred: `quant` resolves per gene and
    // `quant-probe` per reference target. Probe-ness is a property of the
    // reference, which neither the RAD file nor generate-permit-list sees -- a
    // multi-barcode layout, for instance, says nothing about whether the targets
    // are probes. The gene matrix is written either way; --probe-mtx adds the
    // per-probe matrix it was summed from, and changes nothing that is computed.
    let probe_level = quant_opts.probe_level;
    if quant_opts.probe_mtx && !probe_level {
        anyhow::bail!("--probe-mtx requires probe-level quantification; use `quant-probe`.");
    }

    if probe_level {
        // The equivalence classes are built on the probe axis, so the ids in
        // gene_eqclass.txt.gz are reference-target ids. Its format is positional
        // (feature count, class count, then one line per class), so it cannot
        // carry that caveat itself.
        if dump_eq {
            warn!(
                log,
                "--dump-eqclasses with probe-level quantification: UMIs are resolved per probe, so the ids in each equivalence class of gene_eqclass.txt.gz are probe (reference target) ids, not gene ids, and its first line is the number of probes. The ids index the probe names in probe_quants_mat_cols.txt."
            );
        }
        // The bootstrap reports the uncertainty in how the EM allocates a molecule
        // that several features could claim. Flex probes are designed to target a
        // single gene with minimal cross-reactivity, so multi-mapping is rare
        // enough that a bootstrap is not considered necessary here. It is refused
        // rather than silently dropped, like every other option this axis cannot
        // honour, so a run never produces less than what was asked for.
        if num_bootstraps > 0 {
            anyhow::bail!(
                "--num-bootstraps is not supported with probe-level quantification. The bootstrap reports the uncertainty in how the EM allocates a molecule that several features could claim. Flex probes are designed to target a single gene with minimal cross-reactivity, so multi-mapping is rare enough that a bootstrap is not considered necessary here. Re-run without --num-bootstraps."
            );
        }
        // parsimony-gene(-em) build the equivalence map with the reads already
        // projected to genes (`init_from_chunk_gene_level`), so the UMI graph is
        // deduplicated per gene: there is never a per-probe assignment to sum.
        let rejected = match resolution {
            ResolutionStrategy::ParsimonyGene => Some(("parsimony-gene", "parsimony")),
            ResolutionStrategy::ParsimonyGeneEm => Some(("parsimony-gene-em", "parsimony-em")),
            _ => None,
        };
        if let Some((name, counterpart)) = rejected {
            anyhow::bail!(
                "--resolution {name} is not supported with probe-level quantification: it builds gene-level equivalence classes, so no per-probe assignment survives to sum. Use --resolution {counterpart} instead."
            );
        }
        // A 3-column tg-map asks for USA mode, which this axis cannot honour for
        // two separate reasons.
        //
        // The status column of a probe set does not mean what USA mode's means.
        // 10x marks a probe `spliced` when it spans an exon-exon junction, so its
        // evidence is mature mRNA alone, and `unspliced` when it does not, in
        // which case it cannot tell mature from nascent transcript. So a
        // non-junction probe is *ambiguous* in USA terms, not unspliced -- and a
        // transcriptome probe set carries no nascent-specific probe, so USA's
        // unspliced layer has little to hold. Read as a splicing state, the column would
        // write the bulk of a probe set into the unspliced layer (46,022 of the
        // 53,519 included probes of the human v2 set) while those probes mostly
        // measure mature mRNA. 10x uses the two classes of one gene to estimate
        // genomic-DNA background, which is what the column is for.
        //
        // Separately, the splicing state USA mode reports is a resolution
        // outcome, not an annotation: a UMI reaches a gene's ambiguous slot by
        // being compatible with both its spliced and its unspliced variant, which
        // relies on the overlapping transcripts of a transcriptome reference. A
        // probe reference carries little such overlap, so there is next to nothing
        // for that resolution to act on.
        if usa_mode {
            anyhow::bail!(
                "a 3-column (target, gene, status) tg-map is not supported with probe-level quantification. USA mode exists for the splicing ambiguity of a transcriptome reference, which is very rare in a probe reference; and a probe set's status column marks whether the probe spans an exon-exon junction, not the splicing state of a molecule. Pass a 2-column (target, gene) tg-map."
            );
        }
    }

    info!(
        log,
        "tg-map contained {} genes mapping to {} transcripts.",
        gene_names.len().to_formatted_string(&Locale::en),
        tid_to_gid.len().to_formatted_string(&Locale::en)
    );

    // USA mode is detected from the tg-map, so main.rs cannot reject these
    // combinations when it parses the arguments; refuse them here, before any
    // output is written. Bootstrapping is not implemented for USA mode, and
    // trivial resolution counts molecules per gene id, which USA mode splits
    // into spliced, unspliced and ambiguous ids.
    if usa_mode {
        anyhow::ensure!(
            num_bootstraps == 0,
            "currently USA-mode (all-in-one unspliced/spliced/ambiguous) analysis cannot be used with bootstrapping; drop --num-bootstraps or use a 2-column tg-map."
        );
        anyhow::ensure!(
            resolution != ResolutionStrategy::Trivial,
            "--resolution trivial is not supported in USA mode (a 3-column spliced/unspliced tg-map); use another resolution, such as cr-like or cr-like-em, or a 2-column tg-map."
        );
    }

    // read the map for the number of unmapped reads per corrected barcode
    let bc_unmapped_map: Arc<libradicl::unmapped::CollatedUnmappedCounts> = Arc::new(
        libradicl::unmapped::CollatedUnmappedCounts::read_from_file(
            &parent.join("unmapped_bc_count_collated.bin"),
        )
        .unwrap_or_else(|_| {
            libradicl::unmapped::CollatedUnmappedCounts::new_single(
                libradicl::rad_types::RadIntId::U32,
            )
        }),
    );

    // file-level
    let fl_tags = &prelude.file_tags;
    info!(log, "read {:?} file-level tags", fl_tags.tags.len());
    // read-level
    let rl_tags = &prelude.read_tags;
    info!(log, "read {:?} read-level tags", rl_tags.tags.len());
    // alignment-level
    let al_tags = &prelude.aln_tags;
    info!(log, "read {:?} alignemnt-level tags", al_tags.tags.len());

    //let file_tag_map = prelude.file_tags.parse_tags_from_bytes(&mut br)?;
    info!(log, "File-level tag values {:?}", file_tag_map);

    // Get the (cell) barcode length: role-declared if present, else the
    // cblen/b{1,0}len file-tag conventions (single/multi legacy). One shared
    // resolver defines the precedence.
    let barcode_len: u16 = afutils::resolve_declared_len(
        MultiBarcodeRecordContext::cell_bc_len_from_roles(&prelude.read_tags),
        &file_tag_map,
        &["cblen", "b1len", "b0len"],
        "cell barcode",
        log,
    )?;

    // UMI length in bases from the RAD file-level "ulen" tag (chemistry/header,
    // NOT data-derived); caps the Hamming-1 neighbour scan in cr-like UMI
    // correction. Only required when the correction is requested: a RAD without
    // `ulen` (older salmon/piscem-cpp output, third-party writers) must still
    // quant with --umi-edit-dist 0. `umi_len` must be the *packed* width.
    let umi_len: u32 = if crlike_umi_edit > 0 {
        let umi_len_bases: u16 = file_tag_map
            .get("ulen")
            .context(
                "--umi-edit-dist >= 1 (cr-like Hamming-1 UMI correction) requires the `ulen` file-level tag",
            )?
            .try_into()?;
        anyhow::ensure!(
            umi_len_bases <= 32,
            "ulen ({umi_len_bases}) exceeds the 32-base capacity of the u64 UMI packing"
        );
        umi_len_bases as u32
    } else {
        0
    };

    // The molecule table decodes UMIs to sequences, so it needs their length.
    let molecule_umi_len: usize = if dump_molecules {
        let umi_len_bases: u16 = file_tag_map
            .get("ulen")
            .context("--dump-molecules requires the `ulen` file-level tag (the UMI length)")?
            .try_into()?;
        umi_len_bases as usize
    } else {
        0
    };

    // if we have a filter list, extract it here
    let mut retained_bc: Option<HashSet<u64, ahash::RandomState>> = None;
    if let Some(fname) = filter_list {
        match afutils::read_filter_list(fname, barcode_len) {
            Ok(fset) => {
                // the number of cells we expect to
                // actually process
                num_cells = fset.len() as u64;
                retained_bc = Some(fset);
            }
            Err(e) => {
                return Err(e);
            }
        }
    }

    let mut _num_reads: usize = 0;

    let pbar = ProgressBar::with_draw_target(
        Some(num_cells),
        ProgressDrawTarget::stderr_with_hz(5u8), // update at most 5 times/sec.
    );
    pbar.set_style(
        ProgressStyle::default_bar()
            .template(
                "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos:>7}/{len:7} {msg}",
            )
            .expect("ProgressStyle template was invalid.")
            .progress_chars("╢▌▌░╟"),
    );

    // Trying this parallelization strategy to avoid
    // many temporary data structures.

    // We have a work queue that contains collated chunks
    // (i.e. data at the level of each cell).  One thread
    // populates the queue, and the remaining worker threads
    // pop a chunk, perform the quantification, and update the
    // output.  The updating of the output requires acquiring
    // separate locks for matrix batches and paired barcode/feature rows.

    // create a thread-safe queue based on the number of worker threads
    let n_workers = if num_threads > 1 {
        (num_threads - 1) as usize
    } else {
        1
    };
    // Per-chunk codec advertised by the collated RAD's file tags (absent => None).
    // The chunk readers decompress transparently so consumers see uncompressed
    // records; `ParallelChunkReader::new` alone assumes None, so set it here.
    let chunk_codec = libradicl::codec::chunk_codec_from_tag_map(&file_tag_map)?;

    // Optional short-UMI anisotropic cavity saturation calibration.
    // Performs a fast pre-scan over the first ~256 cells (up to 50k molecules)
    // of `map.collated.rad` before launching the worker threads.
    let collapse_model = match resolution {
        ResolutionStrategy::Trivial => UmiCollapseModel::ExactOnly,
        ResolutionStrategy::CellRangerLike | ResolutionStrategy::CellRangerLikeEm => {
            if crlike_umi_edit >= 1 {
                UmiCollapseModel::CellRangerEdit1
            } else {
                UmiCollapseModel::ExactOnly
            }
        }
        ResolutionStrategy::Parsimony
        | ResolutionStrategy::ParsimonyEm
        | ResolutionStrategy::ParsimonyGene
        | ResolutionStrategy::ParsimonyGeneEm => {
            if pug_exact_umi {
                UmiCollapseModel::ExactOnly
            } else {
                UmiCollapseModel::ParsimonyEdit1
            }
        }
    };
    let oversaturated_entries = Arc::new(AtomicU64::new(0));
    let adjusted_entries = Arc::new(AtomicU64::new(0));
    let max_scale_bits = Arc::new(AtomicU64::new(1.0f64.to_bits()));
    let (umi_inverter, mut umi_sat_summary): (
        Option<Arc<CavityInverter>>,
        Option<UmiSaturationSummary>,
    ) = if umi_saturation_mode == UmiSaturationMode::Off {
        (None, None)
    } else {
        let role_ulen = prelude.read_tags.tags.iter().find_map(|td| match td.role {
            libradicl::rad_types::TagRole::Umi { len } if len > 0 => Some(len as u16),
            _ => None,
        });
        let parsed_ulen: Option<usize> = match role_ulen {
            Some(b) => {
                anyhow::ensure!(
                    (1..=32).contains(&b),
                    "UMI role length ({b}) is outside the supported 1..=32 base range for UMI saturation correction"
                );
                Some(b as usize)
            }
            None => match file_tag_map.get("ulen") {
                Some(v) => {
                    let b: u16 = v.try_into()?;
                    anyhow::ensure!(
                        (1..=32).contains(&b),
                        "ulen ({b}) is outside the supported 1..=32 base range for UMI saturation correction"
                    );
                    Some(b as usize)
                }
                None => {
                    if umi_saturation_mode == UmiSaturationMode::On {
                        anyhow::bail!(
                            "--umi-saturation-correction on requires either a UMI tag role or the `ulen` file-level tag in the collated RAD file"
                        );
                    }
                    warn!(
                        log,
                        "--umi-saturation-correction auto: `ulen` file-level tag is absent; skipping saturation correction"
                    );
                    None
                }
            },
        };
        if let Some(sat_umi_len) = parsed_ulen {
            let rad_path = parent.join("map.collated.rad");
            if rad_path.exists() {
                let calib = calibrate_from_rad_file::<B, R>(
                    &rad_path,
                    chunk_codec,
                    &tid_to_gid,
                    usa_mode,
                    sat_umi_len,
                )?;
                let (m_eff, k_nb, _) = calib.anisotropic_params();
                let pressure = if m_eff > 0.0 {
                    let factor = match collapse_model {
                        UmiCollapseModel::ExactOnly => 1.0,
                        _ => k_nb.max(1.0),
                    };
                    (calib.max_gene_u as f64) * factor / m_eff
                } else {
                    0.0
                };
                let should_activate = match umi_saturation_mode {
                    UmiSaturationMode::On => true,
                    UmiSaturationMode::Auto => {
                        sat_umi_len <= AUTO_SHORT_UMI_LEN || pressure > AUTO_PRESSURE_THRESH
                    }
                    UmiSaturationMode::Off => false,
                };
                if should_activate {
                    if let Some(inv) = CavityInverter::fit(&calib, collapse_model) {
                        info!(
                            log,
                            "UMI saturation correction active (mode={}, model={:?}, L={}, M_eff={:.1}, k_nb={:.2}, u_peak={:.1}, n_peak={:.1}, calib={} cells / {} molecules)",
                            umi_saturation_mode,
                            collapse_model,
                            sat_umi_len,
                            inv.m_eff,
                            inv.k_nb,
                            inv.u_peak,
                            inv.n_peak,
                            calib.cells_sampled,
                            calib.molecules_sampled
                        );
                        let summary = UmiSaturationSummary {
                            mode: umi_saturation_mode,
                            active: true,
                            model: Some(collapse_model),
                            umi_len: sat_umi_len,
                            cells_sampled: calib.cells_sampled,
                            molecules_sampled: calib.molecules_sampled,
                            m_eff: Some(inv.m_eff),
                            k_nb: Some(inv.k_nb),
                            u_peak: Some(inv.u_peak),
                            n_peak: Some(inv.n_peak),
                            n_entries_adjusted: 0,
                            max_scale_factor: 1.0,
                            n_oversaturated_entries: 0,
                        };
                        (Some(Arc::new(inv)), Some(summary))
                    } else {
                        warn!(
                            log,
                            "UMI saturation calibration yielded insufficient signal ({} cells, {} molecules); skipping saturation correction",
                            calib.cells_sampled,
                            calib.molecules_sampled
                        );
                        (
                            None,
                            Some(UmiSaturationSummary {
                                mode: umi_saturation_mode,
                                active: false,
                                model: Some(collapse_model),
                                umi_len: sat_umi_len,
                                cells_sampled: calib.cells_sampled,
                                molecules_sampled: calib.molecules_sampled,
                                m_eff: Some(m_eff),
                                k_nb: Some(k_nb),
                                u_peak: None,
                                n_peak: None,
                                n_entries_adjusted: 0,
                                max_scale_factor: 1.0,
                                n_oversaturated_entries: 0,
                            }),
                        )
                    }
                } else {
                    info!(
                        log,
                        "UMI saturation correction auto: not engaged (L={}, M_eff={:.1}, max_gene_u={}, pressure={:.2e})",
                        sat_umi_len,
                        m_eff,
                        calib.max_gene_u,
                        pressure
                    );
                    (
                        None,
                        Some(UmiSaturationSummary {
                            mode: umi_saturation_mode,
                            active: false,
                            model: Some(collapse_model),
                            umi_len: sat_umi_len,
                            cells_sampled: calib.cells_sampled,
                            molecules_sampled: calib.molecules_sampled,
                            m_eff: Some(m_eff),
                            k_nb: Some(k_nb),
                            u_peak: None,
                            n_peak: None,
                            n_entries_adjusted: 0,
                            max_scale_factor: 1.0,
                            n_oversaturated_entries: 0,
                        }),
                    )
                }
            } else {
                warn!(
                    log,
                    "UMI saturation correction requested, but {} is not a seekable collated RAD file on disk; skipping calibration",
                    rad_path.display()
                );
                (None, None)
            }
        } else {
            (None, None)
        }
    };

    let mut chunk_reader = libradicl::readers::ParallelChunkReader::<R>::new(
        &prelude,
        std::num::NonZeroUsize::new(n_workers).unwrap(),
    )
    .with_chunk_codec(chunk_codec);

    // each thread needs a *read-only* copy of this transcript <-> gene map
    let tid_to_gid_shared = std::sync::Arc::new(tid_to_gid);
    // the number of reference sequences
    let ref_count = hdr.ref_count as u32;

    // the number of genes (different than the number of reference sequences, which are transcripts)
    let num_genes = gene_name_to_id.len();

    // create our output directory
    let output_path = std::path::Path::new(quant_opts.output_dir);
    fs::create_dir_all(output_path)?;

    // create sub-directory for matrix
    let output_matrix_path = output_path.join("alevin");
    fs::create_dir_all(&output_matrix_path)?;

    // well need a protected handle to write out the barcode
    let bc_path = output_matrix_path.join("quants_mat_rows.txt");
    let bc_file = fs::File::create(bc_path)?;

    if num_bootstraps > 0 && !summary_stat {
        warn!(
            log,
            "Full per-replicate MTX output is not supported; writing bootstrap mean and variance instead."
        );
    }

    let ff_path = output_path.join("featureDump.txt");
    let mut ff_file = fs::File::create(ff_path)?;
    if sample_names.is_some() {
        writeln!(
            ff_file,
            "CB\tsample_name\tCorrectedReads\tMappedReads\tDeduplicatedReads\tMappingRate\tDedupRate\tMeanByMax\tNumGenesExpressed\tNumGenesOverMean"
        )?;
    } else {
        writeln!(
            ff_file,
            "CB\tCorrectedReads\tMappedReads\tDeduplicatedReads\tMappingRate\tDedupRate\tMeanByMax\tNumGenesExpressed\tNumGenesOverMean"
        )?;
    }
    let alt_res_cells = Arc::new(Mutex::new(Vec::<u64>::new()));
    let empty_resolved_cells = Arc::new(Mutex::new(Vec::<u64>::new()));
    let tiny_cell_resolved_cells = Arc::new(Mutex::new(Vec::<u64>::new()));

    // the length of the vector of gene counts we'll use
    let num_rows = if usa_mode {
        // the number of genes should be the max gene id + 1
        // over the gene ids in gene_name_to_id.  The +2 is
        // because the ids in gene_name_to_id are only for
        // the spliced genes, leaving a space in between for each
        // unspliced variant; so +1 to get the largest valid index and
        // another +1 to get the size (ids are 0 based).
        let mid = (gene_name_to_id
            .values()
            .max()
            .expect("gene name to id map should not be empty.")
            + 2) as usize;

        // spliced, unspliced, ambiguous for each gene
        // but num genes already accounts for spliced & unspliced
        mid + (mid / 2)
    } else {
        num_genes
    };

    let usa_offsets = if usa_mode {
        Some((num_rows / 3, (2 * num_rows / 3)))
    } else {
        None
    };

    // `num_rows` is the width of the gene matrix, which is what gets written.
    // The resolver may work on a wider axis: one column per reference target.
    // This is the one place that decides; everything downstream reads `axis`.
    let axis = if probe_level {
        FeatureAxis::probes(tid_to_gid_shared.clone(), hdr.ref_count as usize)
    } else {
        FeatureAxis::genes(tid_to_gid_shared.clone(), num_rows, num_genes)
    };

    // The count-matrix column names (quants_mat_cols.txt): the gene names, or
    // in USA mode the spliced, then unspliced (-U), then ambiguous (-A) names.
    let feature_names: Arc<Vec<String>> = Arc::new(if usa_mode {
        gene_names
            .iter()
            .cloned()
            .chain(gene_names.iter().map(|g| format!("{g}-U")))
            .chain(gene_names.iter().map(|g| format!("{g}-A")))
            .collect()
    } else {
        gene_names.clone()
    });

    let molecule_out = if dump_molecules {
        let path = output_matrix_path.join(MOLECULE_TABLE_NAME);
        info!(log, "writing the molecule table to {}", path.display());
        Some(Arc::new(MoleculeTableWriter::create(
            &path,
            sample_names.as_deref().map(Vec::as_slice),
            {
                let labeler = FeatureLabeler::new(feature_names.clone(), usa_mode);
                // At probe level the resolver's labels are reference targets;
                // project them onto genes through the table the gene matrix
                // is summed with.
                match &axis.target_to_gene {
                    Some(target_to_gene) => labeler.with_target_to_gene(target_to_gene.clone()),
                    None => labeler,
                }
            },
            molecule_umi_len,
        )?))
    } else {
        None
    };

    let bc_writer = Arc::new(Mutex::new(QuantOutputInfo {
        barcode_file: BufWriter::with_capacity(MATRIX_BUFFER_CAPACITY, bc_file),
        feature_file: BufWriter::with_capacity(MATRIX_BUFFER_CAPACITY, ff_file),
        row_index: 0usize,
    }));

    let open_matrix = |name: &str, width: usize| -> anyhow::Result<MatrixMarketWriter<File>> {
        let path = output_matrix_path.join(name);
        let file =
            File::create(&path).with_context(|| format!("could not create {}", path.display()))?;
        Ok(MatrixMarketWriter::new(file, num_cells as usize, width)?)
    };
    let matrix_out = Arc::new(Mutex::new(open_matrix("quants_mat.mtx", num_rows)?));
    let bootstrap_out = if num_bootstraps > 0 {
        Some(Arc::new(BootstrapOutput {
            mean: Mutex::new(open_matrix("bootstraps_mean.mtx", num_rows)?),
            variance: Mutex::new(open_matrix("bootstraps_var.mtx", num_rows)?),
        }))
    } else {
        None
    };
    // The target matrix is written alongside the gene matrix it was summed
    // into, sharing its rows; the projection table travels with it.
    let probe_level_out: Option<ProbeLevelOutput> = match &axis.target_to_gene {
        Some(target_to_gene) => Some(ProbeLevelOutput {
            target_to_gene: target_to_gene.clone(),
            writer: if quant_opts.probe_mtx {
                Some(Arc::new(Mutex::new(open_matrix(
                    "probe_quants_mat.mtx",
                    axis.rows,
                )?)))
            } else {
                None
            },
            same_gene_reads: Arc::new(AtomicU64::new(0)),
        }),
        None => None,
    };
    let output_failed = Arc::new(AtomicBool::new(false));

    type WorkerResult = anyhow::Result<usize>;
    let mut thread_handles: Vec<thread::JoinHandle<WorkerResult>> = Vec::with_capacity(n_workers);

    // This is the hash table that will hold the global
    // (i.e. across all cells) gene-level equivalence
    // classes.  We have _not_ yet figured out an efficient
    // way to do this in a lock-free manner, so this
    // structure is protected by a lock for now.
    // This will only be used if the `dump_eq` paramater is true.
    let so = ahash::RandomState::with_seeds(2u64, 7u64, 1u64, 8u64);
    let eqid_map_lock = Arc::new(Mutex::new(EqcMap {
        global_eqc: HashMap::with_hasher(so),
        cell_level_count: Vec::new(),
        cell_offset: Vec::new(),
    }));

    // for each worker, spawn off a thread
    for worker in 0..n_workers {
        // each thread will need to access the work queue
        let chunks = chunk_reader.chunk_iter();
        // and the logger
        let log = log.clone();
        // the shared map the resolver projects targets through
        let tid_to_gid = axis.resolver_map.clone();

        // and the file writer
        let bcout = bc_writer.clone();
        // and the streaming count-matrix writer
        let matrix_out = matrix_out.clone();
        let bootstrap_out = bootstrap_out.clone();
        let probe_level_out = probe_level_out.clone();
        let output_failed = output_failed.clone();
        // global gene-level eqc map
        let eqid_map_lockc = eqid_map_lock.clone();
        // and will need to know the barcode length
        let alt_res_cells = alt_res_cells.clone();
        let empty_resolved_cells = empty_resolved_cells.clone();
        let tiny_cell_resolved_cells = tiny_cell_resolved_cells.clone();
        let unmapped_count = bc_unmapped_map.clone();

        // if we are performing parsimony-gene or parsimony-gene-em
        // resolution, then the equivalence classes will be immediately
        // projected to the gene level.
        let eq_map_type = match resolution {
            ResolutionStrategy::ParsimonyGene | ResolutionStrategy::ParsimonyGeneEm => {
                EqMapType::GeneLevel
            }
            _ => EqMapType::TranscriptLevel,
        };

        let num_eq_targets = match eq_map_type {
            EqMapType::TranscriptLevel => ref_count,
            EqMapType::GeneLevel => {
                // get the max spliced gene ID and add 1 to get the unspliced ID
                // and another 1 to get the size.
                gene_name_to_id
                    .values()
                    .max()
                    .expect("gene name to id map should not be empty.")
                    + 2
            }
        };

        let config = WorkerConfig {
            resolution,
            usa_mode,
            usa_offsets,
            em_init_type: if init_uniform {
                EmInitType::Uniform
            } else {
                EmInitType::Informative
            },
            large_graph_thresh,
            pug_exact_umi,
            crlike_umi_edit,
            umi_len,
            sa_model,
            num_bootstraps,
            init_uniform,
            summary_stat,
            dump_eq,
            num_features: axis.features,
            feature_rows: axis.rows,
            gene_rows: num_rows,
            barcode_len,
            tiny_cell_thresh,
        };

        let shared = WorkerSharedState {
            chunks,
            tid_to_gid,
            bcout,
            matrix_out,
            bootstrap_out,
            probe_level_out,
            output_failed,
            eqid_map_lock: eqid_map_lockc,
            alt_res_cells,
            empty_resolved_cells,
            tiny_cell_resolved_cells,
            unmapped_count,
            sample_names: sample_names.clone(),
            sample_idx_extractor: sample_bc_extractor.clone(),
            molecule_out: molecule_out.clone(),
            umi_inverter: umi_inverter.clone(),
            oversaturated_entries: oversaturated_entries.clone(),
            adjusted_entries: adjusted_entries.clone(),
            max_scale_bits: max_scale_bits.clone(),
        };

        // now, make the worker thread
        let handle = std::thread::spawn(move || {
            run_worker_thread::<_, _, P>(worker, config, shared, log, num_eq_targets, eq_map_type)
        });

        thread_handles.push(handle);
    }

    let cb = |_new_bytes: u64, new_rec: u64| {
        pbar.inc(new_rec);
    };

    // push the work onto the queue for the worker threads
    // we spawned above.
    let reader_result = if let Some(ret_bc) = retained_bc {
        let filter_fn =
            |buf: &[u8], record_context: &<R as MappedRecord>::ParsingContext| -> bool {
                let ch = R::peek_collatable_header(&buf[8..], record_context)
                    .expect("at least one record");
                let ck: u64 = ch.collate_key().into();
                ret_bc.contains(&ck)
            };
        chunk_reader.start_filtered(&mut br, filter_fn, Some(cb))
    } else {
        // Parallel read auto-engages when collate wrote a valid chunk-offset
        // sidecar for this RAD; otherwise the stock single reader. Works for
        // uncompressed and per-chunk-codec RADs alike — the fillers decompress
        // each chunk with `chunk_codec` (producer-side, matching the stock
        // reader), so consumers see uncompressed records either way. It does not
        // apply to the legacy whole-file `.sz` stream (not chunk-seekable), which
        // takes the `.sz` branch at the entry point and never reaches here.
        // `AF_RAD_READERS` overrides the reader count (set 1 to disable).
        let rad_path = parent.join("map.collated.rad");
        let idx_path = parent.join("map.collated.rad.chunkidx");
        let num_readers: usize = std::env::var("AF_RAD_READERS")
            .ok()
            .and_then(|v| v.parse::<usize>().ok())
            .unwrap_or(DEFAULT_RAD_READERS);
        let engage = num_readers >= 2 && rad_path.exists() && idx_path.exists();
        match engage
            .then(|| load_and_validate_chunkidx(&idx_path, &rad_path, hdr.num_chunks))
            .transpose()
        {
            Ok(Some((n, offsets))) => {
                info!(
                    log,
                    "parallel RAD reader: {} readers over {} chunks (codec: {})",
                    num_readers,
                    n,
                    chunk_codec.as_str()
                );
                parallel_fill_from_index::<R>(
                    &rad_path,
                    n,
                    &offsets,
                    num_readers,
                    &prelude,
                    chunk_codec,
                    chunk_reader.get_queue(),
                    chunk_reader.is_done(),
                    &pbar,
                )
            }
            Ok(None) => chunk_reader.start(&mut br, Some(cb)),
            Err(e) => {
                warn!(
                    log,
                    "chunk index present but unusable ({}); using the single reader", e
                );
                chunk_reader.start(&mut br, Some(cb))
            }
        }
    };

    let mut total_records = 0usize;
    let mut worker_error = None;
    for handle in thread_handles {
        let result = match handle.join() {
            Ok(result) => result,
            Err(_) => Err(anyhow::anyhow!("quantification worker panicked")),
        };
        match result {
            Ok(records) => total_records += records,
            Err(error) if worker_error.is_none() => worker_error = Some(error),
            Err(_) => {}
        }
    }
    // Every worker is joined even when input or output failed. Never finalize
    // a partial matrix or write success metadata on these error paths.
    if let Some(error) = worker_error {
        return Err(error);
    }
    reader_result.context("could not read collated RAD input")?;

    let emitted_rows = {
        let mut writer = bc_writer
            .lock()
            .map_err(|_| anyhow::anyhow!("barcode/feature output lock was poisoned"))?;
        writer
            .barcode_file
            .flush()
            .context("could not flush barcode output")?;
        writer
            .feature_file
            .flush()
            .context("could not flush feature output")?;
        writer.row_index
    };
    anyhow::ensure!(
        emitted_rows <= num_cells as usize,
        "quantification emitted {} rows, but the matrix declares only {}; check the cell filter for shared barcodes across samples",
        emitted_rows,
        num_cells
    );
    let total_nnz = finish_matrix(&matrix_out, "count matrix")?;
    info!(
        log,
        "wrote streamed count matrix: {} nonzeros",
        total_nnz.to_formatted_string(&Locale::en)
    );

    // The target matrix carries its own nonzero count in its header, so it has
    // to be finalized just like the gene matrix.
    let probe_nnz = match probe_writer(&probe_level_out) {
        Some(probe_out) => {
            let nnz = finish_matrix(probe_out, "probe count matrix")?;
            info!(
                log,
                "wrote streamed probe count matrix: {} nonzeros",
                nnz.to_formatted_string(&Locale::en)
            );
            Some(nnz)
        }
        None => None,
    };

    if let Some(output) = bootstrap_out {
        let output = Arc::try_unwrap(output)
            .map_err(|_| anyhow::anyhow!("bootstrap output is still held by a worker"))?;
        let mean_nnz = output
            .mean
            .lock()
            .map_err(|_| anyhow::anyhow!("bootstrap mean output lock was poisoned"))?
            .finish()
            .context("could not finalize bootstrap mean matrix")?;
        let var_nnz = output
            .variance
            .lock()
            .map_err(|_| anyhow::anyhow!("bootstrap variance output lock was poisoned"))?
            .finish()
            .context("could not finalize bootstrap variance matrix")?;
        // Preserve the existing file set when no bootstrap means were produced.
        // Close first so removal also works on platforms that lock open files.
        drop(output);
        if mean_nnz == 0 {
            fs::remove_file(output_matrix_path.join("bootstraps_mean.mtx"))?;
            fs::remove_file(output_matrix_path.join("bootstraps_var.mtx"))?;
        } else {
            info!(
                log,
                "wrote bootstrap summary statistics: mean ({} entries), variance ({} entries)",
                mean_nnz,
                var_nnz
            );
        }
    }

    // the gene matrix's columns (see `feature_names`)
    let gn_path = output_matrix_path.join("quants_mat_cols.txt");
    write_label_file(&gn_path, feature_names.iter(), "gene names")?;

    // The probe matrix keeps one column per reference target, in RAD header order.
    // Its rows are the gene matrix's rows -- both matrices take a cell's row index
    // from the same counter, under the same lock that appends that cell's barcode --
    // so the row labels are written out a second time under the probe matrix's own
    // name rather than left implicit, which keeps each matrix loadable from its own
    // triple of files. The probe names also name the ids of the equivalence classes,
    // so -d writes them too; without --probe-mtx they are written alone, as there is
    // no probe matrix for rows to describe.
    if quant_opts.probe_mtx || (probe_level && dump_eq) {
        write_label_file(
            &output_matrix_path.join("probe_quants_mat_cols.txt"),
            hdr.ref_names.iter(),
            "probe names",
        )?;
    }
    if quant_opts.probe_mtx {
        // The barcode file is flushed and no longer written to by this point.
        fs::copy(
            output_matrix_path.join("quants_mat_rows.txt"),
            output_matrix_path.join("probe_quants_mat_rows.txt"),
        )
        .context("could not write probe barcode output")?;
    }

    // Every worker has flushed its rows; write the footer.
    let molecule_table = match &molecule_out {
        Some(out) => {
            let num_molecules = out.finish()?;
            info!(
                log,
                "wrote molecule table: {} molecules",
                num_molecules.to_formatted_string(&Locale::en)
            );
            json!({
                "file": format!("alevin/{MOLECULE_TABLE_NAME}"),
                "num_molecules": num_molecules,
            })
        }
        None => serde_json::Value::Null,
    };

    let pb_msg = format!(
        "finished quantifying {} cells.",
        num_cells.to_formatted_string(&Locale::en)
    );
    pbar.finish_with_message(pb_msg);

    info!(
        log,
        "processed {} total read records",
        total_records.to_formatted_string(&Locale::en)
    );

    // Per-target resolution assumes the targets of a gene rarely share reads, as
    // a probe set's do. On a transcriptome most reads are compatible with several
    // isoforms of their gene, and resolving per isoform drops or splits UMIs that
    // `quant` counts once per gene -- without anything else looking wrong.
    let same_gene_reads = probe_level_out
        .as_ref()
        .map(|probe| probe.same_gene_reads.load(Ordering::Relaxed));
    if let Some(n) = same_gene_reads {
        let frac = if total_records > 0 {
            n as f64 / total_records as f64
        } else {
            0.0
        };
        if frac > SAME_GENE_MULTIMAPPING_WARN_FRAC {
            warn!(
                log,
                "{:.1}% of reads ({} of {}) are compatible with two or more targets of the same gene. `quant-probe` is meant for probe-set references (e.g. 10x Flex), whose probes seldom share reads; on a reference like this one it resolves each UMI among its gene's targets and drops or splits UMIs that `quant` would count once for the gene. If this is a transcriptome, quantify it with `quant` instead.",
                100.0 * frac,
                n.to_formatted_string(&Locale::en),
                total_records.to_formatted_string(&Locale::en)
            );
        } else {
            info!(
                log,
                "{} reads ({:.2}%) are compatible with two or more targets of the same gene",
                n.to_formatted_string(&Locale::en),
                100.0 * frac
            );
        }
    }

    if dump_eq {
        write_eqc_counts(
            &eqid_map_lock,
            axis.rows,
            usa_mode,
            &output_matrix_path,
            log,
        )?;
    }

    // Snapshot the tiny-cell list once: it goes into quant.json both as a
    // count and as the cell numbers themselves.
    let tiny_cell_resolved = tiny_cell_resolved_cells.lock().unwrap().clone();
    if !tiny_cell_resolved.is_empty() {
        info!(
            log,
            "{} of {} cells had fewer than {} records and were resolved with the \
             tiny-cell fast path (cr-like winner-take-all semantics) rather than \
             the requested `{}` strategy; they are listed in quant.json under \
             `tiny_cell_resolved_cell_numbers`. Pass `--small-thresh 0` to disable \
             this and resolve every cell with the requested strategy.",
            tiny_cell_resolved.len(),
            num_cells,
            tiny_cell_thresh,
            resolution
        );
    }

    if let Some(ref mut summary) = umi_sat_summary {
        summary.n_oversaturated_entries = oversaturated_entries.load(Ordering::Relaxed);
        summary.n_entries_adjusted = adjusted_entries.load(Ordering::Relaxed);
        summary.max_scale_factor = f64::from_bits(max_scale_bits.load(Ordering::Relaxed));
    }

    let meta_info = json!({
    "cmd" : quant_opts.cmdline,
    "version_str": quant_opts.version,
    "resolution_strategy" : resolution.to_string(),
    "num_quantified_cells" : num_cells,
    "num_genes" : num_rows,
    "feature_axis" : if probe_level { "probe" } else { "gene" },
    "probe_mtx" : quant_opts.probe_mtx,
    "num_probes" : probe_level.then_some(axis.rows),
    "probe_nnz" : probe_nnz,
    "num_same_gene_multimapping_reads" : same_gene_reads,
    "dump_eq" : dump_eq,
    "molecule_table" : molecule_table,
    "usa_mode" : usa_mode,
    "umi_saturation_correction" : umi_sat_summary,
    "alt_resolved_cell_numbers" : *alt_res_cells.lock().unwrap(),
    "empty_resolved_cell_numbers" : *empty_resolved_cells.lock().unwrap(),
    "num_tiny_cell_resolved" : tiny_cell_resolved.len(),
    "tiny_cell_resolved_cell_numbers" : tiny_cell_resolved,
    "quant_options" : quant_opts
    });

    let mut meta_info_file =
        File::create(output_path.join("quant.json")).context("could not create quant.json")?;
    let aux_info_str =
        serde_json::to_string_pretty(&meta_info).context("could not format quant.json")?;
    meta_info_file
        .write_all(aux_info_str.as_bytes())
        .context("could not write quant.json")?;

    // k3yavi: Todo delete after api stability
    // creating a dummy cmd_info.json for R compatibility
    /*
    let cmd_info = json!({
     "salmon_version": "1.4.0",
     "auxDir": "aux_info"
    });
    let mut cmd_info_file = File::create(output_path.join("quant_cmd_info.json"))
    .expect("couldn't create quant_cmd_info.json file.");
    let cmd_info_str =
    serde_json::to_string_pretty(&cmd_info).expect("could not format quant_cmd_info json.");
    cmd_info_file
    .write_all(cmd_info_str.as_bytes())
    .expect("cannot write to quant_cmd_info.json file");
    */
    Ok(())
}

// TODO: see if we'd rather pass an structure
// with these options
pub fn do_quantify_dispatch<T: BufRead>(mut br: T, quant_opts: QuantOpts) -> anyhow::Result<()> {
    let log = quant_opts.log;
    let prelude = RadPrelude::from_bytes(&mut br)?;
    let file_tag_map = prelude
        .file_tags
        .parse_tags_from_bytes(&mut br)
        .context("could not read the file-level tags of the collated RAD file")?;

    let rec_type = afutils::get_record_type_from_prelude(&prelude, &file_tag_map)?;

    match rec_type {
        KnownRecordType::RnaLong(_bc_len) => {
            info!(log, "record type is long read single-cell RNA-seq");
            do_quantify::<_, u64, ScLongReadRecord, LongReadEqClassPayload>(
                br,
                quant_opts,
                prelude,
                file_tag_map,
                None,
            )
        }
        KnownRecordType::AtacSeq(_bc_len) => {
            info!(log, "record type is short read single-cell ATAC-seq");
            anyhow::bail!("To process atac-seq data, you should use the \"atac\" sub-command");
        }
        KnownRecordType::RnaShortPos(_bc_len) => {
            info!(
                log,
                "record type is short read single-cell RNA-seq with positions"
            );
            do_quantify::<_, u64, AlevinFryReadRecordWithPosition, BasicEqClassPayload>(
                br,
                quant_opts,
                prelude,
                file_tag_map,
                None,
            )
        }
        KnownRecordType::RnaShort(_bc_len) => {
            info!(
                log,
                "record type is standard short read single-cell RNA-seq"
            );
            do_quantify::<_, u64, AlevinFryReadRecord, BasicEqClassPayload>(
                br,
                quant_opts,
                prelude,
                file_tag_map,
                None,
            )
        }
        KnownRecordType::RnaShortMultiBC(cell_bc_len, num_bc) => {
            info!(
                log,
                "record type is multi-barcode single-cell RNA-seq ({} barcode levels, cell BC len = {})",
                num_bc,
                cell_bc_len,
            );

            // Run quantification using MultiBarcodeReadRecord.
            // The collation has grouped records by (sample, cell) and each chunk
            // is one cell's data. collate_key() returns the cell barcode.
            // The sample index extractor reads barcodes[0] (the integer sample
            // index written by the scatter phase) from each record.
            let extractor: Arc<dyn Fn(&MultiBarcodeReadRecord) -> usize + Send + Sync> =
                Arc::new(|rec: &MultiBarcodeReadRecord| -> usize { rec.barcodes[0] as usize });
            do_quantify::<_, u64, MultiBarcodeReadRecord, BasicEqClassPayload>(
                br,
                quant_opts,
                prelude,
                file_tag_map,
                Some(extractor),
            )?;

            Ok(())
        }
    }
}

// TODO: see if we'd rather pass an structure
// with these options
pub fn velo_quantify(_quant_opts: QuantOpts) -> anyhow::Result<()> {
    unimplemented!("not implemented on this branch yet");
    //Ok(())
}

#[cfg(test)]
mod collate_version_tests {
    use super::{ensure_ordinal_sample_indices, parse_release_version};

    #[test]
    fn parses_release_versions() {
        assert_eq!(parse_release_version("0.15.0"), Some((0, 15, 0)));
        assert_eq!(parse_release_version("0.18.3-dev"), Some((0, 18, 3)));
        assert_eq!(parse_release_version("v1.2.3"), Some((1, 2, 3)));
        assert_eq!(parse_release_version("0.15"), None);
    }

    #[test]
    fn rejects_collations_that_stored_plate_positions() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("collate.json");
        for (version, ok) in [
            ("0.11.2", false),
            ("0.14.9", false),
            ("0.15.0", true),
            ("0.18.3", true),
        ] {
            std::fs::write(&path, format!(r#"{{"version_str": "{version}"}}"#)).unwrap();
            assert_eq!(
                ensure_ordinal_sample_indices(&path).is_ok(),
                ok,
                "{version}"
            );
        }
        // no collate.json, or no version: accepted
        std::fs::write(&path, "{}").unwrap();
        assert!(ensure_ordinal_sample_indices(&path).is_ok());
        assert!(ensure_ordinal_sample_indices(&dir.path().join("missing.json")).is_ok());
    }
}
