/*
 * Copyright (c) 2020-2024 COMBINE-lab.
 *
 * This file is part of alevin-fry
 * (see https://www.github.com/COMBINE-lab/alevin-fry).
 *
 * License: 3-clause BSD, see https://opensource.org/licenses/BSD-3-Clause
 */

use anyhow::{Context, bail};
use bio_types::strand::Strand;
use clap::{
    Arg, Command, ValueEnum, arg,
    builder::{
        ArgGroup, IntoResettable, PossibleValue, PossibleValuesParser, TypedValueParser,
        ValueParser,
    },
    crate_authors, crate_version, value_parser,
};
use itertools::Itertools;
use mimalloc::MiMalloc;
use rand::RngExt;
use slog::{Drain, crit, info, o, warn};
use std::path::PathBuf;

use alevin_fry::barcode_correction::{BarcodeNeighborhood, Confidence};
use alevin_fry::cellfilter::{CellFilterMethod, generate_permit_list};
use alevin_fry::cmd_parse_utils::{
    pathbuf_directory_exists_validator, pathbuf_file_exists_validator,
};
use alevin_fry::prog_opts::{self, GenPermitListOpts, QuantOpts};
use alevin_fry::quant::{ResolutionStrategy, SplicedAmbiguityModel};
use alevin_fry::utils::{MIN_THREADS, enforce_thread_floor};

#[global_allocator]
static GLOBAL: MiMalloc = MiMalloc;

// grab the version from the Cargo file.
const VERSION: &str = env!("CARGO_PKG_VERSION");

#[allow(dead_code)]
fn gen_random_kmer(k: usize) -> String {
    const CHARSET: &[u8] = b"ACGT";
    let mut rng = rand::rng();
    let s: String = (0..k)
        .map(|_| {
            let idx = rng.random_range(0..CHARSET.len());
            CHARSET[idx] as char
        })
        .collect();
    s
}

/// Determine the default thread count while enforcing alevin-fry's minimum.
///
/// `std::thread::available_parallelism` is what `num_cpus::get` was here for:
/// on Linux it accounts for the CPU affinity mask and for cgroup v1 and v2
/// quotas, which is what matters when alevin-fry runs inside a container or
/// under a scheduler.
fn available_parallelism(log: &slog::Logger) -> u32 {
    match std::thread::available_parallelism() {
        Ok(parallelism) => {
            let reported = u32::try_from(parallelism.get()).unwrap_or(u32::MAX);
            if reported < MIN_THREADS {
                warn!(
                    log,
                    "std::thread::available_parallelism() reported {} thread, but 2 threads is the practical minimum for alevin-fry; using 2 threads.",
                    reported
                );
            }
            reported.max(MIN_THREADS)
        }
        Err(error) => {
            warn!(
                log,
                "Could not determine available parallelism ({}), but 2 threads is the practical minimum for alevin-fry; using 2 threads.",
                error
            );
            MIN_THREADS
        }
    }
}

fn parse_memory_size(value: &str) -> Result<u64, String> {
    let value = value.trim();
    let split = value
        .find(|c: char| !c.is_ascii_digit() && c != '.')
        .unwrap_or(value.len());
    let (number, suffix) = value.split_at(split);
    if number.is_empty() {
        return Err("memory size must start with a positive number".to_string());
    }
    let number: f64 = number
        .parse()
        .map_err(|_| format!("invalid memory size {value:?}"))?;
    if !number.is_finite() || number <= 0.0 {
        return Err("memory size must be positive and finite".to_string());
    }
    let multiplier = match suffix.trim().to_ascii_lowercase().as_str() {
        "" | "b" => 1_u64,
        "k" | "kb" => 1_000,
        "ki" | "kib" => 1_u64 << 10,
        "m" | "mb" => 1_000_000,
        "mi" | "mib" => 1_u64 << 20,
        "g" | "gb" => 1_000_000_000,
        "gi" | "gib" => 1_u64 << 30,
        "t" | "tb" => 1_000_000_000_000,
        "ti" | "tib" => 1_u64 << 40,
        other => return Err(format!("unsupported memory-size suffix {other:?}")),
    };
    let bytes = number * multiplier as f64;
    if bytes > u64::MAX as f64 {
        return Err("memory size exceeds the supported range".to_string());
    }
    Ok(bytes.round() as u64)
}

#[allow(clippy::manual_clamp)]
fn main() -> anyhow::Result<()> {
    let decorator = slog_term::TermDecorator::new().build();
    let drain = slog_term::CompactFormat::new(decorator)
        .use_custom_timestamp(|out: &mut dyn std::io::Write| {
            write!(out, "{}", chrono::Local::now().format("%Y-%m-%d %H:%M:%S")).unwrap();
            Ok(())
        })
        .build()
        .fuse();
    let drain = slog_async::Async::new(drain).build().fuse();
    let log = slog::Logger::root(drain, o!());

    let num_hardware_threads = available_parallelism(&log);
    let max_num_threads: String = num_hardware_threads.to_string();
    let max_num_collate_threads: String = (16_u32.min(num_hardware_threads).max(2_u32)).to_string();
    let max_num_gpl_threads: String = (8_u32.min(num_hardware_threads).max(2_u32)).to_string();

    let crate_authors = crate_authors!("\n");
    let version = crate_version!();

    // capture the entire command line as a string
    let cmdline = std::env::args().join(" ");

    let convert_app = Command::new("convert")
        .about("Convert a BAM file to a RAD file")
        .version(version)
        .author(crate_authors)
        .arg(
            arg!(-b --bam <BAMFILE> "input SAM/BAM file")
                .required(true)
                .value_parser(pathbuf_file_exists_validator),
        )
        .arg(
            arg!(-t --threads <THREADS> "number of threads to use for processing (minimum: 2; lower values use 2)")
                .required(false)
                .value_parser(value_parser!(u32))
                .default_value(max_num_threads.clone()),
        )
        .arg(arg!(-f --filter_best "keep only the highest scoring alignments for each read"))
        .arg(
            arg!(-o --output <RADFILE> "output RAD file")
                .required(true)
                .value_parser(value_parser!(PathBuf)),
        );

    let view_app = Command::new("view")
        .about("View a RAD file")
        .version(version)
        .author(crate_authors)
        .arg(
            arg!(-r --rad <RADFILE> "input RAD file")
                .required(true)
                .value_parser(pathbuf_file_exists_validator),
        )
        .arg(arg!(-H --header "flag for printing header"));

    let gen_app = Command::new("generate-permit-list")
        .about("Generate a permit list of barcodes from a RAD file")
        .version(version)
        .author(crate_authors)
        .arg(arg!(-i --input <INPUT>  "input directory containing the map.rad RAD file")
            .required(true)
            .value_parser(pathbuf_directory_exists_validator))
        .arg(arg!(-d --"expected-ori" <EXPECTEDORI> "the expected orientation of alignments")
             .required(true)
             .ignore_case(true)
             .value_parser(["fw", "rc", "both", "either"]))
        .arg(arg!(-o --"output-dir" <OUTPUTDIR>  "output directory").required(true).value_parser(value_parser!(PathBuf)))
        .arg(arg!(
            -k --"knee-distance"  "attempt to determine the number of barcodes to keep using the knee distance method."
            )
        )
        .arg(arg!(-t --threads <THREADS> "number of threads to use for the first phase of permit-list generation (minimum: 2; lower values use 2)").value_parser(value_parser!(u32)).default_value(max_num_gpl_threads))
        .arg(arg!(-e --"expect-cells" <EXPECTCELLS> "defines the expected number of cells to use in determining the (read, not UMI) based cutoff")
             .value_parser(value_parser!(usize)))
        .arg(arg!(-f --"force-cells" <FORCECELLS>  "select the top-k most-frequent barcodes, based on read count, as valid (true)")
             .value_parser(value_parser!(usize)))
        .arg(
            arg!(-b --"valid-bc" <VALIDBC> "uses true barcode collected from a provided file")
            .value_parser(pathbuf_file_exists_validator)
        )
        .arg(
            arg!(-u --"unfiltered-pl" <UNFILTEREDPL> "uses an unfiltered external permit list")
            .value_parser(pathbuf_file_exists_validator)
        )
        .group(ArgGroup::new("filter-method")
               .args(["knee-distance", "expect-cells", "force-cells", "valid-bc", "unfiltered-pl"])
               .required(true)
               )
        .arg(
            arg!(-m --"min-reads" <MINREADS> "minimum read count threshold; only used with --unfiltered-pl")
                .value_parser(value_parser!(usize))
                .default_value("10"))
        // Multi-barcode options (e.g., 10x Flex)
        .arg(
            arg!(--"sample-bc-list" <SAMPLELIST> "file containing known sample/library barcodes (one per line); triggers multi-barcode mode")
                .value_parser(pathbuf_file_exists_validator)
        )
        .arg(
            arg!(--"sample-names" <SAMPLENAMES> "file mapping sample barcodes to human-readable names (TSV: barcode\\tname)")
                .value_parser(pathbuf_file_exists_validator)
                .requires("sample-bc-list")
        )
        .arg(
            arg!(--"sample-bc-correction" <SCMODE> "sample-barcode correction policy")
                .value_parser(["exact", "unique", "frequency"])
                .requires("sample-bc-list")
                .conflicts_with("sample-correction-mode")
        )
        .arg(
            arg!(--"sample-correction-mode" <SCMODE> "deprecated alias: exact, or 1-edit (Unique plus substitution-or-shift-1)")
                .value_parser(["exact", "1-edit"])
                .requires("sample-bc-list")
                .hide(true)
        )
        .arg(
            arg!(--"cell-bc-correction" <STRATEGY> "cell-barcode collision policy: `unique` accepts one canonical target; `frequency` uses frozen exact counts and a confidence threshold; `molecule-lbf` runs whitelist-free shared-(target, UMI) Log-Bayes-Factor deconvolution")
                .value_parser(["unique", "frequency", "molecule-lbf"])
                .default_value("unique")
        )
        .arg(
            arg!(--"cell-bc-neighborhood" <NEIGHBORHOOD> "cell-barcode neighbourhood; edit-1 is a compatibility alias for substitution-or-shift-1")
                .value_parser(["hamming-1", "substitution-or-shift-1", "edit-1"])
        )
        .arg(
            arg!(--"sample-bc-neighborhood" <NEIGHBORHOOD> "sample-barcode neighbourhood for non-exact correction")
                .value_parser(["hamming-1", "substitution-or-shift-1", "edit-1"])
                .default_value("hamming-1")
                .requires("sample-bc-list")
        )
        .arg(
            arg!(--"cell-bc-confidence" <CONFIDENCE> "Frequency confidence as a decimal or exact fraction")
                .value_parser(value_parser!(Confidence))
                .default_value("0.975")
        )
        .arg(
            arg!(--"sample-bc-confidence" <CONFIDENCE> "sample-Frequency confidence as a decimal or exact fraction")
                .value_parser(value_parser!(Confidence))
                .default_value("0.975")
                .requires("sample-bc-list")
        )
        .arg(
            arg!(--"memory-limit" <MEMORY> "memory available to deferred GPL correction buffers")
                .value_parser(parse_memory_size)
                .default_value("512MiB")
        )
        .arg(
            arg!(--"tmp-dir" <TMPDIR> "directory for temporary GPL correction spools (default: output directory)")
                .value_parser(value_parser!(PathBuf))
        )
        .arg(
            arg!(--"sample-bc-ori" <SBCORI> "orientation of sample barcodes in the whitelist relative to the read (forward = whitelist matches read as-is; reverse = reverse-complement the whitelist before lookup, e.g. 10x Flex v2)")
                .value_parser(["forward", "reverse"])
                .default_value("forward")
                .requires("sample-bc-list")
        );

    let collate_app = Command::new("collate")
    .about("Collate a RAD file by corrected cell barcode")
    .version(version)
    .author(crate_authors)
    .arg(arg!(-i --"input-dir" <INPUTDIR> "input directory made by generate-permit-list")
        .required(true)
        .value_parser(pathbuf_directory_exists_validator))
    .arg(arg!(-r --"rad-dir" <RADFILE> "the directory containing the RAD file to be collated")
        .required(true)
        .value_parser(pathbuf_directory_exists_validator))
    .arg(arg!(-t --threads <THREADS> "number of threads to use for processing (minimum: 2; lower values use 2)").value_parser(value_parser!(u32)).default_value(max_num_collate_threads))
    .arg(arg!(-c --compress [CODEC] "compress the output collated RAD file; optional per-chunk codec: lz4 (default, pure-Rust) or zstd (requires a build with --features zstd)")
        .num_args(0..=1)
        .default_missing_value("lz4")
        .value_parser(["lz4", "zstd"]))
    .arg(arg!(-m --"max-records" <MAXRECORDS> "deprecated approximate record-count memory control; use --memory-limit")
         .value_parser(value_parser!(u32))
         .conflicts_with("memory-limit")
         .hide(true))
    .arg(arg!(--"memory-limit" <SIZE> "collation buffer budget, excluding indexes and page cache (for example 2GiB or 4GB; default: 2GiB)")
         .value_parser(parse_memory_size)
         .conflicts_with("max-records"))
    .arg(arg!(--"collation-mode" <CMODE> "deprecated compatibility alias; all values select the optimized collator")
         .value_parser(["two-round", "fast"])
         .hide(true));

    // The two subcommands accept different resolution *values*, but the same flag:
    // built once so the help text and parsing rules cannot drift apart.
    fn resolution_arg(parser: impl IntoResettable<ValueParser>) -> Arg {
        arg!(-r --resolution <RESOLUTION> "the resolution strategy by which molecules will be counted")
            .required(true)
            .ignore_case(true)
            .value_parser(parser)
    }

    // `quant` and `quant-probe` differ only in the feature axis UMIs are resolved
    // on, so they share every option the axis does not change. The axis-specific
    // ones are added to each below: bootstrapping and the splicing-ambiguity model
    // are only meaningful per gene, and --probe-mtx only per probe.
    let quant_common = |name: &'static str, about: &'static str, resolution: Arg| {
        Command::new(name)
    .about(about)
    .version(version)
    .author(crate_authors)
    .arg(arg!(-i --"input-dir" <INPUTDIR>  "input directory containing collated RAD file")
        .required(true)
        .value_parser(pathbuf_directory_exists_validator))
    .arg(arg!(-m --"tg-map" <TGMAP>  "transcript to gene map").required(true).value_parser(pathbuf_file_exists_validator))
    .arg(arg!(-o --"output-dir" <OUTPUTDIR> "output directory where quantification results will be written").required(true).value_parser(value_parser!(PathBuf)))
    .arg(arg!(-t --threads <THREADS> "number of threads to use for processing (minimum: 2; lower values use 2)").value_parser(value_parser!(u32)).default_value(max_num_threads.clone()))
    .arg(arg!(-d --"dump-eqclasses" "flag for dumping equivalence classes"))
    .arg(arg!(--"dump-molecules" "write alevin/molecules.parquet: one row per resolved molecule (cell barcode, representative UMI, feature, supporting reads, status), before molecules are summed into the count matrix"))
    .arg(arg!(--"use-mtx" "flag for writing output matrix in matrix market format (default, kept for compatibility)"))
    .arg(arg!(--"use-eds" "[DEPRECATED] EDS output has been removed").hide(true))
    .arg(arg!(--"quant-subset" <SFILE> "file containing list of barcodes to quantify, those not in this list will be ignored").value_parser(pathbuf_file_exists_validator))
    .arg(resolution)
    .arg(arg!(--"umi-edit-dist" <EDIST> "the Hamming distance within which potentially colliding UMIs will be considered for correction; for cr-like/cr-like-em, 1 enables Cell Ranger-style Hamming-1 UMI collapsing (not supported in USA mode)")
        .value_parser(value_parser!(u32))
        .hide(true))
    .arg(arg!(--"umi-saturation-correction" <MODE> "short-UMI anisotropic cavity saturation inversion: off (default), auto (engage on <=8 bp UMIs or detected collision pressure), or on")
        .ignore_case(true)
        .value_parser(value_parser!(alevin_fry::umi_saturation::UmiSaturationMode))
        .default_value("off"))
    .arg(arg!(--"large-graph-thresh" <NVERT> "the order (number of nodes) of a PUG above which the alternative resolution strategy will be applied")
        .value_parser(value_parser!(usize))
        .hide(true))
    .arg(arg!(--"small-thresh" <SMALLTHRESH> "cells with fewer than this many reads are resolved by a fast path that applies cr-like (winner-take-all) semantics regardless of --resolution; pass 0 to resolve every cell with the requested strategy")
        .value_parser(value_parser!(usize))
        .default_value("100"))
    // Multi-sample output option (for multi-barcode RAD files)
    .arg(arg!(--"multi-sample-output" <MSOUTPUT> "deprecated and ignored; multi-sample output is always one combined matrix whose rows are <sample>_<barcode>")
        .value_parser(["separate", "combined", "both"])
        .hide(true))
    };

    let quant_app = quant_common(
        "quant",
        "Quantify expression from a collated RAD file",
        resolution_arg(value_parser!(ResolutionStrategy)),
    )
    .arg(
        arg!(-b --"num-bootstraps" <NUMBOOTSTRAPS> "number of bootstraps to use")
            .value_parser(value_parser!(u32))
            .default_value("0"),
    )
    .arg(arg!(--"init-uniform" "flag for uniform sampling").requires("num-bootstraps"))
    .arg(
        arg!(--"summary-stat" "flag for storing only summary statistics")
            .requires("num-bootstraps"),
    )
    .arg(
        arg!(--"sa-model" <SAMODEL> "preferred model of splicing ambiguity")
            .ignore_case(true)
            .value_parser(value_parser!(SplicedAmbiguityModel))
            .default_value("winner-take-all")
            .hide(true),
    );

    // Probe-level quantification is requested, never inferred: probe-ness is a
    // property of the reference, which neither the RAD file nor
    // generate-permit-list sees. Options this axis cannot honour are simply absent
    // here (-b, --init-uniform, --summary-stat, --sa-model); the resolution
    // strategies it cannot honour are refused by name, with their counterpart.
    let quant_probe_app = quant_common(
        "quant-probe",
        "Quantify a probe-based (e.g. 10x Flex) collated RAD file per probe, summing each gene's probes into its count; for probe-set references only (quantify a transcriptome with `quant`)",
        // parsimony-gene(-em) resolve to genes as the equivalence classes are
        // built, so no per-probe assignment survives to sum. They are hidden
        // rather than dropped: hidden still parses, so the refusal comes from
        // `quantify`, which knows that parsimony-gene's counterpart is parsimony
        // and parsimony-gene-em's is parsimony-em. Dropping them instead left
        // clap to guess the counterpart, and it guessed parsimony-em for both.
        resolution_arg(
            PossibleValuesParser::new([
                PossibleValue::new("trivial"),
                PossibleValue::new("cr-like"),
                PossibleValue::new("cr-like-em"),
                PossibleValue::new("parsimony"),
                PossibleValue::new("parsimony-em"),
                PossibleValue::new("parsimony-gene").hide(true),
                PossibleValue::new("parsimony-gene-em").hide(true),
            ])
            // the parser hands over the value as typed (`-r CR-LIKE` included),
            // so match it as `quant` does, ignoring case
            .map(|s| {
                <ResolutionStrategy as ValueEnum>::from_str(&s, true)
                    .expect("every listed value is a resolution strategy")
            }),
        ),
    )
    .arg(arg!(--"probe-mtx" "also write the probe x cell count matrix the gene matrix was summed from; the gene matrix is written either way"));

    let infer_app = Command::new("infer")
    .about("Perform inference on equivalence class count data")
    .version(version)
    .author(crate_authors)
    .arg(arg!(-c --"count-mat" <EQCMAT> "matrix of cells by equivalence class counts")
        .required(true)
        .value_parser(pathbuf_file_exists_validator))
    .arg(arg!(-e --"eq-labels" <EQLABELS> "file containing the gene labels of the equivalence classes")
        .required(true)
        .value_parser(pathbuf_file_exists_validator))
    .arg(arg!(-o --"output-dir" <OUTPUTDIR> "output directory where quantification results will be written").required(true).value_parser(value_parser!(PathBuf)))
    .arg(arg!(-t --threads <THREADS> "number of threads to use for processing (minimum: 2; lower values use 2)").value_parser(value_parser!(u32)).default_value(max_num_threads.clone()))
    .arg(arg!(--usa "flag specifying that input equivalence classes were computed in USA mode"))
    .arg(arg!(--"quant-subset" <SFILE> "file containing list of barcodes to quantify, those not in this list will be ignored").value_parser(pathbuf_file_exists_validator))
    .arg(arg!(--"use-mtx" "flag for writing output matrix in matrix market format (default, kept for compatibility)"))
    .arg(arg!(--"use-eds" "[DEPRECATED] EDS output has been removed").hide(true));

    let call_cells_app = Command::new("call-cells")
        .about("Perform post-quantification ambient-aware cell calling (deterministic bimodal depth + Dirichlet-Multinomial compositional testing + optional USA nuclear fraction)")
        .version(version)
        .author(crate_authors)
        .arg(arg!(-i --"input-dir" <INPUTDIR> "input directory produced by `alevin-fry quant`")
            .required(true)
            .value_parser(pathbuf_directory_exists_validator))
        .arg(arg!(-o --"output-dir" <OUTPUTDIR> "output directory where cell_calls.tsv, called_barcodes.txt, and call_cells.json will be written")
            .required(true)
            .value_parser(value_parser!(PathBuf)))
        .arg(arg!(-t --threads <THREADS> "number of threads for parallel null-grid evaluation")
            .value_parser(value_parser!(u32))
            .default_value(max_num_threads))
        .arg(arg!(--method <METHOD> "cell-calling algorithm: joint (default), emptydrops, or zipf-bhatt (legacy v0.20.0)")
            .value_parser(["joint", "emptydrops", "zipf-bhatt"])
            .default_value("joint"))
        .arg(arg!(--fdr <FDR> "Benjamini-Hochberg FDR threshold for ambient-divergent rescue")
            .value_parser(value_parser!(f64))
            .default_value("0.01"))
        .arg(arg!(--"min-rescue-umis" <MINUMIS> "minimum UMI total for rescue candidates")
            .value_parser(value_parser!(f64))
            .default_value("20"))
        .arg(arg!(--"min-rescue-h2" <MINH2> "minimum excess Hellinger divergence from ambient RNA required for rescue")
            .value_parser(value_parser!(f64))
            .default_value("0.15"))
        .arg(arg!(--"use-nuclear-fraction" "incorporate USA unspliced/(spliced+unspliced) nuclear fraction into snRNA soup pruning and sub-knee rescue (recommended for snRNA; requires USA-mode input)"))
        .arg(arg!(--"no-per-sample" "disable automatic per-sample stratification on multi-sample (e.g. Flex) matrices"))
        .arg(arg!(--"no-prune" "disable above-knee ambient-soup plateau pruning"))
        .arg(arg!(--"no-rescue" "disable ambient-divergent rescue"))
        .arg(arg!(--force "override pre-filtered input safeguards and run cell calling anyway (diagnostic warnings are still recorded in call_cells.json)"))
        .arg(arg!(--"write-filtered-mtx" "also write a filtered alevin/quants_mat.{mtx,rows,cols} containing only called cells"));

    let atac_app = atac_sub_commands(num_hardware_threads);

    let opts = Command::new("alevin-fry")
        .subcommand_required(true)
        .arg_required_else_help(true)
        .version(version)
        .author(crate_authors)
        .about("Process RAD files from the command line")
        .subcommand(gen_app)
        .subcommand(collate_app)
        .subcommand(quant_app)
        .subcommand(quant_probe_app)
        .subcommand(call_cells_app)
        .subcommand(infer_app)
        .subcommand(convert_app)
        .subcommand(view_app)
        .subcommand(atac_app)
        .get_matches();

    use alevin_fry::atac;
    if let Some(t) = opts.subcommand_matches("atac") {
        info!(&log, "scATAC-seq mode");
        atac::run::run(t, VERSION, &cmdline, &log)?;
    }

    // You can handle information about subcommands by requesting their matches by name
    // (as below), requesting just the name used, or both at the same time
    if let Some(t) = opts.subcommand_matches("generate-permit-list") {
        let input_dir: &PathBuf = t.get_one("input").expect("no input directory specified");
        let output_dir: &PathBuf = t
            .get_one("output-dir")
            .expect("no output directory specified");

        let valid_ori: bool;
        let expected_ori = match t
            .get_one::<String>("expected-ori")
            .unwrap()
            .to_uppercase()
            .as_str()
        {
            "RC" => {
                valid_ori = true;
                Strand::Reverse
            }
            "FW" => {
                valid_ori = true;
                Strand::Forward
            }
            "BOTH" => {
                valid_ori = true;
                Strand::Unknown
            }
            "EITHER" => {
                valid_ori = true;
                Strand::Unknown
            }
            _ => {
                valid_ori = false;
                Strand::Unknown
            }
        };

        if !valid_ori {
            crit!(
                log,
                "{} is not a valid option for --expected-ori",
                expected_ori
            );
            std::process::exit(1);
        }

        let mut fmeth = CellFilterMethod::KneeFinding;

        let _expect_cells: Option<usize> = match t.get_one::<usize>("expect-cells") {
            Some(v) => {
                fmeth = CellFilterMethod::ExpectCells(*v);
                Some(*v)
            }
            None => None,
        };

        if t.get_flag("knee-distance") {
            fmeth = CellFilterMethod::KneeFinding;
        }

        let _force_cells = match t.get_one::<usize>("force-cells") {
            Some(v) => {
                fmeth = CellFilterMethod::ForceCells(*v);
                Some(*v)
            }
            None => None,
        };

        let _valid_bc = match t.get_one::<PathBuf>("valid-bc") {
            Some(v) => {
                fmeth = CellFilterMethod::ExplicitList(v.clone());
                Some(v)
            }
            None => None,
        };

        //let _unfiltered_pl = match t.get_one::<String>("unfiltered-pl") {
        if let Some(v) = t.get_one::<PathBuf>("unfiltered-pl") {
            let min_reads: usize = *t
                .get_one("min-reads")
                .expect("min-reads must be a valid integer");
            if min_reads < 1 {
                crit!(
                    log,
                    "min-reads < 1 is not supported, the value {} was provided",
                    min_reads
                );
                std::process::exit(1);
            }
            fmeth = CellFilterMethod::UnfilteredExternalList(v.clone(), min_reads);
        };

        // velo_mode --- currently, on this branch, it is always false
        let velo_mode = false; //t.get_flag("velocity-mode");
        let gpl_threads = enforce_thread_floor(
            *t.get_one::<u32>("threads")
                .expect("valid integer number of threads"),
            &log,
        ) as usize;

        // Parse multi-barcode options
        let sample_bc_list: Option<PathBuf> = t.get_one::<PathBuf>("sample-bc-list").cloned();
        let sample_names: Option<PathBuf> = t.get_one::<PathBuf>("sample-names").cloned();
        let sample_correction_mode = if let Some(mode) =
            t.get_one::<String>("sample-correction-mode")
        {
            warn!(
                log,
                "--sample-correction-mode is deprecated; use --sample-bc-correction and --sample-bc-neighborhood"
            );
            match mode.as_str() {
                "1-edit" => prog_opts::SampleCorrectionMode::OneEdit,
                _ => prog_opts::SampleCorrectionMode::Exact,
            }
        } else {
            match t
                .get_one::<String>("sample-bc-correction")
                .map(String::as_str)
            {
                Some("unique") => prog_opts::SampleCorrectionMode::Unique,
                Some("frequency") => prog_opts::SampleCorrectionMode::Frequency,
                _ => prog_opts::SampleCorrectionMode::Exact,
            }
        };

        let cell_bc_correction = match t
            .get_one::<String>("cell-bc-correction")
            .map(|s| s.as_str())
        {
            Some("frequency") => prog_opts::CellBarcodeCorrectionStrategy::Frequency,
            Some("molecule-lbf") => prog_opts::CellBarcodeCorrectionStrategy::MoleculeLbf,
            _ => prog_opts::CellBarcodeCorrectionStrategy::Unique,
        };

        let sample_bc_ori = match t.get_one::<String>("sample-bc-ori").map(|s| s.as_str()) {
            Some("reverse") => prog_opts::SampleBarcodeOri::Reverse,
            _ => prog_opts::SampleBarcodeOri::Forward,
        };

        let cell_bc_neighborhood = t
            .get_one::<String>("cell-bc-neighborhood")
            .map(|value| value.parse::<BarcodeNeighborhood>())
            .transpose()?;
        let sample_bc_neighborhood = t
            .get_one::<String>("sample-bc-neighborhood")
            .expect("sample barcode neighbourhood has a default")
            .parse::<BarcodeNeighborhood>()?;
        let cell_bc_confidence = *t
            .get_one::<Confidence>("cell-bc-confidence")
            .expect("cell barcode confidence has a default");
        let sample_bc_confidence = *t
            .get_one::<Confidence>("sample-bc-confidence")
            .expect("sample barcode confidence has a default");
        let memory_limit = *t
            .get_one::<u64>("memory-limit")
            .expect("GPL memory limit has a default");
        let tmp_dir = t.get_one::<PathBuf>("tmp-dir").cloned();

        let gpl_opts = GenPermitListOpts::builder()
            .input_dir(input_dir)
            .output_dir(output_dir)
            .fmeth(fmeth)
            .expected_ori(expected_ori)
            .version(VERSION)
            .threads(gpl_threads)
            .velo_mode(velo_mode)
            .cmdline(&cmdline)
            .log(&log)
            .sample_bc_list(sample_bc_list)
            .sample_names(sample_names)
            .sample_correction_mode(sample_correction_mode)
            .sample_bc_ori(sample_bc_ori)
            .cell_bc_correction(cell_bc_correction)
            .cell_bc_neighborhood(cell_bc_neighborhood)
            .sample_bc_neighborhood(sample_bc_neighborhood)
            .cell_bc_confidence(cell_bc_confidence)
            .sample_bc_confidence(sample_bc_confidence)
            .memory_limit(memory_limit)
            .tmp_dir(tmp_dir)
            .build();

        match generate_permit_list(gpl_opts) {
            Ok(0) => {
                warn!(log, "found 0 corrected barcodes; please check the input.");
            }
            Err(e) => return Err(e),
            _ => (),
        };
    }

    // convert a BAM file, in *transcriptomic coordinates*, with
    // the appropriate barcode and umi tags, into a RAD file
    if let Some(t) = opts.subcommand_matches("convert") {
        let input_file: &PathBuf = t.get_one("bam").unwrap();
        let rad_file: &PathBuf = t.get_one("output").unwrap();
        let num_threads = enforce_thread_floor(*t.get_one("threads").unwrap(), &log);
        let filter: bool = t.get_flag("filter_best");
        alevin_fry::convert::bam2rad(input_file, rad_file, num_threads, filter, &log)?
    }

    // convert a rad file to a textual representation and write to stdout
    if let Some(t) = opts.subcommand_matches("view") {
        let rad_file: &PathBuf = t.get_one("rad").unwrap();
        let print_header = t.get_flag("header");
        alevin_fry::convert::view(rad_file, print_header, &log)?;
    }

    // collate a rad file to group together all records corresponding
    // to the same corrected barcode.
    if let Some(t) = opts.subcommand_matches("collate") {
        let input_dir: &PathBuf = t.get_one("input-dir").unwrap();
        let rad_dir: &PathBuf = t.get_one("rad-dir").unwrap();
        let num_threads = enforce_thread_floor(*t.get_one("threads").unwrap(), &log);
        let codec = alevin_fry::collate::codec_from_compress_arg(
            t.get_one::<String>("compress").map(|s| s.as_str()),
        )?;
        let max_records = t
            .get_one::<u32>("max-records")
            .copied()
            .unwrap_or(30_000_000);
        let memory_limit = t.get_one::<u64>("memory-limit").copied().or_else(|| {
            t.get_one::<u32>("max-records")
                .is_none()
                .then_some(2_u64 << 30)
        });
        if let Some(mode) = t.get_one::<String>("collation-mode") {
            warn!(
                log,
                "--collation-mode={} is deprecated; using the optimized collator", mode
            );
        }
        alevin_fry::collate::collate_with_memory_limit(
            input_dir,
            rad_dir,
            num_threads,
            max_records,
            memory_limit,
            codec,
            &cmdline,
            VERSION,
            &log,
        )
        .with_context(|| format!("could not collate the RAD file in {}", rad_dir.display()))?;
    }

    // perform quantification of a collated rad file.
    // `quant` and `quant-probe` run the same quantification; they differ in the
    // feature axis, and so in which options exist at all. Everything below is
    // shared, so the two stay in step by construction.
    let quant_invocation = opts
        .subcommand_matches("quant")
        .map(|t| (t, false))
        .or_else(|| opts.subcommand_matches("quant-probe").map(|t| (t, true)));

    if let Some((t, probe_level)) = quant_invocation {
        let num_threads = enforce_thread_floor(*t.get_one("threads").unwrap(), &log);
        // Bootstrapping and the splicing-ambiguity model are only meaningful per
        // gene, so `quant-probe` does not define them; --probe-mtx is only
        // meaningful per probe, so `quant` does not define it. Reading an argument
        // a subcommand never declared would panic, hence the split.
        let (num_bootstraps, init_uniform, summary_stat, sa_model) = if probe_level {
            (0u32, false, false, SplicedAmbiguityModel::WinnerTakeAll)
        } else {
            (
                *t.get_one("num-bootstraps").unwrap(),
                t.get_flag("init-uniform"),
                t.get_flag("summary-stat"),
                *t.get_one::<SplicedAmbiguityModel>("sa-model").unwrap(),
            )
        };
        let probe_mtx = probe_level && t.get_flag("probe-mtx");
        let dump_eq = t.get_flag("dump-eqclasses");
        let dump_molecules = t.get_flag("dump-molecules");
        if t.get_flag("use-eds") {
            anyhow::bail!(
                "--use-eds is no longer supported. EDS output has been removed as of v0.12."
            );
        }
        // never implemented: quant always writes a single combined matrix
        if let Some(mode) = t.get_one::<String>("multi-sample-output") {
            warn!(
                log,
                "--multi-sample-output={} is deprecated and has no effect; quant always writes one combined matrix, whose rows are named <sample>_<barcode> for multi-sample (e.g. Flex) input",
                mode
            );
        }
        let input_dir: &PathBuf = t.get_one("input-dir").unwrap();
        let output_dir: &PathBuf = t.get_one("output-dir").unwrap();
        let tg_map: &PathBuf = t.get_one("tg-map").unwrap();
        let resolution = *t.get_one::<ResolutionStrategy>("resolution").unwrap();
        let umi_saturation_mode = *t
            .get_one::<alevin_fry::umi_saturation::UmiSaturationMode>("umi-saturation-correction")
            .unwrap();
        let small_thresh = *t.get_one("small-thresh").unwrap();
        let filter_list: Option<&PathBuf> = t.get_one("quant-subset");
        // Both defaults depend on the strategy, so they are taken from the parsed
        // value. clap's `default_value_ifs` compared the text as typed, so a
        // strategy `ignore_case` accepted in another case (`-r CR-LIKE`) got no
        // --umi-edit-dist at all, and with one given, `-r PARSIMONY` got a
        // --large-graph-thresh of 0.
        let parsimony = matches!(
            resolution,
            ResolutionStrategy::Parsimony
                | ResolutionStrategy::ParsimonyEm
                | ResolutionStrategy::ParsimonyGene
                | ResolutionStrategy::ParsimonyGeneEm
        );
        let large_graph_thresh: usize = t
            .get_one("large-graph-thresh")
            .copied()
            .unwrap_or(if parsimony { 1000 } else { 0 });
        let umi_edit_dist: u32 =
            t.get_one("umi-edit-dist")
                .copied()
                .unwrap_or(if parsimony { 1 } else { 0 });
        let mut pug_exact_umi = false;
        // cr-like Hamming-1 UMI correction level: 0 = off.
        let mut crlike_umi_edit: u32 = 0;

        match umi_edit_dist {
            0 => {
                match resolution {
                    ResolutionStrategy::Trivial
                    | ResolutionStrategy::CellRangerLike
                    | ResolutionStrategy::CellRangerLikeEm => {
                        // already false, not pug_exact_umi because
                        // these methods don't use PUG
                    }
                    ResolutionStrategy::Parsimony
                    | ResolutionStrategy::ParsimonyEm
                    | ResolutionStrategy::ParsimonyGene
                    | ResolutionStrategy::ParsimonyGeneEm => {
                        pug_exact_umi = true;
                    }
                }
            }
            1 => {
                match resolution {
                    ResolutionStrategy::CellRangerLike | ResolutionStrategy::CellRangerLikeEm => {
                        // Cell Ranger-style Hamming-1 UMI correction per
                        // (cell, gene) before winner-take-all resolution.
                        crlike_umi_edit = 1;
                    }
                    ResolutionStrategy::Trivial => {
                        // trivial still has no 1-edit UMI support
                        crit!(
                            log,
                            "\n\nResolution strategy {:?} doesn't currently support 1-edit UMI resolution",
                            resolution
                        );
                        bail!("Invalid command line option");
                    }
                    ResolutionStrategy::Parsimony
                    | ResolutionStrategy::ParsimonyEm
                    | ResolutionStrategy::ParsimonyGene
                    | ResolutionStrategy::ParsimonyGeneEm => {
                        pug_exact_umi = false;
                    }
                }
            }
            j => {
                // no method currently supported edit distance 2 or greater correction
                crit!(
                    log,
                    "\n\nResolution strategy {:?} doesn't currently support {}-edit UMI resolution",
                    resolution,
                    j
                );
                bail!("Invalid command line option");
            }
        }

        // The Hamming-1 UMI correction operates on raw gene ids; in USA
        // (prefer-ambiguity) mode those are spliced/unspliced variants, so the
        // correction is not meaningful there. Reject rather than silently no-op.
        if crlike_umi_edit >= 1 && sa_model == SplicedAmbiguityModel::PreferAmbiguity {
            crit!(
                log,
                "\n\n--umi-edit-dist 1 (cr-like Hamming-1 UMI correction) is not supported with --sa-model prefer-ambiguity"
            );
            bail!("Invalid command line option");
        }

        if dump_eq && (resolution == ResolutionStrategy::Trivial) {
            crit!(
                log,
                "\n\nGene equivalence classes are not meaningful in case of Trivial resolution."
            );
            std::process::exit(1);
        }

        if num_bootstraps > 0 {
            match resolution {
                ResolutionStrategy::CellRangerLikeEm
                | ResolutionStrategy::ParsimonyEm
                | ResolutionStrategy::ParsimonyGeneEm => {
                    // sounds good
                }
                _ => {
                    eprintln!(
                        "\n\nThe num_bootstraps argument was set to {}, but bootstrapping can only be used with the cr-like-em, parsimony-em, or parsimony-gene-em resolution strategies",
                        num_bootstraps
                    );
                    std::process::exit(1);
                }
            }
        }

        // first make sure that the input direcory passed in has the
        // appropriate json file in it.
        // we should take care to document this workflow explicitly.
        let parent = std::path::Path::new(&input_dir);
        let json_path = parent.join("generate_permit_list.json");

        // build the QuantOpts structure
        let quant_opts = QuantOpts::builder()
            .input_dir(input_dir)
            .tg_map(tg_map)
            .output_dir(output_dir)
            .num_threads(num_threads)
            .num_bootstraps(num_bootstraps)
            .init_uniform(init_uniform)
            .summary_stat(summary_stat)
            .dump_eq(dump_eq)
            .dump_molecules(dump_molecules)
            .resolution(resolution)
            .probe_level(probe_level)
            .probe_mtx(probe_mtx)
            .sa_model(sa_model)
            .small_thresh(small_thresh)
            .large_graph_thresh(large_graph_thresh)
            .filter_list(filter_list)
            .pug_exact_umi(pug_exact_umi)
            .crlike_umi_edit(crlike_umi_edit)
            .umi_saturation_mode(umi_saturation_mode)
            .cmdline(&cmdline)
            .version(VERSION)
            .log(&log)
            .build();

        // if the input directory contains the valid json file we want
        // then proceed.  otherwise print a critical error.
        if json_path.exists() {
            let velo_mode = alevin_fry::utils::is_velo_mode(quant_opts.input_dir);
            // velo_quantify has its own feature axis -- it resolves to the spliced
            // and unspliced variants of a gene -- and does not read probe_level.
            // Refuse rather than quantify on an axis that was not asked for.
            if velo_mode && probe_level {
                anyhow::bail!(
                    "this input directory was produced in velocity mode, which resolves to the spliced and unspliced variants of a gene; it has no probe axis to sum. Use `quant` instead of `quant-probe`."
                );
            }
            let result = if velo_mode {
                alevin_fry::quant::velo_quantify(quant_opts)
            } else {
                alevin_fry::quant::quantify(quant_opts)
            };
            result.context("could not quantify RAD file")?;
        } else {
            crit!(
                log,
                "The provided input directory lacks a generate_permit_list.json file; this should not happen."
            );
            bail!(
                "The provided input directory lacks a generate_permit_list.json file; this should not happen."
            );
        }
    } // end quant if

    // Given an input of equivalence class counts, perform inference
    // and output a target-by-cell count matrix.
    if let Some(t) = opts.subcommand_matches("infer") {
        let num_threads = enforce_thread_floor(*t.get_one("threads").unwrap(), &log);
        if t.get_flag("use-eds") {
            anyhow::bail!(
                "--use-eds is no longer supported. EDS output has been removed as of v0.12."
            );
        }
        let output_dir = t.get_one("output-dir").unwrap();
        let count_mat = t.get_one("count-mat").unwrap();
        let eq_label_file = t.get_one("eq-labels").unwrap();
        let filter_list: Option<&PathBuf> = t.get_one("quant-subset");
        let usa_mode = t.get_flag("usa");

        alevin_fry::infer::infer(
            count_mat,
            eq_label_file,
            usa_mode,
            num_threads,
            filter_list,
            output_dir,
            &log,
        )
        .context("could not perform inference from equivalence class counts")?;
    }

    if let Some(t) = opts.subcommand_matches("call-cells") {
        let input_dir: &PathBuf = t.get_one("input-dir").unwrap();
        let output_dir: &PathBuf = t.get_one("output-dir").unwrap();
        let num_threads = (*t.get_one::<u32>("threads").unwrap()).max(1) as usize;
        let method_str: &String = t.get_one("method").unwrap();
        let method = alevin_fry::call_cells::CallCellsMethod::parse(method_str)?;
        let rescue_fdr = *t.get_one::<f64>("fdr").unwrap();
        let min_rescue_umis = *t.get_one::<f64>("min-rescue-umis").unwrap();
        let min_rescue_h2 = *t.get_one::<f64>("min-rescue-h2").unwrap();
        let use_nuclear_fraction = t.get_flag("use-nuclear-fraction");
        let per_sample = !t.get_flag("no-per-sample");
        let enable_prune = !t.get_flag("no-prune");
        let enable_rescue = !t.get_flag("no-rescue");
        let force = t.get_flag("force");
        let write_filtered_mtx = t.get_flag("write-filtered-mtx");

        let config = alevin_fry::call_cells::CallCellsConfig {
            method,
            enable_prune,
            enable_rescue,
            use_nuclear_fraction,
            per_sample,
            rescue_fdr,
            min_rescue_umis,
            min_rescue_h2,
            num_threads,
        };
        let cc_opts = alevin_fry::call_cells::CallCellsOpts {
            input_dir,
            output_dir,
            config,
            force,
            write_filtered_mtx,
            cmdline: &cmdline,
            version: VERSION,
            log: &log,
        };
        alevin_fry::call_cells::run_call_cells(cc_opts)
            .context("could not perform ambient-aware cell calling")?;
    }
    Ok(())
}

fn atac_sub_commands(num_hardware_threads: u32) -> Command {
    let max_num_threads: String = num_hardware_threads.to_string();
    let max_num_collate_threads: String = (16_u32.min(num_hardware_threads).max(2_u32)).to_string();
    let max_num_gpl_threads: String = (8_u32.min(num_hardware_threads).max(2_u32)).to_string();
    let max_num_sort_threads: String = (16_u32.min(num_hardware_threads).max(2_u32)).to_string();

    let crate_authors = crate_authors!("\n");
    let version = crate_version!();

    let gen_app = Command::new("generate-permit-list")
        .about("Generate a permit list of barcodes from a whitelist file")
        .version(version)
        .author(crate_authors)
        .arg(arg!(-i --input <INPUT>  "input directory containing the map.rad file")
            .required(true)
            .value_parser(pathbuf_directory_exists_validator))
        .arg(arg!(-o --"output-dir" <OUTPUTDIR>  "output directory")
            .required(true)
            .value_parser(value_parser!(PathBuf))
        )
        .arg(arg!(-t --threads <THREADS> "number of threads to use for the first phase of permit-list generation (minimum: 2; lower values use 2)").value_parser(value_parser!(u32)).default_value(max_num_gpl_threads))
        .arg(
            arg!(-u --"unfiltered-pl" <UNFILTEREDPL> "uses an unfiltered external permit list")
                .value_parser(pathbuf_file_exists_validator)
        )
        .group(ArgGroup::new("filter-method")
            .args(["unfiltered-pl"])
            .required(true)
        )
        .arg(
            arg!(-m --"min-reads" <MINREADS> "minimum read count threshold; only used with --unfiltered-pl")
                .value_parser(value_parser!(usize))
                .default_value("10"))
        .arg(arg!(-d --"permit-bc-ori" <EXPECTEDORI> "the expected orientation of barcodes in the permit list")
             .ignore_case(true)
             .default_value("rc")
             .value_parser(["fw", "rc"]))
        .arg(
            arg!(--"cell-bc-correction" <STRATEGY> "cell-barcode collision policy")
                .value_parser(["unique", "frequency"])
                .default_value("unique")
        )
        .arg(
            arg!(--"cell-bc-neighborhood" <NEIGHBORHOOD> "cell-barcode neighbourhood")
                .value_parser(["hamming-1", "substitution-or-shift-1", "edit-1"])
                .default_value("hamming-1")
        )
        .arg(
            arg!(--"cell-bc-confidence" <CONFIDENCE> "Frequency confidence as a decimal or exact fraction")
                .value_parser(value_parser!(Confidence))
                .default_value("0.90")
        );

    // Hidden: provisional, and not part of the supported scATAC-seq pipeline.
    // See the module comment on `atac::collate`.
    let collate_app = Command::new("collate")
        .about("Collate a RAD file with corrected cell barcode")
        .hide(true)
        .version(version)
        .author(crate_authors)
        .arg(arg!(-i --"input-dir" <INPUTDIR> "output directory made by generate-permit-list")
            .required(true)
            .value_parser(pathbuf_directory_exists_validator))
        .arg(arg!(-r --"rad-dir" <RADDIR> "the directory containing the map.rad file which will be collated (typically produced as an output of the mapping)")
            .required(true)
            .value_parser(pathbuf_directory_exists_validator))
        .arg(arg!(-t --threads <THREADS> "number of threads to use for processing (minimum: 2; lower values use 2)").value_parser(value_parser!(u32)).default_value(max_num_collate_threads.clone()))
        .arg(arg!(-c --compress "compress the output collated RAD file"))
        .arg(arg!(-m --"max-records" <MAXRECORDS> "the maximum number of read records to keep in memory at once")
            .value_parser(value_parser!(u32))
            .default_value("30000000"));

    let sort_app = Command::new("sort")
        .about("Produce coordinate sorted bed file")
        .version(version)
        .author(crate_authors)
        .arg(arg!(-i --"input-dir" <INPUTDIR> "output directory made by generate-permit-list")
            .required(true)
            .value_parser(pathbuf_directory_exists_validator))
        .arg(arg!(-r --"rad-dir" <RADDIR> "the directory containing the map.rad file which will be sorted (typically produced as an output of the mapping)")
            .required(true)
            .value_parser(pathbuf_directory_exists_validator))
        .arg(arg!(-t --threads <THREADS> "number of threads to use for processing (minimum: 2; lower values use 2)").value_parser(value_parser!(u32)).default_value(max_num_sort_threads))
        .arg(arg!(-c --compress "compress the output of the sorted RAD file"))
        .arg(arg!(-m --"max-records" <MAXRECORDS> "the maximum number of read records to keep in memory at once")
            .value_parser(value_parser!(u32))
            .default_value("30000000"));

    // Hidden: provisional, and not part of the supported scATAC-seq pipeline.
    // See the module comment on `atac::deduplicate`.
    let deduplicate_app = Command::new("deduplicate")
        .about("Deduplicate the RAD file and output a BED file")
        .hide(true)
        .version(version)
        .author(crate_authors)
        .arg(arg!(-i --"input-dir" <INPUTDIR> "input directory made by generate-permit-list that also contains the output of collate")
            .required(true)
            .value_parser(pathbuf_directory_exists_validator))
        .arg(arg!(-t --threads <THREADS> "number of threads to use for processing (minimum: 2; lower values use 2)").value_parser(value_parser!(u32)).default_value(max_num_threads))
        .arg(arg!(-d --"permit-bc-ori" <EXPECTEDORI> "the expected orientation of barcodes in the permit list")
             .ignore_case(true)
             .default_value("rc")
             .value_parser(["fw", "rc"]));

    Command::new("atac")
        .about("subcommand for processing scATAC-seq RAD files")
        .version(version)
        .author(crate_authors)
        .subcommand(gen_app)
        .subcommand(sort_app)
        .subcommand(collate_app)
        .subcommand(deduplicate_app)
}

#[cfg(test)]
mod tests {
    use super::parse_memory_size;

    #[test]
    fn parses_human_readable_memory_sizes() {
        assert_eq!(parse_memory_size("2048").unwrap(), 2048);
        assert_eq!(parse_memory_size("256MiB").unwrap(), 256_u64 << 20);
        assert_eq!(parse_memory_size("1.5 GiB").unwrap(), 3_u64 << 29);
        assert_eq!(parse_memory_size("4GB").unwrap(), 4_000_000_000);
    }

    #[test]
    fn rejects_invalid_memory_sizes() {
        for value in ["", "0", "-1GiB", "1XB", "NaN"] {
            assert!(parse_memory_size(value).is_err(), "accepted {value:?}");
        }
    }
}
