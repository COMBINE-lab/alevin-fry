/*
 * Copyright (c) 2020-2024 COMBINE-lab.
 *
 * This file is part of alevin-fry
 * (see https://www.github.com/COMBINE-lab/alevin-fry).
 *
 * License: 3-clause BSD, see https://opensource.org/licenses/BSD-3-Clause
 */

pub mod atac;
pub mod barcode_correction;
pub mod call_cells;
pub mod cellfilter;
pub mod cmd_parse_utils;
pub mod collate;
pub mod constants;
pub mod convert;
pub mod correction_plan;
mod correction_spool;
pub mod diagnostics;
pub mod em;
pub mod eq_class;
pub mod infer;
pub mod knee_finding;
pub mod lbf_deconv;
mod matrix_market;
pub mod molecules;
pub mod multinomial;
pub mod prog_opts;
pub mod pugutils;
pub mod quant;
pub mod umi_saturation;
pub mod utils;
