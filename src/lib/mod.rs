//! `unmux`: flexible record parsing and demultiplexing to FASTX/SAM/BAM/CRAM
//! (SAM/BAM/CRAM written unmapped, except an aligned `@RG` split, which keeps
//! its alignments), on the `sassy` approximate matcher.
//!
//! The command language is one quote-free grammar shared by the CLI and sheets.
//! The demux command exposes a `DemuxArgs` struct and a `run_demux` entry
//! point, re-exported here for the binary to dispatch.
#![warn(missing_docs)]

/// The adapter search of chelae, copied from https://github.com/fulcrumgenomics/chelae/commit/1d71de7.
#[allow(clippy::all, deprecated, missing_docs)]
#[rustfmt::skip]
#[doc(hidden)]
pub mod chelae;
mod chunks;
mod cram_raw;
pub mod demux;
pub mod extract;
pub mod fanout;
pub mod grammar;
pub mod input;
pub mod iupac;
pub mod matcher;
pub mod metrics;
pub mod output;
mod per_base;
mod pool;
mod profile;
pub mod qc;
pub mod readgroup;
pub mod reference;
mod reference_check;
mod sink;
mod tag_index;
pub mod tags;
mod trim;
pub mod writer;

pub use demux::{DemuxArgs, run_demux};
pub use extract::{Extracted, MatchSpan, Segment, extract};
pub use fanout::{
    Disposition, RemoveTarget, Route, Routing, Target, compile_routing, expand_from_group,
    load_sample_sheet, parse_sample_sheet,
};
pub use grammar::{DemuxPlan, parse_demux};
pub use input::{Fragment, FragmentReader, InputRecord, SniffedFormat, sniff_bytes, sniff_input};
pub use matcher::{CompiledGroup, GroupOutcome, MatchStrand, TagMatch, match_group, next_window};
pub use readgroup::{ResolvedReadGroup, resolve as resolve_read_group};
pub use tags::{TagColumns, TagEntry, TagSet, load_tag_file, load_tag_file_columns};
pub use trim::LEARNING_FRAGMENTS;
pub use writer::{OutputFormat, OutputWriter, output_format};
