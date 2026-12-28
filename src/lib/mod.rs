//! `unmux`: flexible record parsing and demultiplexing to FASTX/SAM/BAM/CRAM
//! (SAM/BAM/CRAM written unmapped, except an aligned `@RG` split, which keeps
//! its alignments), on the `sassy` approximate matcher.
//!
//! The command language is one quote-free grammar shared by the CLI and sheets.
//! The demux command exposes a `DemuxArgs` struct and a `run_demux` entry
//! point, re-exported here for the binary to dispatch.
#![warn(missing_docs)]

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
pub mod qc;
pub mod readgroup;
pub mod reference;
mod reference_check;
mod sink;
mod tag_index;
pub mod tags;
mod trim;
pub mod writer;

pub use demux::{run_demux, DemuxArgs};
pub use extract::{extract, Extracted, MatchSpan, Segment};
pub use fanout::{
    compile_routing, expand_from_group, load_sample_sheet, parse_sample_sheet, Disposition,
    RemoveTarget, Route, Routing, Target,
};
pub use grammar::{parse_demux, DemuxPlan};
pub use input::{sniff_bytes, sniff_input, Fragment, FragmentReader, InputRecord, SniffedFormat};
pub use matcher::{match_group, next_window, CompiledGroup, GroupOutcome, MatchStrand, TagMatch};
pub use readgroup::{resolve as resolve_read_group, ResolvedReadGroup};
pub use tags::{load_tag_file, load_tag_file_columns, TagColumns, TagEntry, TagSet};
pub use trim::LEARNING_FRAGMENTS;
pub use writer::{output_format, OutputFormat, OutputWriter};
