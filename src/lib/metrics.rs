//! Demux metrics: per-fan-out-target and pool-level record counts plus
//! `frac_bases_unextracted`, written as headered, concatenable TSVs
//! (`--metrics-per-sample` / `--metrics-summary`) and always logged to stderr,
//! match counts of each tag of each group (`--metrics-per-tag`),
//! and unassigned record counts by reason (`--metrics-unassigned`): a find bound
//! or `nearest_tie` with its group, `missing_stream` or `short_stream` with its
//! stream, `no_sample`, or `short_template` with its stream.
//!
//! `frac_bases_unextracted` is the fraction of bases in retained records not
//! routed into a `--template` or `--tag` stream, pooled as `sum(unextracted) /
//! sum(denominator)` over the target's records (0 for a pure pass-through run,
//! where the whole record is the output).

use std::collections::BTreeMap;
use std::fs::File;
use std::io::BufWriter;
use std::path::Path;

use ahash::AHashMap;
use anyhow::{Context, Result};
use csv::{Terminator, WriterBuilder};
use serde::Serialize;
use smallvec::SmallVec;
use thousands::Separable;

use crate::fanout::Target;
use crate::matcher::{CompiledGroup, FindFailure, FindKind};
use crate::qc::Unassigned;
use crate::tags::{TagEntry, TagSet};
use crate::trim::Trim;

/// One `--metrics-unassigned` row's reason; the derived order is the row order.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum UnassignedReason {
    FindConstraint { group: usize, kind: FindKind },
    NearestTie { group: usize },
    MissingStream(String),
    ShortStream(String),
    NoSample,
    ShortTemplate(String),
}

impl From<&Unassigned> for UnassignedReason {
    fn from(reason: &Unassigned) -> Self {
        match reason {
            Unassigned::FindConstraint {
                group,
                failure: FindFailure::Bound { kind, .. },
            } => Self::FindConstraint {
                group: *group,
                kind: *kind,
            },
            Unassigned::FindConstraint {
                group,
                failure: FindFailure::NearestTie,
            } => Self::NearestTie { group: *group },
            Unassigned::MissingStream(stream) => Self::MissingStream(stream.clone()),
            Unassigned::ShortStream { stream, .. } => Self::ShortStream(stream.clone()),
            Unassigned::NoSample => Self::NoSample,
            Unassigned::ShortTemplate { stream, .. } => Self::ShortTemplate(stream.clone()),
        }
    }
}

impl UnassignedReason {
    /// The reason, group and stream columns of this reason's row.
    fn columns<'a>(&'a self, groups: &'a [CompiledGroup]) -> (&'a str, &'a str, &'a str) {
        let name = |group: &usize| groups.get(*group).map_or("", |g| g.name.as_str());
        match self {
            Self::FindConstraint { group, kind } => (kind.as_str(), name(group), ""),
            Self::NearestTie { group } => ("nearest_tie", name(group), ""),
            Self::MissingStream(stream) => ("missing_stream", "", stream.as_str()),
            Self::ShortStream(stream) => ("short_stream", "", stream.as_str()),
            Self::NoSample => ("no_sample", "", ""),
            Self::ShortTemplate(stream) => ("short_template", "", stream.as_str()),
        }
    }
}

/// A running per-target tally: records routed to it, and the pooled
/// `frac_bases_unextracted` numerator and denominator.
#[derive(Default, Clone)]
struct TargetTally {
    reads: u64,
    denominator_bases: u64,
    unextracted_bases: u64,
    trimmed: Trimmed,
}

/// Records and bases trimmed by `--trim-adapters`.
#[derive(Default, Clone, Copy)]
struct Trimmed {
    reads_by_overlap: u64,
    reads_by_sequence: u64,
    bases: u64,
}

impl Trimmed {
    fn add(&mut self, more: Self) {
        self.reads_by_overlap += more.reads_by_overlap;
        self.reads_by_sequence += more.reads_by_sequence;
        self.bases += more.bases;
    }

    fn reads(&self) -> u64 {
        self.reads_by_overlap + self.reads_by_sequence
    }
}

/// A tag that a group matched in one record.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct TagFind {
    /// The group's canonical index.
    pub group: usize,
    /// The tag's index in the group.
    pub tag: usize,
    /// The bases substituted, inserted, or deleted.
    pub edits: usize,
}

/// The tags that the groups matched in one record, empty without `--metrics-per-tag`.
pub type TagFinds = SmallVec<[TagFind; 4]>;

/// Accumulated demux metrics for one run.
pub struct Metrics {
    pool: String,
    targets: Vec<Target>,
    per_target: Vec<TargetTally>,
    total: u64,
    pass_through: u64,
    unassigned: u64,
    unassigned_by_reason: BTreeMap<UnassignedReason, u64>,
    tags: AHashMap<TagFind, u64>,
    removed: u64,
    non_primary: u64,
    retained_denominator_bases: u64,
    retained_unextracted_bases: u64,
    /// Whether to write the trimming columns.
    trims: bool,
    trimmed: Trimmed,
    /// Trimmed records whose lone template ends with the start of another read.
    ends_in_other_read: u64,
    /// Per-input-file (segment-index) record-length sum and count, for the mean
    /// record length QC column.
    input_len_sums: Vec<u64>,
    input_len_counts: Vec<u64>,
}

impl Metrics {
    /// A fresh accumulator for `pool` with one tally slot per fan-out `target`
    /// (in first-seen order).
    pub fn new(pool: impl Into<String>, targets: &[Target]) -> Self {
        Self {
            pool: pool.into(),
            targets: targets.to_vec(),
            per_target: vec![TargetTally::default(); targets.len()],
            total: 0,
            pass_through: 0,
            unassigned: 0,
            unassigned_by_reason: BTreeMap::new(),
            tags: AHashMap::new(),
            removed: 0,
            non_primary: 0,
            retained_denominator_bases: 0,
            retained_unextracted_bases: 0,
            trims: false,
            trimmed: Trimmed::default(),
            ends_in_other_read: 0,
            input_len_sums: Vec::new(),
            input_len_counts: Vec::new(),
        }
    }

    /// An empty tally over `targets` fan-out targets, for one batch of records
    /// to add to the metrics of the run with [`Metrics::absorb`].
    pub fn tally(targets: usize) -> Self {
        let mut tally = Self::new(String::new(), &[]);
        tally.per_target = vec![TargetTally::default(); targets];
        tally
    }

    /// Add the counts of `batch`, a [`Metrics::tally`] over the same targets.
    pub fn absorb(&mut self, batch: &Self) {
        for (tally, more) in self.per_target.iter_mut().zip(&batch.per_target) {
            tally.reads += more.reads;
            tally.denominator_bases += more.denominator_bases;
            tally.unextracted_bases += more.unextracted_bases;
            tally.trimmed.add(more.trimmed);
        }
        self.trimmed.add(batch.trimmed);
        self.ends_in_other_read += batch.ends_in_other_read;
        self.total += batch.total;
        self.pass_through += batch.pass_through;
        self.unassigned += batch.unassigned;
        for (reason, reads) in &batch.unassigned_by_reason {
            *self.unassigned_by_reason.entry(reason.clone()).or_default() += reads;
        }
        for (&find, reads) in &batch.tags {
            *self.tags.entry(find).or_default() += reads;
        }
        self.removed += batch.removed;
        self.non_primary += batch.non_primary;
        self.retain_bases(
            batch.retained_denominator_bases,
            batch.retained_unextracted_bases,
        );
        let inputs = batch.input_len_sums.len();
        if self.input_len_sums.len() < inputs {
            self.input_len_sums.resize(inputs, 0);
            self.input_len_counts.resize(inputs, 0);
        }
        for input in 0..inputs {
            self.input_len_sums[input] += batch.input_len_sums[input];
            self.input_len_counts[input] += batch.input_len_counts[input];
        }
    }

    /// Count one processed fragment (every record, before routing).
    pub fn record_processed(&mut self) {
        self.total += 1;
    }

    /// Accumulate one record's per-input-file (segment) base lengths, for the
    /// mean-record-length column. Called for every processed record (assigned,
    /// pass-through, unassigned, or removed), indexed by input order.
    pub fn record_read_lengths(&mut self, lengths: impl Iterator<Item = usize>) {
        for (input, len) in lengths.enumerate() {
            if input >= self.input_len_sums.len() {
                self.input_len_sums.resize(input + 1, 0);
                self.input_len_counts.resize(input + 1, 0);
            }
            self.input_len_sums[input] += len as u64;
            self.input_len_counts[input] += 1;
        }
    }

    /// The mean record length per input file as a comma-separated list (rounded
    /// to the nearest base), e.g. `117,145,61`; empty when no records were
    /// processed.
    fn mean_read_len_by_input(&self) -> String {
        self.input_len_sums
            .iter()
            .zip(&self.input_len_counts)
            // Rounded mean read length; checked_div yields None (-> 0) for an
            // unused input slot.
            .map(|(&sum, &count)| (sum + count / 2).checked_div(count).unwrap_or(0))
            .map(|mean| mean.to_string())
            .collect::<Vec<_>>()
            .join(",")
    }

    /// Count a record routed to the `target`th fan-out target, with its
    /// `frac_bases_unextracted` contribution.
    pub fn record_assigned(&mut self, target: usize, denominator: u64, unextracted: u64) {
        let tally = &mut self.per_target[target];
        tally.reads += 1;
        tally.denominator_bases += denominator;
        tally.unextracted_bases += unextracted;
        self.retain_bases(denominator, unextracted);
    }

    /// Count a passed-through record (no sample fan-out configured), with its
    /// bases contribution.
    pub fn record_pass_through(&mut self, denominator: u64, unextracted: u64) {
        self.pass_through += 1;
        self.retain_bases(denominator, unextracted);
    }

    /// Add the trimming columns to the TSVs.
    pub fn report_trimmed(&mut self) {
        self.trims = true;
    }

    /// Count the bases trimmed from one record, for its `target` if it has one.
    pub fn record_trimmed(&mut self, target: Option<usize>, trim: &Trim) {
        let cut = trim.bases > 0;
        let trimmed = Trimmed {
            reads_by_overlap: u64::from(cut && trim.by_overlap),
            reads_by_sequence: u64::from(cut && !trim.by_overlap),
            bases: trim.bases,
        };
        if let Some(target) = target {
            self.per_target[target].trimmed.add(trimmed);
        }
        self.trimmed.add(trimmed);
        self.ends_in_other_read += u64::from(cut && trim.ends_in_other_read);
    }

    /// Log the trimming totals, if the run trims.
    pub fn log_trimmed(&self) {
        if !self.trims {
            return;
        }
        log::info!(
            "trimmed adapters from {} of {} reads ({} bases)",
            self.trimmed.reads().separate_with_commas(),
            (self.assigned() + self.pass_through).separate_with_commas(),
            self.trimmed.bases.separate_with_commas()
        );
        if self.ends_in_other_read > 0 {
            log::warn!(
                "{} of {} trimmed templates end with the start of another read; if that is a \
                 technical sequence, cut it too: for that read, add a --template for the bases \
                 after it, and set minLength=0 if there are none",
                self.ends_in_other_read.separate_with_commas(),
                self.trimmed.reads().separate_with_commas()
            );
        }
    }

    /// Count a record that matched no sample, and why.
    pub fn record_unassigned(&mut self, reason: &Unassigned) {
        self.unassigned += 1;
        *self
            .unassigned_by_reason
            .entry(UnassignedReason::from(reason))
            .or_default() += 1;
    }

    /// Count the tags that the groups matched in a record.
    pub fn record_tags(&mut self, tags: &[TagFind]) {
        for &find in tags {
            *self.tags.entry(find).or_default() += 1;
        }
    }

    /// Count a secondary or supplementary record passed through by an aligned
    /// `@RG` split; it is logged but left out of every other count.
    pub fn record_non_primary(&mut self) {
        self.non_primary += 1;
    }

    /// Records that matched no sample.
    pub fn unassigned(&self) -> u64 {
        self.unassigned
    }

    /// Count a record removed by a `--remove` rule.
    pub fn record_removed(&mut self) {
        self.removed += 1;
    }

    fn retain_bases(&mut self, denominator: u64, unextracted: u64) {
        self.retained_denominator_bases += denominator;
        self.retained_unextracted_bases += unextracted;
    }

    /// Total records routed to a fan-out target.
    fn assigned(&self) -> u64 {
        self.per_target.iter().map(|tally| tally.reads).sum()
    }

    /// The fraction of processed records that matched no sample (the `log`
    /// warning fires at `>= 0.20`).
    pub fn unassigned_rate(&self) -> f64 {
        frac(self.unassigned, self.total)
    }

    /// Write the per-sample TSV: leading `pool`/`sample`/`sub_sample`, then the
    /// wide metric columns, one row per fan-out target.
    pub fn write_per_sample_tsv(&self, path: &Path) -> Result<()> {
        let mut writer = tsv_writer(path)?;
        for (target, tally) in self.targets.iter().zip(&self.per_target) {
            writer
                .serialize(PerSampleRow {
                    pool: &self.pool,
                    sample: &target.sample,
                    sub_sample: target.sub_sample.as_deref().unwrap_or(""),
                    reads: tally.reads,
                    frac_of_pool: frac(tally.reads, self.total),
                    frac_bases_unextracted: frac(tally.unextracted_bases, tally.denominator_bases),
                    reads_trimmed: self.trims.then_some(tally.trimmed.reads()),
                    reads_trimmed_by_overlap: self.trims.then_some(tally.trimmed.reads_by_overlap),
                    reads_trimmed_by_sequence: self
                        .trims
                        .then_some(tally.trimmed.reads_by_sequence),
                    bases_trimmed: self.trims.then_some(tally.trimmed.bases),
                })
                .context("failed to write a per-sample metrics row")?;
        }
        writer.flush().context("failed to flush metrics")
    }

    /// Write the per-tag TSV, one row per tag of each group, given as its index, name, and tags.
    pub fn write_per_tag_tsv<'a>(
        &self,
        path: &Path,
        groups: impl Iterator<Item = (usize, &'a str, &'a TagSet)>,
    ) -> Result<()> {
        let mut by_edits: AHashMap<(usize, usize), [u64; 4]> = AHashMap::new();
        for (find, reads) in &self.tags {
            by_edits.entry((find.group, find.tag)).or_default()[find.edits.min(3)] += reads;
        }
        let mut writer = tsv_writer(path)?;
        let mut groups = groups.peekable();
        if groups.peek().is_none() {
            writer
                .write_record(PER_TAG_HEADER)
                .context("failed to write the per-tag metrics header")?;
        }
        for (index, group, tags) in groups {
            for (tag, TagEntry { id, seq, .. }) in tags.entries.iter().enumerate() {
                let edits = by_edits.get(&(index, tag)).copied().unwrap_or_default();
                let reads = edits.iter().sum();
                writer
                    .serialize(PerTagRow {
                        pool: &self.pool,
                        group,
                        id,
                        seq,
                        reads,
                        reads_exact: edits[0],
                        reads_one_edit: edits[1],
                        reads_two_edits: edits[2],
                        reads_more_edits: edits[3],
                        frac_of_pool: frac(reads, self.total),
                    })
                    .context("failed to write a per-tag metrics row")?;
            }
        }
        writer.flush().context("failed to flush metrics")
    }

    /// Write the pool-level summary TSV: leading `pool`, then the wide metric
    /// columns, one row.
    pub fn write_summary_tsv(&self, path: &Path) -> Result<()> {
        let assigned = self.assigned();
        let mut writer = tsv_writer(path)?;
        writer
            .serialize(SummaryRow {
                pool: &self.pool,
                total_reads: self.total,
                reads_assigned: assigned,
                reads_pass_through: self.pass_through,
                reads_unassigned: self.unassigned,
                reads_removed: self.removed,
                frac_assigned: frac(assigned, self.total),
                frac_bases_unextracted: frac(
                    self.retained_unextracted_bases,
                    self.retained_denominator_bases,
                ),
                mean_read_len_by_input: self.mean_read_len_by_input(),
                reads_trimmed: self.trims.then_some(self.trimmed.reads()),
                reads_trimmed_by_overlap: self.trims.then_some(self.trimmed.reads_by_overlap),
                reads_trimmed_by_sequence: self.trims.then_some(self.trimmed.reads_by_sequence),
                bases_trimmed: self.trims.then_some(self.trimmed.bases),
            })
            .context("failed to write the summary metrics row")?;
        writer.flush().context("failed to flush metrics")
    }

    /// Write the unassigned TSV, one row per reason seen, adding up to `reads_unassigned`.
    pub fn write_unassigned_tsv(&self, path: &Path, groups: &[CompiledGroup]) -> Result<()> {
        let mut writer = tsv_writer(path)?;
        if self.unassigned_by_reason.is_empty() {
            writer
                .write_record(UNASSIGNED_HEADER)
                .context("failed to write the unassigned metrics header")?;
        }
        for (reason, &reads) in &self.unassigned_by_reason {
            let (reason, group, stream) = reason.columns(groups);
            writer
                .serialize(UnassignedRow {
                    pool: &self.pool,
                    reason,
                    group,
                    stream,
                    reads,
                    frac_of_pool: frac(reads, self.total),
                })
                .context("failed to write an unassigned metrics row")?;
        }
        writer.flush().context("failed to flush metrics")
    }

    /// Log the metrics to stderr as a long-form table (always emitted, with or
    /// without the TSV flags), with one line for the reads unassigned as
    /// `nearest_tie`, by their group in `groups`.
    pub fn log(&self, groups: &[CompiledGroup]) {
        let assigned = self.assigned();
        log::info!(
            "metrics pool={}: {} reads ({} assigned, {} pass-through, {} unassigned, {} removed) frac_assigned={:.4} frac_bases_unextracted={:.4} mean_read_len_by_input={}",
            self.pool,
            self.total.separate_with_commas(),
            assigned.separate_with_commas(),
            self.pass_through.separate_with_commas(),
            self.unassigned.separate_with_commas(),
            self.removed.separate_with_commas(),
            frac(assigned, self.total),
            frac(
                self.retained_unextracted_bases,
                self.retained_denominator_bases
            ),
            self.mean_read_len_by_input(),
        );
        if self.non_primary > 0 {
            log::info!(
                "metrics pool={}: {} secondary/supplementary records passed through, not counted above",
                self.pool,
                self.non_primary.separate_with_commas(),
            );
        }
        for (target, tally) in self.targets.iter().zip(&self.per_target) {
            log::info!(
                "metrics pool={} sample={} sub_sample={}: reads={} frac_of_pool={:.4} frac_bases_unextracted={:.4}",
                self.pool,
                target.sample,
                target.sub_sample.as_deref().unwrap_or(""),
                tally.reads.separate_with_commas(),
                frac(tally.reads, self.total),
                frac(tally.unextracted_bases, tally.denominator_bases),
            );
        }
        let ties: Vec<(&str, u64)> = self
            .unassigned_by_reason
            .iter()
            .filter(|(reason, _)| matches!(reason, UnassignedReason::NearestTie { .. }))
            .map(|(reason, &reads)| (reason.columns(groups).1, reads))
            .collect();
        if !ties.is_empty() {
            let total: u64 = ties.iter().map(|&(_, reads)| reads).sum();
            let by_group: Vec<String> = ties
                .iter()
                .map(|(group, reads)| format!("{group}={}", reads.separate_with_commas()))
                .collect();
            log::info!(
                "metrics pool={}: {} reads unassigned as nearest_tie ({})",
                self.pool,
                total.separate_with_commas(),
                by_group.join(", "),
            );
        }
        let unassigned_rate = self.unassigned_rate();
        if unassigned_rate >= 0.20 {
            log::warn!(
                "metrics pool={}: {:.1}% of reads were unassigned (>= 20%)",
                self.pool,
                unassigned_rate * 100.0,
            );
        }
    }
}

/// `numerator / denominator` as a fraction, or `0.0` when the denominator is
/// zero. Every caller passes `numerator <= denominator` (a count over its own
/// total), so the result is in `[0, 1]`; the assert enforces that invariant in
/// debug/test builds rather than silently emitting a fraction > 1.
fn frac(numerator: u64, denominator: u64) -> f64 {
    debug_assert!(
        numerator <= denominator,
        "frac numerator {numerator} exceeds denominator {denominator}"
    );
    if denominator == 0 {
        0.0
    } else {
        numerator as f64 / denominator as f64
    }
}

/// Serialize an `f64` as a fixed 6-decimal string, the metrics TSV's fraction
/// format.
fn six_dp<S: serde::Serializer>(
    value: &f64,
    serializer: S,
) -> std::result::Result<S::Ok, S::Error> {
    serializer.serialize_str(&format!("{value:.6}"))
}

/// One per-sample metrics row; the field names are the TSV header, in column
/// order.
#[derive(Serialize)]
struct PerSampleRow<'a> {
    pool: &'a str,
    sample: &'a str,
    sub_sample: &'a str,
    reads: u64,
    #[serde(serialize_with = "six_dp")]
    frac_of_pool: f64,
    #[serde(serialize_with = "six_dp")]
    frac_bases_unextracted: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    reads_trimmed: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    reads_trimmed_by_overlap: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    reads_trimmed_by_sequence: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    bases_trimmed: Option<u64>,
}

/// One per-tag metrics row; the field names are the TSV header, in column order.
#[derive(Serialize)]
struct PerTagRow<'a> {
    pool: &'a str,
    group: &'a str,
    id: &'a str,
    seq: &'a str,
    reads: u64,
    reads_exact: u64,
    reads_one_edit: u64,
    reads_two_edits: u64,
    reads_more_edits: u64,
    #[serde(serialize_with = "six_dp")]
    frac_of_pool: f64,
}

/// The [`PerTagRow`] header, for a file with no rows, where serde writes none.
const PER_TAG_HEADER: [&str; 10] = [
    "pool",
    "group",
    "id",
    "seq",
    "reads",
    "reads_exact",
    "reads_one_edit",
    "reads_two_edits",
    "reads_more_edits",
    "frac_of_pool",
];

/// The pool-level summary metrics row; the field names are the TSV header, in
/// column order.
#[derive(Serialize)]
struct SummaryRow<'a> {
    pool: &'a str,
    total_reads: u64,
    reads_assigned: u64,
    reads_pass_through: u64,
    reads_unassigned: u64,
    reads_removed: u64,
    #[serde(serialize_with = "six_dp")]
    frac_assigned: f64,
    #[serde(serialize_with = "six_dp")]
    frac_bases_unextracted: f64,
    mean_read_len_by_input: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    reads_trimmed: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    reads_trimmed_by_overlap: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    reads_trimmed_by_sequence: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    bases_trimmed: Option<u64>,
}

/// One unassigned metrics row; the field names are the TSV header, in column order.
#[derive(Serialize)]
struct UnassignedRow<'a> {
    pool: &'a str,
    reason: &'a str,
    group: &'a str,
    stream: &'a str,
    reads: u64,
    #[serde(serialize_with = "six_dp")]
    frac_of_pool: f64,
}

/// The [`UnassignedRow`] header, for a file with no rows, where serde writes none.
const UNASSIGNED_HEADER: [&str; 6] = ["pool", "reason", "group", "stream", "reads", "frac_of_pool"];

/// A tab-delimited, `\n`-terminated `csv::Writer` at `path`. The header row is
/// the serialized struct's field names (written before the first record).
/// Missing parent directories are created.
fn tsv_writer(path: &Path) -> Result<csv::Writer<BufWriter<File>>> {
    Ok(WriterBuilder::new()
        .delimiter(b'\t')
        .terminator(Terminator::Any(b'\n'))
        .from_writer(create(path)?))
}

/// Create a buffered TSV writer at `path`, creating missing parent directories.
fn create(path: &Path) -> Result<BufWriter<File>> {
    if let Some(parent) = path.parent()
        && !parent.as_os_str().is_empty()
    {
        std::fs::create_dir_all(parent)
            .with_context(|| format!("failed to create metrics directory: {}", parent.display()))?;
    }
    let file = File::create(path)
        .with_context(|| format!("failed to create metrics file: {}", path.display()))?;
    Ok(BufWriter::new(file))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn target(sample: &str, sub: Option<&str>) -> Target {
        Target {
            sample: sample.to_string(),
            sub_sample: sub.map(str::to_string),
        }
    }

    /// Read a written TSV back as lines.
    fn lines(path: &Path) -> Vec<String> {
        std::fs::read_to_string(path)
            .unwrap()
            .lines()
            .map(str::to_string)
            .collect()
    }

    #[test]
    fn test_per_sample_tsv_rows_and_fracs() {
        let dir = tempfile::tempdir().unwrap();
        let targets = vec![target("dna01", Some("lib1")), target("dna02", None)];
        let mut metrics = Metrics::new("pool1", &targets);
        for _ in 0..10 {
            metrics.record_processed();
        }
        // dna01: 6 reads, 9/100 bases unextracted each. dna02: 2 reads, fully
        // extracted.
        for _ in 0..6 {
            metrics.record_assigned(0, 100, 9);
        }
        for _ in 0..2 {
            metrics.record_assigned(1, 50, 0);
        }
        metrics.record_unassigned(&Unassigned::NoSample);
        metrics.record_unassigned(&Unassigned::NoSample);

        let path = dir.path().join("per_sample.tsv");
        metrics.write_per_sample_tsv(&path).unwrap();
        let rows = lines(&path);
        assert_eq!(
            rows[0],
            "pool\tsample\tsub_sample\treads\tfrac_of_pool\tfrac_bases_unextracted"
        );
        // dna01: 6 reads, frac_of_pool 0.6, frac_bases_unextracted 54/600 =
        // 0.09.
        assert_eq!(rows[1], "pool1\tdna01\tlib1\t6\t0.600000\t0.090000");
        // dna02: 2 reads, 0.2, fully extracted 0.0.
        assert_eq!(rows[2], "pool1\tdna02\t\t2\t0.200000\t0.000000");
    }

    #[test]
    fn test_summary_tsv_totals() {
        let dir = tempfile::tempdir().unwrap();
        let targets = vec![target("s1", None)];
        let mut metrics = Metrics::new("p", &targets);
        // Two inputs; lengths vary so the mean rounds: input 0 ->
        // mean(10,10,11,11,12), input 1 fixed 20.
        for lens in [[10usize, 20], [10, 20], [11, 20], [11, 20], [12, 20]] {
            metrics.record_processed();
            metrics.record_read_lengths(lens.into_iter());
        }
        metrics.record_assigned(0, 100, 10);
        metrics.record_assigned(0, 100, 10);
        metrics.record_unassigned(&Unassigned::NoSample);
        metrics.record_removed();
        metrics.record_removed();

        let path = dir.path().join("summary.tsv");
        metrics.write_summary_tsv(&path).unwrap();
        let rows = lines(&path);
        assert!(rows[0].ends_with("\tmean_read_len_by_input"));
        // total 5, assigned 2, pass_through 0, unassigned 1, removed 2,
        // frac_assigned 0.4, frac_bases_unextracted 20/200 = 0.1; input 0 mean
        // (10+10+11+11+12)/5 = 10.8 -> 11, input 1 = 20.
        assert_eq!(rows[1], "p\t5\t2\t0\t1\t2\t0.400000\t0.100000\t11,20");
    }

    #[test]
    fn test_unassigned_tsv_counts_each_reason_in_row_order() {
        use crate::matcher::FindFailure;

        let dir = tempfile::tempdir().unwrap();
        let groups = vec![
            CompiledGroup::new("bc1", vec![b"AAAA".to_vec()]),
            CompiledGroup::new("bc2", vec![b"CCCC".to_vec()]),
        ];
        let constraint = |group, kind, observed, bound| Unassigned::FindConstraint {
            group,
            failure: FindFailure::Bound {
                kind,
                observed,
                bound,
            },
        };
        let short = |found| Unassigned::ShortStream {
            stream: "umi".to_string(),
            length: 6,
            found,
        };
        let mut metrics = Metrics::new("p", &[]);
        for _ in 0..10 {
            metrics.record_processed();
        }
        // Out of row order, and with observed counts that must not split rows.
        metrics.record_unassigned(&Unassigned::NoSample);
        metrics.record_unassigned(&short(3));
        metrics.record_unassigned(&Unassigned::MissingStream("umi".to_string()));
        metrics.record_unassigned(&constraint(1, FindKind::MinPerGroup, 0, 1));
        metrics.record_unassigned(&constraint(0, FindKind::MaxPerGroup, 2, 1));
        metrics.record_unassigned(&constraint(0, FindKind::MaxPerGroup, 3, 1));
        metrics.record_unassigned(&constraint(0, FindKind::MinPerGroup, 0, 1));
        metrics.record_unassigned(&short(5));

        let path = dir.path().join("unassigned.tsv");
        metrics.write_unassigned_tsv(&path, &groups).unwrap();
        assert_eq!(
            lines(&path),
            vec![
                "pool\treason\tgroup\tstream\treads\tfrac_of_pool",
                "p\tmin_finds_per_group\tbc1\t\t1\t0.100000",
                "p\tmax_finds_per_group\tbc1\t\t2\t0.200000",
                "p\tmin_finds_per_group\tbc2\t\t1\t0.100000",
                "p\tmissing_stream\t\tumi\t1\t0.100000",
                "p\tshort_stream\t\tumi\t2\t0.200000",
                "p\tno_sample\t\t\t1\t0.100000",
            ]
        );
    }

    #[test]
    fn test_unassigned_tsv_counts_a_nearest_tie_under_its_own_reason() {
        use crate::grammar::MatchMode;
        use crate::matcher::{Scratch, match_group};

        let mut tied = CompiledGroup::new("bc", vec![b"AAAACCCC".to_vec(), b"GGGGTTTT".to_vec()]);
        tied.mode = MatchMode::Nearest;
        tied.max_finds_per_group = Some(1);
        let mut index = CompiledGroup::new("i7", vec![b"ACGTACGT".to_vec()]);
        index.min_finds_per_group = Some(1);
        let read: [&[u8]; 1] = [b"AAAACCCCGGGGTTTT"];
        let failure = |group: &CompiledGroup| {
            let outcome = match_group(group, &mut Scratch::new(), &read);
            group
                .find_failure(&outcome)
                .expect("the read fails the group")
        };
        let mut metrics = Metrics::new("p", &[]);
        for _ in 0..4 {
            metrics.record_processed();
        }
        for _ in 0..2 {
            metrics.record_unassigned(&Unassigned::FindConstraint {
                group: 0,
                failure: failure(&tied),
            });
        }
        metrics.record_unassigned(&Unassigned::FindConstraint {
            group: 1,
            failure: failure(&index),
        });

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("unassigned.tsv");
        metrics.write_unassigned_tsv(&path, &[tied, index]).unwrap();
        assert_eq!(
            lines(&path),
            vec![
                "pool\treason\tgroup\tstream\treads\tfrac_of_pool",
                "p\tmin_finds_per_group\ti7\t\t1\t0.250000",
                "p\tnearest_tie\tbc\t\t2\t0.500000",
            ]
        );
    }

    #[test]
    fn test_unassigned_tsv_is_header_only_when_nothing_is_unassigned() {
        let dir = tempfile::tempdir().unwrap();
        let mut metrics = Metrics::new("p", &[]);
        metrics.record_processed();
        metrics.record_pass_through(10, 0);
        let path = dir.path().join("unassigned.tsv");
        metrics.write_unassigned_tsv(&path, &[]).unwrap();
        assert_eq!(
            lines(&path),
            vec!["pool\treason\tgroup\tstream\treads\tfrac_of_pool"]
        );
    }

    #[test]
    fn test_unassigned_rate_threshold() {
        // The stderr warning fires at >= 20% unassigned; the rate predicate
        // drives it.
        let mut low = Metrics::new("p", &[]);
        for _ in 0..10 {
            low.record_processed();
        }
        low.record_unassigned(&Unassigned::NoSample);
        assert!(low.unassigned_rate() < 0.20, "1/10 is below the threshold");

        let mut high = Metrics::new("p", &[]);
        for _ in 0..10 {
            high.record_processed();
        }
        for _ in 0..3 {
            high.record_unassigned(&Unassigned::NoSample);
        }
        assert!(high.unassigned_rate() >= 0.20, "3/10 meets the threshold");
    }

    #[test]
    fn test_pass_through_is_fully_extracted() {
        let dir = tempfile::tempdir().unwrap();
        let mut metrics = Metrics::new("p", &[]);
        for _ in 0..3 {
            metrics.record_processed();
            metrics.record_pass_through(80, 0);
        }
        let path = dir.path().join("summary.tsv");
        metrics.write_summary_tsv(&path).unwrap();
        let rows = lines(&path);
        // all pass-through, nothing assigned, frac_bases_unextracted 0; no read
        // lengths recorded here, so the mean-read-len column is empty.
        assert_eq!(rows[1], "p\t3\t0\t3\t0\t0\t0.000000\t0.000000\t");
    }
}
