//! Flexible record parsing and demultiplexing to FASTX/SAM/BAM/CRAM.
use std::ffi::OsString;
use std::path::PathBuf;
use std::process;

use anyhow::{Error, Result};
use clap::builder::styling::{AnsiColor, Effects, Style, Styles};
use clap::{CommandFactory, FromArgMatches, Parser};
use env_logger::Env;
use log::*;
use mimalloc::MiMalloc;

use unmux::DemuxArgs;

/// A fast general-purpose allocator for the whole binary; demux is
/// allocation-heavy in its hot loop (per-record segment buffers, tag joins,
/// output records), so the global allocator matters. Measured ~15-18% faster
/// than the system allocator on a dual-index demux at equal RSS.
#[global_allocator]
static GLOBAL: MiMalloc = MiMalloc;

pub(crate) const HEADER: Style = AnsiColor::Green.on_default().effects(Effects::BOLD);
pub(crate) const USAGE: Style = AnsiColor::Green.on_default().effects(Effects::BOLD);
pub(crate) const LITERAL: Style = AnsiColor::Cyan.on_default().effects(Effects::BOLD);
pub(crate) const PLACEHOLDER: Style = AnsiColor::Cyan.on_default();
pub(crate) const ERROR: Style = AnsiColor::Red.on_default().effects(Effects::BOLD);
pub(crate) const VALID: Style = AnsiColor::Cyan.on_default().effects(Effects::BOLD);
pub(crate) const INVALID: Style = AnsiColor::Yellow.on_default().effects(Effects::BOLD);

/// The tool's one-line description at the top of the help: magenta, the same
/// color code as the [`FOOTER`], so the help opens and closes in one color.
pub(crate) const TITLE: Style = AnsiColor::Magenta.on_default();
/// Indented code examples and backtick-wrapped terms in help text: tertiary
/// color (yellow). Like the title color, this is a named ANSI slot rather than
/// a hard-coded RGB value, so it follows the user's terminal palette.
pub(crate) const CODE: Style = AnsiColor::Yellow.on_default();
/// The license/attribution footer at the bottom of the help: magenta, a named
/// ANSI slot shared with the [`TITLE`], so it follows the terminal.
pub(crate) const FOOTER: Style = AnsiColor::Magenta.on_default();
/// The right-hand description column of an indented two-column table: a faded
/// gray (bright-black), so the left-hand code term (in [`CODE`]) stands out.
pub(crate) const FADED: Style = AnsiColor::BrightBlack.on_default();

/// Cargo's color style.
/// [source](https://github.com/crate-ci/clap-cargo/blob/master/src/style.rs)
pub(crate) const CARGO_STYLING: Styles = Styles::styled()
    .header(HEADER)
    .usage(USAGE)
    .literal(LITERAL)
    .placeholder(PLACEHOLDER)
    .error(ERROR)
    .valid(VALID)
    .invalid(INVALID);

/// Flexible record parsing and demultiplexing to FASTX/SAM/BAM/CRAM.
///
/// This tool reads multiple FASTX/SAM/BAM/CRAM inputs, identifies and extracts
/// technical sequences (barcodes, UMIs, adapters) with error tolerance using an
/// approximate matcher, writes FASTX/SAM/BAM/CRAM data with preserved
/// per-record segment qualities, fanning a record pool out into per-sample, and
/// optionally per-sample and per-library, files. And, in a single pass!
///
/// MENTAL MODEL
///
///  1. Scan the inputs and match each tag `--group`(s) against each record
///  2. Pull those matched bases into named `--extract` streams
///  3. Route the record: assign to a `--sample`, else unassigned, or `--remove` it
///  4. Set streams as the primary record sequences with `--template`
///  5. Also set streams into SAM tags with `--tag`(s)
///  6. Write records by fanning them to files by sample, sub-sample, ordinal
///
/// A "pool" is all input records for one run of unmux.
///
/// EXAMPLES
///
///  1. Simply convert FASTQ to uBAM:
///
///   unmux in.fq --out out.bam
///
///  2. Extract a slice of each input record into a new FASTQ:
///
///   unmux in.fq --extract myslice=0:0:9 --template myslice > out.fq
///
///  3. Demux a library where the barcodes can be anywhere into per-sample BAMs:
///
///   unmux r1.fq r2.fq --group bc=bc.tsv --sample s=bc::t01 --out %sample.bam
///
///  4. Split a multi-read-group BAM into per-sample BAMs by its @RG header:
///
///   unmux in.bam --group rg=@RG::SM --sample-from-group rg --out %sample.bam
///
/// Notation (also see param docs below with expressive examples):
///
///   file:start:end   0-based, half-open; `end` is the record LENGTH;
///                    negative counts from the record END. The FIRST number
///                    is the input file index. 1:5:9 = file 1 & bases [5,9).
///   @grp             a group's matched span. `@grp+off:len` & `@grp-off:len`
///                    step past & before it (trailing number is a LENGTH!),
///                    in the matched tag's orientation (see `bothStrands`).
///   @grpA..@grpB     the region between two matched spans.
///   @grp::COLUMN     the matched tag's value in a tag-file column, or its `id`.
///   @RG[::F[::F]]    an input read-group `--group` source (SAM/BAM/CRAM only);
///                    bare = by RG ID, or by subfield(s), e.g. `@RG::SM::LB`.
///   +                concat streams (`cb+umi`) or 'AND' samples (`gA::a+gB::b`).
///   |                fall back to the next stream when one is absent (`--tag` only).
///   ~                reverse-complement the stream (`~cb`, `BC=~bc`).
///   ,                list separator ('OR' a tag pool & attribute lists).
///   %XX              percent-escape a byte in a tag sep/qual-sep value, a
///                    COLUMN, or an output path (`%20`=space, `%2C`=comma).
///   %pool            the pool ID (see `--pool`).
///   %sample          the sample ID (`--out` only)
///   %sample::COLUMN  the routing sheet row's value in COLUMN (`--extract` only).
///   %sub_sample      the sub-sample ID (`@RG LB`) (`--out` only).
///   %ordinal         1-based read ordinal (R`%ordinal` → R1, R2) (`--out` only).
///   %source          0-based input file idx (`--unassigned` or `--remove` only).
#[derive(Debug, Parser)]
#[command(author, version, color = clap::ColorChoice::Always, verbatim_doc_comment, override_usage = "unmux [READS]... [OPTIONS]")]
#[clap(styles = CARGO_STYLING)]
struct Cli {
    #[command(flatten)]
    demux: DemuxCmd,
}

/// Arguments for the `demux` subcommand.
#[derive(Debug, Parser)]
#[command(about, rename_all = "kebab-case")]
struct DemuxCmd {
    /// Input files, positional (FASTX/SAM/BAM/CRAM; auto-detected).
    ///
    /// 0-based by order, the first file is index 0. With no
    /// inputs at all, file 0 defaults to stdin, so bare unmux reads stdin.
    /// Mutually exclusive with `--in`. Inputs must agree on yes/no qualities
    /// FASTA cannot blend with a quality-containing FASTQ/SAM/BAM/CRAM.
    /// SAM tags in a FASTX record-name comment are lifted onto the record,
    /// and a malformed one stops the run. Alignment tags such as `NM` and
    /// `MD` are dropped there, as from SAM/BAM/CRAM input.
    ///
    ///   unmux r1.fq r2.fq i1.fq   files 0, 1, 2
    ///   unmux < reads.fq          file 0 from stdin (no args = stdin)
    #[arg(value_name = "READS", num_args = 0.., verbatim_doc_comment)]
    inputs_positional: Vec<PathBuf>,

    /// Input files set with `N=PATH` for explicit 0-based file indices.
    ///
    /// Repeatable; indices must be unique and contiguous from 0 (flag order
    /// is free; a gap or non-zero start is an error). `PATH` may be '`-`' for
    /// stdin (at most once). Mutually exclusive with positional inputs.
    ///
    ///   --in 0=r1.fq.gz --in 1=r2.fq.gz   file 0 = r1, file 1 = r2
    ///   --in 0=- --in 1=r2.fq.gz          file 0 from stdin, file 1 = r2
    ///
    /// [default: /dev/stdin]
    #[arg(
        long = "in",
        value_name = "N=PATH",
        conflicts_with = "inputs_positional",
        verbatim_doc_comment
    )]
    inputs: Vec<String>,

    /// Identifier for the input pool; fills the placeholder `%pool`.
    ///
    /// Optional, and defaults to the common stem of the input filenames,
    /// without a read marker they share, such as the `R` of `R1` and `R2`,
    /// or to `pool` when nothing is left.
    /// SAM/BAM/CRAM output needs it to be printable ASCII.
    ///
    ///   --pool lib01   the `%pool` placeholder is now set to 'lib01'
    #[arg(long = "pool", value_name = "ID", verbatim_doc_comment)]
    pool: Option<String>,

    /// Output path for demultiplexed records.
    ///
    /// Format set by extension (FASTX/SAM/BAM/CRAM). '`-`' or `/dev/stdout`
    /// writes standard output in the input format. Read groups and SAM tags
    /// are SAM/BAM/CRAM-only; FASTX puts `--tag` values in the record-name
    /// comment. BAM stores a U base as T. A record of a single aligned input
    /// (`@SQ` present) that no `--template` rewrites keeps its alignment in
    /// SAM/BAM, under the input's `@HD`, `@SQ`, `@PG`, and `@CO` lines, and a
    /// run that would write one to CRAM is refused. Other records are written
    /// unmapped, in input order with each read's records together, so their
    /// `@HD` declares `SO:unsorted GO:query` (only `SO:unsorted` under
    /// `--per-record`). Missing parent dirs are created. Placeholders fan-out
    /// the pool into multiple files including `%pool`, `%sample`,
    /// `%sub_sample`, and `%ordinal`. Outputs that would be one file are
    /// refused: paths differing only in case (one file on a case-insensitive
    /// file system), two spellings of one file, a metrics file on another
    /// output's path, an `--unassigned` or `--remove` path equal to an
    /// `--out` path only once placeholders expand, or an output that is a
    /// file the run reads under any name (an input, a tag file, the sample
    /// sheet, or the reference and its indexes). Pass the `--out` pattern
    /// itself to `--unassigned` or `--remove` to keep those records in the
    /// `--out` file.
    ///
    ///   --out out.bam                   one file with all assigned records
    ///   --out %sample.bam               one file per sample
    ///   --out %sample.%sub_sample.bam   per sample and sub-sample
    ///   --out %pool.R%ordinal.fq.gz     per pool, per template ordinal
    ///
    /// [default: /dev/stdout]
    #[arg(long = "out", value_name = "PATTERN", verbatim_doc_comment)]
    out: Option<String>,

    /// Tag-group definition or attributes (repeatable; accumulates).
    ///
    /// `NAME=SOURCE` is the UMI/barcode/adapter set; `NAME::ATTRS` constrains
    /// matching. Tags may use IUPAC codes, and a U in a read or a tag matches
    /// as T. An N in a tag matches any read base, even an N; against any
    /// other tag base, an N in the read is a mismatch. A matched `@grp` span
    /// is error-corrected by default. Each tag in a set needs its own ID;
    /// pool several tags into one sample with `--sample NAME=GROUP::ID1,ID2`.
    ///
    /// A set is checked for two tags that one read can match at one place
    /// within `dist`, counting a shorter tag inside a longer one and, with
    /// `bothStrands=true`, the reverse strand. A read that matches both tags
    /// exactly is always refused. Otherwise, under `mode=nearest`, the default,
    /// which leaves such reads unassigned, the pairs are only warned about,
    /// and not at all in a group that only whole-group `--remove` rules read,
    /// where either tag removes the read. Under `mode=all`, which assigns such
    /// reads by tie-break, a pair one read can match without an indel is
    /// refused, and pairs it can match only through an indel, or long tags
    /// too costly to compare under a large indel budget, are warned about.
    /// Matches cut short by `partial5` or `partial3` are not checked. Without
    /// `anchor`, tags slide along a whole record or any window wider than
    /// they are, and two of them can then both match one read at shifted
    /// positions, as `ACGTAC` and `CGTACG` both match `TACGTACGT`, which the
    /// check does not flag.
    ///
    /// Sources (`NAME::SOURCE`):
    ///
    ///   bc=tags.tsv        from a TSV file with `id` and `seq` columns; any
    ///                      other column can feed a `@bc::COLUMN` extract
    ///   bc={AAC,ACG,TTG}   inline set, auto tag IDs
    ///   bc={a=AAC,b=ACG}   inline set, explicit tag IDs
    ///   rg=@RG             the input @RG read groups, keyed by RG ID
    ///   rg=@RG::SM         ...keyed by a subfield (`SM` here; also `LB`)
    ///   rg=@RG::SM::LB     ...two tiers: `SM` then `LB` (sample, sub_sample)
    ///
    /// Attributes (`NAME::key=val`):
    ///
    ///   bc::loc=1:0:8            file 1 bases [0,8) (default: whole record)
    ///   bc::dist=1               allow 1 substitution (default: 0)
    ///   bc::dist=1:1:2           1 sub + 1 indel, total ≤ 2
    ///   bc::mode=nearest         default: keep best if it beats runner-up...
    ///   bc::delta=2              ...by ≥ 2 (default: 1)
    ///   bc::mode=all             every match counts; leftmost best wins
    ///   bc::next=bc3:0-8         bc3 lies within 0-8 bp past this match
    ///   bc::prev=bc1             require bc1 to have matched earlier
    ///   bc::minFindsPerGroup=1   group matches ≥ once (keeplist)
    ///   bc::maxFindsPerGroup=1   group matches ≤ once
    ///   bc::minFindsPerTag=1     per-tag bounds (also use maxFindsPerTag)
    ///   bc::findOne              exactly one match (unambiguous single tag)
    ///   bc::bothStrands=true     match forward and reverse-complement
    ///   bc::partial5=3           5' truncation ok but ≥3 bp must match
    ///   bc::partial3=3:0.1       same at the 3'-end, and ≤10% mismatches
    ///   bc::anchor=5p            anchor tags' 5-prime base at `loc.start`
    ///   bc::anchor=3p            anchor tags' 3-prime base at `loc.end`
    ///   bc::match=i7+i5          match tags on joined `--extract` streams
    ///
    /// A `next=G` target is searched after this group's match, past it when
    /// the link has a window, but is not required: route on both groups, or
    /// set `minFindsPerGroup=1` on `G`, to require it.
    ///
    /// Under `mode=nearest`, the default, the find bounds count only the match
    /// it keeps, as one find for the group and its tag, so a runner-up within
    /// `dist` is no find, and a `minFindsPerGroup` or `minFindsPerTag` above 1
    /// is refused. A read whose best match does not beat the runner-up by
    /// `delta` fails every find bound the group has and is unassigned as
    /// `nearest_tie`, unless a `--remove` rule reads it; with no find bound,
    /// the group is left unmatched. Under `mode=all` every match within
    /// `dist` counts.
    ///
    /// A reverse-strand match (`bothStrands=true`) is read in its tag's own
    /// orientation, as if the record were reverse-complemented: `@grp`
    /// streams from it are reverse-complemented with their qualities
    /// reversed, and offsets and `next=G:lo-hi` windows step from it in that
    /// orientation (`+` toward the record start). A windowed `next=` target
    /// matches on that match's strand (or either strand, with its own
    /// `bothStrands=true`); a bare `next=G` target keeps its own `loc` and
    /// strands. The match itself is still chosen in read coordinates, so
    /// where the tag matches the same bases in a record and its reverse
    /// complement, the two give the same spans and windowed targets.
    ///
    /// A `match=` group joins an `@grp` self-span error-corrected, as a
    /// `--tag` without `raw=true` writes it, and any other stream, such as
    /// `1:0:8` or `@grp+0:8`, as the observed bases. A self-span whose tag
    /// has an ambiguity code, such as `N`, also joins as the observed bases.
    ///
    /// A `loc` or `next=G:lo-hi` window must hold a tag of its group: one too
    /// narrow for every tag, after the indels `dist` allows or a `partial5` or
    /// `partial3` minimum, is refused, as the group could never match. An
    /// `anchor=5p` tag runs past its window end, so its window may be narrower.
    ///
    /// When `dist` allows an edit, a `loc`, `next` or `match=` window wider than a
    /// tag lets a read match another tag at a shifted position as closely
    /// as its true tag: under `mode=nearest`, the default, the read is then
    /// left unmatched, and under `mode=all` the leftmost match wins. Unmux
    /// warns where it estimates this for over 0.3% of reads with an error,
    /// suggesting removing `mode=all`, a window as wide as the tags if no
    /// indel upstream shifts the barcode, or, with an indel budget, a window
    /// wider than the tags by twice that budget. A whole-record search, or a
    /// window that runs to the record end, has the same risk but is not
    /// warned about.
    ///
    /// An `@RG` source reads the input header's read groups instead of
    /// matching sequences (SAM/BAM/CRAM only; no barcode attributes, no
    /// `@`-span). Pair with `--sample-from-group` to write one file per
    /// read group, sample, or library.
    ///
    /// An aligned input (`@SQ` present) split into SAM/BAM keeps every
    /// record whole, secondary and supplementary included: flags, position,
    /// CIGAR, MAPQ, mate fields, and tags. Each file gets the input `@HD`,
    /// `@SQ`, `@PG`, and `@CO` lines, only its own `@RG` lines, and an unmux
    /// `@PG`; records keep input order. `--rg-tag` has no effect there, and
    /// `--template`, `--tag`, sequence-matching groups, aligned CRAM output,
    /// FASTX outputs beside SAM/BAM ones, and several inputs are errors.
    /// For unmapped records, run `samtools reset` on the outputs.
    #[arg(long = "group", value_name = "SPEC", verbatim_doc_comment)]
    groups: Vec<String>,

    /// Make a named record segment into a stream `NAME=[SPEC]` (repeatable).
    ///
    /// `NAME` becomes a stream for `--template`, `--tag`, and group `match=`. An
    /// extracted stream carries both bases AND qualities.
    ///
    /// `file:start:end` is 0-based half-open; the trailing number is an `END`
    /// (full record length); negatives count from the record end. The
    /// anchored `@grp` forms take a `LENGTH` as the trailing number instead.
    ///
    /// A `file:start:end` whose bounds both count from the record start, as
    /// `0:8:14`, or both from its end, as `0:-10:end` and `0:-8:-2`, and an
    /// anchored form with a numeric `LENGTH` take a fixed number of bases. A
    /// read too short for them, at either end and on either strand, is
    /// unassigned as `short_stream` where a `--template`, `--tag`, or
    /// `match=` group takes the stream, rather than given fewer bases. A short
    /// stream is not absent, so a `--tag` does not fall back from it with '`|`'.
    ///
    /// The `@grpA..@grpB` form is the bases from the end of `grpA`'s match to
    /// the start of `grpB`'s, in `grpA`'s orientation. It is empty, but still
    /// present, where a group is unmatched or `grpB` does not follow `grpA` in
    /// the same input file.
    ///
    /// A `@grp` form anchored on a reverse-strand match (`bothStrands=true`)
    /// is taken in the tag's orientation: `@grp+off:len` steps toward the
    /// record start, and the bases are reverse-complemented and the qualities
    /// reversed, so the stream reads as the tag does.
    ///
    /// The `@grp::COLUMN` form is the matched tag's text in a column of the
    /// group's tag file, where a blank means the tag's `seq`. Header case is
    /// ignored unless two headers differ only by case, and a header character
    /// other than letters, digits, '`_`', '`-`', and '`.`' is percent-escaped.
    /// Values may hold printable ASCII and spaces. The tag ID is `@grp::id`,
    /// also for an inline set, and `@grp::seq` is the same as `@grp`. Column
    /// streams have no qualities, so only `--tag` takes them, and a tag built
    /// from one has no quality tag. A `match=` group has columns but no span.
    ///
    /// The `%sample::COLUMN` form is the text in a `--sample-sheet` column of
    /// the row that routed the record, so rows of one sample may differ, e.g.
    /// `nuc=%sample::same_cell`. Where that cell is blank, every tag built
    /// from the stream is left out. `sample` and `sub_sample` work with any
    /// sample flag, e.g. `sm=%sample::sample`. Headers and values follow the
    /// `@grp::COLUMN` rules.
    ///
    ///   r=0:9:end          file 0, base 9 to the end
    ///   bc=1:0:8           file 1, bases [0,8)
    ///   tail=0:-10:end     last 10 bases of file 0
    ///   mid=0:5:-2         file 0, base 5 to (length - 2)
    ///   cb=@grp            the group's own matched span
    ///   umi=@grp+19:9      9 bases, 19 past grp's match end
    ///   up=@grp-0:9        9 bases just left of grp's match
    ///   ins=@grpA..@grpB   region between two anchors
    ///   cell=@grp::cell    the matched tag's value in the `cell` column
    ///   t=@grp::a%20b      the same for a column headed 'a b'
    ///   name=@grp::id      the matched tag's ID
    #[arg(long = "extract", value_name = "SPEC", verbatim_doc_comment)]
    extracts: Vec<String>,

    /// Set which streams become the primary record sequences (repeatable).
    ///
    /// Each name is an `--extract` stream (an input record is not a stream
    /// until extracted). Concatenate with '`+`'; one value per output record
    /// (R1, R2, ...). Optional; with none the full input is the raw output.
    /// A record a template builds is unmapped (MAPQ 0), as its bases are new.
    ///
    /// SAM/BAM/CRAM allows at most two ordinals; multi-FASTX may have more.
    /// `::raw=true` emits observed bases for a stream from a corrected `@grp`
    /// (default: corrected; no effect on a never-corrected stream). On a
    /// reverse-strand match, observed bases are in the tag's orientation, as
    /// the corrected ones are; the `obs` of `--qc-tag` stays in the read's.
    ///
    /// A record keeps the input tags of the read its first bases come from.
    /// Per-base tags such as `OQ` follow its bases: a trimmed, reordered, or
    /// flipped record takes the matching slices, reversed where flipped
    /// (bases, as in `E2`, reverse-complemented). A stream from a
    /// reverse-strand match counts as flipped unless `~` turns it back.
    /// Others, such as `MM`/`ML`, stay only on a record that copies that
    /// whole read in order; otherwise they are left out, with a warning, as
    /// are all per-base tags of a record that joins reads or holds a
    /// corrected barcode.
    ///
    ///   --template cdna               one record = the whole cdna stream
    ///   --template cb+umi             concatenate two streams into one
    ///   --template r1 r2              two output records (a pair)
    ///   --template r1 --template r2   same, repeated-flag form
    ///   --template cb::raw=true       observed bases of a corrected stream
    ///   --template ~r1                reverse-complement the stream
    #[arg(long = "template", value_name = "SPEC", num_args = 1.., verbatim_doc_comment)]
    templates: Vec<String>,

    /// Cut 3' adapters off the templates (repeatable; accumulates).
    ///
    /// Off by default. With no settings it means `kit=auto`, which is for read
    /// pairs. If the reads are single-end, or only one read of a pair has a
    /// template, set the kit, such as `kit=truseq`, or use `kit=all` if you
    /// don't know it. Join settings with commas:
    ///
    ///   --trim-adapters
    ///   --trim-adapters kit=auto,minLength=20
    ///
    /// If the insert is shorter than the read, the read continues into the
    /// other read's technical sequences, if it has any, and then into the
    /// adapter. With a template from each read, all of that is cut off, even
    /// where the read ends before the adapter:
    ///
    ///     read 1: technical 1 |------ insert ------| technical 2 | adapter
    ///                         |<--- template r1 -->|<------ cut off ----->
    ///
    /// How unmux finds the adapter depends on how many reads it can use:
    ///
    ///     templates from:         both reads           one read
    ///     finds the adapter:      by lining them up    by its sequence
    ///     adapter it needs:       1 base or more       6 bases or more
    ///     technical sequences:    cut off              left on
    ///     kit=auto:               yes                  no, set the kit
    ///
    /// Without `--template`, the reads themselves are cut at the adapter. They
    /// keep the technical sequences, as unmux can't tell where those are.
    /// There can be two templates at most, each from a different read, and
    /// `--group`, `--extract`, and `--tag` still see the uncut reads.
    ///
    /// A template can end up with no bases, and by default its record is left
    /// out. Raise `minLength` to leave out short ones too: if either template
    /// is shorter, cut or not, the whole record is unassigned
    /// (`short_template`), and `--unassigned` gets the uncut reads.
    ///
    /// For pairs, unmux buffers the first 65,536 to learn the insert size,
    /// which read comes first, and which kits were used. `kit=auto` cuts each
    /// kit that has at least 1% of the adapters found there, and logs which.
    /// To cut a rarer one too, list them, as in `kit=truseq+nextera`. Where a
    /// pair lines up, adapters from other kits below are still cut.
    /// `kit=all` cuts every kit, but misses more pairs with only 1 to 3 bases
    /// of adapter. If your adapter is not from one of the kits below, give
    /// its sequence, or it stays on.
    ///
    /// `--metrics-summary` and `--metrics-per-sample` count the reads and bases
    /// cut, and `--qc-tag` gives the position of each cut.
    ///
    ///   kit=auto             the kits found in the first pairs
    ///   kit=truseq           or `nextera`, `small-rna`, `aviti`, `mgi`, `all`
    ///   kit=truseq+nextera   more than one kit
    ///   r1=CATTGCATGACCG     your own adapter for one template (here `r1`), as
    ///                        it appears in the read: 12 bases or more, with
    ///                        only A, C, G, and T in the first 16
    ///   0=CATTGCATGACCG      the same for file 0, if there is no `--template`
    ///   minLength=1          shortest template to keep (default: 1); 0 also
    ///                        keeps templates with no bases left
    ///   minOverlap=30        shortest insert to find by lining up the reads,
    ///                        technical sequences included (default: 30); if
    ///                        the insert or either read is shorter, unmux
    ///                        looks for the adapter by its sequence
    ///   maxMismatch=0.1      mismatch rate allowed between lined-up reads
    ///                        (default: 0.1); some pairs above it, up to
    ///                        0.3, still pass if enough adapter follows
    ///   fpr=0.0001           how often other bases may pass as adapter by
    ///                        chance (default: 0.0001); higher cuts more
    ///                        reads, some of them wrongly, and 1 cuts
    ///                        without checking for an adapter
    ///
    /// The adapter search is from chelae:
    ///
    ///   https://github.com/fulcrumgenomics/chelae
    #[arg(
        long = "trim-adapters",
        value_name = "ATTRS",
        num_args = 0..=1,
        default_missing_value = "kit=auto",
        verbatim_doc_comment
    )]
    trim_adapters: Vec<String>,

    /// SAM tag binding or attributes (repeatable; accumulates).
    ///
    /// `TAG=STREAM[+STREAM]` concats record bases (join with '`+`'); `TAG::ATTRS`
    /// sets `qual`/`sep`/`raw`. A multi-stream tag joins sequences with `sep`
    /// (default: '`-`') and qualities with `qual-sep` (default: a space).
    /// Default `qual` tags pre-exist for: `CB`/`CY` `CR`/`CY` `RX`/`QX` `BC`/`QT` `OX`/`BZ`.
    ///
    /// A tag that two writers would set is an error. The writers are each
    /// binding, its `qual` tag (named or default), and `--qc-tag`; where a
    /// default `qual` tag clashes, set `qual=none` or `qual=TAG`. The exception
    /// is `CB` and `CR`, which may both default to `CY`: a record's `CY` holds
    /// the `CR` qualities where `CR` writes them (the SAM spec pairs them) and
    /// the `CB` qualities elsewhere. The tag `RG` is reserved for the read
    /// group, which unmux sets itself on SAM/BAM/CRAM output.
    ///
    /// A stream may list others after '`|`' to use, in order, when it is
    /// absent, and '`|`' binds tighter than '`+`'. A tag is written only when
    /// every stream in it, or one of its fallbacks, is present; otherwise the
    /// tag, its quality tag, and any input copies of them are left out.
    ///
    /// A tag built from an `@grp::COLUMN` or `%sample::COLUMN` stream, or a
    /// record's tag that falls back to one, has no quality tag, since
    /// qualities could not line up with its text: the default one is left out
    /// (a carried one is dropped). Setting `qual=TAG` is an error unless each
    /// part of the tag has a choice with bases. Such a stream cannot take `~`,
    /// and `raw` does not change it.
    ///
    ///   --tag RX=umi                     UMI tag (auto quality tag `QX`)
    ///   --tag CB=bc1+bc2+bc3             join three barcode streams
    ///   --tag xc=cell+bc2+bc3            join column text and barcodes
    ///   --tag CB=cell|bc1+bc2            column text if present, else bc1
    ///   --tag CB::sep=_                  join sequences with '`_`' not '`-`'
    ///   --tag CB::qual=CY                name the paired quality tag
    ///   --tag CB::qual=none              emit no quality tag
    ///   --tag CB::qual-sep=%20           join qualities with a space
    ///   --tag CR=bc --tag CR::raw=true   the observed (uncorrected) bases
    ///   --tag BC=~bc                     reverse-complement the stream
    #[arg(long = "tag", value_name = "SPEC", verbatim_doc_comment)]
    tags: Vec<String>,

    /// Shared `@RG` header fields for every output read group (repeatable).
    ///
    /// Outside an @RG split, an output's read groups are the ones unmux
    /// writes, one per sample or the pool's, and the input's `@RG` lines are
    /// not carried: set fields such as `PL` here.
    ///
    ///   --rg-tag PL=ILLUMINA CN=Acme   sequencing platform and center
    ///   --rg-tag PU=run1.lane1         platform unit
    #[arg(long = "rg-tag", value_name = "K=V", num_args = 1.., verbatim_doc_comment)]
    rg_tags: Vec<String>,

    /// Per-record QC in a UTF-8 JSON tag value for how the record was routed.
    ///
    /// Bare `--qc-tag` uses tag `ZS`; `--qc-tag=TAG` names another 2-char tag which
    /// must start with X/Y/Z or contain a lowercase char. QC is available for
    /// assigned, unassigned, and removed records.
    ///
    /// If `--trim-adapters` cut a record, `trim` holds where the adapter starts
    /// in each read and where the template was cut, as `file:position` in the
    /// uncut read, counting from 0. An adapter position past the end of the
    /// read means that the read ended inside the other read's technical
    /// sequences.
    ///
    ///   ...           no `--qc-tag` means no QC is written
    ///   --qc-tag      JSON in tag `ZS` (the default)
    ///   --qc-tag=ZQ   JSON in tag `ZQ`
    #[arg(long = "qc-tag", value_name = "TAG", num_args = 0..=1, default_missing_value = "ZS", verbatim_doc_comment)]
    qc_tag: Option<String>,

    /// Sample fan-out target `SAMPLE[::SUB_SAMPLE]=SELECTOR` (repeatable).
    ///
    /// `SELECTOR` is `group::id-or-seq[,...]` (comma is OR pool), a bare `group`
    /// (any of its tags), or several joined with '`+`' (AND across groups).
    /// `SAMPLE` → `@RG SM` and `SUB_SAMPLE` → `@RG LB`.
    ///
    /// A read goes to the first sample whose selector it satisfies. Two
    /// samples claiming one tag combination are an error, and selectors over
    /// different groups that one read can both satisfy, as `s1=i7::a` and
    /// `s2=i5::b` can, are warned about.
    ///
    /// Exclusive with `--sample-sheet` and `--sample-from-group`.
    ///
    ///   --sample s1=bc::t01          route tag t01 to sample s1
    ///   --sample s1=bc::t01,t02      OR pool: any listed tag
    ///   --sample s1=i7::a+i5::b      AND: needs both indices
    ///   --sample s1::lib9=bc::t01    sub_sample lib9 (→ `@RG LB`)
    ///   --sample s1::%pool=bc::t01   sub_sample from pool ID
    #[arg(long = "sample", value_name = "SPEC", verbatim_doc_comment)]
    samples: Vec<String>,

    /// Input sample sheet in TSV format (the table form of `--sample`).
    ///
    /// A required `sample` column (→ `@RG SM`), an optional `sub_sample` column
    /// (→ `@RG LB`), and one column per group, in any order. A group cell holds
    /// a tag ID or sequence; `sample`/`sub_sample` cells are plain labels. Rows
    /// sharing a `sample` are OR'd into one pool; group columns filled in the
    /// same row are AND'd (a match is needed in each). Below, s1 needs i7 `a`
    /// AND i5 `b`; s2 pools (i7 `c` AND i5 `d`) OR (i7 `e` AND i5 `f`).
    ///
    /// A read goes to the first row it satisfies. Rows of two samples that
    /// one read can both satisfy, as rows filling different group columns
    /// can, are warned about.
    ///
    /// Every other column must be a group or be read by a `%sample::COLUMN`
    /// extract; skip extra metadata columns with `--sample-sheet-ignore`.
    /// Exclusive with `--sample` and `--sample-from-group`.
    ///
    ///   --sample-sheet samples.tsv
    ///
    /// Example:
    ///
    ///   sample  sub_sample  i7  i5
    ///   s1      lib9        a   b
    ///   s2                  c   d
    ///   s2                  e   f
    #[arg(
        long = "sample-sheet",
        value_name = "FILE",
        conflicts_with_all = ["samples", "sample_from_group"],
        verbatim_doc_comment
    )]
    sample_sheet: Option<PathBuf>,

    /// A `--sample-sheet` column to skip unread (repeatable).
    ///
    /// For per-sample metadata unmux does not use. The ignored column's cells
    /// may hold any value. It must be in the sheet's header and may not be
    /// `sample`, `sub_sample`, or a declared group. Requires `--sample-sheet`.
    ///
    ///   --sample-sheet-ignore assay   skip the assay column
    ///   --sample-sheet-ignore notes   repeat the flag to skip more
    #[arg(
        long = "sample-sheet-ignore",
        value_name = "COLUMN",
        requires = "sample_sheet",
        conflicts_with_all = ["samples", "sample_from_group"],
        verbatim_doc_comment
    )]
    sample_sheet_ignore: Vec<String>,

    /// Make every tag in `GROUP` its own sample, 1-to-1 (a shortcut).
    ///
    /// The "just split by barcode" mode: each tag in `GROUP` becomes a sample
    /// with no `--sample` lines and no sheet to maintain. Each sample's ID
    /// (`@RG SM`, and thus `%sample` in `--out`) is the tag's ID: the `id`
    /// column when the tag file names it, else the sequence itself for an
    /// inline tag written without `id=`. An optional `sub_sample` column in the
    /// group's tag file sets `@RG LB`. Records whose `GROUP` tag matches
    /// nothing are unassigned, as with `--sample`.
    ///
    /// Exclusive with `--sample` and `--sample-sheet`.
    ///
    ///   --sample-from-group bc   one sample per tag in group bc
    ///   --sample-from-group rg   one sample per tag; `rg` may be an `@RG` group
    ///
    /// With `--out %sample.bam` the files are named by that tag ID:
    ///
    ///   named tags (id column)    s01.bam, s02.bam, ...
    ///   inline tags with no id=   ACGT.bam, TGCA.bam, ...
    #[arg(long = "sample-from-group", value_name = "GROUP", conflicts_with_all = ["samples", "sample_sheet"], verbatim_doc_comment)]
    sample_from_group: Option<String>,

    /// Output path pattern for records matching no sample.
    ///
    /// The only placeholders are `%pool` and `%source` (input file index);
    /// `%source` fans these to one file per input record. Without this flag,
    /// unassigned records are dropped. Unmux warns when unassigned fraction
    /// reaches ≥20% of the pool. Given the `--out` pattern itself, these
    /// records share the `--out` file, whose SAM/BAM/CRAM header then also
    /// declares the pool read group; a run where a sample there has the
    /// pool's read group ID is refused.
    ///
    ///   --unassigned unmatched.%source.fq.gz   one file per input file
    ///   --unassigned unmatched.fa              all segments in one FASTA
    #[arg(long = "unassigned", value_name = "PATTERN", verbatim_doc_comment)]
    unassigned: Option<String>,

    /// Records to remove via `SEL[=PATH_PATTERN]` (repeatable).
    ///
    /// A record matching `SEL` (a `group` or `group::id`) is removed and tallied as
    /// removed (distinct from `--unassigned`), even when another group fails a
    /// find bound such as `minFindsPerGroup`, but not when the `SEL` group fails
    /// its own, unless as a `mode=nearest` tie. A read that `mode=nearest`
    /// leaves unsettled matches a bare `group` on any match within `dist`, and
    /// `group::id` when `id` is a contender, its best match costing less than
    /// the group's best plus `delta`, as a tied tag's does; a rule on a tag
    /// that another tag beats outright does not fire. With `=PATH_PATTERN`
    /// the removed records are written to the output path otherwise they are
    /// simply ignored. `SEL` is required. The only placeholders allowed in
    /// `PATH_PATTERN` are `%pool` and `%source` (input file index). Given the
    /// `--out` pattern itself, removed records share the `--out` file, with
    /// the read group rules of `--unassigned`.
    ///
    ///   --remove phiX                      drop records matching phiX group
    ///   --remove bc::t99                   drop one specific tag's records
    ///   --remove phiX=phiX.%source.fq.gz   ...and write them out
    #[arg(
        long = "remove",
        value_name = "SEL[=PATH_PATTERN]",
        verbatim_doc_comment
    )]
    remove: Vec<String>,

    /// Per-sample metrics TSV with one data row per fan-out target.
    ///
    /// Only `%pool` is a valid path placeholder.
    ///
    ///   --metrics-per-sample %pool.unmux.per_sample.tsv
    #[arg(
        long = "metrics-per-sample",
        value_name = "PATTERN",
        verbatim_doc_comment
    )]
    metrics_per_sample: Option<PathBuf>,

    /// Per-tag metrics TSV with one data row per tag of each group.
    ///
    /// Counts each read once per group, for the tag that the group matched,
    /// by the bases substituted, inserted, or deleted. A read pair is one
    /// read. A tag with no reads has a row of zeros.
    ///
    /// A read still counts if another group failed or a `--remove` rule
    /// removed it. It does not count in a group that failed its own find
    /// constraints or tied between two tags, or whose `next` or `prev` group
    /// did not match. Bases cut off under `partial5` or `partial3` are not
    /// edits.
    ///
    /// The id of an inline tag without one is its sequence. An `@RG` group
    /// has no sequences to match, so it has no rows.
    ///
    /// Only `%pool` is a valid path placeholder.
    ///
    ///   --metrics-per-tag %pool.unmux.per_tag.tsv
    #[arg(long = "metrics-per-tag", value_name = "PATTERN", verbatim_doc_comment)]
    metrics_per_tag: Option<PathBuf>,

    /// Pool-level summary metrics TSV.
    ///
    /// Only `%pool` is a valid path placeholder.
    ///
    ///   --metrics-summary %pool.unmux.summary.tsv
    #[arg(long = "metrics-summary", value_name = "PATTERN", verbatim_doc_comment)]
    metrics_summary: Option<PathBuf>,

    /// Unassigned-reason metrics TSV with one row per reason seen.
    ///
    /// A record's `reason` is the first it meets, in this order: the first
    /// group to fail, on a find bound such as `min_finds_per_group`, on a
    /// `nearest_tie`, or, for a `match=` group, on a short stream it joins
    /// (`short_stream`); then `no_sample`; then an absent `--template` stream
    /// (`missing_stream`); then a `--template` or `--tag` stream the record
    /// is too short for (`short_stream`); then a template shorter than
    /// `minLength` after `--trim-adapters` (`short_template`). The `group` or
    /// `stream` column tells which. A `--remove` rule that fires removes the
    /// record instead.
    ///
    /// Only `%pool` is a valid path placeholder.
    ///
    ///   --metrics-unassigned %pool.unmux.unassigned.tsv
    #[arg(
        long = "metrics-unassigned",
        value_name = "PATTERN",
        verbatim_doc_comment
    )]
    metrics_unassigned: Option<PathBuf>,

    /// Fail fast unless every tag of every group named by a `--sample` and
    /// `--sample-sheet` selector is claimed by some sample (no tag in
    /// a sampled group left unclaimed). Off by default; applies only when
    /// samples are declared.
    #[arg(long = "require-samples-explain-all-tags", verbatim_doc_comment)]
    require_samples_explain_all_tags: bool,

    /// Disable auto pair-detection. Treat each record as single-end, even
    /// when one input looks interleaved (mate-name pairing) or holds paired
    /// SAM/BAM/CRAM records (flag 0x1). Both are otherwise auto-detected,
    /// and SAM/BAM/CRAM mates must be adjacent and are ordered by their flags
    /// (except in an aligned read-group split, which keeps records whole).
    /// With several inputs, where a read takes one record from each, an input
    /// holding both mates of a pair is refused, as they would be split.
    ///
    /// A SAM/BAM/CRAM header then claims no grouping by read name: its `@HD`
    /// line is `SO:unsorted` with no `GO:query`, as mates read apart need not
    /// be adjacent.
    #[arg(long, verbatim_doc_comment)]
    per_record: bool,

    /// Indexed FASTA (with a `.fai`) to read a reference-compressed CRAM.
    ///
    /// Records decode as samtools decodes them, including the `MD` and `NM`
    /// tags the CRAM left out for the reference to restore.
    /// Before any output is written, every CRAM `@SQ` contig must be in the
    /// FASTA (matched by `SN`) with the same `LN` and, where `@SQ` has
    /// one, the same `M5`. Other `@SQ` fields such as `UR` are not used.
    /// SAM/BAM/FASTX inputs ignore it, and a run with no CRAM input warns
    /// that it is unused.
    ///
    ///   --reference ref.fa   decode CRAM input against ref.fa
    #[arg(long = "reference", value_name = "FASTA", verbatim_doc_comment)]
    reference: Option<PathBuf>,

    /// Skip the `--reference` check against the `@SQ` lines of CRAM input.
    ///
    /// For a CRAM input whose header lists contigs that the FASTA lacks and
    /// no record uses. A record on a missing contig still fails as it is
    /// decoded.
    #[arg(long, requires = "reference", verbatim_doc_comment)]
    skip_reference_check: bool,

    /// Compression level 0-9 for BGZF (BAM) and gzip (FASTX.gz).
    /// CRAM uses its own codecs and ignores this.
    #[arg(long, value_name = "LEVEL", default_value_t = 5, value_parser = clap::value_parser!(u8).range(0..=9), verbatim_doc_comment)]
    compression: u8,

    /// Worker thread count.
    ///
    /// More threads speed up large inputs; 1 runs fully serially.
    #[arg(long, default_value_t = 8, value_parser = clap::value_parser!(u16).range(1..), verbatim_doc_comment)]
    threads: u16,
}

/// The ANSI escape that starts `style`, or an empty string when `color` is off
/// (honoring `NO_COLOR`). Its matching reset comes from [`reset`].
fn esc(style: Style, color: bool) -> String {
    if color {
        style.render().to_string()
    } else {
        String::new()
    }
}

/// The reset escape for `style` (a full SGR reset), or empty when `color` is off.
fn esc_reset(style: Style, color: bool) -> String {
    if color {
        style.render_reset().to_string()
    } else {
        String::new()
    }
}

/// Paint the first line of `text` in the [`TITLE`] color (the tool's one-line
/// description), leaving the rest of the text untouched. With `color` off, the
/// text is returned unchanged.
fn title_first_line(text: &str, color: bool) -> String {
    let title = esc(TITLE, color);
    let reset = esc_reset(TITLE, color);
    match text.split_once('\n') {
        Some((first, rest)) => format!("{title}{first}{reset}\n{rest}"),
        None => format!("{title}{text}{reset}"),
    }
}

/// Drop the backticks around terms (`` `like this` ``), painting each term with
/// the `code` escape. `after` is the escape that restores the surrounding text's
/// color once a term ends: a reset for default prose, or the code/faded color
/// again inside a code or description column. With color off, `code` and `after`
/// are empty, so this just strips the backticks.
fn paint_backtick_terms(text: &str, code: &str, after: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(open) = rest.find('`') {
        out.push_str(&rest[..open]);
        let tail = &rest[open + 1..];
        match tail.find('`') {
            Some(close) => {
                out.push_str(code);
                out.push_str(&tail[..close]);
                out.push_str(after);
                rest = &tail[close + 1..];
            }
            // An unmatched backtick has no closing partner; keep it verbatim.
            None => {
                out.push('`');
                rest = tail;
                break;
            }
        }
    }
    out.push_str(rest);
    out
}

/// Split an indented two-column row into (left, gap, right) at the first run of
/// three or more spaces that follows the left-hand term. The 3-space minimum is
/// the table delimiter; single-column example lines (no such gap) return `None`.
fn split_two_column(content: &str) -> Option<(&str, &str, &str)> {
    let bytes = content.as_bytes();
    let mut seen_term = false;
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b' ' {
            let start = i;
            while i < bytes.len() && bytes[i] == b' ' {
                i += 1;
            }
            if seen_term && i - start >= 3 {
                return Some((&content[..start], &content[start..i], &content[i..]));
            }
        } else {
            seen_term = true;
            i += 1;
        }
    }
    None
}

/// Style one help string, dropping backticks throughout:
///
/// - indented two-column rows: the left code term in [`CODE`] (yellow), the
///   right description column in [`FADED`] (gray);
/// - indented description continuations (deeper indent, no term): all [`FADED`];
/// - indented single-column examples (a bare command): all [`CODE`];
/// - prose: default color, with backtick terms painted in [`CODE`].
///
/// Backtick terms stay [`CODE`] everywhere, so code stands out even inside a
/// faded description.
fn style_help_text(text: &str, color: bool) -> String {
    let code = esc(CODE, color);
    let faded = esc(FADED, color);
    let reset = esc_reset(CODE, color);
    text.split_inclusive('\n')
        .map(|line| {
            let (content, newline) = match line.strip_suffix('\n') {
                Some(content) => (content, "\n"),
                None => (line, ""),
            };
            if !content.starts_with("  ") || content.trim().is_empty() {
                // Prose (or a blank line): only the backtick terms are painted.
                return format!("{}{newline}", paint_backtick_terms(content, &code, &reset));
            }
            if let Some((left, gap, right)) = split_two_column(content) {
                let left = paint_backtick_terms(left, &code, &code);
                let right = paint_backtick_terms(right, &code, &faded);
                format!("{code}{left}{reset}{gap}{faded}{right}{reset}{newline}")
            } else if content.len() - content.trim_start().len() > 2 {
                // A wrapped description continuation aligned past the left column.
                let painted = paint_backtick_terms(content, &code, &faded);
                format!("{faded}{painted}{reset}{newline}")
            } else {
                // A single-column code example (a bare command, no description).
                let painted = paint_backtick_terms(content, &code, &code);
                format!("{code}{painted}{reset}{newline}")
            }
        })
        .collect()
}

/// Style the command's help: paint the first line of the about text in the
/// [`TITLE`] color and apply [`style_help_text`] (code-color the
/// examples, paint backtick terms, drop the backticks). Applied to the short
/// about (drives `-h`), the long about (drives `--help`), and each option's
/// short and long help.
fn decorate_help(cmd: clap::Command, color: bool) -> clap::Command {
    let about = cmd.get_about().map(ToString::to_string);
    let long_about = cmd
        .get_long_about()
        .map(ToString::to_string)
        .or_else(|| about.clone());

    let footer = format!(
        "{}MIT License 2026 · Clint Valentine{}",
        esc(FOOTER, color),
        esc_reset(FOOTER, color),
    );

    let choice = if color {
        clap::ColorChoice::Always
    } else {
        clap::ColorChoice::Never
    };
    let mut cmd = cmd.color(choice);
    if let Some(about) = about {
        cmd = cmd.about(title_first_line(&style_help_text(&about, color), color));
    }
    if let Some(long_about) = long_about {
        cmd = cmd.long_about(title_first_line(
            &style_help_text(&long_about, color),
            color,
        ));
    }
    cmd = cmd
        .next_line_help(true)
        .after_help(footer.clone())
        .after_long_help(footer);
    cmd.mut_args(|mut arg| {
        if let Some(help) = arg.get_help().map(ToString::to_string) {
            arg = arg.help(style_help_text(&help, color));
        }
        if let Some(long_help) = arg.get_long_help().map(ToString::to_string) {
            arg = arg.long_help(style_help_text(&long_help, color));
        }
        arg
    })
}

/// Main binary entrypoint.
fn main() -> Result<(), Error> {
    // NO_COLOR (https://no-color.org): if the variable is present at all, even
    // empty, suppress every ANSI color, both ours and clap's and the logger's.
    let color = std::env::var_os("NO_COLOR").is_none();

    let env = Env::default().default_filter_or("info,unmux::chelae=warn");
    let write_style = if color {
        env_logger::WriteStyle::Auto
    } else {
        env_logger::WriteStyle::Never
    };
    env_logger::Builder::from_env(env)
        .write_style(write_style)
        .init();

    if let Err(error) = unmux::writer::clean_up_on_termination() {
        warn!("cannot remove unfinished outputs on a termination signal: {error}");
    }

    // Our doc comments are hand-wrapped to fit 80 columns (that is what
    // `verbatim_doc_comment` is for), and `decorate_help` injects ANSI color
    // into them. clap's own help wrapping would count those escape bytes as
    // visible width and mis-wrap the styled lines, so we disable it and let the
    // authored line breaks stand as the wrapping.
    let cmd = decorate_help(Cli::command().term_width(usize::MAX), color);
    let matches = cmd.get_matches_from(with_default_kit(std::env::args_os()));
    let cli = Cli::from_arg_matches(&matches).unwrap_or_else(|e| e.exit());

    // `unmux` is the demux command: the flattened top-level args are the demux
    // invocation.
    let result = run_demux_cmd(cli.demux);

    match result {
        Ok(()) => process::exit(0),
        Err(e) => {
            error!("{e:#}");
            process::exit(1);
        }
    }
}

/// Adds `kit=auto` after each `--trim-adapters` that no `key=value` setting follows.
fn with_default_kit(args: impl IntoIterator<Item = OsString>) -> Vec<OsString> {
    let mut args = args.into_iter().peekable();
    let mut with_kits = Vec::new();
    while let Some(arg) = args.next() {
        let is_trim = arg == "--trim-adapters";
        with_kits.push(arg);
        if is_trim && !args.peek().is_some_and(is_setting) {
            with_kits.push("kit=auto".into());
        }
    }
    with_kits
}

fn is_setting(arg: &OsString) -> bool {
    arg.to_string_lossy().contains('=')
}

/// Run a parsed `demux` invocation, recording its command line for the `@PG` header.
fn run_demux_cmd(cmd: DemuxCmd) -> Result<()> {
    let command_line = std::env::args_os()
        .map(|arg| arg.to_string_lossy().into_owned())
        .collect::<Vec<_>>()
        .join(" ");
    unmux::run_demux(demux_args(cmd, Some(command_line)))
}

/// Resolve a parsed `demux` invocation into [`DemuxArgs`].
/// Positional inputs are rewritten to the `N=PATH` form so the engine sees one
/// input list regardless of entry style. With no inputs given at all, file 0
/// defaults to stdin (`0=-`), so a bare `unmux` is a stdin→stdout filter
/// (paired with --out's stdout default).
fn demux_args(cmd: DemuxCmd, command_line: Option<String>) -> DemuxArgs {
    let inputs = if !cmd.inputs_positional.is_empty() {
        cmd.inputs_positional
            .iter()
            .enumerate()
            .map(|(i, p)| format!("{i}={}", p.display()))
            .collect()
    } else if !cmd.inputs.is_empty() {
        cmd.inputs
    } else {
        vec!["0=-".to_string()]
    };
    DemuxArgs {
        pool: cmd.pool,
        inputs,
        groups: cmd.groups,
        extracts: cmd.extracts,
        templates: cmd.templates,
        trim_adapters: cmd.trim_adapters,
        tags: cmd.tags,
        rg_tags: cmd.rg_tags,
        samples: cmd.samples,
        sample_sheet: cmd.sample_sheet,
        sample_sheet_ignore: cmd.sample_sheet_ignore,
        sample_from_group: cmd.sample_from_group,
        require_samples_explain_all_tags: cmd.require_samples_explain_all_tags,
        remove: cmd.remove,
        out: cmd.out,
        unassigned: cmd.unassigned,
        metrics_per_sample: cmd.metrics_per_sample,
        metrics_per_tag: cmd.metrics_per_tag,
        metrics_summary: cmd.metrics_summary,
        metrics_unassigned: cmd.metrics_unassigned,
        qc_tag: cmd.qc_tag,
        per_record: cmd.per_record,
        compression: cmd.compression,
        threads: cmd.threads as usize,
        reference: cmd.reference,
        skip_reference_check: cmd.skip_reference_check,
        command_line,
    }
}

#[cfg(test)]
mod tests {
    use std::collections::{BTreeSet, HashSet};

    use thousands::Separable;

    use super::*;

    /// An example row of the help, with the option whose help holds it and its arguments.
    struct Example {
        help: String,
        row: String,
        args: Vec<String>,
    }

    /// Every example row of the long help as users see it, for the command and each option.
    fn examples() -> Vec<Example> {
        let cmd = decorate_help(Cli::command(), false);
        let about = cmd.get_long_about().map(ToString::to_string);
        let mut helps = vec![("unmux".to_string(), None, about.unwrap_or_default())];
        for arg in cmd.get_arguments() {
            let Some(help) = arg.get_long_help().or(arg.get_help()) else {
                continue;
            };
            let name = match (arg.get_long(), arg.get_value_names()) {
                (Some(long), _) => format!("--{long}"),
                (None, Some([value, ..])) => value.to_string(),
                (None, _) => arg.get_id().to_string(),
            };
            helps.push((name, arg.get_long(), help.to_string()));
        }
        let is_command = |row: &str| row == "unmux" || row.starts_with("unmux ");
        let is_setting = |row: &str| row.contains('=') && !row.contains(' ');
        let mut examples = Vec::new();
        for (help, long, text) in helps {
            let rows: Vec<&str> = text
                .lines()
                .filter(|line| line.starts_with("  ") && !line[2..].starts_with(' '))
                .map(|line| {
                    split_two_column(line)
                        .map_or(line, |(left, _, _)| left)
                        .trim()
                })
                .collect();
            let has_flag_rows = rows
                .iter()
                .any(|row| row.starts_with("--") || is_command(row));
            for row in rows {
                let args = if is_command(row) {
                    let mut words = row.split_whitespace().skip(1);
                    let mut args = Vec::new();
                    while let Some(word) = words.next() {
                        match word {
                            "<" | ">" => {
                                words.next();
                            }
                            _ => args.push(word.to_string()),
                        }
                    }
                    args
                } else if row.starts_with("--") {
                    row.split_whitespace().map(str::to_string).collect()
                } else if let Some(long) = long.filter(|_| !has_flag_rows || is_setting(row)) {
                    vec![format!("--{long}"), row.to_string()]
                } else {
                    continue;
                };
                examples.push(Example {
                    help: help.clone(),
                    row: row.to_string(),
                    args,
                });
            }
        }
        examples
    }

    /// The name a `--group` or `--tag` value binds, and whether the value sets its attributes.
    fn binding(value: &str) -> (&str, bool) {
        let end = value
            .find(|c: char| !(c.is_ascii_alphanumeric() || c == '_'))
            .unwrap_or(value.len());
        (&value[..end], value[end..].starts_with("::"))
    }

    /// The arguments an example presumes but leaves out, such as the binding its attributes set.
    fn presumed(args: &[String]) -> Vec<String> {
        let values = |flag: &'static str| {
            args.windows(2)
                .filter(move |pair| pair[0] == flag)
                .map(|pair| pair[1].as_str())
        };
        let has = |flag: &str| args.iter().any(|arg| arg == flag);
        let mut context = Vec::new();
        for (flag, source) in [("--group", "tags.tsv"), ("--tag", "s")] {
            let names = |attrs: bool| -> BTreeSet<&str> {
                values(flag)
                    .map(binding)
                    .filter(|&(_, sets)| sets == attrs)
                    .map(|(name, _)| name)
                    .collect()
            };
            for name in names(true).difference(&names(false)) {
                context.extend([flag.to_string(), format!("{name}={source}")]);
            }
        }
        let settings = ["minLength", "minOverlap", "maxMismatch", "fpr"];
        let trims: Vec<&str> = values("--trim-adapters")
            .flat_map(|value| value.split(','))
            .map(|field| field.split_once('=').map_or(field, |(key, _)| key))
            .collect();
        if !trims.is_empty() && trims.iter().all(|key| settings.contains(key)) {
            context.extend(["--trim-adapters".to_string(), "kit=truseq".to_string()]);
        }
        let templates = trims
            .iter()
            .filter(|key| !settings.contains(key) && !["kit", "fasta", "0", "1"].contains(key));
        for (read, name) in templates.enumerate() {
            context.extend(["--template".to_string(), name.to_string()]);
            context.extend(["--extract".to_string(), format!("{name}={read}:0:end")]);
        }
        let anchored: BTreeSet<&str> = values("--group")
            .filter(|value| value.contains("anchor="))
            .map(|value| binding(value).0)
            .collect();
        for name in anchored {
            let windowed =
                values("--group").any(|value| binding(value).0 == name && value.contains("loc="));
            if !windowed {
                context.extend(["--group".to_string(), format!("{name}::loc=0:0:8")]);
            }
        }
        let per_sample =
            values("--out").any(|value| value.contains("%sample") || value.contains("%sub_sample"));
        let samples = ["--sample", "--sample-sheet", "--sample-from-group"];
        if per_sample && !samples.iter().any(|flag| has(flag)) {
            context.extend(["--sample-from-group".to_string(), "samples".to_string()]);
        }
        if has("--sample-sheet-ignore") && !has("--sample-sheet") {
            context.extend(["--sample-sheet".to_string(), "samples.tsv".to_string()]);
        }
        context
    }

    /// The kind and name of the declaration an error says is missing.
    fn undefined(message: &str) -> Option<(&str, &str)> {
        ["group", "extract stream"].into_iter().find_map(|kind| {
            let marker = format!("references undefined {kind} `");
            let at = message.find(&marker)? + marker.len();
            let name = message[at..].split('`').next()?;
            Some((kind, name))
        })
    }

    /// Parse an example with the context it presumes, declaring each name it references.
    fn accept(args: &[String]) -> std::result::Result<(), String> {
        let mut context = presumed(args);
        for _ in 0..16 {
            let argv = std::iter::once("unmux".to_string())
                .chain(args.iter().cloned())
                .chain(context.iter().cloned());
            let cli = Cli::try_parse_from(argv).map_err(|error| {
                let rendered = error.to_string();
                rendered.lines().next().unwrap_or_default().to_string()
            })?;
            let error = match unmux::parse_demux(&demux_args(cli.demux, None)) {
                Ok(_) => return Ok(()),
                Err(error) => format!("{error:#}"),
            };
            match undefined(&error) {
                Some(("group", name)) => {
                    context.extend(["--group".to_string(), format!("{name}=tags.tsv")]);
                }
                Some((_, name)) => {
                    context.extend(["--extract".to_string(), format!("{name}=0:0:1")]);
                }
                None => return Err(error),
            }
        }
        Err("it references more names than the check declares".to_string())
    }

    #[test]
    fn test_the_trimming_help_holds_the_real_defaults() {
        let args = ["unmux", "--out", "o.bam", "--trim-adapters", "kit=truseq"];
        let cli = Cli::try_parse_from(args).unwrap();
        let plan = unmux::parse_demux(&demux_args(cli.demux, None)).unwrap();
        let trim = plan.trim_adapters.unwrap();
        let cmd = decorate_help(Cli::command(), false);
        let help = cmd
            .get_arguments()
            .find(|arg| arg.get_long() == Some("trim-adapters"))
            .and_then(|arg| arg.get_long_help())
            .unwrap()
            .to_string();
        let first = unmux::LEARNING_FRAGMENTS.separate_with_commas();
        assert!(help.contains(&format!("buffers the first {first} ")));
        let defaults = [
            ("minLength", trim.min_length.to_string()),
            ("minOverlap", trim.min_overlap.to_string()),
            ("maxMismatch", trim.max_mismatch.to_string()),
            ("fpr", trim.fpr.to_string()),
        ];
        for (key, value) in defaults {
            let (_, row) = help
                .split_once(&format!("  {key}={value} "))
                .unwrap_or_else(|| panic!("the help has no row for {key}={value}"));
            let (_, default) = row.split_once("(default: ").unwrap();
            assert!(
                default.starts_with(&format!("{value})")),
                "{key}: {default}"
            );
        }
    }

    #[test]
    fn test_every_help_example_parses() {
        let examples = examples();
        let with_examples: HashSet<&str> = examples.iter().map(|ex| ex.help.as_str()).collect();
        let expected = [
            "unmux",
            "--group",
            "--extract",
            "--template",
            "--tag",
            "--sample",
            "--out",
        ];
        for help in expected {
            assert!(
                with_examples.contains(help),
                "found no examples in the help of {help}"
            );
        }
        let refused: Vec<String> = examples
            .iter()
            .filter_map(|ex| {
                let error = accept(&ex.args).err()?;
                Some(format!("  {}: `{}`: {error}", ex.help, ex.row))
            })
            .collect();
        assert!(
            refused.is_empty(),
            "{} of {} help examples are refused:\n{}",
            refused.len(),
            examples.len(),
            refused.join("\n")
        );
    }
}
