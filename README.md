![Banner for unmux](https://raw.githubusercontent.com/clintval/unmux/main/.github/img/unmux_banner.svg)

---

[![Install with bioconda](https://img.shields.io/badge/Install%20with-bioconda-brightgreen.svg)](http://bioconda.github.io/recipes/unmux/README.html)
[![Anaconda Version](https://anaconda.org/bioconda/unmux/badges/version.svg)](http://bioconda.github.io/recipes/unmux/README.html)
[![Build Status](https://github.com/clintval/unmux/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/clintval/unmux/actions/workflows/ci.yml?query=branch%3Amain)
[![Coverage Status](https://coveralls.io/repos/github/clintval/unmux/badge.svg?branch=main)](https://coveralls.io/github/clintval/unmux?branch=main)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Language](https://img.shields.io/badge/language-rust-dea588.svg)](https://www.rust-lang.org/)

Flexible record parsing and demultiplexing to FASTX/SAM/BAM/CRAM.

- [Introduction](#introduction)
- [How It Works](#how-it-works)
- [Quick Start](#quick-start)
- [Examples](#examples)
  - [10x Genomics Chromium Single Cell 3′](#10x-genomics-chromium-single-cell-3)
  - [CITE-seq](#cite-seq)
  - [Duplex Sequencing UMIs](#duplex-sequencing-umis)
  - [Explaining Assignments](#explaining-assignments)
  - [FASTQ to Unmapped BAM](#fastq-to-unmapped-bam)
  - [Illumina Dual-Index Demultiplexing](#illumina-dual-index-demultiplexing)
  - [inDrop Variable-Length Barcodes](#indrop-variable-length-barcodes)
  - [Oxford Nanopore Native Barcoding](#oxford-nanopore-native-barcoding)
  - [RAD-seq Inline Barcodes](#rad-seq-inline-barcodes)
  - [Read Group Splits](#read-group-splits)
  - [SPLiT-seq Combinatorial Barcodes](#split-seq-combinatorial-barcodes)
- [Development and Testing](#development-and-testing)

# Introduction

The tool `unmux` finds barcodes, UMIs, and adapters in reads, allowing for sequencing errors.

It writes technical sequences to SAM tags and splits reads into per-sample files, all in one pass.

Install with mamba, conda, or run directly with pixi:

```bash
pixi exec -c conda-forge -c bioconda unmux --help
```

Or install with cargo, where x86-64 needs the flag to turn on AVX2:

```bash
RUSTFLAGS="-C target-cpu=native" cargo install --locked unmux
```

<details>
<summary>The full <code>unmux --help</code></summary>

<!-- help:start -->

```console
❯ unmux --help
Flexible record parsing and demultiplexing to FASTX/SAM/BAM/CRAM.

This tool reads multiple FASTX/SAM/BAM/CRAM inputs, identifies and extracts
technical sequences (barcodes, UMIs, adapters) with error tolerance using an
approximate matcher, writes FASTX/SAM/BAM/CRAM data with preserved
per-record segment qualities, fanning a record pool out into per-sample, and
optionally per-sample and per-library, files. And, in a single pass!

MENTAL MODEL

 1. Scan the inputs and match each tag --group(s) against each record
 2. Pull those matched bases into named --extract streams
 3. Route the record: assign to a --sample, else unassigned, or --remove it
 4. Set streams as the primary record sequences with --template
 5. Also set streams into SAM tags with --tag(s)
 6. Write records by fanning them to files by sample, sub-sample, ordinal

A "pool" is all input records for one run of unmux.

EXAMPLES

 1. Simply convert FASTQ to uBAM:

  unmux in.fq --out out.bam

 2. Extract a slice of each input record into a new FASTQ:

  unmux in.fq --extract myslice=0:0:9 --template myslice > out.fq

 3. Demux a library where the barcodes can be anywhere into per-sample BAMs:

  unmux r1.fq r2.fq --group bc=bc.tsv --sample s=bc::t01 --out %sample.bam

 4. Split a multi-read-group BAM into per-sample BAMs by its @RG header:

  unmux in.bam --group rg=@RG::SM --sample-from-group rg --out %sample.bam

Notation (also see param docs below with expressive examples):

  file:start:end   0-based, half-open; end is the record LENGTH;
                   negative counts from the record END. The FIRST number
                   is the input file index. 1:5:9 = file 1 & bases [5,9).
  @grp             a group's matched span. @grp+off:len & @grp-off:len
                   step past & before it (trailing number is a LENGTH!),
                   in the matched tag's orientation (see bothStrands).
  @grpA..@grpB     the region between two matched spans.
  @grp::COLUMN     the matched tag's value in a tag-file column, or its id.
  @RG[::F[::F]]    an input read-group --group source (SAM/BAM/CRAM only);
                   bare = by RG ID, or by subfield(s), e.g. @RG::SM::LB.
  +                concat streams (cb+umi) or 'AND' samples (gA::a+gB::b).
  |                fall back to the next stream when one is absent (--tag only).
  ~                reverse-complement the stream (~cb, BC=~bc).
  ,                list separator ('OR' a tag pool & attribute lists).
  %XX              percent-escape a byte in a tag sep/qual-sep value, a
                   COLUMN, or an output path (%20=space, %2C=comma).
  %pool            the pool ID (see --pool).
  %sample          the sample ID (--out only)
  %sample::COLUMN  the routing sheet row's value in COLUMN (--extract only).
  %sub_sample      the sub-sample ID (@RG LB) (--out only).
  %ordinal         1-based read ordinal (R%ordinal → R1, R2) (--out only).
  %source          0-based input file idx (--unassigned or --remove only).

Usage: unmux [READS]... [OPTIONS]

Arguments:
  [READS]...
          Input files, positional (FASTX/SAM/BAM/CRAM; auto-detected).
          
          0-based by order, the first file is index 0. With no
          inputs at all, file 0 defaults to stdin, so bare unmux reads stdin.
          Mutually exclusive with --in. Inputs must agree on yes/no qualities
          FASTA cannot blend with a quality-containing FASTQ/SAM/BAM/CRAM.
          SAM tags in a FASTX record-name comment are lifted onto the record,
          and a malformed one stops the run. Alignment tags such as NM and
          MD are dropped there, as from SAM/BAM/CRAM input.
          
            unmux r1.fq r2.fq i1.fq   files 0, 1, 2
            unmux < reads.fq          file 0 from stdin (no args = stdin)

Options:
      --in <N=PATH>
          Input files set with N=PATH for explicit 0-based file indices.
          
          Repeatable; indices must be unique and contiguous from 0 (flag order
          is free; a gap or non-zero start is an error). PATH may be '-' for
          stdin (at most once). Mutually exclusive with positional inputs.
          
            --in 0=r1.fq.gz --in 1=r2.fq.gz   file 0 = r1, file 1 = r2
            --in 0=- --in 1=r2.fq.gz          file 0 from stdin, file 1 = r2
          
          [default: /dev/stdin]

      --pool <ID>
          Identifier for the input pool; fills the placeholder %pool.
          
          Optional, and defaults to the common stem of the input filenames,
          without a read marker they share, such as the R of R1 and R2,
          or to pool when nothing is left.
          SAM/BAM/CRAM output needs it to be printable ASCII.
          
            --pool lib01   the %pool placeholder is now set to 'lib01'

      --out <PATTERN>
          Output path for demultiplexed records.
          
          Format set by extension (FASTX/SAM/BAM/CRAM). '-' or /dev/stdout
          writes standard output in the input format. Read groups and SAM tags
          are SAM/BAM/CRAM-only; FASTX puts --tag values in the record-name
          comment. BAM stores a U base as T. A record of a single aligned input
          (@SQ present) that no --template rewrites keeps its alignment in
          SAM/BAM, under the input's @HD, @SQ, @PG, and @CO lines, and a
          run that would write one to CRAM is refused. Other records are written
          unmapped, in input order with each read's records together, so their
          @HD declares SO:unsorted GO:query (only SO:unsorted under
          --per-record). Missing parent dirs are created. Placeholders fan-out
          the pool into multiple files including %pool, %sample,
          %sub_sample, and %ordinal. Outputs that would be one file are
          refused: paths differing only in case (one file on a case-insensitive
          file system), two spellings of one file, a metrics file on another
          output's path, an --unassigned or --remove path equal to an
          --out path only once placeholders expand, or an output that is a
          file the run reads under any name (an input, a tag file, the sample
          sheet, or the reference and its indexes). Pass the --out pattern
          itself to --unassigned or --remove to keep those records in the
          --out file.
          
            --out out.bam                   one file with all assigned records
            --out %sample.bam               one file per sample
            --out %sample.%sub_sample.bam   per sample and sub-sample
            --out %pool.R%ordinal.fq.gz     per pool, per template ordinal
          
          [default: /dev/stdout]

      --group <SPEC>
          Tag-group definition or attributes (repeatable; accumulates).
          
          NAME=SOURCE is the UMI/barcode/adapter set; NAME::ATTRS constrains
          matching. Tags may use IUPAC codes, and a U in a read or a tag matches
          as T. An N in a tag matches any read base, even an N; against any
          other tag base, an N in the read is a mismatch. A matched @grp span
          is error-corrected by default. Each tag in a set needs its own ID;
          pool several tags into one sample with --sample NAME=GROUP::ID1,ID2.
          
          A set is checked for two tags that one read can match at one place
          within dist, counting a shorter tag inside a longer one and, with
          bothStrands=true, the reverse strand. A read that matches both tags
          exactly is always refused. Otherwise, under mode=nearest, the default,
          which leaves such reads unassigned, the pairs are only warned about,
          and not at all in a group that only whole-group --remove rules read,
          where either tag removes the read. Under mode=all, which assigns such
          reads by tie-break, a pair one read can match without an indel is
          refused, and pairs it can match only through an indel, or long tags
          too costly to compare under a large indel budget, are warned about.
          Matches cut short by partial5 or partial3 are not checked. Without
          anchor, tags slide along a whole record or any window wider than
          they are, and two of them can then both match one read at shifted
          positions, as ACGTAC and CGTACG both match TACGTACGT, which the
          check does not flag.
          
          Sources (NAME::SOURCE):
          
            bc=tags.tsv        from a TSV file with id and seq columns; any
                               other column can feed a @bc::COLUMN extract
            bc={AAC,ACG,TTG}   inline set, auto tag IDs
            bc={a=AAC,b=ACG}   inline set, explicit tag IDs
            rg=@RG             the input @RG read groups, keyed by RG ID
            rg=@RG::SM         ...keyed by a subfield (SM here; also LB)
            rg=@RG::SM::LB     ...two tiers: SM then LB (sample, sub_sample)
          
          Attributes (NAME::key=val):
          
            bc::loc=1:0:8            file 1 bases [0,8) (default: whole record)
            bc::dist=1               allow 1 substitution (default: 0)
            bc::dist=1:1:2           1 sub + 1 indel, total ≤ 2
            bc::mode=nearest         default: keep best if it beats runner-up...
            bc::delta=2              ...by ≥ 2 (default: 1)
            bc::mode=all             every match counts; leftmost best wins
            bc::next=bc3:0-8         bc3 lies within 0-8 bp past this match
            bc::prev=bc1             require bc1 to have matched earlier
            bc::minFindsPerGroup=1   group matches ≥ once (keeplist)
            bc::maxFindsPerGroup=1   group matches ≤ once
            bc::minFindsPerTag=1     per-tag bounds (also use maxFindsPerTag)
            bc::findOne              exactly one match (unambiguous single tag)
            bc::bothStrands=true     match forward and reverse-complement
            bc::partial5=3           5' truncation ok but ≥3 bp must match
            bc::partial3=3:0.1       same at the 3'-end, and ≤10% mismatches
            bc::anchor=5p            anchor tags' 5-prime base at loc.start
            bc::anchor=3p            anchor tags' 3-prime base at loc.end
            bc::match=i7+i5          match tags on joined --extract streams
          
          A next=G target is searched after this group's match, past it when
          the link has a window, but is not required: route on both groups, or
          set minFindsPerGroup=1 on G, to require it.
          
          Under mode=nearest, the default, the find bounds count only the match
          it keeps, as one find for the group and its tag, so a runner-up within
          dist is no find, and a minFindsPerGroup or minFindsPerTag above 1
          is refused. A read whose best match does not beat the runner-up by
          delta fails every find bound the group has and is unassigned as
          nearest_tie, unless a --remove rule reads it; with no find bound,
          the group is left unmatched. Under mode=all every match within
          dist counts.
          
          A reverse-strand match (bothStrands=true) is read in its tag's own
          orientation, as if the record were reverse-complemented: @grp
          streams from it are reverse-complemented with their qualities
          reversed, and offsets and next=G:lo-hi windows step from it in that
          orientation (+ toward the record start). A windowed next= target
          matches on that match's strand (or either strand, with its own
          bothStrands=true); a bare next=G target keeps its own loc and
          strands. The match itself is still chosen in read coordinates, so
          where the tag matches the same bases in a record and its reverse
          complement, the two give the same spans and windowed targets.
          
          A match= group joins an @grp self-span error-corrected, as a
          --tag without raw=true writes it, and any other stream, such as
          1:0:8 or @grp+0:8, as the observed bases. A self-span whose tag
          has an ambiguity code, such as N, also joins as the observed bases.
          
          A loc or next=G:lo-hi window must hold a tag of its group: one too
          narrow for every tag, after the indels dist allows or a partial5 or
          partial3 minimum, is refused, as the group could never match. An
          anchor=5p tag runs past its window end, so its window may be narrower.
          
          When dist allows an edit, a loc, next or match= window wider than a
          tag lets a read match another tag at a shifted position as closely
          as its true tag: under mode=nearest, the default, the read is then
          left unmatched, and under mode=all the leftmost match wins. Unmux
          warns where it estimates this for over 0.3% of reads with an error,
          suggesting removing mode=all, a window as wide as the tags if no
          indel upstream shifts the barcode, or, with an indel budget, a window
          wider than the tags by twice that budget. A whole-record search, or a
          window that runs to the record end, has the same risk but is not
          warned about.
          
          An @RG source reads the input header's read groups instead of
          matching sequences (SAM/BAM/CRAM only; no barcode attributes, no
          @-span). Pair with --sample-from-group to write one file per
          read group, sample, or library.
          
          An aligned input (@SQ present) split into SAM/BAM keeps every
          record whole, secondary and supplementary included: flags, position,
          CIGAR, MAPQ, mate fields, and tags. Each file gets the input @HD,
          @SQ, @PG, and @CO lines, only its own @RG lines, and an unmux
          @PG; records keep input order. --rg-tag has no effect there, and
          --template, --tag, sequence-matching groups, aligned CRAM output,
          FASTX outputs beside SAM/BAM ones, and several inputs are errors.
          For unmapped records, run samtools reset on the outputs.

      --extract <SPEC>
          Make a named record segment into a stream NAME=[SPEC] (repeatable).
          
          NAME becomes a stream for --template, --tag, and group match=. An
          extracted stream carries both bases AND qualities.
          
          file:start:end is 0-based half-open; the trailing number is an END
          (full record length); negatives count from the record end. The
          anchored @grp forms take a LENGTH as the trailing number instead.
          
          A file:start:end whose bounds both count from the record start, as
          0:8:14, or both from its end, as 0:-10:end and 0:-8:-2, and an
          anchored form with a numeric LENGTH take a fixed number of bases. A
          read too short for them, at either end and on either strand, is
          unassigned as short_stream where a --template, --tag, or
          match= group takes the stream, rather than given fewer bases. A short
          stream is not absent, so a --tag does not fall back from it with '|'.
          
          The @grpA..@grpB form is the bases from the end of grpA's match to
          the start of grpB's, in grpA's orientation. It is empty, but still
          present, where a group is unmatched or grpB does not follow grpA in
          the same input file.
          
          A @grp form anchored on a reverse-strand match (bothStrands=true)
          is taken in the tag's orientation: @grp+off:len steps toward the
          record start, and the bases are reverse-complemented and the qualities
          reversed, so the stream reads as the tag does.
          
          The @grp::COLUMN form is the matched tag's text in a column of the
          group's tag file, where a blank means the tag's seq. Header case is
          ignored unless two headers differ only by case, and a header character
          other than letters, digits, '_', '-', and '.' is percent-escaped.
          Values may hold printable ASCII and spaces. The tag ID is @grp::id,
          also for an inline set, and @grp::seq is the same as @grp. Column
          streams have no qualities, so only --tag takes them, and a tag built
          from one has no quality tag. A match= group has columns but no span.
          
          The %sample::COLUMN form is the text in a --sample-sheet column of
          the row that routed the record, so rows of one sample may differ, e.g.
          nuc=%sample::same_cell. Where that cell is blank, every tag built
          from the stream is left out. sample and sub_sample work with any
          sample flag, e.g. sm=%sample::sample. Headers and values follow the
          @grp::COLUMN rules.
          
            r=0:9:end          file 0, base 9 to the end
            bc=1:0:8           file 1, bases [0,8)
            tail=0:-10:end     last 10 bases of file 0
            mid=0:5:-2         file 0, base 5 to (length - 2)
            cb=@grp            the group's own matched span
            umi=@grp+19:9      9 bases, 19 past grp's match end
            up=@grp-0:9        9 bases just left of grp's match
            ins=@grpA..@grpB   region between two anchors
            cell=@grp::cell    the matched tag's value in the cell column
            t=@grp::a%20b      the same for a column headed 'a b'
            name=@grp::id      the matched tag's ID

      --template <SPEC>...
          Set which streams become the primary record sequences (repeatable).
          
          Each name is an --extract stream (an input record is not a stream
          until extracted). Concatenate with '+'; one value per output record
          (R1, R2, ...). Optional; with none the full input is the raw output.
          A record a template builds is unmapped (MAPQ 0), as its bases are new.
          
          SAM/BAM/CRAM allows at most two ordinals; multi-FASTX may have more.
          ::raw=true emits observed bases for a stream from a corrected @grp
          (default: corrected; no effect on a never-corrected stream). On a
          reverse-strand match, observed bases are in the tag's orientation, as
          the corrected ones are; the obs of --qc-tag stays in the read's.
          
          A record keeps the input tags of the read its first bases come from.
          Per-base tags such as OQ follow its bases: a trimmed, reordered, or
          flipped record takes the matching slices, reversed where flipped
          (bases, as in E2, reverse-complemented). A stream from a
          reverse-strand match counts as flipped unless ~ turns it back.
          Others, such as MM/ML, stay only on a record that copies that
          whole read in order; otherwise they are left out, with a warning, as
          are all per-base tags of a record that joins reads or holds a
          corrected barcode.
          
            --template cdna               one record = the whole cdna stream
            --template cb+umi             concatenate two streams into one
            --template r1 r2              two output records (a pair)
            --template r1 --template r2   same, repeated-flag form
            --template cb::raw=true       observed bases of a corrected stream
            --template ~r1                reverse-complement the stream

      --trim-adapters [<ATTRS>]
          Cut 3' adapters off the templates (repeatable; accumulates).
          
          Off by default. With no settings it means kit=auto, which is for read
          pairs. If the reads are single-end, or only one read of a pair has a
          template, set the kit, such as kit=truseq, or use kit=all if you
          don't know it. Join settings with commas:
          
            --trim-adapters
            --trim-adapters kit=auto,minLength=20
          
          If the insert is shorter than the read, the read continues into the
          other read's technical sequences, if it has any, and then into the
          adapter. With a template from each read, all of that is cut off, even
          where the read ends before the adapter:
          
              read 1: technical 1 |------ insert ------| technical 2 | adapter
                                  |<--- template r1 -->|<------ cut off ----->
          
          How unmux finds the adapter depends on how many reads it can use:
          
              templates from:         both reads           one read
              finds the adapter:      by lining them up    by its sequence
              adapter it needs:       1 base or more       6 bases or more
              technical sequences:    cut off              left on
              kit=auto:               yes                  no, set the kit
          
          Without --template, the reads themselves are cut at the adapter. They
          keep the technical sequences, as unmux can't tell where those are.
          There can be two templates at most, each from a different read, and
          --group, --extract, and --tag still see the uncut reads.
          
          A template can end up with no bases. Set minLength to leave out short
          ones: if either template is shorter, cut or not, the whole record is
          unassigned (short_template), and --unassigned gets the uncut reads.
          
          For pairs, unmux buffers the first 65,536 to learn the insert size,
          which read comes first, and which kits were used. kit=auto cuts each
          kit that has at least 1% of the adapters found there, and logs which.
          To cut a rarer one too, list them, as in kit=truseq+nextera. Where a
          pair lines up, adapters from other kits below are still cut.
          kit=all cuts every kit, but misses more pairs with only 1 to 3 bases
          of adapter. If your adapter is not from one of the kits below, give
          its sequence, or it stays on.
          
          --metrics-summary and --metrics-per-sample count the reads and bases
          cut, and --qc-tag gives the position of each cut.
          
            kit=auto             the kits found in the first pairs
            kit=truseq           or nextera, small-rna, aviti, mgi, all
            kit=truseq+nextera   more than one kit
            r1=CATTGCATGACCG     your own adapter for one template (here r1), as
                                 it appears in the read: 12 bases or more, with
                                 only A, C, G, and T in the first 16
            0=CATTGCATGACCG      the same for file 0, if there is no --template
            minLength=0          shortest template to keep (default: 0); 0 also
                                 keeps templates with no bases left
            minOverlap=30        shortest insert to find by lining up the reads,
                                 technical sequences included (default: 30); if
                                 the insert or either read is shorter, unmux
                                 looks for the adapter by its sequence
            maxMismatch=0.1      mismatch rate allowed between lined-up reads
                                 (default: 0.1); some pairs above it, up to
                                 0.3, still pass if enough adapter follows
            fpr=0.0001           how often other bases may pass as adapter by
                                 chance (default: 0.0001); higher cuts more
                                 reads, some of them wrongly, and 1 cuts
                                 without checking for an adapter
          
          The adapter search is from chelae:
          
            https://github.com/fulcrumgenomics/chelae

      --tag <SPEC>
          SAM tag binding or attributes (repeatable; accumulates).
          
          TAG=STREAM[+STREAM] concats record bases (join with '+'); TAG::ATTRS
          sets qual/sep/raw. A multi-stream tag joins sequences with sep
          (default: '-') and qualities with qual-sep (default: a space).
          Default qual tags pre-exist for: CB/CY CR/CY RX/QX BC/QT OX/BZ.
          
          A tag that two writers would set is an error. The writers are each
          binding, its qual tag (named or default), and --qc-tag; where a
          default qual tag clashes, set qual=none or qual=TAG. The exception
          is CB and CR, which may both default to CY: a record's CY holds
          the CR qualities where CR writes them (the SAM spec pairs them) and
          the CB qualities elsewhere. The tag RG is reserved for the read
          group, which unmux sets itself on SAM/BAM/CRAM output.
          
          A stream may list others after '|' to use, in order, when it is
          absent, and '|' binds tighter than '+'. A tag is written only when
          every stream in it, or one of its fallbacks, is present; otherwise the
          tag, its quality tag, and any input copies of them are left out.
          
          A tag built from an @grp::COLUMN or %sample::COLUMN stream, or a
          record's tag that falls back to one, has no quality tag, since
          qualities could not line up with its text: the default one is left out
          (a carried one is dropped). Setting qual=TAG is an error unless each
          part of the tag has a choice with bases. Such a stream cannot take ~,
          and raw does not change it.
          
            --tag RX=umi                     UMI tag (auto quality tag QX)
            --tag CB=bc1+bc2+bc3             join three barcode streams
            --tag xc=cell+bc2+bc3            join column text and barcodes
            --tag CB=cell|bc1+bc2            column text if present, else bc1
            --tag CB::sep=_                  join sequences with '_' not '-'
            --tag CB::qual=CY                name the paired quality tag
            --tag CB::qual=none              emit no quality tag
            --tag CB::qual-sep=%20           join qualities with a space
            --tag CR=bc --tag CR::raw=true   the observed (uncorrected) bases
            --tag BC=~bc                     reverse-complement the stream

      --rg-tag <K=V>...
          Shared @RG header fields for every output read group (repeatable).
          
          Outside an @RG split, an output's read groups are the ones unmux
          writes, one per sample or the pool's, and the input's @RG lines are
          not carried: set fields such as PL here.
          
            --rg-tag PL=ILLUMINA CN=Acme   sequencing platform and center
            --rg-tag PU=run1.lane1         platform unit

      --qc-tag [<TAG>]
          Per-record QC in a UTF-8 JSON tag value for how the record was routed.
          
          Bare --qc-tag uses tag ZS; --qc-tag=TAG names another 2-char tag which
          must start with X/Y/Z or contain a lowercase char. QC is available for
          assigned, unassigned, and removed records.
          
          If --trim-adapters cut a record, trim holds where the adapter starts
          in each read and where the template was cut, as file:position in the
          uncut read, counting from 0. An adapter position past the end of the
          read means that the read ended inside the other read's technical
          sequences.
          
            ...           no --qc-tag means no QC is written
            --qc-tag      JSON in tag ZS (the default)
            --qc-tag=ZQ   JSON in tag ZQ

      --sample <SPEC>
          Sample fan-out target SAMPLE[::SUB_SAMPLE]=SELECTOR (repeatable).
          
          SELECTOR is group::id-or-seq[,...] (comma is OR pool), a bare group
          (any of its tags), or several joined with '+' (AND across groups).
          SAMPLE → @RG SM and SUB_SAMPLE → @RG LB.
          
          A read goes to the first sample whose selector it satisfies. Two
          samples claiming one tag combination are an error, and selectors over
          different groups that one read can both satisfy, as s1=i7::a and
          s2=i5::b can, are warned about.
          
          Exclusive with --sample-sheet and --sample-from-group.
          
            --sample s1=bc::t01          route tag t01 to sample s1
            --sample s1=bc::t01,t02      OR pool: any listed tag
            --sample s1=i7::a+i5::b      AND: needs both indices
            --sample s1::lib9=bc::t01    sub_sample lib9 (→ @RG LB)
            --sample s1::%pool=bc::t01   sub_sample from pool ID

      --sample-sheet <FILE>
          Input sample sheet in TSV format (the table form of --sample).
          
          A required sample column (→ @RG SM), an optional sub_sample column
          (→ @RG LB), and one column per group, in any order. A group cell holds
          a tag ID or sequence; sample/sub_sample cells are plain labels. Rows
          sharing a sample are OR'd into one pool; group columns filled in the
          same row are AND'd (a match is needed in each). Below, s1 needs i7 a
          AND i5 b; s2 pools (i7 c AND i5 d) OR (i7 e AND i5 f).
          
          A read goes to the first row it satisfies. Rows of two samples that
          one read can both satisfy, as rows filling different group columns
          can, are warned about.
          
          Every other column must be a group or be read by a %sample::COLUMN
          extract; skip extra metadata columns with --sample-sheet-ignore.
          Exclusive with --sample and --sample-from-group.
          
            --sample-sheet samples.tsv
          
          Example:
          
            sample  sub_sample  i7  i5
            s1      lib9        a   b
            s2                  c   d
            s2                  e   f

      --sample-sheet-ignore <COLUMN>
          A --sample-sheet column to skip unread (repeatable).
          
          For per-sample metadata unmux does not use. The ignored column's cells
          may hold any value. It must be in the sheet's header and may not be
          sample, sub_sample, or a declared group. Requires --sample-sheet.
          
            --sample-sheet-ignore assay   skip the assay column
            --sample-sheet-ignore notes   repeat the flag to skip more

      --sample-from-group <GROUP>
          Make every tag in GROUP its own sample, 1-to-1 (a shortcut).
          
          The "just split by barcode" mode: each tag in GROUP becomes a sample
          with no --sample lines and no sheet to maintain. Each sample's ID
          (@RG SM, and thus %sample in --out) is the tag's ID: the id
          column when the tag file names it, else the sequence itself for an
          inline tag written without id=. An optional sub_sample column in the
          group's tag file sets @RG LB. Records whose GROUP tag matches
          nothing are unassigned, as with --sample.
          
          Exclusive with --sample and --sample-sheet.
          
            --sample-from-group bc   one sample per tag in group bc
            --sample-from-group rg   one sample per tag; rg may be an @RG group
          
          With --out %sample.bam the files are named by that tag ID:
          
            named tags (id column)    s01.bam, s02.bam, ...
            inline tags with no id=   ACGT.bam, TGCA.bam, ...

      --unassigned <PATTERN>
          Output path pattern for records matching no sample.
          
          The only placeholders are %pool and %source (input file index);
          %source fans these to one file per input record. Without this flag,
          unassigned records are dropped. Unmux warns when unassigned fraction
          reaches ≥20% of the pool. Given the --out pattern itself, these
          records share the --out file, whose SAM/BAM/CRAM header then also
          declares the pool read group; a run where a sample there has the
          pool's read group ID is refused.
          
            --unassigned unmatched.%source.fq.gz   one file per input file
            --unassigned unmatched.fa              all segments in one FASTA

      --remove <SEL[=PATH_PATTERN]>
          Records to remove via SEL[=PATH_PATTERN] (repeatable).
          
          A record matching SEL (a group or group::id) is removed and tallied as
          removed (distinct from --unassigned), even when another group fails a
          find bound such as minFindsPerGroup, but not when the SEL group fails
          its own, unless as a mode=nearest tie. A read that mode=nearest
          leaves unsettled matches a bare group on any match within dist, and
          group::id when id is a contender, its best match costing less than
          the group's best plus delta, as a tied tag's does; a rule on a tag
          that another tag beats outright does not fire. With =PATH_PATTERN
          the removed records are written to the output path otherwise they are
          simply ignored. SEL is required. The only placeholders allowed in
          PATH_PATTERN are %pool and %source (input file index). Given the
          --out pattern itself, removed records share the --out file, with
          the read group rules of --unassigned.
          
            --remove phiX                      drop records matching phiX group
            --remove bc::t99                   drop one specific tag's records
            --remove phiX=phiX.%source.fq.gz   ...and write them out

      --metrics-per-sample <PATTERN>
          Per-sample metrics TSV with one data row per fan-out target.
          
          Only %pool is a valid path placeholder.
          
            --metrics-per-sample %pool.unmux.per_sample.tsv

      --metrics-per-tag <PATTERN>
          Per-tag metrics TSV with one data row per tag of each group.
          
          Counts each read once per group, for the tag that the group matched,
          by the bases substituted, inserted, or deleted. A read pair is one
          read. A tag with no reads has a row of zeros.
          
          A read still counts if another group failed or a --remove rule
          removed it. It does not count in a group that failed its own find
          constraints or tied between two tags, or whose next or prev group
          did not match. Bases cut off under partial5 or partial3 are not
          edits.
          
          The id of an inline tag without one is its sequence. An @RG group
          has no sequences to match, so it has no rows.
          
          Only %pool is a valid path placeholder.
          
            --metrics-per-tag %pool.unmux.per_tag.tsv

      --metrics-summary <PATTERN>
          Pool-level summary metrics TSV.
          
          Only %pool is a valid path placeholder.
          
            --metrics-summary %pool.unmux.summary.tsv

      --metrics-unassigned <PATTERN>
          Unassigned-reason metrics TSV with one row per reason seen.
          
          A record's reason is the first it meets, in this order: the first
          group to fail, on a find bound such as min_finds_per_group, on a
          nearest_tie, or, for a match= group, on a short stream it joins
          (short_stream); then no_sample; then an absent --template stream
          (missing_stream); then a --template or --tag stream the record
          is too short for (short_stream); then a template shorter than
          minLength after --trim-adapters (short_template). The group or
          stream column tells which. A --remove rule that fires removes the
          record instead.
          
          Only %pool is a valid path placeholder.
          
            --metrics-unassigned %pool.unmux.unassigned.tsv

      --require-samples-explain-all-tags
          Fail fast unless every tag of every group named by a --sample and
          --sample-sheet selector is claimed by some sample (no tag in
          a sampled group left unclaimed). Off by default; applies only when
          samples are declared.

      --per-record
          Disable auto pair-detection. Treat each record as single-end, even
          when one input looks interleaved (mate-name pairing) or holds paired
          SAM/BAM/CRAM records (flag 0x1). Both are otherwise auto-detected,
          and SAM/BAM/CRAM mates must be adjacent and are ordered by their flags
          (except in an aligned read-group split, which keeps records whole).
          With several inputs, where a read takes one record from each, an input
          holding both mates of a pair is refused, as they would be split.
          
          A SAM/BAM/CRAM header then claims no grouping by read name: its @HD
          line is SO:unsorted with no GO:query, as mates read apart need not
          be adjacent.

      --reference <FASTA>
          Indexed FASTA (with a .fai) to read a reference-compressed CRAM.
          
          Records decode as samtools decodes them, including the MD and NM
          tags the CRAM left out for the reference to restore.
          Before any output is written, every CRAM @SQ contig must be in the
          FASTA (matched by SN) with the same LN and, where @SQ has
          one, the same M5. Other @SQ fields such as UR are not used.
          SAM/BAM/FASTX inputs ignore it, and a run with no CRAM input warns
          that it is unused.
          
            --reference ref.fa   decode CRAM input against ref.fa

      --skip-reference-check
          Skip the --reference check against the @SQ lines of CRAM input.
          
          For a CRAM input whose header lists contigs that the FASTA lacks and
          no record uses. A record on a missing contig still fails as it is
          decoded.

      --compression <LEVEL>
          Compression level 0-9 for BGZF (BAM) and gzip (FASTX.gz).
          CRAM uses its own codecs and ignores this.
          
          [default: 5]

      --threads <THREADS>
          Worker thread count.
          
          More threads speed up large inputs; 1 runs fully serially.
          
          [default: 8]

  -h, --help
          Print help (see a summary with '-h')

  -V, --version
          Print version

MIT License 2026 · Clint Valentine
```

<!-- help:end -->

</details>

# How It Works

<img src=".github/img/overview.svg" width="100%" alt="One SPLiT-seq command listed line by line beside what each step does to one read pair: find its barcodes, extract them, build its record, route it to a sample, and write it.">

Flags repeat, and one flag can set several attributes: `--group "bc::loc=0:0:8,dist=1"`.

# Quick Start

Sort three reads by the 8 bp barcode at their start, allowing one substitution:

```console
❯ cat reads.fq
@r1
ACGTACGTTTTTGGGGCCCC
+
IIIIIIIIIIIIIIIIIIII
@r2
TGCAAGCAAAAACCCCGGGG
+
IIII#IIIIIIIIIIIIIII
@r3
GGGGGGGGTTTTACGTACGT
+
IIIIIIIIIIIIIIIIIIII
```

```bash
unmux reads.fq \
  --group "bc={s1=ACGTACGT,s2=TGCATGCA}" \
  --group "bc::loc=0:0:8,dist=1" \
  --extract "barcode=@bc" \
  --extract "insert=0:8:end" \
  --template insert \
  --tag "BC=barcode" \
  --sample-from-group bc \
  --out "%sample.sam" \
  --unassigned unassigned.sam
```

```console
❯ grep -v '^@' s1.sam s2.sam | cut -f 1,10,12-
s1.sam:r1	TTTTGGGGCCCC	BC:Z:ACGTACGT	QT:Z:IIIIIIII	RG:Z:s1
s2.sam:r2	AAAACCCCGGGG	BC:Z:TGCATGCA	QT:Z:IIII#III	RG:Z:s2
```

```console
❯ grep -v '^@' unassigned.sam | cut -f 1,10,12-
r3	GGGGGGGGTTTTACGTACGT	RG:Z:reads
```

- Each record keeps the read's insert, with its barcode in `BC` and qualities as read in `QT`.
- Read r2 had a miscalled base and was corrected to s2; r3 matched neither barcode.

# Examples

## 10x Genomics Chromium Single Cell 3′

Correct 10x cell barcodes to the 737,280-barcode v2 keeplist and tag each read's UMI.

<img src=".github/img/10x-read-structure.svg" width="100%" alt="A 10x Chromium v2 read pair drawn base by base against a cycle axis, and the record unmux writes from it, with a miscalled barcode base corrected in CB, the barcode as read in CR, and the UMI in UR and UB.">

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --group "cb=cells.tsv" \
  --group "cb::loc=0:0:16,dist=1" \
  --extract "cell=@cb" \
  --extract "barcode=0:0:16" \
  --extract "umi=0:16:26" \
  --extract "cdna=1:0:end" \
  --template cdna \
  --tag "CB=cell" \
  --tag "CR=barcode" \
  --tag "UR=umi" --tag "UR::qual=UY" \
  --tag "UB=umi" \
  --out sampleA.unmapped.bam
```

The first rows of `cells.tsv`:

```tsv
id	seq
1	AAACCTGAGAAACCAT
2	AAACCTGAGAAACCGC
…
```

```bash
samtools view -h sampleA.unmapped.bam \
  | grep -e '^@' -e 'A00111:245:HGKNTDMXX:1:1101:19461:23296' \
  | squint --tags
```

<img src=".github/img/squint-10x.svg" width="100%" alt="squint's card for a 10x read: its 90 cDNA bases with a quality strip, then the corrected barcode in CB, the barcode as read in CR over a quality strip that marks the miscalled base, and the UMI in UR and UB.">

This read's barcode had one miscalled base, T, corrected to C in `CB`; `CR` keeps it as read.

## Adapter Trimming

When an insert is shorter than the read, the read continues into the adapter. Cut it off with `--trim-adapters`:

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --trim-adapters \
  --out sampleA.unmapped.bam
```

- This detects the adapter kits from the first pairs, and warns if it leaves out a rare one.
- To choose the kits yourself, use `--trim-adapters kit=truseq+nextera`.
- Where a pair lines up, adapters from other known kits are still cut.
- For single-end reads, set the kit, as in `--trim-adapters kit=truseq`.
- Every pair is kept, even if nothing is left of its insert.
- To send pairs with a short insert to `--unassigned`, use `--trim-adapters kit=auto,minLength=20`.
- Trimming uses [chelae](https://github.com/fulcrumgenomics/chelae).

If the reads start with UMIs, give each read a `--template` to cut off the other read's UMI too:

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --extract "umi1=0:0:10" --extract "umi2=1:0:10" \
  --extract "r1=0:11:end" --extract "r2=1:11:end" \
  --template r1 r2 \
  --tag "RX=umi1+umi2" \
  --trim-adapters \
  --out sampleA.unmapped.bam
```

## CITE-seq

Find each antibody barcode in R2, correct it, and tag the record with the antibody's name.

<img src=".github/img/cite-seq.svg" width="100%" alt="A CITE-seq read pair with the cell barcode and UMI on R1 and the antibody barcode on R2, and the record that holds the antibody's id.">

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --group "ab=antibodies.tsv" \
  --group "ab::loc=1:10:25,dist=1,minFindsPerGroup=1" \
  --extract "cell=0:0:16" \
  --extract "umi=0:16:end" \
  --extract "barcode=@ab" \
  --extract "antibody=@ab::id" \
  --extract "r2=1:0:end" \
  --template r2 \
  --tag "CR=cell" \
  --tag "UR=umi" --tag "UR::qual=UY" \
  --tag "fb=barcode" \
  --tag "fx=antibody" \
  --out sampleA.unmapped.bam
```

The first rows of `antibodies.tsv`:

```tsv
id	seq
CD3	CTCATTGTAACTCCT
CD4	TGTTCCCGCTCAACT
…
```

```bash
samtools view -h sampleA.unmapped.bam \
  | grep -e '^@' -e 'A00519:1254:HLVWHDSX3:4:1101:31846:4351' \
  | squint --tags
```

<img src=".github/img/squint-cite-seq.svg" width="100%" alt="squint's card for CITE-seq read A00519:1254:HLVWHDSX3:4:1101:31846:4351, the read the diagram draws: its 90 bases with a quality strip, then the cell barcode as read in CR, the corrected antibody barcode in fb, the UMI in UR, and the antibody CD8 in fx.">

- The stream `@ab::id` writes the matched antibody's `id` to `fx` as text.
- The tag `fb` holds the corrected antibody barcode.

## Duplex Sequencing UMIs

Move the UMI at the start of each read into one `RX` tag, R1's first, and trim it off.

<img src=".github/img/duplex-umis.svg" width="100%" alt="A duplex read pair, each read with a 10 bp UMI and a spacer base, joined into one RX tag with the reads trimmed.">

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --extract "umi1=0:0:10" --extract "umi2=1:0:10" \
  --extract "r1=0:11:end" --extract "r2=1:11:end" \
  --template r1 r2 \
  --tag "RX=umi1+umi2" \
  --out sampleA.unmapped.bam
```

```bash
squint --tags -n 1 sampleA.unmapped.bam
```

<img src=".github/img/squint-duplex.svg" width="100%" alt="squint's card for read pair SRR6109255.184: both reads with their quality strips, each with the joined UMIs CGCCATACAA-TAATGCTCCC in RX and their qualities in QX.">

If an insert can be shorter than the read, [trim the adapters](#adapter-trimming) too.

For a fixed UMI list, correct each UMI and keep the bases as read in `OX`:

<img src=".github/img/duplex-umis-fixed.svg" width="100%" alt="A duplex read pair whose UMIs are each corrected to a fixed list, with the corrected UMIs in RX and the UMIs as read in OX.">

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --group "umi1=umis.tsv" --group "umi1::loc=0:0:8,dist=1" \
  --group "umi2=umis.tsv" --group "umi2::loc=1:0:8,dist=1" \
  --extract "fixed1=@umi1" --extract "fixed2=@umi2" \
  --extract "r1=0:8:end" --extract "r2=1:8:end" \
  --template r1 r2 \
  --tag "RX=fixed1+fixed2" --tag "RX::qual=none" \
  --tag "OX=fixed1+fixed2" --tag "OX::raw=true" \
  --out sampleA.unmapped.bam
```

The first rows of `umis.tsv`:

```tsv
id	seq
1	GAGACGAT
2	TTCCAAGG
…
```

```bash
samtools view -h sampleA.unmapped.bam \
  | grep -e '^@' -e '^SRR6109255\.1031[[:space:]]' \
  | squint --tags
```

<img src=".github/img/squint-duplex-fixed.svg" width="100%" alt="squint's card for read pair SRR6109255.1031: both reads, each with the corrected UMIs in RX and the UMIs as read in OX, with their qualities in BZ.">

- The attribute `RX::qual=none` leaves the corrected `RX` without qualities.
- The attribute `OX::raw=true` writes the same UMIs as read, before correction.
- A pair whose UMIs are not both on the list gets neither `RX` nor `OX`.
- Add `--metrics-per-tag` to count how often each UMI on the list was read, exactly and with edits.

In some kits, a T follows each UMI except for those that already end in T, so the insert starts at one of two positions. Put an `N` in the list where that T goes, and start each insert where its match ends:

<img src=".github/img/duplex-umis-trimmed.svg" width="100%" alt="A duplex read pair with a short insert. Each read runs through the insert into the other read's UMI and the adapter, and --trim-adapters cuts both off.">

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --group "umi1=umis.tsv" --group "umi1::loc=0:0:9,anchor=5p,dist=1" \
  --group "umi2=umis.tsv" --group "umi2::loc=1:0:9,anchor=5p,dist=1" \
  --extract "fixed1=@umi1::id" --extract "fixed2=@umi2::id" \
  --extract "seen1=0:0:8" --extract "seen2=1:0:8" \
  --extract "r1=@umi1+0:end" --extract "r2=@umi2+0:end" \
  --template r1 r2 \
  --tag "RX=fixed1+fixed2" --tag "RX::qual=none" \
  --tag "OX=seen1+seen2" \
  --trim-adapters \
  --out sampleA.unmapped.bam
```

The first rows of `umis.tsv`:

```tsv
id	seq
GAGACGAT	GAGACGAT
TTCCAAGG	TTCCAAGGN
…
```

- An `N` matches any base, so an error in that T doesn't count toward `dist`.
- The stream `@umi1+0:end` starts right after the match, whether it's 8 or 9 bases long.
- The stream `@umi1::id` is the UMI's `id` in the list, which leaves out the `N`.
- A pair with a UMI that isn't on the list has no insert to write, so it goes to `--unassigned`.
- Only [`--trim-adapters`](#adapter-trimming) cuts off what comes after the insert.

## Explaining Assignments

Add `--qc-tag` to record in a `ZS` tag how each read was routed.

<img src=".github/img/qc-tag.svg" width="100%" alt="A read's two index reads against the tags they matched, one with a miscalled base, and the ZS fields that describe the match.">

```bash
unmux R1.fastq.gz R2.fastq.gz I1.fastq.gz I2.fastq.gz \
  --pool lane1 \
  --group "i7=i7.tsv" --group "i7::loc=2:0:8,dist=1" \
  --group "i5=i5.tsv" --group "i5::loc=3:0:8,dist=1" \
  --group "phix=phix.tsv" --group "phix::loc=0:0:end,dist=1,bothStrands=true" \
  --extract "r1=0:0:end" --extract "r2=1:0:end" \
  --template r1 r2 \
  --sample-sheet samples.tsv \
  --out "fastq/%sample.R%ordinal.fastq.gz" \
  --remove "phix=removed/PhiX.%source.fastq.gz" \
  --unassigned "fastq/Undetermined.%source.fastq.gz" \
  --qc-tag
```

The first rows of `i7.tsv`:

```tsv
id	seq
N701	ATTCCGCT
N702	GCATGATC
…
```

The file `i5.tsv`:

```tsv
id	seq
N504	AGAGTAGA
```

The first rows of `phix.tsv`:

```tsv
id	seq
phix_1	GAGTTTTATCGCTTCCATGACGCA
phix_13	TTCCATGACGCAGAAGTTAACACT
…
```

The first rows of `samples.tsv`:

```tsv
i7	i5	sample
N701	N504	N701_N504
N702	N504	N702_N504
…
```

```console
❯ gzip -dc fastq/N702_N504.R1.fastq.gz | grep -m 1 '^@M03958:36:000000000-B85D5:1:1101:18659:2306 ' | sed 's/.*ZS:Z://' | jq .
```

```json
{
  "v": 1,
  "outcome": "assigned",
  "sample": "N702_N504",
  "sub_sample": null,
  "groups": [
    {
      "g": "i7",
      "tag": "GCATGATC",
      "loc": "2:0:8",
      "obs": "GCATGATC",
      "sub": 0,
      "ind": 0
    },
    {
      "g": "i5",
      "tag": "AGAGTAGA",
      "loc": "3:0:8",
      "obs": "AGAATAGA",
      "sub": 1,
      "ind": 0
    }
  ]
}
```

- This read was assigned with one substitution in its i5 index and none in its i7.
- An unassigned read gives its `reason`, and a removed read the rule that took it.

## FASTQ to Unmapped BAM

Store read pairs as one unmapped BAM, with a read group on every record.

<img src=".github/img/fastq-to-ubam.svg" width="100%" alt="A read pair and the two unmapped BAM records it becomes, flagged 77 and 141, each with the read group sampleA.">

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --rg-tag PL=ILLUMINA \
  --out sampleA.unmapped.bam
```

```console
❯ samtools view -H sampleA.unmapped.bam | grep -v '^@PG'
@HD	VN:1.6	SO:unsorted	GO:query
@RG	ID:sampleA	SM:sampleA	LB:sampleA	PL:ILLUMINA
```

```bash
squint --tags -n 1 sampleA.unmapped.bam
```

<img src=".github/img/squint-fastq-to-ubam.svg" width="100%" alt="squint's card for read pair SRR390728.1: R1 and R2, each 36 bases over a cycle axis with a quality strip and the read group.">

The read group takes its name from the input names; set it with `--pool`.

## Illumina Dual-Index Demultiplexing

Split an Illumina run into per-sample BAMs by its two index reads and a sample sheet.

<img src=".github/img/illumina-dual-index.svg" width="100%" alt="An Illumina read pair with its i7 and i5 index reads, the sample the two indexes pick from the sheet, and the UMI after the i5 index written to RX.">

```bash
unmux Undetermined_S0_L001_R1_001.fastq.gz Undetermined_S0_L001_R2_001.fastq.gz \
  Undetermined_S0_L001_I1_001.fastq.gz Undetermined_S0_L001_I2_001.fastq.gz \
  --pool fig2b \
  --group "i7=i7.tsv" --group "i7::loc=2:0:8,dist=1" \
  --group "i5=i5.tsv" --group "i5::loc=3:0:8,dist=1" \
  --extract "r1=0:0:end" --extract "r2=1:0:end" --extract "umi=3:8:end" \
  --template r1 r2 \
  --tag "RX=umi" \
  --sample-sheet samples.tsv \
  --rg-tag PL=ILLUMINA \
  --out "bam/%sample.unmapped.bam" \
  --metrics-per-sample metrics.per_sample.tsv
```

The first rows of `i7.tsv`:

```tsv
id	seq
N701	ATTCCGCT
N702	GCATGATC
…
```

The file `i5.tsv`:

```tsv
id	seq
N504	AGAGTAGA
```

The first rows of `samples.tsv`:

```tsv
i7	i5	sample
N701	N504	N701_N504
N702	N504	N702_N504
…
```

```bash
samtools view -h bam/N712_N504.unmapped.bam \
  | grep -e '^@' -e 'M03958:36:000000000-B85D5:1:1101:19875:5628' \
  | squint --tags
```

<img src=".github/img/squint-illumina.svg" width="100%" alt="squint's card for read pair M03958:36:000000000-B85D5:1:1101:19875:5628: R1 and R2, each 300 bases with a quality strip, both with the UMI AATAATAAAT in RX and the read group N712_N504.">

- Each index group searches its own index read, allowing one substitution.
- A read goes to the sheet row that holds both of its indexes; its UMI goes to `RX`.
- A `sub_sample` column adds a level, written with `--out "%sample.%sub_sample.bam"`.
- Add `--metrics-summary` and `--metrics-unassigned` for pool totals and unassigned reasons.

## inDrop Variable-Length Barcodes

Parse inDrop reads, whose second barcode and UMI shift with an 8 to 11 bp first barcode.

<img src=".github/img/indrop.svg" width="100%" alt="Two inDrop barcode reads with 11 and 8 bp first barcodes, so the linker, second barcode, and UMI of the second start 3 cycles earlier, and the CB and RX tags unmux writes from each.">

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --group "bc1=gel_barcode1.tsv" \
  --group "bc1::loc=0:0:11,anchor=5p,dist=1,next=w1:0-22,minFindsPerGroup=1" \
  --group "w1={GAGTGATTGCTTGTGACGCCTT}" \
  --group "w1::dist=2,next=bc2:0-8,minFindsPerGroup=1" \
  --group "bc2=gel_barcode2.tsv" \
  --group "bc2::dist=1,minFindsPerGroup=1" \
  --extract "bc1=@bc1" \
  --extract "bc2=@bc2" \
  --extract "umi=@bc2+0:6" \
  --extract "cdna=1:0:end" \
  --template cdna \
  --tag "CB=bc1+bc2" \
  --tag "RX=umi" \
  --out sampleA.unmapped.bam
```

The first rows of `gel_barcode1.tsv`:

```tsv
id	seq
bc1-001	GTTTGTTT
bc1-002	ACCGTGTTT
…
```

The first rows of `gel_barcode2.tsv`:

```tsv
id	seq
bc2-001	GTTTGTTT
bc2-002	CCGTGTTT
…
```

```bash
samtools view -h sampleA.unmapped.bam \
  | grep -E -e '^@' -e '^SRR1784313\.(1|67)[[:space:]]' \
  | squint --tags
```

<img src=".github/img/squint-indrop.svg" width="100%" alt="squint's cards for inDrop reads 1 and 67: each read's cDNA with a quality strip, then CB joining both barcodes with their qualities, the read group, and the 6 bp UMI in RX.">

- The `bc1` list holds tags of 8 to 11 bp, and `anchor=5p` starts each at base 0.
- Each `next=` link searches the next group just past a match, in a window as wide as its tag.
- The UMI is the 6 bp just past `bc2`, taken by `@bc2+0:6` wherever that falls.
- The tag files hold the inDrops gel barcode lists, reverse-complemented to read as R1 does.

## Oxford Nanopore Native Barcoding

Demultiplex ONT reads by the native barcode at each end, and trim both barcodes off.

<img src=".github/img/ont-native-barcoding.svg" width="100%" alt="A Nanopore read with its native barcode near the start and its reverse complement near the end, and the insert between them that becomes the record.">

```bash
unmux reads.fastq.gz \
  --group "front=native_barcodes.tsv" \
  --group "front::loc=0:0:150,dist=14:14:14" \
  --group "rear=native_barcodes.tsv" \
  --group "rear::loc=0:-150:end,dist=14:14:14,bothStrands=true" \
  --extract "insert=@front..@rear" \
  --template insert \
  --sample-sheet barcode_pairs.tsv \
  --out "demux/%sample.fastq.gz" \
  --unassigned demux/unclassified.fastq.gz
```

The first rows of `native_barcodes.tsv`:

```tsv
id	seq
NB01	ATTGCTAAGGTTAACACAAAGACACCGACAACTTTCTTCAGCACCT
NB02	ATTGCTAAGGTTAAACAGACGACTACAAACGGAATCGACAGCACCT
…
```

The first rows of `barcode_pairs.tsv`:

```tsv
sample	front	rear
NB01	NB01	NB01
NB02	NB02	NB02
…
```

```bash
samtools import -0 demux/NB14.fastq.gz \
  | grep -e '^@' -e '^SRR14560523\.12[[:space:]]' \
  | squint --tags
```

<img src=".github/img/squint-nanopore.svg" width="100%" alt="squint's card for read SRR14560523.12 after demultiplexing: the 379 bases between its two barcodes, with a quality strip.">

- The front and rear groups search the first and last 150 bases, allowing 14 edits.
- The sheet asks for one barcode at both ends; `@front..@rear` keeps the bases between.

## RAD-seq Inline Barcodes

Demultiplex RAD-seq reads by the 5 bp barcode at their start, as fqtk does with `5B+T`.

<img src=".github/img/radseq-inline-barcodes.svg" width="100%" alt="A RAD-seq read with its 5 bp barcode, the PstI remnant checked after it, and the insert the record keeps.">

```bash
unmux pool.fastq.gz \
  --pool D0BTPACXX.8 \
  --group "bc=barcodes.tsv" --group "bc::loc=0:0:5,dist=1" \
  --group "site={PstI=TGCAG}" --group "site::loc=0:5:10,minFindsPerGroup=1" \
  --extract "barcode=0:0:5" --extract "insert=0:5:end" \
  --template insert \
  --tag "BC=barcode" \
  --sample-from-group bc \
  --rg-tag PL=ILLUMINA \
  --out "bam/%sample.unmapped.bam"
```

The first rows of `barcodes.tsv`:

```tsv
id	seq
CR01	AAAAA
CR02	AACCC
…
```

```bash
squint --tags -n 1 bam/CR01.unmapped.bam
```

<img src=".github/img/squint-radseq.svg" width="100%" alt="squint's card for read DRR021959.1: its 96 bases, starting with the PstI remnant TGCAG, then the barcode as read in BC with its qualities and the read group CR01.">

- The site group requires the PstI remnant `TGCAG` after the barcode; the insert keeps it.
- This read's barcode AAGAA is one substitution from CR01's AAAAA; `BC` keeps it as read.

## Read Group Splits

Write each read group of an aligned SAM or BAM to its own file, keeping every alignment.

<img src=".github/img/read-group-split.svg" width="100%" alt="Aligned records fanning out by their read group into one BAM per read group, with records of no known read group in unknown.bam.">

```bash
unmux sampleA.sam \
  --group "rg=@RG" \
  --sample-from-group rg \
  --out "by_rg/%sample.bam" \
  --unassigned by_rg/unknown.bam
```

```console
❯ samtools view -H by_rg/grp1.bam | grep -v -e '^@CO' -e '^@PG'
@HD	VN:1.4	SO:coordinate
@SQ	SN:ref1	LN:56	M5:08c04d512d4797d9ba2a156c1daba468
@SQ	SN:ref2	LN:60	M5:7c35feac7036c1cdef3bee0cc4b21437
@SQ	SN:ref3_unused	LN:70	M5:5fdd18c2c6ecac4838996d029bf395b5
@RG	ID:grp1	DS:Group 1	LB:Library 1	SM:Sample
```

- Each file keeps the input's header and records, with only its own `@RG` line.
- Records with no read group, or one the header lacks, go to `unknown.bam`.
- With `--group "rg=@RG::SM"` the files are per sample instead.

## SPLiT-seq Combinatorial Barcodes

Correct SPLiT-seq's three cell barcodes on R2, join them in `CB`, and tag each read's UMI.

<img src=".github/img/splitseq-read-structure.svg" width="100%" alt="A SPLiT-seq read pair drawn base by base against a cycle axis, and the record unmux writes from it, with two miscalled barcode bases corrected in CB and the UMI in RX.">

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --group "round1=round1.tags.txt" \
  --group "round1::loc=1:78:86" \
  --group "round1::dist=1" \
  --group "round1::minFindsPerGroup=1" \
  --group "round2=round2_3.tags.txt" \
  --group "round2::loc=1:48:56" \
  --group "round2::dist=1" \
  --group "round2::minFindsPerGroup=1" \
  --group "round3=round2_3.tags.txt" \
  --group "round3::loc=1:10:18" \
  --group "round3::dist=1" \
  --group "round3::minFindsPerGroup=1" \
  --extract "cdna=0:0:end" \
  --extract "umi=1:0:10" \
  --extract "bc1=@round1" \
  --extract "bc2=@round2" \
  --extract "bc3=@round3" \
  --template "cdna" \
  --tag "CB=bc1+bc2+bc3" \
  --tag "CB::qual=CY" \
  --tag "CB::sep=-" \
  --tag "CB::qual-sep=%20" \
  --tag "RX=umi" \
  --tag "RX::qual=QX" \
  --out sampleA.unmapped.bam
```

The first rows of `round1.tags.txt`:

```tsv
id	seq
bc0	ACTCGTAA
bc1	AAACGATA
…
```

The first rows of `round2_3.tags.txt`:

```tsv
id	seq
bc1	AACGTGAT
bc2	AAACATCG
…
```

```bash
samtools view -h sampleA.unmapped.bam \
  | grep -e '^@' -e '^SRR13948565\.1001581[[:space:]]' \
  | squint --tags
```

<img src=".github/img/squint-splitseq.svg" width="100%" alt="squint's card for SPLiT-seq read SRR13948565.1001581, the read the diagram draws: its 74 cDNA bases over a cycle axis with a quality strip, then the corrected cell barcode in CB with its qualities, the read group, and the UMI in RX.">

- A read that misses a round fails `minFindsPerGroup=1` and is dropped.
- The barcodes in `CB` are joined with `-`, and their qualities in `CY` with a space (`%20`).

# Development and Testing

See the [contributing guide](./CONTRIBUTING.md) for more information.
