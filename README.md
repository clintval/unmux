![Banner for unmux](https://raw.githubusercontent.com/clintval/unmux/main/.github/img/unmux_banner.svg)

---

[![Install with bioconda](https://img.shields.io/badge/Install%20with-bioconda-brightgreen.svg)](http://bioconda.github.io/recipes/unmux/README.html)
[![Anaconda Version](https://anaconda.org/bioconda/unmux/badges/version.svg)](http://bioconda.github.io/recipes/unmux/README.html)
[![Build Status](https://github.com/clintval/unmux/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/clintval/unmux/actions/workflows/ci.yml?query=branch%3Amain)
[![Coverage Status](https://coveralls.io/repos/github/clintval/unmux/badge.svg?branch=main)](https://coveralls.io/github/clintval/unmux?branch=main)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Language](https://img.shields.io/badge/language-rust-dea588.svg)](https://www.rust-lang.org/)

Flexible record parsing and demultiplexing to FASTX/SAM/BAM/CRAM.

## Introduction

The tool `unmux` finds barcodes, UMIs and adapters in reads, allowing for sequencing errors.

It writes them to SAM tags and splits reads into per-sample files, all in one pass.

Install with mamba, conda, or run directly with pixi:

```console
❯ pixi exec -c conda-forge -c bioconda unmux --help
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
          as T. A matched @grp span is error-corrected by default. Each tag in a
          set needs its own ID; pool several tags into one sample with
          --sample NAME=GROUP::ID1,ID2.
          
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
          
          A required sample column (→ @RG SM), an optional sub_sample
          column (→ @RG LB), then one column per group. A group cell holds a
          tag ID or sequence; sample/sub_sample cells are plain labels. Rows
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

      --metrics-summary <PATTERN>
          Pool-level summary metrics TSV.
          
          Only %pool is a valid path placeholder.
          
            --metrics-summary %pool.unmux.summary.tsv

      --metrics-unassigned <PATTERN>
          Unassigned-reason metrics TSV with one row per reason seen.
          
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

## How It Works

<img src=".github/img/overview.svg" width="100%" alt="One SPLiT-seq command listed line by line beside what each step does to one read pair: find its barcodes, extract them, build its record, route it to a sample and write it.">

Flags repeat, and one flag can set several attributes: `--group "bc::loc=0:0:8,dist=1"`.

## Basic Usage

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
❯ grep -v '^@' s1.sam s2.sam unassigned.sam | cut -f 1,10,12-
s1.sam:r1	TTTTGGGGCCCC	BC:Z:ACGTACGT	QT:Z:IIIIIIII	RG:Z:s1
s2.sam:r2	AAAACCCCGGGG	BC:Z:TGCATGCA	QT:Z:IIII#III	RG:Z:s2
unassigned.sam:r3	GGGGGGGGTTTTACGTACGT	RG:Z:reads
```

- Each record keeps the read's insert, with its barcode in `BC` and qualities as read in `QT`.
- Read r2 had a miscalled base and was corrected to s2; r3 matched neither barcode.

## Quick Start

Process a SPLiT-seq run, with cDNA on R1 and a UMI and three cell barcodes on R2:

<img src=".github/img/splitseq-read-structure.svg" width="100%" alt="A SPLiT-seq read pair drawn base by base against a cycle axis, and the record unmux writes from it, with two miscalled barcode bases corrected in CB and the UMI in RX.">

```bash
unmux "splitseq_R1.fastq.gz" "splitseq_R2.fastq.gz" \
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
  --out "splitseq.unmapped.bam"
```

```console
❯ samtools view splitseq.unmapped.bam | head -n 1 | verticalize -n
>>> 1
$1	SRR13948565.1000001
$2	4
$3	*
$4	0
$5	0
$6	*
$7	*
$8	0
$9	0
$10	GGAGGTGGAGCACGAGCGTACGCGTTAGGACCCGAAAGATGGTGAACTATGCCTGGGCAGGGCGAAGCCAGAGG
$11	AAAAAAEEEEEEEA/EEEEEEEEAEEEEEAEEEEEEEEEEEEEEEAEEEEE/EEEEAEEEEEA6E<EEAA//66
$12	CB:Z:CGTGGTTG-ATCATTCC-CTGGCATA
$13	CY:Z:EEEEEEEA EEAEEEA< EEEEEEEE
$14	RX:Z:TAATATCTTA
$15	QX:Z:66AAAEEEEE
$16	RG:Z:splitseq
<<< 1
```

A read that misses a round fails `minFindsPerGroup=1` and is dropped.

## Examples

### FASTQ to Unmapped BAM

Store read pairs as one unmapped BAM, with a read group on every record.

<img src=".github/img/fastq-to-ubam.svg" width="100%" alt="A read pair of SRR390728 and the two unmapped BAM records it becomes, flagged 77 and 141, each with its read group.">

<details>
<summary>Command and output</summary>

```bash
unmux SRR390728_1.fastq.gz SRR390728_2.fastq.gz \
  --rg-tag PL=ILLUMINA \
  --out SRR390728.unmapped.bam
```

```console
❯ samtools view -H --no-PG SRR390728.unmapped.bam | grep -v '^@PG'
@HD	VN:1.6	SO:unsorted	GO:query
@RG	ID:SRR390728	SM:SRR390728	LB:SRR390728	PL:ILLUMINA
❯ samtools view SRR390728.unmapped.bam | head -n 1 | verticalize -n
>>> 1
$1	SRR390728.1
$2	77
$3	*
$4	0
$5	0
$6	*
$7	*
$8	0
$9	0
$10	CATTCTTCACGTAGTTCTCGAGCCTTGGTTTTCAGC
$11	;;;;;;;;;;;;;;;;;;;;;;;;;;;9;;665142
$12	RG:Z:SRR390728
<<< 1
```

The read group takes its name from the input names; set it with `--pool`.

</details>

### Read Group Splits

Write each read group of an aligned SAM or BAM to its own file, keeping every alignment.

<img src=".github/img/read-group-split.svg" width="100%" alt="Aligned records fanning out by their read group into one BAM per read group, with records of no known read group in unknown.bam.">

<details>
<summary>Command and output</summary>

```bash
unmux split.sam \
  --group "rg=@RG" \
  --sample-from-group rg \
  --out "by_rg/%sample.bam" \
  --unassigned by_rg/unknown.bam
```

```console
❯ samtools view -H --no-PG by_rg/grp1.bam | grep -v -e '^@CO' -e 'PN:unmux'
@HD	VN:1.4	SO:coordinate
@SQ	SN:ref1	LN:56	M5:08c04d512d4797d9ba2a156c1daba468
@SQ	SN:ref2	LN:60	M5:7c35feac7036c1cdef3bee0cc4b21437
@SQ	SN:ref3_unused	LN:70	M5:5fdd18c2c6ecac4838996d029bf395b5
@RG	ID:grp1	DS:Group 1	LB:Library 1	SM:Sample
@PG	ID:prog1	PN:emacs	CL:emacs	VN:23.1.1
```

- Each file keeps the input's header and records, with only its own `@RG` line.
- Records with no read group, or one the header lacks, go to `unknown.bam`.
- With `--group "rg=@RG::SM"` the files are per sample instead.

</details>

### Explaining Assignments

Add `--qc-tag` to record in a `ZS` tag how each read was routed.

<img src=".github/img/qc-tag.svg" width="100%" alt="A read's two index reads against the tags they matched, one with a miscalled base, and the ZS fields that describe the match.">

<details>
<summary>Command and output</summary>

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

</details>

### Illumina Dual-Index Demultiplexing

Split an Illumina run into per-sample BAMs by its two index reads and a sample sheet.

All 20,000 read pairs of this run were assigned.

<img src=".github/img/illumina-dual-index.svg" width="100%" alt="An Illumina read pair with its i7 and i5 index reads, the sample the two indexes pick from the sheet, and the UMI after the i5 index written to RX.">

<details>
<summary>Command and output</summary>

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

```console
❯ for f in bam/*.bam; do echo "$f $(samtools view -c -f 64 "$f")"; done
bam/N701_N504.unmapped.bam 1765
bam/N702_N504.unmapped.bam 3221
bam/N703_N504.unmapped.bam 2383
bam/N704_N504.unmapped.bam 2398
bam/N705_N504.unmapped.bam 1330
bam/N706_N504.unmapped.bam 1847
bam/N707_N504.unmapped.bam 1322
bam/N710_N504.unmapped.bam 1058
bam/N711_N504.unmapped.bam 2360
bam/N712_N504.unmapped.bam 2316
```

- Each index group searches its own index read, allowing one substitution.
- A read goes to the sheet row that holds both of its indexes; its UMI goes to `RX`.
- A `sub_sample` column adds a level, written with `--out "%sample.%sub_sample.bam"`.
- Add `--metrics-summary` and `--metrics-unassigned` for pool totals and unassigned reasons.

</details>

### RAD-seq Inline Barcodes

Demultiplex RAD-seq reads by the 5 bp barcode at their start, as fqtk does with `5B+T`.

All 8,000 reads went to their own sample.

<img src=".github/img/radseq-inline-barcodes.svg" width="100%" alt="A RAD-seq read with its 5 bp barcode, the PstI remnant checked after it, and the insert the record keeps.">

<details>
<summary>Command and output</summary>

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

```console
❯ samtools view bam/CR01.unmapped.bam | awk '$1 == "DRR021959.1"' | verticalize -n
>>> 1
$1	DRR021959.1
$2	4
$3	*
$4	0
$5	0
$6	*
$7	*
$8	0
$9	0
$10	TGCAGGATATGGGATACAGACTCAGCCTTGTCGCAACCCGCACGGCACATCCGCTGCTCTGCTGGATTGCTGGGGAGTCCCCTGCATGGGAGGTTA
$11	FFFHHHHHIJJJJHIIGHIJJJJJIJJIJJHHGIIIIJJGGGIIJJHHFFFFDCDDDDDDDDCDDBDDCCCDDD><BDDCCDDDDCCDDD3<@BDD
$12	BC:Z:AAGAA
$13	QT:Z:CCCFD
$14	RG:Z:CR01
<<< 1
```

- The site group requires the PstI remnant `TGCAG` after the barcode; the insert keeps it.
- This read's barcode AAGAA is one substitution from CR01's AAAAA; `BC` keeps it as read.

</details>

### Duplex Sequencing UMIs

Move the UMI at the start of each read into one `RX` tag, R1's first, and trim it off.

<img src=".github/img/duplex-umis.svg" width="100%" alt="A duplex read pair, each read with a 10 bp UMI and a spacer base, joined into one RX tag with the reads trimmed.">

<details>
<summary>Command and output</summary>

```bash
unmux SRR6109255_1.fastq.gz SRR6109255_2.fastq.gz \
  --extract "umi1=0:0:10" --extract "umi2=1:0:10" \
  --extract "r1=0:11:end" --extract "r2=1:11:end" \
  --template r1 r2 \
  --tag "RX=umi1+umi2" \
  --out SRR6109255.unmapped.bam
```

```console
❯ samtools view SRR6109255.unmapped.bam | head -n 1 | verticalize -n
>>> 1
$1	SRR6109255.184
$2	77
$3	*
$4	0
$5	0
$6	*
$7	*
$8	0
$9	0
$10	AATACTGAGGAAAAGGGAGCATTAAGATCGGAAGAGCACACGTCTGAACTCCAGTCACTACAAGATCTCGTATGCCGTCTTCTGCTTGAAAAAAAAAAACAAAAAAACACTAACAAACACAACCACACAACAAACAATCGCTCACCAACCTCAACCACCCCTCAATCCCCTCCCTTTCATATCTATAGTCACATTCACTCTATAACACCATACTTCCTCTCTCCCCCTCCAACACATTTCACCTCTTTTAAATTTTCTCCTCCACTTAAACCACACTCTACACACAACC
$11	GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGFGGGGGGGGGGCEFFGGGGGGGGGGGFGGGGGGGGGGGGGGGGG@+::4,:>8:F,,,,:,,,,,,,+83F@=3+:+3,,@F,,,++,,8,3,,++,5@F,,**63**6,,7>,:::**:,5,,5,,2,5,?,2,,6,,,,,,,,5,1;,,,,,**3+A++22+2+**/2*/)2*2****))/*0*****0*****)))0*.*))))0.((-*)-.=((-(,48).44(),(-(,
$12	RX:Z:CGCCATACAA-TAATGCTCCC
$13	QX:Z:CCCCCGGGGG CCCCCGGGGG
$14	RG:Z:SRR6109255
<<< 1
```

Keep R1's UMI first: fgbio tells a molecule's two strands apart by the order of its UMIs.

For a fixed UMI list, correct each UMI and keep the bases as read in `OX`:

<img src=".github/img/duplex-umis-fixed.svg" width="100%" alt="A duplex read pair whose UMIs are each corrected to a fixed list, with the corrected UMIs in RX and the UMIs as read in OX.">

```bash
unmux synthetic_nonrandom_umi_1.fastq.gz synthetic_nonrandom_umi_2.fastq.gz \
  --group "umi1=umis.tsv" --group "umi1::loc=0:0:8,dist=1" \
  --group "umi2=umis.tsv" --group "umi2::loc=1:0:8,dist=1" \
  --extract "fixed1=@umi1" --extract "fixed2=@umi2" \
  --extract "seen1=0:0:8" --extract "seen2=1:0:8" \
  --extract "r1=0:8:end" --extract "r2=1:8:end" \
  --template r1 r2 \
  --tag "RX=fixed1+fixed2" --tag "RX::qual=none" \
  --tag "OX=seen1+seen2" \
  --out umis.unmapped.bam
```

```console
❯ samtools view umis.unmapped.bam | awk '$1 == "SRR6109255.1031"' | head -n 1 | verticalize -n
>>> 1
$1	SRR6109255.1031
$2	77
$3	*
$4	0
$5	0
$6	*
$7	*
$8	0
$9	0
$10	AGGATGGCAGCTCCAGCTCTGAGGCAAGAGCTGAGAATGTGCTGGCTTGACACATGGATGCTCAAGCCATCCATAAAATATAAAAAGTCAAATTTTAAAAAAGGTTTACTGCAAACTAAAAATAAGCACAAATTTTGATAAAATATTTCACGAAGCTACATATCACAAGTTTACAAGTTATTAGAGGATTCCTTTAACAGCTGGTTGAGATCGGAAGAGCACACGTCTGAACTCCAGTCACTACAAGATCTCGTATGCCGTCTTCTGCTTGAAAAAAAAAAAAAAAAAA
$11	GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGFFFGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGFGGGFGGGGGGGFFFFGFGFFGFFFFFCFFBFEFFFFFFFFFFFFFFFFFFEEDFFBFF(-((((-(
$12	RX:Z:ACGACTTG-CGCATGAT
$13	OX:Z:ACGACTAG-CGCCTGAT
$14	BZ:Z:IIIIIIII IIIIIIII
$15	RG:Z:synthetic_nonrandom_umi
<<< 1
```

The attribute `RX::qual=none` leaves the corrected `RX` without qualities.

</details>

### 10x Genomics Chromium Single Cell 3′

Correct 10x cell barcodes to the 737,280-barcode v2 keeplist and tag each read's UMI.

Of 100,000 reads, 96,512 match a barcode exactly, 779 are corrected and 2,709 have no `CB`.

<img src=".github/img/10x-read-structure.svg" width="100%" alt="A 10x Chromium v2 read pair drawn base by base against a cycle axis, and the record unmux writes from it, with a miscalled barcode base corrected in CB, the barcode as read in CR and the UMI in UR and UB.">

<details>
<summary>Command and output</summary>

```bash
unmux S10_L001_R1_001.fastq.gz S10_L001_R2_001.fastq.gz \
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
  --out S10.unmapped.bam
```

```console
❯ samtools view S10.unmapped.bam | awk '$1 == "A00111:245:HGKNTDMXX:1:1101:19461:23296"' | verticalize -n
>>> 1
$1	A00111:245:HGKNTDMXX:1:1101:19461:23296
$2	4
$3	*
$4	0
$5	0
$6	*
$7	*
$8	0
$9	0
$10	GTGCGCATTGCATTGGAGTGACTGAACAACAAGGCTGTCACCAAATCCCACACATTTTATTAAGAAATGTTTCCTAAGGGAGCATTTTTG
$11	FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF
$12	CB:Z:ACTGCTCCATCACCCT
$13	CY:Z:FFFFFFF,FFFFFFFF
$14	CR:Z:ACTGCTCTATCACCCT
$15	UR:Z:CTCACTTGTA
$16	UY:Z:FFFFFFFFFF
$17	UB:Z:CTCACTTGTA
$18	RG:Z:S10_L001
<<< 1
```

This read's barcode had one miscalled base, T, corrected to C in `CB`; `CR` keeps it as read.

</details>

### CITE-seq

Find each antibody barcode in R2, correct it, and tag the record with the antibody's name.

Of 10,000 reads, 9,460 hold a panel barcode within one substitution.

<img src=".github/img/cite-seq.svg" width="100%" alt="A CITE-seq read pair with the cell barcode and UMI on R1 and the antibody barcode on R2, and the record that holds the antibody's id.">

<details>
<summary>Command and output</summary>

```bash
unmux subsampled_5k_human_antiCMV_T_TBNK_connect_AB_S2_L004_R1_001.fastq.gz \
  subsampled_5k_human_antiCMV_T_TBNK_connect_AB_S2_L004_R2_001.fastq.gz \
  --pool antiCMV_AB \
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
  --out adt.unmapped.bam
```

```console
❯ samtools view adt.unmapped.bam | head -n 1 | verticalize -n
>>> 1
$1	A00519:1254:HLVWHDSX3:4:1101:3296:1000
$2	4
$3	*
$4	0
$5	0
$6	*
$7	*
$8	0
$9	0
$10	TTCATACTTGTCGCAACTTGATGATGGCAGAGTGAAGGTATAAGTTAGCATAGCGAACAAGCGCACCTTATTAAGATCTGAAGAGAGTCG
$11	F:::FFFF,,,FFFFF:FFFFF:FF,,FFFFFFF,,F,FFF,FF,,,FFFF:,,FFFFFF,F::F,FFFFF,,FFFF:FFFFFFFFFF,F
$12	CR:Z:NAATAAGGTGCGCTTG
$13	CY:Z:#:FFFFFF:FFFFFFF
$14	UR:Z:TTCGCTATGCTA
$15	UY:Z:,FFFFFFFFF,,
$16	fb:Z:GCGCAACTTGATGAT
$17	fx:Z:CD8
$18	RG:Z:antiCMV_AB
<<< 1
```

- The stream `@ab::id` writes the matched antibody's `id` to `fx` as text.
- The tag `fb` holds the corrected antibody barcode.

</details>

### inDrop Variable-Length Barcodes

Parse inDrop reads, whose second barcode and UMI shift with an 8 to 11 bp first barcode.

Of 10,000 read pairs, 7,012 hold both barcodes and the W1 linker between them.

<img src=".github/img/indrop.svg" width="100%" alt="Two inDrop barcode reads with 11 and 8 bp first barcodes, so the linker, second barcode and UMI of the second start 3 cycles earlier, and the CB and RX tags unmux writes from each.">

<details>
<summary>Command and output</summary>

```bash
unmux SRR1784313_1.fastq.gz SRR1784313_2.fastq.gz \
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
  --out SRR1784313.unmapped.bam
```

```console
❯ samtools view SRR1784313.unmapped.bam | grep -E '^SRR1784313\.(1|67)[[:space:]]' | cut -f 1,12- | verticalize -n
>>> 1
$1	SRR1784313.1
$2	CB:Z:TGAAGGAGCTT-TGTGGCTA
$3	CY:Z:8-6-A9,,9CE F9E8,:C,
$4	RX:Z:TCATTT
$5	QX:Z:CE,EFF
$6	RG:Z:SRR1784313
<<< 1

>>> 2
$1	SRR1784313.67
$2	CB:Z:TGACCAGT-GAATACGC
$3	CY:Z:@--@@98; ,,;C,;7,
$4	RX:Z:CTCCGA
$5	QX:Z:@8@F:6
$6	RG:Z:SRR1784313
<<< 2
❯ samtools view SRR1784313.unmapped.bam | grep -o 'CB:Z:[ACGT]*' | awk '{ print length($0) - 5 }' | sort -n | uniq -c
2083 8
1512 9
1604 10
1813 11
```

- The `bc1` list holds tags of 8 to 11 bp, and `anchor=5p` starts each at base 0.
- Each `next=` link searches the next group just past a match, in a window as wide as its tag.
- The UMI is the 6 bp just past `bc2`, taken by `@bc2+0:6` wherever that falls.
- The tag files hold the inDrops gel barcode lists, reverse-complemented to read as R1 does.

</details>

### Oxford Nanopore Native Barcoding

Demultiplex ONT reads by the native barcode at each end, and trim both barcodes off.

Of 4,800 reads, 4,748 went to their own barcode and 52 are unclassified.

<img src=".github/img/ont-native-barcoding.svg" width="100%" alt="A Nanopore read with its native barcode near the start and its reverse complement near the end, and the insert between them that becomes the record.">

<details>
<summary>Command and output</summary>

```bash
unmux reads.fastq.gz \
  --group "front=native_barcodes.tsv" \
  --group "front::loc=0:0:150,dist=12:12:12" \
  --group "rear=native_barcodes.tsv" \
  --group "rear::loc=0:-150:end,dist=12:12:12,bothStrands=true" \
  --extract "insert=@front..@rear" \
  --template insert \
  --sample-sheet barcode_pairs.tsv \
  --out "demux/%sample.fastq.gz" \
  --unassigned demux/unclassified.fastq.gz
```

```console
❯ for f in demux/NB0[1-3].fastq.gz demux/unclassified.fastq.gz; do
  echo "$f $(gzip -dc "$f" | wc -l | awk '{print $1 / 4}')"
done
demux/NB01.fastq.gz 199
demux/NB02.fastq.gz 199
demux/NB03.fastq.gz 200
demux/unclassified.fastq.gz 52
```

- The front and rear groups search the first and last 150 bases, allowing 12 edits.
- The sheet asks for one barcode at both ends; `@front..@rear` keeps the bases between.

</details>

## Development and Testing

See the [contributing guide](./CONTRIBUTING.md) for more information.
