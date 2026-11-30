![Banner for unmux](https://raw.githubusercontent.com/clintval/unmux/main/.github/img/unmux_banner.svg)

---

[![Install with bioconda](https://img.shields.io/badge/Install%20with-bioconda-brightgreen.svg)](http://bioconda.github.io/recipes/unmux/README.html)
[![Anaconda Version](https://anaconda.org/bioconda/unmux/badges/version.svg)](http://bioconda.github.io/recipes/unmux/README.html)
[![Build Status](https://github.com/clintval/unmux/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/clintval/unmux/actions/workflows/ci.yml?query=branch%3Amain)
[![Coverage Status](https://coveralls.io/repos/github/clintval/unmux/badge.svg?branch=main)](https://coveralls.io/github/clintval/unmux?branch=main)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Language](https://img.shields.io/badge/language-rust-dea588.svg)](https://www.rust-lang.org/)

Flexible record parsing and demultiplexing to FASTX/SAM/BAM/CRAM, splitcode-style.

## Introduction

The tool `unmux` reads multiple FASTX/SAM/BAM/CRAM inputs, identifies and extracts technical sequences (barcodes, UMIs, adapters) with error tolerance using the [`sassy`](https://github.com/RagnarGrootKoerkamp/sassy) approximate matcher, and writes FASTX/SAM/BAM/CRAM files with preserved per-record segment qualities, fanning a record pool out into per-sample, and optionally per-sample and per-library, files in a single pass.

<details>
<summary>
It aims to do in one shot what otherwise would take a combination of separate tools.
</summary>

<br>

- [`barQC`](https://github.com/mayflylab/barQC): extract, error-correct, and determine combinatorial cell barcodes and UMIs into uBAM
- [`fgbio FastqToBam`](https://github.com/fulcrumgenomics/fgbio): stitch multiple FASTQs into one unmapped BAM via read structures and SAM tags
- [`fqtk`](https://github.com/fulcrumgenomics/fqtk): fast sample demultiplexing driven by per-read barcode structures
- [`matchbox`](https://github.com/jakob-schuster/matchbox): flexible read processor using matchbox scripts
- [`Picard FastqToSam`](https://github.com/broadinstitute/picard): convert raw FASTQs into an unmapped BAM
- [`qualrepair`](https://bioconda.github.io/recipes/qualrepair/README.html): repair the base qualities that splitcode mangles during extraction
- [`samtools split`](https://github.com/samtools/samtools): split one BAM into per-read-group (per-sample) BAMs
- [`seqproc`](https://github.com/COMBINE-lab/seqproc): a general purpose read processor with a strict grammar
- [`splitcode`](https://github.com/pachterlab/splitcode): identify, extract, and edit technical sequences from a declarative config
- [`splitseq-toolbox`](https://github.com/RebekkaWegmann/splitseq_toolbox): demultiplex SPLiT-seq combinatorial split-pool cell barcodes
- [`UMI-tools extract`](https://github.com/CGATOxford/UMI-tools): pull UMIs out of records and onto the read names

</details>

Install with mamba, conda, or run directly with pixi:

```bash
pixi exec \
    -c conda-forge -c bioconda \
    unmux --help
```

![unmux --help](.github/img/help.avif)

## Quick Start

Process a SPLiT-seq run (splitcode's [SPLiT-seq example](https://splitcode.readthedocs.io/en/latest/tutorials_splitseq.html)) in one call: cDNA template on R1, 10 bp UMI and three rounds of 8 bp cell barcodes on R2, emitted as an unmapped BAM with `CB` and `RX` tags containing the error-corrected/canonical barcodes and their associated quality scores in tags `CY` and `QX`:

```bash
unmux "R1.fastq.gz" "R2.fastq.gz" \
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

## Features

- **FASTX/SAM/BAM/CRAM in and out**, with per-segment qualities carried through extraction. A record of an aligned SAM/BAM/CRAM input that no `--template` rewrites keeps its alignment (flag, position, CIGAR, MAPQ, mate fields and alignment tags) in SAM or BAM output, under the input's `@HD`, `@SQ`, `@PG` and `@CO` lines; a run that would write such records to CRAM is refused, so write SAM or BAM and convert it afterwards with `samtools view -C`. Other records are written unmapped with MAPQ 0, keeping the pair and QC-fail flags, in input order with each read's records together, so the header declares them unsorted and grouped by read name (`@HD SO:unsorted GO:query`), as tools that merge an unmapped BAM with its alignments expect; under `--per-record` it claims no grouping. Outside a read-group split, output read groups are the ones unmux writes, one per sample or the pool's, so fields of the input's `@RG` lines such as `PL` are not carried; set them with `--rg-tag`.
- **Alignment-preserving read-group splits**: `unmux "in.bam" --group sm=@RG::SM --sample-from-group sm --out "%sample.bam"` splits an aligned SAM/BAM/CRAM into per-sample SAM/BAM files with every record (secondary and supplementary included), the `@SQ` dictionary, and the sort order kept intact. For unmapped records, run `samtools reset` on the outputs.
- **splitcode-style matching**: tag groups, variable-length tags, location windows, mismatch/indel tolerance, sequential `next`/`prev` anchoring, `@extract` spans, and error-correction to canonical barcodes.
- **SAM tags with quality tags**: a binding such as `--tag "RX=umi"` writes a stream to a SAM tag and its qualities to a paired tag (by default `CY` for `CB` and `CR`, `QX` for `RX`, `QT` for `BC`, and `BZ` for `OX`, or another with `::qual=TAG`). A command where two bindings, their quality tags, or `--qc-tag` would write the same tag is refused before any record is read, as is a binding of `RG`, which unmux reserves for the read group. The exception is `CB` and `CR`, which may both default to `CY`: a record's `CY` holds the `CR` qualities where `CR` writes them, as the SAM spec pairs them, and the `CB` qualities elsewhere.
- **Tag-file columns as SAM tags**: an extract such as `--extract "cell=@bc::cell"` takes the matched tag's value in the `cell` column of `--group "bc=tags.tsv"`, alone or joined with barcodes (`--tag "CB=cell+bc2+bc3"`). A tag built from a column has no quality tag. A joined tag is written only when every stream in it is present, so a record that misses one barcode carries no `CB` rather than a shorter value that another barcode combination could share.
- **Sample-sheet columns as SAM tags**: `--extract "nuc=%sample::same_cell"` takes the `same_cell` value of the `--sample-sheet` row that routed the record, so each row can carry its own value, e.g. a nucleus barcoded in two wells of one round (`--tag "nu=nuc+cb2+cb3"`). Where the cell is blank, any tag built from it is left out.
- **Fallback streams**: `|` lists streams to try in order, so `--tag "CB=nuc|bc1+bc2+bc3"` writes the sheet value where the row has one and the barcode `bc1` where it is blank. A record whose tag takes column text has no quality tag.
- **Single-pass demultiplexing, optionally nested**: split a pool into per-sample outputs and, if you like, each sample into sub-samples (a library of samples, sub-libraries of lysates, and so on), each written as its own FASTX/SAM/BAM/CRAM with `SM`/`LB` read group identifiers.
- **Configured on the CLI or in sheets** with the same grammar: flags repeat and accumulate, so a spec can be built up piece by piece (`--group g1::loc=... --group g1::dist=...`), or written compactly with comma lists (`--group g1::loc=...,dist=...`).

## Development and Testing

See the [contributing guide](./CONTRIBUTING.md) for more information.
