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

The tool `unmux` finds barcodes, UMIs and adapters in FASTX/SAM/BAM/CRAM records, allowing errors, with the [`sassy`](https://github.com/RagnarGrootKoerkamp/sassy) approximate matcher.
It writes them to SAM tags or new reads with their base qualities, and splits the records into per-sample files in one pass.

<details>
<summary>
It does in one run what otherwise takes several tools.
</summary>

<br>

- [barQC](https://github.com/mayflylab/barQC): extract, error-correct, and determine combinatorial cell barcodes and UMIs into uBAM
- [fgbio FastqToBam](https://github.com/fulcrumgenomics/fgbio): stitch multiple FASTQs into one unmapped BAM via read structures and SAM tags
- [fqtk](https://github.com/fulcrumgenomics/fqtk): fast sample demultiplexing driven by per-read barcode structures
- [matchbox](https://github.com/jakob-schuster/matchbox): flexible read processor using matchbox scripts
- [Picard FastqToSam](https://github.com/broadinstitute/picard): convert raw FASTQs into an unmapped BAM
- [qualrepair](https://bioconda.github.io/recipes/qualrepair/README.html): repair the base qualities that splitcode mangles during extraction
- [samtools split](https://github.com/samtools/samtools): split one BAM into per-read-group (per-sample) BAMs
- [seqproc](https://github.com/COMBINE-lab/seqproc): a general purpose read processor with a strict grammar
- [splitcode](https://github.com/pachterlab/splitcode): identify, extract, and edit technical sequences from a declarative config
- [splitseq-toolbox](https://github.com/RebekkaWegmann/splitseq_toolbox): demultiplex SPLiT-seq combinatorial split-pool cell barcodes
- [UMI-tools extract](https://github.com/CGATOxford/UMI-tools): pull UMIs out of records and onto the read names

</details>

Install with mamba, conda, or run directly with pixi:

```bash
pixi exec \
    -c conda-forge -c bioconda \
    unmux --help
```

![unmux --help](.github/img/help.avif)

## Quick Start

Process a SPLiT-seq run, as in splitcode's [SPLiT-seq example](https://splitcode.readthedocs.io/en/latest/tutorials_splitseq.html), with the cDNA on R1 and a 10 bp UMI and three 8 bp cell barcodes on R2:

![A SPLiT-seq read pair and the record unmux writes from it: R1 holds the cDNA, and R2 holds a 10 bp UMI and three 8 bp cell barcodes between fixed linkers. The record takes R1's bases, joins the barcodes as bc1-bc2-bc3 in CB with their qualities in CY, and writes the UMI to RX with its qualities in QX.](.github/img/splitseq-read-structure.svg)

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

A group is a set of tags, of any lengths, matched within a window (`loc`) and an error budget (`dist`).
An extract takes bases from an input or from a group's match, and the template and tags write them to the record's bases and SAM tags.
Attributes can also share one flag, as in `--group "round1::loc=1:78:86,dist=1"`.
A read that misses a round fails `minFindsPerGroup=1` and is dropped.

```bash
samtools view splitseq.unmapped.bam | head -n 2 | cut -f 1,2,12-
```

```text
SRR13948565.1000001	4	CB:Z:CGTGGTTG-ATCATTCC-CTGGCATA	CY:Z:EEEEEEEA EEAEEEA< EEEEEEEE	RX:Z:TAATATCTTA	QX:Z:66AAAEEEEE	RG:Z:pool
SRR13948565.1000002	4	CB:Z:ATCATGCA-GAGCTGAA-CGGATTGC	CY:Z:EEEEEEEE EEEEEEEE EEEEEEEE	RX:Z:GCTTGTACTG	QX:Z:AAAAAEEEEE	RG:Z:pool
```

The read group defaults to `pool` because the input names share only their read marker; set it with `--pool`.

## Examples

### Dual-Index Demultiplexing

Split an Illumina run into per-sample unmapped BAMs by its i7 and i5 index reads and a sample sheet.
All 20,000 read pairs of this run were assigned.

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

Each index group searches its own index read with one substitution allowed, and a read goes to the sheet row that holds both of its indexes.
The I2 read also holds a 10 bp UMI after its 8 bp index, which goes to `RX`.

```bash
for f in bam/*.bam; do echo "$f $(samtools view -c -f 64 "$f")"; done
```

```text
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

A sheet has a `sample` column and a column of tag IDs or sequences for each group.
An optional `sub_sample` column, such as the lysates of a sample, adds a level that `--out "%sample.%sub_sample.bam"` writes to its own files.
The flags `--metrics-summary` and `--metrics-unassigned` add the pool's totals and the reasons reads went unassigned.

</details>

### UMIs into `RX`

Move the UMI at the start of each read of a duplex library into one `RX` tag, R1's first, and trim each UMI and the spacer base after it.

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

```bash
samtools view SRR6109255.unmapped.bam | head -n 2 | cut -f 1,2,12-
```

```text
SRR6109255.184	77	RX:Z:CGCCATACAA-TAATGCTCCC	QX:Z:CCCCCGGGGG CCCCCGGGGG	RG:Z:SRR6109255
SRR6109255.184	141	RX:Z:CGCCATACAA-TAATGCTCCC	QX:Z:CCCCCGGGGG CCCCCGGGGG	RG:Z:SRR6109255
```

Keep R1's UMI first, as fgbio's duplex workflow tells a molecule's two strands apart by the order of its UMIs.

For a kit with a fixed list of UMIs, correct each UMI to the list and keep the bases as read in `OX`:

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

```bash
samtools view umis.unmapped.bam | awk '$1 == "SRR6109255.1031"' | cut -f 1,2,12-
```

```text
SRR6109255.1031	77	RX:Z:ACGACTTG-CGCATGAT	OX:Z:ACGACTAG-CGCCTGAT	BZ:Z:IIIIIIII IIIIIIII	RG:Z:synthetic_nonrandom_umi
SRR6109255.1031	141	RX:Z:ACGACTTG-CGCATGAT	OX:Z:ACGACTAG-CGCCTGAT	BZ:Z:IIIIIIII IIIIIIII	RG:Z:synthetic_nonrandom_umi
```

Both UMIs of this pair were one substitution from a list UMI.
The bases as read are in `OX`, with their qualities in `BZ`, and `RX::qual=none` leaves the corrected `RX` without qualities.

</details>

### 10x Cell Barcodes

Correct 10x Chromium cell barcodes to the 737,280-barcode v2 keeplist and tag each read with its UMI.
Of 100,000 reads, 96,512 match a keeplist barcode exactly, 779 are corrected and 2,709 have no `CB`.

![A 10x Chromium v2 read pair and the record unmux writes from it: R1 holds a 16 bp cell barcode and a 10 bp UMI, and R2 holds the cDNA. The record takes R2's bases, writes the barcode corrected to the keeplist to CB and the barcode as read to CR, and writes the UMI to UR and UB.](.github/img/10x-read-structure.svg)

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

```bash
samtools view S10.unmapped.bam | grep -E '^(A00111:245:HGKNTDMXX:1:1101:13241:1000|A00111:245:HGKNTDMXX:1:1101:3893:1000)[[:space:]]' | cut -f 1,2,12-
```

```text
A00111:245:HGKNTDMXX:1:1101:3893:1000	4	CR:Z:TTGCCTCTGCATATTG	CY:Z:FFFFFFFFFFFFFFFF	UR:Z:TTCCTGATTG	UY:Z:FFFFFFFFFF	UB:Z:TTCCTGATTG	RG:Z:S10_L001
A00111:245:HGKNTDMXX:1:1101:13241:1000	4	CB:Z:CGTCTACAGGCAATTA	CY:Z:#FFFFF:FFFFFFFFF	CR:Z:NGTCTACAGGCAATTA	UR:Z:TGAAACGCTA	UY:Z:FFFFFFFFFF	UB:Z:TGAAACGCTA	RG:Z:S10_L001
```

The first read has no keeplist barcode within one substitution, so it has `CR` but no `CB`.
The second read's leading `N` was corrected to `C`.

</details>

### Read Group Splits

Write each read group of an aligned SAM or BAM to its own file, with every alignment kept whole.

<details>
<summary>Command and output</summary>

```bash
unmux split.sam \
  --group "rg=@RG" \
  --sample-from-group rg \
  --out "by_rg/%sample.bam" \
  --unassigned by_rg/unknown.bam
```

```bash
samtools view --no-PG -H by_rg/grp1.bam | grep -v -e '^@CO' -e 'PN:unmux'
```

```text
@HD	VN:1.4	SO:coordinate
@SQ	SN:ref1	LN:56	M5:08c04d512d4797d9ba2a156c1daba468
@SQ	SN:ref2	LN:60	M5:7c35feac7036c1cdef3bee0cc4b21437
@SQ	SN:ref3_unused	LN:70	M5:5fdd18c2c6ecac4838996d029bf395b5
@RG	ID:grp1	DS:Group 1	LB:Library 1	SM:Sample
@PG	ID:prog1	PN:emacs	CL:emacs	VN:23.1.1
```

Each file keeps the input's header and records, secondary and supplementary included, with only its own `@RG` line.
Records with no read group, or one the header lacks, go to `unknown.bam`.
With `--group "rg=@RG::SM"` the files are per sample instead.

</details>

### Long-Read Barcodes

Demultiplex Nanopore reads with a native barcode at the start and its reverse complement at the end, and trim both off.
Of 4,800 reads, 4,748 went to their own barcode and 52 are unclassified.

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

The front group searches the first 150 bases, and the rear group the last 150 on both strands, each allowing 12 edits in a 46 bp barcode.
The sheet asks for the same barcode at both ends, and `@front..@rear` keeps the bases between the matches.

```bash
for f in demux/NB0[1-3].fastq.gz demux/unclassified.fastq.gz; do
  echo "$f $(gzip -dc "$f" | wc -l | awk '{print $1 / 4}')"
done
```

```text
demux/NB01.fastq.gz 199
demux/NB02.fastq.gz 199
demux/NB03.fastq.gz 200
demux/unclassified.fastq.gz 52
```

</details>

### Explaining Assignments

Add `--qc-tag` to record in a `ZS` tag how each read was routed.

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

The phix group searches R1 on both strands for k-mers of the PhiX genome, and `--remove` writes the reads it matches to their own files.

```bash
gzip -dc fastq/N701_N504.R1.fastq.gz | grep '^@M03958:36:000000000-B85D5:1:1101:9622:1073 '
gzip -dc fastq/Undetermined.0.fastq.gz | grep '^@M04856:31:000000000-B34WN:1:1101:17469:1000 '
gzip -dc removed/PhiX.0.fastq.gz | grep '^@A00488:97:HTCHGDSXY:3:1101:1145:1000 '
```

```text
@M03958:36:000000000-B85D5:1:1101:9622:1073 ZS:Z:{"v":1,"outcome":"assigned","sample":"N701_N504","sub_sample":null,"groups":[{"g":"i7","tag":"ATTCCGCT","loc":"2:0:8","obs":"NTTCCGCT","sub":1,"ind":0},{"g":"i5","tag":"AGAGTAGA","loc":"3:0:8","obs":"NGAGTAGA","sub":1,"ind":0}]}
@M04856:31:000000000-B34WN:1:1101:17469:1000 ZS:Z:{"v":1,"outcome":"unassigned","reason":"no_sample","groups":[]}
@A00488:97:HTCHGDSXY:3:1101:1145:1000 ZS:Z:{"v":1,"outcome":"removed","rule":"phix","group":"phix","groups":[]}
```

The first read was assigned with an `N` in each index, one substitution apiece.
The second matched no sample, and the third, a PhiX read, was taken by the `--remove` rule.
In FASTQ output the tag is in the read-name comment.

</details>

## Development and Testing

See the [contributing guide](./CONTRIBUTING.md) for more information.
