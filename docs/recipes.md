# unmux cookbook

Recipes for common unmux jobs, each with the data it ran on, its command, and what it wrote.

Every command ran with unmux 0.12.0, samtools 1.25, and squint 0.1.1.

Every output is copied from that run, and the workflow in [`docs/recipes/`](recipes/) rewrites this page.

Commands are bash and run in a directory that holds their inputs.

Records are drawn with [squint](https://github.com/clintval/squint), installed with bioconda as unmux is.

Logs appear without timestamps, and an excerpt that skips lines marks the gap with ….

## Contents

- [Quick start](#quick-start)
  - [1. Three reads sorted by an inline barcode](#1-three-reads-sorted-by-an-inline-barcode)
- [Conversions](#conversions)
  - [2. Paired FASTQ to an unmapped BAM](#2-paired-fastq-to-an-unmapped-bam)
  - [3. Unmapped BAM back to paired FASTQ](#3-unmapped-bam-back-to-paired-fastq)
  - [4. What plain SAM or BAM pass-through keeps and changes](#4-what-plain-sam-or-bam-pass-through-keeps-and-changes)
  - [5. Split an aligned BAM by read group](#5-split-an-aligned-bam-by-read-group)
  - [6. Join read pairs end to end for CHANGE-seq](#6-join-read-pairs-end-to-end-for-change-seq)
- [Illumina demultiplexing](#illumina-demultiplexing)
  - [7. Dual-index demultiplexing with a sample sheet](#7-dual-index-demultiplexing-with-a-sample-sheet)
  - [8. Undetermined reads and a PhiX bin](#8-undetermined-reads-and-a-phix-bin)
  - [9. Inline barcodes into unmapped BAMs](#9-inline-barcodes-into-unmapped-bams)
- [UMIs and duplex sequencing](#umis-and-duplex-sequencing)
  - [10. Random duplex UMIs into RX](#10-random-duplex-umis-into-rx)
  - [11. Fixed duplex UMIs corrected to a list](#11-fixed-duplex-umis-corrected-to-a-list)
- [Single cell](#single-cell)
  - [12. 10x Chromium cell barcodes and UMIs](#12-10x-chromium-cell-barcodes-and-umis)
  - [13. SPLiT-seq barcodes in three rounds](#13-split-seq-barcodes-in-three-rounds)
  - [14. Keep the reads of called cells with a joined match](#14-keep-the-reads-of-called-cells-with-a-joined-match)
  - [15. CITE-seq antibody barcodes](#15-cite-seq-antibody-barcodes)
  - [16. inDrop barcodes at a variable position](#16-indrop-barcodes-at-a-variable-position)
- [Long reads](#long-reads)
  - [17. Nanopore native barcodes at both ends](#17-nanopore-native-barcodes-at-both-ends)
  - [18. PacBio barcode pairs, compared with lima](#18-pacbio-barcode-pairs-compared-with-lima)
  - [19. Direct RNA reads with U bases to BAM](#19-direct-rna-reads-with-u-bases-to-bam)
  - [20. Lift SAM tags from FASTQ comments back onto records](#20-lift-sam-tags-from-fastq-comments-back-onto-records)
- [Diagnostics](#diagnostics)
  - [21. Explain one read's assignment with --qc-tag](#21-explain-one-reads-assignment-with---qc-tag)
  - [22. Read the metrics files](#22-read-the-metrics-files)
  - [23. The tag-collision check](#23-the-tag-collision-check)
  - [24. Search windows wider than their tags](#24-search-windows-wider-than-their-tags)
- [Data sources](#data-sources)
- [Regenerating this page](#regenerating-this-page)
- [Concordance at a glance](#concordance-at-a-glance)

## Quick start

The README's Quick Start, run as written.

### 1. Three reads sorted by an inline barcode

Sort three reads by the 8 bp barcode at their start, allowing one substitution, as in the README's Quick Start.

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

## Conversions

Conversions with nothing to demultiplex, between FASTQ, SAM, and BAM, compared with samtools.

### 2. Paired FASTQ to an unmapped BAM

Store read pairs as one unmapped BAM, with a read group on every record.

**Data:** the first 2,000 read pairs of SRA run [SRR390728](https://www.ncbi.nlm.nih.gov/sra/SRR390728), as `sampleA_R1.fastq.gz` and `sampleA_R2.fastq.gz`:

```bash
fg-sra fastq --min-spot-id 1 --max-spot-id 2000 --r1 SRR390728_1.fastq --r2 SRR390728_2.fastq SRR390728
```

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --rg-tag PL=ILLUMINA \
  --out sampleA.unmapped.bam
```

```console
❯ samtools view -H --no-PG sampleA.unmapped.bam | grep -v '^@PG'
@HD	VN:1.6	SO:unsorted	GO:query
@RG	ID:sampleA	SM:sampleA	LB:sampleA	PL:ILLUMINA
```

```bash
squint --tags -n 1 sampleA.unmapped.bam
```

<img src="recipes/img/fastq_to_ubam.svg" width="100%" alt="squint&#x27;s card for read pair SRR390728.1: R1 and R2, each 36 bases over a cycle axis with a quality strip and the read group sampleA.">

- Each record keeps its read's name, bases and qualities, with flags 77 and 141 and MAPQ 0.
- The read group takes its name from the input names; set it with `--pool`.

Given the same read group, `samtools import` writes the same records:

```bash
samtools import -r ID:sampleA -r SM:sampleA -r LB:sampleA -r PL:ILLUMINA \
  -1 sampleA_R1.fastq.gz -2 sampleA_R2.fastq.gz -o samtools.unmapped.bam
diff <(samtools view samtools.unmapped.bam) <(samtools view sampleA.unmapped.bam) && echo identical
```

```text
identical
```

Given the same read group, fgbio 4.1.1 FastqToBam and fgumi 0.9.0 extract write them too:

```bash
fgbio FastqToBam --input sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --sample sampleA --library sampleA --read-group-id sampleA --platform ILLUMINA \
  --output fgbio.unmapped.bam
fgumi extract --inputs sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --sample sampleA --library sampleA --read-group-id sampleA --platform ILLUMINA \
  --output fgumi.unmapped.bam
for tool in fgbio fgumi; do
  diff <(samtools view $tool.unmapped.bam) <(samtools view sampleA.unmapped.bam) && echo "$tool identical"
done
```

```text
fgbio identical
fgumi identical
```

| Reads | fgbio FastqToBam | fgumi extract |
| --- | ---: | ---: |
| Same call from both | 2,000 | 2,000 |
| Different calls | 0 | 0 |
| A call from unmux only | 0 | 0 |
| A call from the other tool only | 0 | 0 |
| No call from either | 0 | 0 |

How unmux expresses their settings, with their read structures in [recipe 10](#10-random-duplex-umis-into-rx):

| fgbio FastqToBam | fgumi extract | unmux |
| --- | --- | --- |
| `--input`, one FASTQ per read | `--inputs` | the inputs, in order |
| no `--read-structures`, for one or two FASTQs of template reads | the same | no `--extract` or `--template`, so each input is one read of the pair |
| `--sample`, `--library` and `--read-group-id` | the same | `--pool`, one value for ID, SM, and LB |
| `--platform`, `illumina` by default, and the other `@RG` fields, such as `--platform-unit` | the same | `--rg-tag`, such as `PL=ILLUMINA` or `PU=run1.lane1`, with no PL by default |
| no equivalent | `--interleaved`, both reads of a pair in one FASTQ | found from the mate names, and turned off with `--per-record` |
| `--sort`, records in name order | no equivalent | no equivalent: records keep the input order |
| `--comment`, `@CO` header lines | the same | no equivalent |

- The headers differ only in their `@PG` lines: fgumi and unmux each add one, and fgbio none.
- fgbio and fgumi can add `@CO` header lines, and FastqToBam can sort by name; unmux keeps the input order.

### 3. Unmapped BAM back to paired FASTQ

Write the reads of an unmapped BAM back to FASTQ, one file per read of the pair.

**Data:** the unmapped BAM from [recipe 2](#2-paired-fastq-to-an-unmapped-bam).

```bash
unmux sampleA.unmapped.bam --out "sampleA.R%ordinal.fastq.gz"
```

```console
❯ ls sampleA.R*.fastq.gz
sampleA.R1.fastq.gz
sampleA.R2.fastq.gz
❯ gzip -dc sampleA.R1.fastq.gz | head -n 4
@SRR390728.1 RG:Z:sampleA
CATTCTTCACGTAGTTCTCGAGCCTTGGTTTTCAGC
+
;;;;;;;;;;;;;;;;;;;;;;;;;;;9;;665142
```

- The placeholder `%ordinal` writes one file per read of the pair.
- Each record's tags, here the read group, go into the FASTQ comment.
- Bases and qualities equal the original FASTQ for all 2,000 pairs.

The files match `samtools fastq -T RG` once its tab before the tags is read as a space:

```bash
samtools fastq -T RG -1 samtools.R1.fastq.gz -2 samtools.R2.fastq.gz sampleA.unmapped.bam
for r in 1 2; do
  diff <(gzip -dc samtools.R$r.fastq.gz | tr '\t' ' ') <(gzip -dc sampleA.R$r.fastq.gz) && echo "R$r identical"
done
```

```text
R1 identical
R2 identical
```

### 4. What plain SAM or BAM pass-through keeps and changes

Pass aligned reads through with their alignments, or write an unmapped copy of them.

**Data:** two aligned Nanopore reads with MM/ML modification calls, one per strand ([fwd_rev_modbase_records.bam](https://raw.githubusercontent.com/nanoporetech/modkit/5cecc3fb3a9336068d9e3c68d5c08d678153dd2c/tests/resources/fwd_rev_modbase_records.bam)).

With no `--template`, one aligned input written to SAM or BAM keeps its alignments:

```bash
unmux modbam.aligned.bam --out modbam.kept.bam
```

```bash
squint -n 1 modbam.kept.bam
```

<img src="recipes/img/passthrough_kept.svg" width="100%" alt="squint's picture of the first read kept with its alignment: the read over the reference with its quality, 5hmC and 5mC strips, and its record's CIGAR and NM.">

- Each record keeps its flag, position, MAPQ, CIGAR, bases, qualities, and tags; only RG:Z becomes the pool.
- The header keeps `@HD`, `@SQ`, and `@PG`, adds unmux's `@PG`, and swaps `@RG` for the pool's, `PL:ONT` and all.
- Records kept with their alignments cannot go to CRAM: unmux refuses the run and asks for SAM or BAM.

Apart from RG:Z, the records equal the input's:

```bash
diff <(samtools view -x RG modbam.aligned.bam) <(samtools view -x RG modbam.kept.bam) && echo identical
```

```text
identical
```

A template of the whole read writes an unmapped copy of each, as `samtools reset` does:

```bash
unmux modbam.aligned.bam --extract "read=0:0:end" --template read --out modbam.unmapped.bam
```

```bash
squint -n 1 modbam.unmapped.bam
```

<img src="recipes/img/passthrough_unmapped.svg" width="100%" alt="squint's card for the unmapped copy of the first read: its bases over a cycle axis with a quality strip, then its tags, MM and ML among them.">

- Each record becomes unmapped, and the reverse-strand read gets back its sequenced orientation.
- Alignment tags, here MD, NM, are dropped; per-read tags such as MM and ML are kept.
- The header holds `SO:unsorted GO:query`, the pool's read group, and unmux's `@PG`, with no `@SQ`.

Apart from RG:Z, which `samtools reset` leaves as it was, the records equal those it writes:

```bash
samtools reset -o reset.bam modbam.aligned.bam
diff <(samtools view -x RG reset.bam) <(samtools view -x RG modbam.unmapped.bam) && echo identical
```

```text
identical
```

- To write aligned records to one file per read group, see [recipe 5](#5-split-an-aligned-bam-by-read-group).

### 5. Split an aligned BAM by read group

Write each read group of an aligned SAM or BAM to its own file, keeping every alignment.

**Data:** 34 aligned records in two read groups, some with no read group or one the header lacks ([split.sam](https://raw.githubusercontent.com/samtools/samtools/7162950d0988480faeddeb49f03520737e13a9c4/test/split/split.sam)).

```bash
unmux sampleA.sam \
  --group "rg=@RG" \
  --sample-from-group rg \
  --out "by_rg/%sample.bam" \
  --unassigned by_rg/unknown.bam
```

```console
❯ for f in by_rg/*.bam; do echo "$f $(samtools view -c "$f")"; done
by_rg/grp1.bam 14
by_rg/grp2.bam 14
by_rg/unknown.bam 6
❯ samtools view -H --no-PG by_rg/grp1.bam | grep -v -e '^@CO' -e '^@PG'
@HD	VN:1.4	SO:coordinate
@SQ	SN:ref1	LN:56	M5:08c04d512d4797d9ba2a156c1daba468
@SQ	SN:ref2	LN:60	M5:7c35feac7036c1cdef3bee0cc4b21437
@SQ	SN:ref3_unused	LN:70	M5:5fdd18c2c6ecac4838996d029bf395b5
@RG	ID:grp1	DS:Group 1	LB:Library 1	SM:Sample
```

- Each file keeps the input's header and records, with only its own `@RG` line.
- Records with no read group, or one the header lacks, go to `unknown.bam`.

The records are those `samtools split` writes:

```bash
samtools split --no-PG -u unknown.samtools.bam -f "%!.samtools.bam" sampleA.sam
for rg in grp1 grp2 unknown; do
  diff <(samtools view by_rg/$rg.bam) <(samtools view $rg.samtools.bam) && echo "$rg identical"
done
```

```text
grp1 identical
grp2 identical
unknown identical
```

The headers differ only in where `@SQ` sits and in unmux's `@PG` line:

```bash
diff <(samtools view --no-PG -H by_rg/grp1.bam) <(samtools view --no-PG -H grp1.samtools.bam)
```

```diff
2,4d1
< @SQ	SN:ref1	LN:56	M5:08c04d512d4797d9ba2a156c1daba468
< @SQ	SN:ref2	LN:60	M5:7c35feac7036c1cdef3bee0cc4b21437
< @SQ	SN:ref3_unused	LN:70	M5:5fdd18c2c6ecac4838996d029bf395b5
7d3
< @PG	ID:unmux	PN:unmux	VN:0.12.0	CL:unmux sampleA.sam --group rg=@RG --sample-from-group rg --out by_rg/%sample.bam --unassigned by_rg/unknown.bam	PP:prog1
28a25,27
> @SQ	SN:ref1	LN:56	M5:08c04d512d4797d9ba2a156c1daba468
> @SQ	SN:ref2	LN:60	M5:7c35feac7036c1cdef3bee0cc4b21437
> @SQ	SN:ref3_unused	LN:70	M5:5fdd18c2c6ecac4838996d029bf395b5
```

- With `--group "rg=@RG::SM"` the files are per sample, and `@RG::SM::LB` adds a library level.

### 6. Join read pairs end to end for CHANGE-seq

Join each read pair end to end, as CIRCLE-seq and CHANGE-seq align it: R1 reverse-complemented, then R2.

**Data:** the CHANGE-seq pipeline's test libraries, 2,439 treated pairs and 967 control pairs:

- [TEST.r1.fastq.gz](https://raw.githubusercontent.com/tsailabSJ/changeseq/742427fb1ee9e016d247fa263039f1cd349a42cf/test/data/input/TEST.r1.fastq.gz)
- [TEST.r2.fastq.gz](https://raw.githubusercontent.com/tsailabSJ/changeseq/742427fb1ee9e016d247fa263039f1cd349a42cf/test/data/input/TEST.r2.fastq.gz)
- [TEST_control.r1.fastq.gz](https://raw.githubusercontent.com/tsailabSJ/changeseq/742427fb1ee9e016d247fa263039f1cd349a42cf/test/data/input/TEST_control.r1.fastq.gz)
- [TEST_control.r2.fastq.gz](https://raw.githubusercontent.com/tsailabSJ/changeseq/742427fb1ee9e016d247fa263039f1cd349a42cf/test/data/input/TEST_control.r2.fastq.gz)

```console
❯ gzip -dc TEST.r1.fastq.gz | head -n 2 | cut -c 1-70
@M01326:241:000000000-AHF83:1:1101:16662:2289 1:N:0:3
CCGTCTGGGACTCTGCATCTTTCAGACCCACCTGTCCTCTTGAACTTAGCCCTCCCTAACTTGGGAGCAA
❯ gzip -dc TEST.r2.fastq.gz | head -n 2 | cut -c 1-70
@M01326:241:000000000-AHF83:1:1101:16662:2289 2:N:0:3
CTTGAAAAACTCTTTTTGTGGAATTTGCAAGTGGAGATTTCAGCCGCTTTGAGGTCCATGGTAGAAAAGG
```

```bash
unmux TEST.r1.fastq.gz TEST.r2.fastq.gz \
  --extract "r1=0:0:end" --extract "r2=1:0:end" \
  --template "~r1+r2" \
  --out TEST_merged.fastq.gz
unmux TEST_control.r1.fastq.gz TEST_control.r2.fastq.gz \
  --extract "r1=0:0:end" --extract "r2=1:0:end" \
  --template "~r1+r2" \
  --out control_TEST_merged.fastq.gz
```

```bash
samtools import -0 TEST_merged.fastq.gz | squint -n 1
```

<img src="recipes/img/changeseq.svg" width="100%" alt="squint's card for the first joined read: its 302 bases, R1 reverse-complemented then R2, over a cycle axis with a quality strip.">

- The `~` reverse-complements the R1 stream, its qualities reversed with it.
- The `+` joins the two streams into one read, named for the pair without its comment.
- Every joined read of both libraries equals what [mergeReads.py](https://raw.githubusercontent.com/tsailabSJ/changeseq/742427fb1ee9e016d247fa263039f1cd349a42cf/changeseq/mergeReads.py) writes, bases and qualities.

## Illumina demultiplexing

Short-read runs split by index reads or inline barcodes, with reads of known origin to score each call.

### 7. Dual-index demultiplexing with a sample sheet

Split an Illumina run into per-sample BAMs by its two index reads and a sample sheet.

**Data:** the first 20,000 reads of the UDiTaS fig2b MiSeq run, with its sample sheet:

- [Undetermined_S0_L001_R1_001.fastq](https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/data/fig2b/Undetermined_S0_L001_R1_001.fastq.gz)
- [Undetermined_S0_L001_R2_001.fastq](https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/data/fig2b/Undetermined_S0_L001_R2_001.fastq.gz)
- [Undetermined_S0_L001_I1_001.fastq](https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/data/fig2b/Undetermined_S0_L001_I1_001.fastq.gz)
- [Undetermined_S0_L001_I2_001.fastq](https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/data/fig2b/Undetermined_S0_L001_I2_001.fastq.gz)
- [sample_info.csv](https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/data/fig2b/sample_info.csv)

- Its 10 samples share the i5 index N504, and each has its own i7.
- I1 is the 8 bp i7 index; I2 is the 8 bp i5 index, then a 10 bp UMI.

```console
❯ gzip -dc Undetermined_S0_L001_I1_001.fastq.gz | head -n 4
@M03958:36:000000000-B85D5:1:1101:9410:1062 1:N:0:0
NATCTCCT
+
#8BCCGGG
❯ gzip -dc Undetermined_S0_L001_I2_001.fastq.gz | head -n 4
@M03958:36:000000000-B85D5:1:1101:9410:1062 2:N:0:0
NGAGTAGAGGATTTTTGT
+
#8ACCGGGGGGGGGGGGG
```

Build a sample sheet and a tag file per index from the run's `sample_info.csv`:

```bash
awk -F , 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; print "i7\ti5\tsample"; next }
  { print $c["index_I1"] "\t" $c["index_I2"] "\t" $c["index_I1"] "_" $c["index_I2"] }' sample_info.csv > samples.tsv
awk -F , 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; print "id\tseq"; next }
  !seen[$c["index_I1"]]++ { print $c["index_I1"] "\t" $c["barcode_I1"] }' sample_info.csv > i7.tsv
awk -F , 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; print "id\tseq"; next }
  !seen[$c["index_I2"]]++ { print $c["index_I2"] "\t" $c["barcode_I2"] }' sample_info.csv > i5.tsv
```

The first rows of `samples.tsv`:

```tsv
i7	i5	sample
N701	N504	N701_N504
N702	N504	N702_N504
…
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

```bash
squint --tags -n 1 bam/N702_N504.unmapped.bam
```

<img src="recipes/img/uditas.svg" width="100%" alt="squint's card for the first read pair of sample N702_N504: R1 and R2 with their quality strips, both with the UMI in RX and its qualities in QX, and the read group N702_N504.">

- Each index group searches only its own index read and corrects one substitution.
- A read goes to the sheet row that holds both its indexes; its UMI goes to RX, with qualities in QX.
- 20,000 of 20,000 reads were assigned, checked against UDiTaS's `demultiplex()` rules in [uditas_helpers.py](https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/uditas/uditas_helpers.py).
- unmux makes the same call as those rules on all 20,000 reads.
- UDiTaS masks bases below Q12 to N before matching; unmux does not, and no call here changes.
- Where two barcodes are one mismatch from a read, UDiTaS takes the first, and unmux leaves it unassigned.
- The i7 barcodes here are at least 4 substitutions apart, so no read is one mismatch from two.

fqtk 0.5.0 reads the barcodes at fixed positions, and each sample's two indexes joined in one column:

```bash
awk 'BEGIN { print "sample_id\tbarcode" } FNR == 1 { next }
  FILENAME == "i7.tsv" { i7[$1] = $2; next } FILENAME == "i5.tsv" { i5[$1] = $2; next }
  { print $3 "\t" i7[$1] i5[$2] }' i7.tsv i5.tsv samples.tsv > fqtk.samples.tsv
head -n 3 fqtk.samples.tsv
```

```tsv
sample_id	barcode
N701_N504	ATTCCGCTAGAGTAGA
N702_N504	GCATGATCAGAGTAGA
```

```bash
fqtk demux \
  --inputs Undetermined_S0_L001_R1_001.fastq.gz Undetermined_S0_L001_R2_001.fastq.gz \
    Undetermined_S0_L001_I1_001.fastq.gz Undetermined_S0_L001_I2_001.fastq.gz \
  --read-structures +T +T 8B 8B+M \
  --sample-metadata fqtk.samples.tsv \
  --max-mismatches 2 --min-mismatch-delta 1 \
  --umi-in-name false \
  --output fqtk
```

- fqtk counts mismatches over the joined barcode, so `--max-mismatches 2` admits one in each index.
- `--min-mismatch-delta 1` takes the best sample when it beats the next by one, as `mode=nearest` does.
- With `--umi-in-name false` the read names stay as they are, so each read can be matched with unmux's.

| Reads | these settings | fqtk's defaults |
| --- | ---: | ---: |
| Same call from both | 20,000 | 19,828 |
| Different calls | 0 | 0 |
| A call from unmux only | 0 | 172 |
| A call from fqtk only | 0 | 0 |
| No call from either | 0 | 0 |

- With these settings fqtk makes unmux's call on all 20,000 reads.
- They would also admit two mismatches in one index, which unmux does not; no read here has that.
- fqtk's defaults, one mismatch and a lead of two, leave unmatched the 172 reads with a mismatch in each index.

How unmux expresses fqtk's settings:

| fqtk | unmux |
| --- | --- |
| `--read-structures`, with `B` for the barcode bases of each read | a group's `loc`, such as `i7::loc=2:0:8` |
| `--sample-metadata`, each sample's barcodes joined | `--sample-sheet`, a column per group, and a tag file per group |
| `--max-mismatches`, over all the barcode bases | `dist`, for each group, or over joined streams with `match=` |
| `--min-mismatch-delta` | `mode=nearest`, the default, with `delta`, 1 unless set |
| `M` segments, the UMI | `--extract` and `--tag "RX=umi"` |
| `T` segments, written to one FASTQ per sample and read | `--template` and `--out` |
| `--unmatched-prefix` | `--unassigned` |
| `demux-metrics.txt` | `--metrics-per-sample` and `--metrics-summary` |
| IUPAC codes in expected barcodes | IUPAC codes in tags |
| `--header-format illumina` and `--umi-in-name` | no equivalent |

- fqtk can write bcl2fastq-style headers, with the barcode in the comment and the UMI in the read name.
- unmux writes the barcode and UMI as SAM tags instead, in the record or in the FASTQ comment.

### 8. Undetermined reads and a PhiX bin

Keep the reads that match no sample, as `bcl-convert` writes Undetermined files, and bin spike-ins such as PhiX.

**Data:** a lane pooled from three real runs, so the origin of every read is known:

- the 20,000 fig2b reads of [recipe 7](#7-dual-index-demultiplexing-with-a-sample-sheet);
- the first 5,000 reads of the fig2c run, whose i5 the fig2b sheet lacks ([Undetermined_S0_L001_R1_001.fastq](https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/data/fig2c/Undetermined_S0_L001_R1_001.fastq.gz));
- 2,000 read pairs of the PhiX control run [SRR27862880](https://www.ncbi.nlm.nih.gov/sra/SRR27862880), fetched with fg-sra:

```bash
fg-sra fastq --min-spot-id 1 --max-spot-id 2000 --r1 SRR27862880_1.fastq --r2 SRR27862880_2.fastq --defline '$sn $ri:N:0:$sg' SRR27862880
```

- SRA kept the PhiX run's index only in its spot group, `GGGGGGGG+AGATCTCG`, so its I1 and I2 are built from it.

The PhiX tags are 24-mers taken every 12 bases of the PhiX174 genome, [NC_001422.1](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001422.1&rettype=fasta&retmode=text):

```bash
awk '!/^>/ { seq = seq $0 } END { print "id\tseq"
  for (i = 1; i + 23 <= length(seq); i += 12) print "phix_" i "\t" substr(seq, i, 24) }' NC_001422.1.fasta > phix.tsv
```

The first rows of `phix.tsv`:

```tsv
id	seq
phix_1	GAGTTTTATCGCTTCCATGACGCA
phix_13	TTCCATGACGCAGAAGTTAACACT
…
```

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
  --metrics-per-sample metrics.per_sample.tsv \
  --metrics-summary metrics.summary.tsv \
  --metrics-unassigned metrics.unassigned.tsv
```

```bash
for f in removed/*.fastq.gz fastq/Undetermined.*.fastq.gz; do
  echo "$f $(gzip -dc "$f" | wc -l | awk '{print $1 / 4}')"
done
```

```text
removed/PhiX.0.fastq.gz 2003
removed/PhiX.1.fastq.gz 2003
removed/PhiX.2.fastq.gz 2003
removed/PhiX.3.fastq.gz 2003
fastq/Undetermined.0.fastq.gz 5000
fastq/Undetermined.1.fastq.gz 5000
fastq/Undetermined.2.fastq.gz 5000
fastq/Undetermined.3.fastq.gz 5000
```

```console
❯ cat metrics.unassigned.tsv
pool	reason	group	stream	reads	frac_of_pool
lane1	no_sample			5000	0.185185
```

- The `phix` group looks for the 24-mers on either strand of R1, and `--remove` bins the reads it matches.
- A rule on a whole group removes a read on any match within `dist`, even where two tags tie.
- The `--unassigned` pattern keeps the reads that match no sample, one file per input with `%source`.
- The PhiX bin holds all 2,000 PhiX pairs and 3 UDiTaS pairs, 1 exact and 2 one substitution off.
- Two or more tags tie for the closest in 1,995 of the binned pairs.
- Undetermined holds the other 5,000 fig2c pairs, and the samples the other 19,997 fig2b pairs.
- With `dist=0` in the `phix` group, the bin takes 1,994 PhiX pairs and 0 others.
- With `minFindsPerGroup=1` on both index groups, the metrics give i7 for 2,333 pairs and i5 for 2,667.
- Pass the `--out` pattern itself to `--unassigned` to keep unassigned reads in the `--out` files.

### 9. Inline barcodes into unmapped BAMs

Demultiplex reads by an inline barcode at their start, as in RAD-seq, and trim it off.

**Data:** 250 reads of each of 32 RAD-seq runs of ground beetles, study [DRP001067](https://www.ncbi.nlm.nih.gov/bioproject/PRJDB2148) (Takahashi et al. 2014).

- Each run is one sample, so the sample of every read is known.
- Each 101 bp read starts with the sample's 5 bp barcode and the PstI site remnant TGCAG.
- The barcodes are those of each run's BioSample record, at least 3 substitutions apart.

```bash
for run in DRR0219{59..90}; do
  fg-sra fastq --min-spot-id 1 --max-spot-id 250 --unpaired "$run.fastq" "$run"
done
```

The first rows of `barcodes.tsv`:

```tsv
id	seq
CR01	AAAAA
CR02	AACCC
…
```

```console
❯ gzip -dc pool.fastq.gz | head -n 2
@DRR021959.1
AAGAATGCAGGATATGGGATACAGACTCAGCCTTGTCGCAACCCGCACGGCACATCCGCTGCTCTGCTGGATTGCTGGGGAGTCCCCTGCATGGGAGGTTA
```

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

A read whose barcode had one substitution:

```bash
samtools view -h bam/CR01.unmapped.bam | grep -e '^@' -e '^DRR021959.1[[:space:]]' | squint --tags
```

<img src="recipes/img/inline.svg" width="100%" alt="squint's card for read DRR021959.1: its 96 bases after the barcode, starting with the PstI remnant, then the barcode as read in BC with its qualities and the read group CR01.">

- The `site` group requires the remnant right after the barcode; the insert keeps it, as RAD pipelines expect.
- BC and QT keep the barcode as read, here DRR021959.1's, corrected to CR01.
- All 8,000 reads went to their run's sample, and 8,000 carry the remnant exactly.
- The submitter split these runs allowing one substitution, so no read has more errors than `dist=1` corrects.
- With `dist=0`, 7,829 reads are assigned and the 171 with a substitution in the barcode are not.

The same pool through fqtk 0.5.0, with one mismatch and a lead of one, as `dist=1` and `mode=nearest` ask:

```bash
awk 'BEGIN { print "sample_id\tbarcode" } NR > 1 { print $1 "\t" $2 }' barcodes.tsv > fqtk.samples.tsv
fqtk demux \
  --inputs pool.fastq.gz \
  --read-structures 5B+T \
  --sample-metadata fqtk.samples.tsv \
  --max-mismatches 1 --min-mismatch-delta 1 \
  --output fqtk
```

| Reads | fqtk |
| --- | ---: |
| Same call from both | 8,000 |
| Different calls | 0 |
| A call from unmux only | 0 |
| A call from fqtk only | 0 |
| No call from either | 0 |

- fqtk makes unmux's call on all 8,000 reads; [recipe 7](#7-dual-index-demultiplexing-with-a-sample-sheet) maps its settings to unmux's.
- fqtk reads the barcode from a fixed read structure and has no check like the `site` group's.

## UMIs and duplex sequencing

UMIs into the RX tag for duplex consensus calling, on reads from the nf-core/fastquorum tests.

### 10. Random duplex UMIs into RX

Move the UMI at the start of each read into one RX tag, R1's first, and trim it off, as fgbio expects.

**Data:** the 9,901 read pairs of SRR6109255 in the nf-core/fastquorum test set:

- [SRR6109255_1.fastq.gz](https://raw.githubusercontent.com/nf-core/test-datasets/2ca9f8176f1f40ec1124c5182c58524766c95411/testdata/fastqs/tiny/SRR6109255_1.fastq.gz)
- [SRR6109255_2.fastq.gz](https://raw.githubusercontent.com/nf-core/test-datasets/2ca9f8176f1f40ec1124c5182c58524766c95411/testdata/fastqs/tiny/SRR6109255_2.fastq.gz)
- [samplesheet.tiny.csv](https://raw.githubusercontent.com/nf-core/test-datasets/2ca9f8176f1f40ec1124c5182c58524766c95411/testdata/samplesheets/samplesheet.tiny.csv)

- The sample sheet gives the read structure `10M1S+T 10M1S+T`: a 10 bp UMI and a 1 bp spacer, then the template.
- The spacer is a T in 98.2% of reads.

```console
❯ gzip -dc sampleA_R1.fastq.gz | head -n 4 | cut -c 1-60
@SRR6109255.184 184/1
CGCCATACAATAATACTGAGGAAAAGGGAGCATTAAGATCGGAAGAGCACACGTCTGAAC
+
CCCCCGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG
❯ gzip -dc sampleA_R2.fastq.gz | head -n 4 | cut -c 1-60
@SRR6109255.184 184/2
TAATGCTCCCTTTTCCTCAGTATTATTGTATGGCGAGATCGGAAGAGCGTCGTGTAGGGA
+
CCCCCGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGFGGGGFGGGGG
```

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

<img src="recipes/img/duplex.svg" width="100%" alt="squint's card for the first read pair: both reads with their quality strips, each with the joined UMIs in RX and their qualities in QX.">

- On all 9,901 pairs, RX holds R1's UMI, a hyphen, then R2's, and QX their qualities joined by a space.
- Both reads start after their spacer, at base 11 counting from 0.
- Keep R1's UMI first: a molecule's two strands carry A-B and B-A, and fgbio tells them apart by the order.
- Next, align the reads, restore the tags with fgbio ZipperBams, and group them with `--strategy paired`.

In this sample 870 of the 8,875 UMI pairs also appear swapped, as B-A for an A-B:

```bash
samtools view -f 64 sampleA.unmapped.bam | grep -o 'RX:Z:[^[:space:]]*' | cut -c 6- \
  | sort -u > umi_pairs.txt
awk 'BEGIN { FS = "-" } { print $2 "-" $1 }' umi_pairs.txt | sort | comm -12 - umi_pairs.txt \
  | awk 'END { print NR }'
```

```text
870
```

- They are 435 molecules read from both strands, in 1,042 read pairs, which the paired strategy joins.

fgbio 4.1.1 FastqToBam and fgumi 0.9.0 extract take the sheet's read structure and write the same 9,901 pairs:

```bash
fgbio FastqToBam --input sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --read-structures 10M1S+T 10M1S+T --umi-qual-tag QX \
  --sample sampleA --library sampleA --read-group-id sampleA \
  --output fgbio.unmapped.bam
fgumi extract --inputs sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --read-structures 10M1S+T 10M1S+T --store-umi-quals \
  --sample sampleA --library sampleA --read-group-id sampleA \
  --output fgumi.unmapped.bam
```

| Reads | fgbio FastqToBam | fgumi extract |
| --- | ---: | ---: |
| Same call from both | 9,901 | 9,901 |
| Different calls | 0 | 0 |
| A call from unmux only | 0 | 0 |
| A call from the other tool only | 0 | 0 |
| No call from either | 0 | 0 |

- Only the tag order and the header differ: fgbio and fgumi add `PL:illumina`, and fgbio adds no `@PG`.

How unmux expresses their settings:

| fgbio FastqToBam | fgumi extract | unmux |
| --- | --- | --- |
| `--read-structures`, one per FASTQ, such as `10M1S+T` | the same | an `--extract` for each segment kept, such as `umi1=0:0:10` and `r1=0:11:end` |
| `T`, the template | the same | `--template`, such as `--template r1 r2` |
| `S`, bases to skip | the same | bases that no `--extract` takes |
| `M`, the UMI, into `--umi-tag`, RX by default | `M`, into RX | `--tag "RX=umi1+umi2"`, or any other tag |
| several `M` segments joined with `-` | the same | joined with `-`, or another separator set with `RX::sep` |
| `--umi-qual-tag QX` | `--store-umi-quals`, into QX | QX by default with RX, left out with `RX::qual=none` |
| `B`, the sample barcode, into BC, with QT from `--store-sample-barcode-qualities` | the same | `--tag "BC=bc"`, with QT by default |
| `C`, the cell barcode, into `--cell-tag`, CB by default, with `--cell-qual-tag` | `C`, into CB, with CY from `--store-cell-quals` | `--tag "CB=cb"`, with CY by default |
| `--extract-umis-from-read-names` | the same | no equivalent |
| no equivalent | `--annotate-read-names`, the UMIs added to each read name | no equivalent |

- fgbio and fgumi can take a UMI from the read name; unmux takes UMIs from the bases only.
- unmux can also correct UMIs to a list as it reads them, as in [recipe 11](#11-fixed-duplex-umis-corrected-to-a-list).

### 11. Fixed duplex UMIs corrected to a list

Correct each read's UMI to a fixed list, as for IDT xGen cfDNA, keeping the UMIs as read in OX.

**Data:** the nf-core/fastquorum test set for fixed UMIs, and the UMI list:

- [synthetic_nonrandom_umi_1.fastq.gz](https://raw.githubusercontent.com/nf-core/test-datasets/2ca9f8176f1f40ec1124c5182c58524766c95411/testdata/fastqs/synthetic-nonrandom-umi/synthetic_nonrandom_umi_1.fastq.gz)
- [synthetic_nonrandom_umi_2.fastq.gz](https://raw.githubusercontent.com/nf-core/test-datasets/2ca9f8176f1f40ec1124c5182c58524766c95411/testdata/fastqs/synthetic-nonrandom-umi/synthetic_nonrandom_umi_2.fastq.gz)
- [idt-xgen-cfdna-umis.txt](https://raw.githubusercontent.com/nf-core/test-datasets/2ca9f8176f1f40ec1124c5182c58524766c95411/testdata/umis/idt-xgen-cfdna-umis.txt)
- [samplesheet.nonrandom.csv](https://raw.githubusercontent.com/nf-core/test-datasets/2ca9f8176f1f40ec1124c5182c58524766c95411/testdata/samplesheets/samplesheet.nonrandom.csv)

- Its 9,901 pairs are those of [recipe 10](#10-random-duplex-umis-into-rx), with each read's first 11 bases replaced by an 8 bp UMI.
- Each UMI is one of the 32 IDT xGen cfDNA UMIs or, in 1,999 of the 19,802 reads, one substitution away.
- The read structure is `8M+T 8M+T`: an 8 bp UMI, then the template.

```console
❯ gzip -dc sampleA_R1.fastq.gz | head -n 4 | cut -c 1-60
@SRR6109255.184 184/1
GATGTGTGAATACTGAGGAAAAGGGAGCATTAAGATCGGAAGAGCACACGTCTGAACTCC
+
IIIIIIIIGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG
```

Number the list's UMIs to give it the `id` and `seq` columns unmux reads:

```bash
awk 'BEGIN { print "id\tseq" } { print NR "\t" $1 }' idt-xgen-cfdna-umis.txt > umis.tsv
```

The first rows of `umis.tsv`:

```tsv
id	seq
1	GAGACGAT
2	TTCCAAGG
…
```

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --group "umi1=umis.tsv" --group "umi1::loc=0:0:8,dist=1" \
  --group "umi2=umis.tsv" --group "umi2::loc=1:0:8,dist=1" \
  --extract "fixed1=@umi1" --extract "fixed2=@umi2" \
  --extract "seen1=0:0:8" --extract "seen2=1:0:8" \
  --extract "r1=0:8:end" --extract "r2=1:8:end" \
  --template r1 r2 \
  --tag "RX=fixed1+fixed2" --tag "RX::qual=none" \
  --tag "OX=seen1+seen2" \
  --out sampleA.unmapped.bam
```

A pair whose R1 UMI had one substitution:

```bash
samtools view -h sampleA.unmapped.bam | grep -e '^@' -e '^SRR6109255.1031[[:space:]]' | squint --tags
```

<img src="recipes/img/duplex_fixed.svg" width="100%" alt="squint's card for read pair SRR6109255.1031: both reads, each with the corrected UMIs in RX and the UMIs as read in OX, with their qualities in BZ.">

- On all 9,901 pairs RX holds the two list UMIs, and OX the bases as read, with their qualities in BZ.
- 989 R1 UMIs and 1,010 R2 UMIs had one substitution and were corrected.
- Every UMI here is within one substitution of the list, so no pair is left uncorrected.

To see what happens to a UMI that cannot be corrected, allow none (`dist=0`):

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --group "umi1=umis.tsv" --group "umi1::loc=0:0:8,dist=0" \
  --group "umi2=umis.tsv" --group "umi2::loc=1:0:8,dist=0" \
  --extract "fixed1=@umi1" --extract "fixed2=@umi2" \
  --extract "seen1=0:0:8" --extract "seen2=1:0:8" \
  --extract "r1=0:8:end" --extract "r2=1:8:end" \
  --template r1 r2 \
  --tag "RX=fixed1+fixed2" --tag "RX::qual=none" \
  --tag "OX=seen1+seen2" \
  --out sampleA.exact.bam
```

```bash
samtools view -c -f 64 sampleA.exact.bam
samtools view -c -f 64 -d RX sampleA.exact.bam
```

```text
9901
8000
```

- The 1,901 pairs with a substitution in either UMI are written with OX and BZ but no RX.
- A tag is left out when any stream in it is missing.
- To set such pairs aside, add `minFindsPerGroup=1` to both groups and give `--unassigned`.

With `dist=2`, a read can be two substitutions from two list UMIs, and unmux warns about each such pair:

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --group "umi1=umis.tsv" --group "umi1::loc=0:0:8,dist=2" \
  --group "umi2=umis.tsv" --group "umi2::loc=1:0:8,dist=2" \
  --extract "fixed1=@umi1" --extract "fixed2=@umi2" \
  --extract "seen1=0:0:8" --extract "seen2=1:0:8" \
  --extract "r1=0:8:end" --extract "r2=1:8:end" \
  --template r1 r2 \
  --tag "RX=fixed1+fixed2" --tag "RX::qual=none" \
  --tag "OX=seen1+seen2" \
  --out sampleA.dist2.bam
```

```text
[WARN  unmux::demux] group `umi1`: tags `GAGACGAT` and `CGCATGAT` can both match one read within dist=2 (the bases `CGGACGAT` match both); mode=nearest leaves ambiguous reads unassigned unless delta separates them
…
[WARN  unmux::demux] group `umi1`: 59 more pairs of tags can both match one read within dist=2; mode=nearest leaves ambiguous reads unassigned unless delta separates them
[WARN  unmux::demux] group `umi2`: tags `GAGACGAT` and `CGCATGAT` can both match one read within dist=2 (the bases `CGGACGAT` match both); mode=nearest leaves ambiguous reads unassigned unless delta separates them
…
[WARN  unmux::demux] group `umi2`: 59 more pairs of tags can both match one read within dist=2; mode=nearest leaves ambiguous reads unassigned unless delta separates them
```

- The 32 UMIs are at least 3 substitutions apart, so `dist=1` corrects without ties.
- With `dist=2`, 69 pairs of list UMIs can tie; unmux lists 10 per group and counts the rest.
- Under `mode=nearest`, a UMI is corrected only when its nearest list UMI is `delta` closer than the next.
- No UMI here ties: the 221 two from a second list UMI are nearer the first, so records match `dist=1`.

fgbio 4.1.1 CorrectUmis and fgumi 0.9.0 correct correct UMIs already in RX, so first write the UMIs as read:

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --extract "seen1=0:0:8" --extract "seen2=1:0:8" \
  --extract "r1=0:8:end" --extract "r2=1:8:end" \
  --template r1 r2 \
  --tag "RX=seen1+seen2" \
  --out sampleA.raw.bam
```

Then correct them with one mismatch and a lead of one, as `dist=1` and `mode=nearest` allow:

```bash
fgbio CorrectUmis --input sampleA.raw.bam --output fgbio.corrected.bam --rejects fgbio.rejects.bam \
  --umi-files idt-xgen-cfdna-umis.txt --max-mismatches 1 --min-distance 1
fgumi correct --input sampleA.raw.bam --output fgumi.corrected.bam --rejects fgumi.rejects.bam \
  --umi-files idt-xgen-cfdna-umis.txt --max-mismatches 1 --min-distance 1
```

And again with no mismatch, beside a `minFindsPerGroup=1` run of unmux:

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --group "umi1=umis.tsv" --group "umi1::loc=0:0:8,dist=0,minFindsPerGroup=1" \
  --group "umi2=umis.tsv" --group "umi2::loc=1:0:8,dist=0,minFindsPerGroup=1" \
  --extract "fixed1=@umi1" --extract "fixed2=@umi2" \
  --extract "seen1=0:0:8" --extract "seen2=1:0:8" \
  --extract "r1=0:8:end" --extract "r2=1:8:end" \
  --template r1 r2 \
  --tag "RX=fixed1+fixed2" --tag "RX::qual=none" \
  --tag "OX=seen1+seen2" \
  --out sampleA.kept.bam \
  --unassigned sampleA.aside.bam
fgbio CorrectUmis --input sampleA.raw.bam --output fgbio.exact.bam --rejects fgbio.exact.rejects.bam \
  --umi-files idt-xgen-cfdna-umis.txt --max-mismatches 0 --min-distance 1
fgumi correct --input sampleA.raw.bam --output fgumi.exact.bam --rejects fgumi.exact.rejects.bam \
  --umi-files idt-xgen-cfdna-umis.txt --max-mismatches 0 --min-distance 1
```

| Reads | CorrectUmis, one mismatch | fgumi correct, one mismatch | CorrectUmis, no mismatch | fgumi correct, no mismatch |
| --- | ---: | ---: | ---: | ---: |
| Same call from both | 9,901 | 9,901 | 8,000 | 8,000 |
| Different calls | 0 | 0 | 0 | 0 |
| A call from unmux only | 0 | 0 | 0 | 0 |
| A call from the other tool only | 0 | 0 | 0 | 0 |
| No call from either | 0 | 0 | 1,901 | 1,901 |

- With one mismatch both make unmux's call on all 9,901 pairs and reject none.
- With no mismatch both reject the 1,901 pairs unmux sets aside and give the other 8,000 unmux's RX.

```bash
for f in sampleA.aside.bam fgbio.exact.rejects.bam fgumi.exact.rejects.bam; do
  echo "$f $(samtools view -c -f 64 "$f")"
done
```

```text
sampleA.aside.bam 1901
fgbio.exact.rejects.bam 1901
fgumi.exact.rejects.bam 1901
```

- CorrectUmis and fgumi write OX only on the 1,901 pairs they corrected; this recipe writes OX on every pair.
- They leave the UMI qualities in QX, which unmux writes as BZ, the quality tag of OX.

How unmux expresses their settings:

| fgbio CorrectUmis | fgumi correct | unmux |
| --- | --- | --- |
| `--umi-files`, one UMI per line, or `--umis` | the same | a tag file with `id` and `seq` columns, or an inline set such as `{AAC,ACG}` |
| `--umi-tag`, the tag to correct, RX by default | `--target umi` for RX, or `barcode` for BC | a group for the bases of each UMI in the read, such as `umi1::loc=0:0:8` |
| the UMIs of a hyphenated RX, split apart and each corrected | the same | one group per UMI, joined by `--tag "RX=fixed1+fixed2"` |
| `--max-mismatches`, for each UMI | the same, 2 by default | `dist`, for each group, 0 by default |
| `--min-distance`, how many more mismatches the next-best UMI must have | the same | `delta` under `mode=nearest`, 1 by default, counted only against list UMIs within `dist` |
| a no-call counts as a mismatch | the same | an N in the read counts as a substitution |
| `--rejects`, the pairs with a UMI it could not correct | the same | `minFindsPerGroup=1` and `--unassigned`; without them such a pair is written with no RX |
| OX, the UMIs as read, on corrected records, unless `--dont-store-original-umis` | the same, unless `--dont-store-original` | `--tag "OX=seen1+seen2"`, on every record, with BZ |
| `--metrics`, the reads of each UMI | the same | no equivalent |
| `--min-corrected`, a failure when too few reads are kept | the same | no equivalent |

- At 1, `--min-distance` and `delta` agree; above it, `--min-distance` weighs the next list UMI however far it is.
- At `--min-distance 2` they reject 221 pairs two from a second UMI; `dist=1,delta=2` keeps all 9,901.
- They correct UMIs already in a BAM, so they can run after alignment and count each UMI's reads.
- unmux corrects each UMI as it reads it.

## Single cell

Cell barcodes and UMIs into SAM tags, from 10x Chromium, split-pool, antibody-tag, and inDrop libraries.

### 12. 10x Chromium cell barcodes and UMIs

Correct 10x cell barcodes to the 737,280-barcode v2 keeplist and tag each read's UMI.

**Data:** the 100,000 10x v2 read pairs of the nf-core/scrnaseq test set, and the 10x v2 keeplist:

- [S10_L001_R1_001.fastq.gz](https://raw.githubusercontent.com/nf-core/test-datasets/d934d6e8367fe2626184496b1889671cf2b02dab/testdata/S10_L001_R1_001.fastq.gz)
- [S10_L001_R2_001.fastq.gz](https://raw.githubusercontent.com/nf-core/test-datasets/d934d6e8367fe2626184496b1889671cf2b02dab/testdata/S10_L001_R2_001.fastq.gz)
- [10xv2_whitelist.txt](https://raw.githubusercontent.com/nf-core/test-datasets/d934d6e8367fe2626184496b1889671cf2b02dab/reference/kallisto/10xv2_whitelist.txt)

- R1 holds a 16 bp cell barcode and a 10 bp UMI; R2 holds the cDNA.

Number the keeplist's barcodes to give it the `id` and `seq` columns unmux reads:

```bash
awk 'BEGIN { print "id\tseq" } { print NR "\t" $1 }' 10xv2_whitelist.txt > cells.tsv
```

The first rows of `cells.tsv`:

```tsv
id	seq
1	AAACCTGAGAAACCAT
2	AAACCTGAGAAACCGC
…
```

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

A read with no keeplist barcode within one substitution, then one whose barcode was corrected:

```bash
samtools view -h sampleA.unmapped.bam | grep -E -e '^@' -e '^(A00111:245:HGKNTDMXX:1:1101:13241:1000|A00111:245:HGKNTDMXX:1:1101:3893:1000)[[:space:]]' | squint --tags
```

<img src="recipes/img/tenx.svg" width="100%" alt="squint's cards for two 10x reads: one with no keeplist barcode near, so no CB, then one whose barcode was corrected, CB beside CR and its quality strip, each with its UMI in UR and UB.">

- CB holds the corrected barcode, CR and CY the barcode as read, and UR, UY, and UB the UMI.
- Of 100,000 reads, 96,512 matched a keeplist barcode exactly, 779 were corrected, and 2,709 have no CB.
- Those 2,709 keep CR, UR, and UB: 2,162 with no keeplist barcode within one substitution and 547 with two or more.
- On every read, CB agrees with the workflow's own lookup, and CR, CY, UR, UB, and UY equal R1's bases.
- unmux does not correct UMIs, so UB holds the bases of UR; tools such as velocyto read UB.
- The read group is `sampleA`, the input names' stem `sampleA_R` less the read marker `R` and the `_` before it.

unmux warns about keeplist barcodes one read can match equally well, which `mode=nearest` leaves uncorrected:

```text
[WARN  unmux::demux] group `cb`: tags `AAACCTGAGAAACCAT` and `AAACCTGAGAAACCGC` can both match one read within dist=1 (the bases `AAACCTGAGAAACCGT` match both); mode=nearest leaves ambiguous reads unassigned unless delta separates them
[WARN  unmux::demux] group `cb`: tags `AAACCTGAGAAACCAT` and `AAACCTGAGAAACCTA` can both match one read within dist=1 (the bases `AAACCTGAGAAACCTT` match both); mode=nearest leaves ambiguous reads unassigned unless delta separates them
[WARN  unmux::demux] group `cb`: tags `AAACCTGAGAAACCAT` and `AAACCTGAGAAACGAG` can both match one read within dist=1 (the bases `AAACCTGAGAAACGAT` match both); mode=nearest leaves ambiguous reads unassigned unless delta separates them
…
[WARN  unmux::demux] group `cb`: at least 990 more pairs (counting stopped at 1000) of tags can both match one read within dist=1; mode=nearest leaves ambiguous reads unassigned unless delta separates them
```

- It lists 10 pairs and counts the rest until it has found 1,000.

### 13. SPLiT-seq barcodes in three rounds

Correct SPLiT-seq's three cell barcodes on R2, join them in `CB`, and tag each read's UMI, as the README does.

**Data:** 10,000 read pairs of SRA run [SRR13948565](https://www.ncbi.nlm.nih.gov/sra/SRR13948565), LR-Split-seq's C2C12_short_1k library (Rebboah et al. 2021).

- The Parse Biosciences v1 kit made it, and R2 has the split-seq-pipeline's chemistry v2 layout.
- R2 holds a 10 bp UMI, round 3, linker 1, round 2, linker 2, and round 1, N the UMI and I a barcode:

```text
NNNNNNNNNNIIIIIIIIGTGGCCGATGTTTCGCATCGGCGTACGACTIIIIIIIIATCCACGTGCTTGAGACTGTGGIIIIIIII
```

The barcodes are the pipeline's published lists:

- [bc_8nt_v2.csv](https://raw.githubusercontent.com/yjzhang/split-seq-pipeline/c3923ea44a94a1fc0effe5ff8e2ca479c0bff934/split_seq/barcodes/bc_8nt_v2.csv)
- [bc_8nt_v1.csv](https://raw.githubusercontent.com/yjzhang/split-seq-pipeline/c3923ea44a94a1fc0effe5ff8e2ca479c0bff934/split_seq/barcodes/bc_8nt_v1.csv)
- [tools.py](https://raw.githubusercontent.com/yjzhang/split-seq-pipeline/c3923ea44a94a1fc0effe5ff8e2ca479c0bff934/split_seq/tools.py)

```bash
fg-sra fastq --min-spot-id 1000001 --max-spot-id 1010000 --r1 SRR13948565_1.fastq --r2 SRR13948565_2.fastq SRR13948565
```

```text
@SRR13948565.1000001
TAATATCTTACTGGCATAGTGGCCGATGTTTCGCATCGGCGTACGACTATCATTCCATCCACGTGCTTGAGACTGTGGCGTGGTTG
+
66AAAEEEEEEEEEEEEEEAAE<AEAAAAEEE/EEEEEEEAEE6EEEEEEAEEEA<<EEEEAEE/AA/EEEEEEAEE/EEEEEEEA
```

Make the two tag files from the published lists:

```bash
awk -F , 'BEGIN { print "id\tseq" } { print "bc" $1 "\t" $2 }' bc_8nt_v2.csv > round1.tags.txt
awk -F , 'BEGIN { print "id\tseq" } { print "bc" $1 "\t" $2 }' bc_8nt_v1.csv > round2_3.tags.txt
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

```bash
squint --tags -n 1 sampleA.unmapped.bam
```

<img src="recipes/img/splitseq.svg" width="100%" alt="squint's card for the first SPLiT-seq record: its cDNA bases over a cycle axis with a quality strip, the corrected cell barcode in CB with its qualities, the read group, and the UMI in RX.">

- CB joins the three corrected barcodes with `-`, and CY their qualities with spaces; RX and QX hold the UMI.
- A read that misses any round fails `minFindsPerGroup=1` and is dropped.
- 7,116 of 10,000 reads were written, each with the CB, CY, RX, and QX of the workflow's own lookup.
- 5,453 of them belong to 546 of the 568 cells split-pipe called in this library ([GSM5169184](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5169nnn/GSM5169184/suppl/GSM5169184_C2C12_short_1k_cell_metadata.csv.gz)).
- The barcodes are at least 4 substitutions apart, so under `mode=nearest` no window is near two.
- Without `--pool`, every record gets `RG:Z:sampleA`, from `sampleA_R`, the input names' stem less its read marker.

unmux warns that 28.8% of the reads were unassigned, the 2,884 that miss a round:

```text
[WARN  unmux::metrics] metrics pool=sampleA: 28.8% of reads were unassigned (>= 20%)
```

- Each round-1 well primes with an oligo-dT and a random-hexamer barcode, so a cell gets two CBs.
- 404 called cells appear under both here; a cell list joins them, as in [recipe 14](#14-keep-the-reads-of-called-cells-with-a-joined-match).

splitcode 0.31.6 reads this layout in its SPLiT-seq tutorial ([tutorials_splitseq.rst](https://raw.githubusercontent.com/pachterlab/splitcode-tutorial/68387770995199a9ac4ccadc25ee2f8e96cd24be/docs/source/tutorials_splitseq.rst)), with these barcode files:

- [r1_R.txt](https://raw.githubusercontent.com/pachterlab/splitcode-tutorial/68387770995199a9ac4ccadc25ee2f8e96cd24be/uploads/splitseq/r1_R.txt)
- [r1_T.txt](https://raw.githubusercontent.com/pachterlab/splitcode-tutorial/68387770995199a9ac4ccadc25ee2f8e96cd24be/uploads/splitseq/r1_T.txt)
- [r2_r3.txt](https://raw.githubusercontent.com/pachterlab/splitcode-tutorial/68387770995199a9ac4ccadc25ee2f8e96cd24be/uploads/splitseq/r2_r3.txt)

Its config.txt:

```text
@extract <output_R2{*}>,1:0<umi[10]>
tags         distances  ids     groups    minFindsG	locations
r1_R.txt$    1          r1_R    round1    1          1,78,86
r1_T.txt$    1          r1_T    round1    1          1,78,86
r2_r3.txt$   1          r2      round2_3  2          1,48,56
r2_r3.txt$   1          r3      round2_3  2          1,10,18
```

```bash
splitcode -c config.txt --nFastqs=2 --select=0 \
--gzip -o output_R1.fastq.gz,unused_R2.fastq.gz R1.fastq.gz R2.fastq.gz
```

- As the tutorial gives it, with one `-o` file, splitcode stops with `Error: Incorrect number of output files`.
- A second `-o` name, whose file stays empty, is the only change; output_R2.fastq.gz then holds the rounds.
- The tutorial's round-1 files hold 192 barcodes, 43 of them among this library's 96.

A second run puts this library's oligo-dT and random-hexamer barcodes in r1_T.txt and r1_R.txt:

```bash
awk -F , '$1 < 48 { print $2 }' bc_8nt_v2.csv > r1_T.txt
awk -F , '$1 >= 48 { print $2 }' bc_8nt_v2.csv > r1_R.txt
```

| Reads | tutorial files | this library's lists |
| --- | ---: | ---: |
| Same call from both | 3,473 | 7,116 |
| Different calls | 6 | 0 |
| A call from unmux only | 3,637 | 0 |
| A call from splitcode only | 211 | 0 |
| No call from either | 2,673 | 2,884 |

- With this library's lists, splitcode makes unmux's call on every read: 7,116 with a CB and 2,884 without.
- With the tutorial's files, 3,628 of the 3,637 reads only unmux calls have a round-1 barcode outside its lists.
- 9 have round-1 bases within one substitution of two of its barcodes, which splitcode matches to neither.
- The 211 reads only splitcode calls hold a tutorial round-1 barcode, 174 exactly, far from this library's.
- The 6 calls that differ agree on rounds 2 and 3.
- Their round 1 is one off this library's barcode and within one of a tutorial barcode, which splitcode takes.

How unmux expresses splitcode's settings:

| splitcode | unmux |
| --- | --- |
| tag files such as `r1_R.txt$`, one tag per line, each its own id (`r1_R-0`, `r1_R-1`, …), in group `round1` | `--group "round1=round1.tags.txt"`, one tag file for both primers, with an `id` column |
| `distances` 1 | `dist=1` |
| `locations` 1,78,86 | `loc=1:78:86` |
| `minFindsG` 1 for round 1, and 2 for rounds 2 and 3 together | `minFindsPerGroup=1` on each round |
| `@extract 1:0<umi[10]>` | `--extract "umi=1:0:10"` and `--tag "RX=umi"` |
| `@extract <output_R2{*}>`, the corrected tags stitched together | `--tag "CB=bc1+bc2+bc3"` |
| `--select=0`, writing R1 only | `--template "cdna"` |
| without `--min-delta`, bases within `distances` of two tags with different ids match neither, even when one is closer | `mode=nearest` with `delta` above `dist`, such as `dist=1,delta=2` |
| `--min-delta N-1`, which takes the closest tag when the error counts of any two of the tags the bases match differ by more than N-1, so among three or more it can take one of two that tie | `mode=nearest` with `delta=N`, which takes the best match when it beats the runner-up by at least N; the default, `delta=1`, corresponds to `--min-delta 0` |
| each start position judged on its own, from left to right, with the search going on past each match, so two tags that match a wide window at different positions are no tie | closer to `mode=all`, where every match counts and the leftmost of equally close ones wins, than to `mode=nearest`, which compares the matches across the window and leaves a tie unassigned |
| `--keep-grp`, files of tag-group arrangements to keep | `--sample-sheet` |
| `--subs`, such as to turn R barcodes into T barcodes | a `match=` group with a column, as in [recipe 14](#14-keep-the-reads-of-called-cells-with-a-joined-match) |
| `--revcomp` | `bothStrands=true` |
| `next` and `previous`, with the bases between | `next=` |
| `--partial5` and `--partial3` | `partial5` and `partial3` |
| `--qtrim` and `--filter-len` | no equivalent |
| `--assign` and `--mapping`, an ID for each combination of tags | no equivalent |

- splitcode trims bases by quality, filters reads by length, and can give each combination of tags a short ID.
- It also nests configurations and remultiplexes reads.

### 14. Keep the reads of called cells with a joined match

Keep only the reads of cells you have called, and write each cell's name to CB.

**Data:** the SPLiT-seq reads of [recipe 13](#13-split-seq-barcodes-in-three-rounds) and the 568 cells split-pipe called in that library ([GSM5169184](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5169nnn/GSM5169184/suppl/GSM5169184_C2C12_short_1k_cell_metadata.csv.gz)).

- A cell's `cell_barcode` is its round-3 and round-2 barcodes, then its round-1 well.
- A well's oligo-dT and random-hexamer barcodes are rows w and w + 48 of the round-1 list.
- So the list gets a row for each, with the same `cell`:

```bash
gzip -dc GSM5169184_C2C12_short_1k_cell_metadata.csv.gz | awk -F , 'NR == FNR { rt[$1] = $2; next }
  FNR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; print "id\tseq\tcell"; next }
  { cb = $c["cell_barcode"]; w = $c["rnd1_well"]; r3 = substr(cb, 1, 8); r2 = substr(cb, 9, 8)
    print cb "_dT\t" rt[w] r2 r3 "\t" cb; print cb "_hex\t" rt[w + 48] r2 r3 "\t" cb }' bc_8nt_v2.csv - > cells.tsv
```

```console
❯ head -n 3 cells.tsv | column -t
id                       seq                       cell
CAAGGAGCATAGCGAC_22_dT   TACGGTTAATAGCGACCAAGGAGC  CAAGGAGCATAGCGAC_22
CAAGGAGCATAGCGAC_22_hex  CATAGCTAATAGCGACCAAGGAGC  CAAGGAGCATAGCGAC_22
```

```bash
unmux R1.fastq.gz R2.fastq.gz \
  --pool C2C12_short_1k \
  --group "round1=round1.tags.txt" --group "round1::loc=1:78:86,dist=1" \
  --group "round2=round2_3.tags.txt" --group "round2::loc=1:48:56,dist=1" \
  --group "round3=round2_3.tags.txt" --group "round3::loc=1:10:18,dist=1" \
  --group "cells=cells.tsv" \
  --group "cells::match=bc1+bc2+bc3,minFindsPerGroup=1" \
  --extract "bc1=@round1" --extract "bc2=@round2" --extract "bc3=@round3" \
  --extract "name=@cells::cell" \
  --extract "cdna=0:0:end" --extract "umi=1:0:10" \
  --template cdna \
  --tag "CB=name" \
  --tag "RX=umi" \
  --out cells.unmapped.bam \
  --unassigned other.unmapped.bam
```

```bash
squint --tags -n 1 cells.unmapped.bam
```

<img src="recipes/img/match.svg" width="100%" alt="squint's card for the first kept read: its cDNA with a quality strip, then CB holding its cell's name, the read group, and the UMI in RX.">

- A `match=` group looks up the three corrected rounds, joined, in the list, and writes its `cell` column to CB.
- 5,453 reads were kept, of 546 cells, and 4,547 went to other.unmapped.bam, both records of each pair.
- The kept reads are exactly those whose joined barcode is a called cell's, both primers under one name.
- 381 of them needed a correction in some round; `match=` joins each round as corrected.
- Without `minFindsPerGroup=1` on the `match=` group, reads of other barcodes are written too, without a CB.

unmux warns that CB, a column of cells.tsv, has no qualities for CY, and that 45.5% of the reads were unassigned:

```text
[WARN  unmux::grammar] tag `CB` has a column stream, which has no base qualities, so its default quality tag `CY` is left out; set `CB::qual=none` to silence this.
[WARN  unmux::metrics] metrics pool=C2C12_short_1k: 45.5% of reads were unassigned (>= 20%)
```

- The attribute `CB::qual=none` silences the first warning.

### 15. CITE-seq antibody barcodes

Find each antibody barcode in R2, correct it, and tag the record with the antibody's name.

**Data:** the 10,000 antibody read pairs of the 10x 5k anti-CMV T cell set, with its 11 TotalSeq-C antibodies:

- [subsampled_5k_human_antiCMV_T_TBNK_connect_AB_S2_L004_R1_001.fastq.gz](https://raw.githubusercontent.com/nf-core/test-datasets/e8d2f4f2af42cc757ed2448c2398e282e9990235/data/genomics/homo_sapiens/10xgenomics/cellranger/5k_cmvpos_tcells/fastqs/ab/subsampled_5k_human_antiCMV_T_TBNK_connect_AB_S2_L004_R1_001.fastq.gz)
- [subsampled_5k_human_antiCMV_T_TBNK_connect_AB_S2_L004_R2_001.fastq.gz](https://raw.githubusercontent.com/nf-core/test-datasets/e8d2f4f2af42cc757ed2448c2398e282e9990235/data/genomics/homo_sapiens/10xgenomics/cellranger/5k_cmvpos_tcells/fastqs/ab/subsampled_5k_human_antiCMV_T_TBNK_connect_AB_S2_L004_R2_001.fastq.gz)
- [5k_human_antiCMV_T_TBNK_connect_Multiplex_count_feature_reference.csv](https://raw.githubusercontent.com/nf-core/test-datasets/e8d2f4f2af42cc757ed2448c2398e282e9990235/data/genomics/homo_sapiens/10xgenomics/cellranger/5k_cmvpos_tcells/5k_human_antiCMV_T_TBNK_connect_Multiplex_count_feature_reference.csv)

- R1 is a 16 bp cell barcode and the UMI; in R2, the 15 bp antibody barcode follows 10 other bases.

```console
❯ gzip -dc sampleA_R2.fastq.gz | head -n 2
@A00519:1254:HLVWHDSX3:4:1101:3296:1000 2:N:0:AAGGGTTTAC+NGCGTGAGTA
TTCATACTTGTCGCAACTTGATGATGGCAGAGTGAAGGTATAAGTTAGCATAGCGAACAAGCGCACCTTATTAAGATCTGAAGAGAGTCG
```

Give the feature reference the `id` and `seq` columns unmux reads:

```bash
awk -F , 'NR == 1 { print "id\tseq"; next } { print $1 "\t" $5 }' \
  5k_human_antiCMV_T_TBNK_connect_Multiplex_count_feature_reference.csv > antibodies.tsv
```

The first rows of `antibodies.tsv`:

```tsv
id	seq
CD3	CTCATTGTAACTCCT
CD4	TGTTCCCGCTCAACT
…
```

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

```bash
squint --tags -n 1 sampleA.unmapped.bam
```

<img src="recipes/img/cite.svg" width="100%" alt="squint's card for a CITE-seq read: its R2 bases with a quality strip, the cell barcode as read in CR, the corrected antibody barcode in fb, the UMI in UR, and the antibody's name in fx.">

- The stream `@ab::id` writes the matched antibody's `id` to fx as text; fb holds the corrected barcode.
- The tags fb and fx follow Cell Ranger's names for a feature barcode and its feature.

```bash
samtools view sampleA.unmapped.bam | grep -o 'fx:Z:[^[:space:]]*' \
  | sort | uniq -c | awk '{ print $1, $2 }' | sort -k1,1nr -k2,2 | head -n 5
```

```text
2591 fx:Z:CD3
1946 fx:Z:CD8
1524 fx:Z:CD14
646 fx:Z:CD19
620 fx:Z:CD4
```

- 9,460 of 10,000 reads were written: those whose R2 bases 10 to 25 hold a panel barcode within one substitution.
- 9,187 of them hold one exactly, and the panel's barcodes are at least 7 substitutions apart.

### 16. inDrop barcodes at a variable position

Parse inDrop reads, whose second barcode and UMI shift with an 8 to 11 bp first barcode.

**Data:** the first 10,000 read pairs of SRA run [SRR1784313](https://www.ncbi.nlm.nih.gov/sra/SRR1784313), from Klein et al. 2015, sequenced on a MiSeq.

- The cells are mouse ES cells two days after LIF withdrawal ([GSM1599497](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1599497)).
- R1 holds gel barcode 1 (8 to 11 bp), the 22 bp W1 linker, gel barcode 2 (8 bp), a 6 bp UMI, and poly-T.
- R2 holds the cDNA; the barcodes are the inDrops gel barcode lists:

- [gel_barcode1_list.txt](https://raw.githubusercontent.com/indrops/indrops/eeaead84c004a1b279c6e15b8be9b686999c941c/ref/barcode_lists/gel_barcode1_list.txt)
- [gel_barcode2_list.txt](https://raw.githubusercontent.com/indrops/indrops/eeaead84c004a1b279c6e15b8be9b686999c941c/ref/barcode_lists/gel_barcode2_list.txt)

```bash
fg-sra fastq --min-spot-id 1 --max-spot-id 10000 --r1 SRR1784313_1.fastq --r2 SRR1784313_2.fastq SRR1784313
```

W1 starts after 11 bases in read 1 and after 8 in read 67:

```console
❯ gzip -dc sampleA_R1.fastq.gz | paste - - - - | grep -E '^@SRR1784313\.(1|67)[[:space:]]' | cut -f 1,2
@SRR1784313.1	TGAAGGAGCTTGAGTGATTGCTTGTGACGCCTTTGTGGCTATCATTTTTTTTTTT
@SRR1784313.67	TGACCAGTGAGTGATTGCTTGTGACGCCTTGAATCCGCCTCCGATTTTTTTTTTT
```

Make a tag file from each list:

```bash
for n in 1 2; do
  tr -d '\r' < gel_barcode${n}_list.txt | rev | tr ACGT TGCA \
    | awk -v n=$n 'BEGIN { print "id\tseq" } { printf "bc%d-%03d\t%s\n", n, NR, $1 }' > gel_barcode${n}.tsv
done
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

```bash
samtools view -h sampleA.unmapped.bam \
  | grep -E -e '^@' -e '^SRR1784313\.(1|67)[[:space:]]' \
  | squint --tags
```

<img src="recipes/img/indrop.svg" width="100%" alt="squint's cards for inDrop reads 1 and 67: each read's cDNA with a quality strip, then CB joining both barcodes with their qualities, the read group, and the 6 bp UMI in RX.">

- Read 1 has an 11 bp barcode 1, and its barcodes and W1 match exactly.
- Read 67 has an 8 bp barcode 1, and its barcode 2, read as `GAATCCGC`, was corrected to `GAATACGC`.
- The barcode-1 list holds tags of 8 to 11 bp, and `anchor=5p` pins each at base 0.
- Each `next=` link searches the next group just past a match, in a window as wide as its tag.
- The stream `@bc2+0:6` takes the 6 bp just past barcode 2, wherever it falls.
- The inDrops lists give each barcode reverse-complemented, so the loop above turns them around.

```console
❯ samtools view sampleA.unmapped.bam | grep -o 'CB:Z:[ACGT]*' | awk '{ print length($0) - 5 }' | sort -n | uniq -c
2079 8
1511 9
1602 10
1810 11
```

- 7,002 of 10,000 reads were written; the 6,322 whose R1 parses exactly carry that parse's CB and RX.
- RX has 6 bases on every record; 8 reads whose R1 ends inside the UMI are unassigned as `short_stream`.

unmux warns about tag pairs one read can match within one substitution, then the share left unassigned:

```text
[WARN  unmux::demux] group `bc1`: tags `GTTTGTTT` and `GATCGTTT` can both match one read within dist=1 (the bases `GATTGTTT` match both); mode=nearest leaves ambiguous reads unassigned unless delta separates them
…
[WARN  unmux::demux] group `bc1`: 144 more pairs of tags can both match one read within dist=1; mode=nearest leaves ambiguous reads unassigned unless delta separates them
[WARN  unmux::demux] group `bc2`: tags `GTTTGTTT` and `GATCGTTT` can both match one read within dist=1 (the bases `GATTGTTT` match both); mode=nearest leaves ambiguous reads unassigned unless delta separates them
…
[WARN  unmux::demux] group `bc2`: 105 more pairs of tags can both match one read within dist=1; mode=nearest leaves ambiguous reads unassigned unless delta separates them
[WARN  unmux::metrics] metrics pool=sampleA: 30.0% of reads were unassigned (>= 20%)
```

- One read can match both tags of 115 barcode-2 pairs and 154 barcode-1 pairs; it lists 10 of each.
- Of the 2,998 reads unassigned, 30.0%, 2,549 have no W1 within two substitutions after 8 to 11 bases.

## Long reads

Nanopore and PacBio reads: barcodes at both ends, U bases, and tags carried in FASTQ comments.

### 17. Nanopore native barcodes at both ends

Demultiplex Nanopore reads by the native barcode at each end, and trim both barcodes off.

**Data:** 200 reads of each of 24 SRA runs from one MinION flow cell of SARS-CoV-2 ARTIC amplicons ([PRJNA730334](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA730334)).

- The kits were SQK-LSK109 with EXP-NBD104 and EXP-NBD114, in batch VERD6.
- Guppy split the reads into one run per native barcode, so the barcode of every read is known.
- The 4,800 reads are pooled one run after another:

```bash
for run in SRR14560737 SRR14560738 SRR14560739 SRR14560652 SRR14560583 SRR14560584 \
  SRR14560585 SRR14560586 SRR14560587 SRR14560588 SRR14560763 SRR14560764 \
  SRR14560765 SRR14560523 SRR14560525 SRR14560631 SRR14560632 SRR14560633 \
  SRR14560634 SRR14560635 SRR14560769 SRR14560772 SRR14560526 SRR14560531; do
  fg-sra fastq --min-spot-id 1 --max-spot-id 200 --unpaired "$run.fastq" "$run"
done
```

Each tag is a native barcode and its flanks, from dorado ([barcode_kits.cpp](https://raw.githubusercontent.com/nanoporetech/dorado/651980f48c21eb93a5c46c65e1f004136f02c07a/dorado/utils/barcode_kits.cpp)); the sheet wants one at both ends:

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

```bash
samtools import -0 demux/NB14.fastq.gz \
  | grep -e '^@' -e '^SRR14560523\.12[[:space:]]' \
  | squint --tags
```

<img src="recipes/img/nanopore.svg" width="100%" alt="squint's card for read SRR14560523.12 after demultiplexing: the bases between its two barcodes, with a quality strip.">

- The `front` group searches the first 150 bases, and `rear` the last 150 on both strands.
- A budget of 12 edits in a 46 bp tag suits these R9.4.1 reads; `@front..@rear` keeps the bases between.
- 4,748 of 4,800 reads (98.9%) went to their run's barcode and none to another; 52 are unclassified.
- Each trimmed read is cut within the windows: a median of 68 bases off the front and 54 off the rear.
- With `dist=8:8:8`, 4,351 reads go to their run's barcode, none to another, and 449 are unclassified.

With a budget this large, unmux warns about tag pairs one read could match, listing 10 per group:

```text
[WARN  unmux::demux] group `front`: tags `ATTGCTAAGGTTAACACAAAGACACCGACAACTTTCTTCAGCACCT` and `ATTGCTAAGGTTAAACAGACGACTACAAACGGAATCGACAGCACCT` can both match one read within dist=12:12:12 (the bases `ATTGCTAAGGTTAAACAGACGACTACAACAACTTTCTTCAGCACCT` match both); mode=nearest leaves ambiguous reads unassigned unless delta separates them
…
[WARN  unmux::demux] group `front`: 266 more pairs of tags can both match one read within dist=12:12:12; mode=nearest leaves ambiguous reads unassigned unless delta separates them
[WARN  unmux::demux] group `rear`: tags `ATTGCTAAGGTTAACACAAAGACACCGACAACTTTCTTCAGCACCT` and `ATTGCTAAGGTTAAACAGACGACTACAAACGGAATCGACAGCACCT` can both match one read within dist=12:12:12 (the bases `ATTGCTAAGGTTAAACAGACGACTACAACAACTTTCTTCAGCACCT` match both); mode=nearest leaves ambiguous reads unassigned unless delta separates them
…
[WARN  unmux::demux] group `rear`: 266 more pairs of tags can both match one read within dist=12:12:12; mode=nearest leaves ambiguous reads unassigned unless delta separates them
```

- The 150-base windows are over three times as wide as the tags, as long reads need, and draw no window warning.

A trim changes the basecaller's tags, here on the ten modkit reads of [recipe 20](#20-lift-sam-tags-from-fastq-comments-back-onto-records), trimmed by 20 bases:

```bash
unmux modbam.unmapped.bam --out kept.bam
unmux modbam.unmapped.bam --extract "insert=0:20:end" --template insert --out trimmed.bam
samtools view kept.bam | head -n 1 | cut -f 12- | tr '\t' '\n' | cut -d : -f 1 | paste -s -d ' ' -
samtools view trimmed.bam | head -n 1 | cut -f 12- | tr '\t' '\n' | cut -d : -f 1 | paste -s -d ' ' -
```

```text
RG qs ns ts mx ch st du rn f5 sm sd sv mv MM ML
RG qs ns ts mx ch st du rn f5 sm sd sv
```

```text
[WARN  unmux::demux] --template left out per-base tags from 10 records that did not copy a read exactly: MM, ML, mv
```

- Per-base tags such as MM, ML, and mv describe each base, so a record that changes its bases leaves them out.
- Demultiplex without a template to keep the modification calls; the barcodes then stay in the reads.

### 18. PacBio barcode pairs, compared with lima

Demultiplex PacBio HiFi reads by a different barcode at each end, as lima does, and trim both off.

**Data:** the first 1,922 HiFi reads of PacBio's CYP2D6 amplicon set, 22 samples with two barcodes each:

- [prefix.bam](https://downloads.pacbcloud.com/public/dataset/pbAmpliconAnalysis_CYP2D6/workflow_inputs/m64013e_210223_231140.hifi_reads.bam)
- [biosamples.csv](https://downloads.pacbcloud.com/public/dataset/pbAmpliconAnalysis_CYP2D6/workflow_inputs/biosamples.csv)
- [Sequel_96_barcodes_v1.fasta](https://raw.githubusercontent.com/PacificBiosciences/hifi-amplicon-workflow/2964cd1fbddae04243d56914935881cca01f6d13/data/Sequel_96_barcodes_v1.fasta)

- The reads were cut from the first 10 MB of the BAM by an HTTP range request, before lima ran on them.
- Each read starts with a few bases, a barcode, and the M13 primer, and ends with the same for the other barcode.

```bash
curl -sS -A unmux-recipes/1.0 -r 0-9999999 -o prefix.bam https://downloads.pacbcloud.com/public/dataset/pbAmpliconAnalysis_CYP2D6/workflow_inputs/m64013e_210223_231140.hifi_reads.bam
```

Keep the cut's complete records, and build a tag per barcode with its primer and a sheet with each pair both ways:

```bash
samtools view -h prefix.bam 2> /dev/null | samtools view -b -o hifi_reads.bam -
awk -F , 'NR == FNR { if (/^>/) id = substr($0, 2); else seq[id] = $0; next }
  FNR == 1 { print "id\tseq" > "barcodes.tsv"; print "sample\tstart\tend" > "barcode_pairs.tsv"; next }
  { split($1, bc, "--")
    if (!(bc[1] in seen)) { seen[bc[1]]; print bc[1] "\t" seq[bc[1]] "GTAAAACGACGGCCAGT" > "barcodes.tsv" }
    if (!(bc[2] in seen)) { seen[bc[2]]; print bc[2] "\t" seq[bc[2]] "CAGGAAACAGCTATGAC" > "barcodes.tsv" }
    print $2 "\t" bc[1] "\t" bc[2] > "barcode_pairs.tsv"; print $2 "\t" bc[2] "\t" bc[1] > "barcode_pairs.tsv" }' \
  Sequel_96_barcodes_v1.fasta biosamples.csv
```

The first rows of `barcodes.tsv`:

```tsv
id	seq
bc1016	CATAGAGAGATAGTATGTAAAACGACGGCCAGT
bc1056	AGACACACACGCACATCAGGAAACAGCTATGAC
…
```

The first rows of `barcode_pairs.tsv`:

```tsv
sample	start	end
NA02016	bc1016	bc1056
NA02016	bc1056	bc1016
…
```

Run lima 26.2.1 with its HiFi preset for a different barcode at each end:

```bash
lima --hifi-preset ASYMMETRIC --split-named -j 2 --biosample-csv biosamples.csv \
  hifi_reads.bam Sequel_96_barcodes_v1.fasta lima.bam
```

Then run unmux:

```bash
unmux hifi_reads.bam \
  --group "start=barcodes.tsv" \
  --group "start::loc=0:0:60,dist=2:2:3" \
  --group "end=barcodes.tsv" \
  --group "end::loc=0:-60:end,dist=2:2:3,bothStrands=true" \
  --extract "insert=@start..@end" \
  --template insert \
  --sample-sheet barcode_pairs.tsv \
  --out "unmux/%sample.bam" \
  --unassigned unmux/unassigned.bam
```

```bash
squint -n 1 unmux/NA02016.bam
```

<img src="recipes/img/pacbio.svg" width="100%" alt="squint's card for the first read of sample NA02016: its HiFi bases with both barcodes trimmed, over a cycle axis with a quality strip, then the tags PacBio wrote.">

unmux warns about tag pairs one read could match, listing 10 per group, and the share left unassigned:

```text
[WARN  unmux::demux] group `start`: tags `CATAGAGAGATAGTATGTAAAACGACGGCCAGT` and `CGCATGACACGTGTGTGTAAAACGACGGCCAGT` can both match one read within dist=2:2:3 (the bases `CGCATAGAGAGTGTGTGTAAAACGACGGCCAGT` match both); mode=nearest leaves ambiguous reads unassigned unless delta separates them
…
[WARN  unmux::demux] group `start`: 51 more pairs of tags can both match one read within dist=2:2:3; mode=nearest leaves ambiguous reads unassigned unless delta separates them
[WARN  unmux::demux] group `end`: tags `CATAGAGAGATAGTATGTAAAACGACGGCCAGT` and `CGCATGACACGTGTGTGTAAAACGACGGCCAGT` can both match one read within dist=2:2:3 (the bases `CGCATAGAGAGTGTGTGTAAAACGACGGCCAGT` match both); mode=nearest leaves ambiguous reads unassigned unless delta separates them
…
[WARN  unmux::demux] group `end`: 51 more pairs of tags can both match one read within dist=2:2:3; mode=nearest leaves ambiguous reads unassigned unless delta separates them
[WARN  unmux::metrics] metrics pool=hifi_reads: 34.2% of reads were unassigned (>= 20%)
```

Per read, against lima's report (1,261 reads with a sample):

| Call | Reads |
| --- | ---: |
| Same sample from lima and unmux | 1,253 |
| A sample from lima only | 8 |
| A sample from unmux only | 11 |
| No sample from either | 650 |

- The two never call different samples for one read.
- lima's ASYMMETRIC preset removes a read scoring 80 or less; the 11 reads only unmux assigns score 53 to 78.
- unmux needs a tag at both ends; in the 8 reads only lima assigns, `--qc-tag` found one at one end only in all 8.
- There the other end holds no tag within the budget, rather than two that tie, as `minFindsPerGroup=1` shows.
- Of the 650 reads neither assigns, unmux found a tag at one end only in 504 and at neither end in 134.
- lima passed fewer than two barcode regions in 623 of them.
- The other 12 hold two tags but no sample's pair: the same barcode twice in 10 and a pair no sample has in 2.
- lima reports the same barcodes for them.
- One read, of 47 bases, is missing from lima's report.
- Each trimmed read is cut within the windows: a median of 38 bases off the start and 38 off the end.
- Both tools keep the tags PacBio wrote (ec, np, rq, sn, we, ws, zm) on the reads they clip.
- lima adds its own tags, and unmux sets RG to the sample.
- Each cut is a 33-base tag and its pad.

How unmux expresses lima's settings:

| Setting | lima | unmux |
| --- | --- | --- |
| The same barcode at both ends | `--hifi-preset SYMMETRIC`, which sets `--same` | a sheet row with that barcode in both groups, as in [recipe 17](#17-nanopore-native-barcodes-at-both-ends) |
| A different barcode at each end | `--hifi-preset ASYMMETRIC`, which sets `--different` | a sheet row for the pair in each order, since a read can come from either strand |
| The reverse-complemented barcode at the far end | searched by default | `bothStrands=true` on the end group |
| Where to search | `-W` in bases, or `-w` as a multiple of the barcode length | `loc=0:0:N` for the start and `loc=0:-N:end` for the end |
| How well a barcode must fit | `--min-score` and `--min-end-score`, alignment scores out of 100 | `dist`, a budget of substitutions, indels and edits in all |
| How far the best must lead | `--min-score-lead` | `mode=nearest`, the default, with `delta` for a larger lead |
| Sample names and files | `--biosample-csv`, and `--split-named` for a file per barcode pair | `--sample-sheet`, and `--out "%sample.bam"` for a file per sample |
| Barcode removal | clipped by default, kept with `--no-clip` | cut with `--template` and `@start..@end`, kept with no template |
| Read filters | `--min-ref-span`, `--min-scoring-regions` and `--min-length` | no equivalent |
| Finding which barcodes are in use | `--peek-guess` | no equivalent: the sheet lists them |
| Per-read reports | `bc` and `bq` tags, and the `.lima.report` file | `--qc-tag` JSON, and the metrics files |

### 19. Direct RNA reads with U bases to BAM

Store direct RNA reads, which basecallers can write with U for uracil, in an unmapped BAM.

**Data:** a dorado test read written with U, with SAM tags in its FASTQ comment ([fastq_with_us_and_tags.fq](https://raw.githubusercontent.com/nanoporetech/dorado/651980f48c21eb93a5c46c65e1f004136f02c07a/tests/data/bam_reader/fastq_with_us_and_tags.fq)).

```console
❯ head -n 2 direct_rna.fastq | cut -c 1-100
@8623ac42-0956-4692-9a93-bdd99bf1a94e	st:Z:2023-06-22T07:17:48.308+00:00	RG:Z:6a94c5e38fbe36232d63fd
GUUAUGUUAGUCUACCUUGGUUGCAAGUUGUGGUGCUUGCUGGUUUUUGGCUUGAAGUCUGUGUUUGAAAGCCCUGGCCUUCACAACCCAAACUGAAACU
```

```bash
unmux direct_rna.fastq --out direct_rna.bam
```

```bash
squint direct_rna.bam
```

<img src="recipes/img/direct_rna.svg" width="100%" alt="squint's card for the direct RNA read: its bases, stored with T for U, over a cycle axis with a quality strip, then the tags from its FASTQ comment.">

- BAM has no code for U, so all 1,473 U bases are stored as T, as `samtools import` stores them.
- The comment's tags become SAM tags, as in [recipe 20](#20-lift-sam-tags-from-fastq-comments-back-onto-records), and RG:Z becomes the pool.

SAM and FASTQ output keep the U as read:

```bash
unmux direct_rna.fastq --out direct_rna.sam
grep -v '^@' direct_rna.sam | cut -f 10 | cut -c 1-40
unmux direct_rna.fastq --out copy.fastq
head -n 2 copy.fastq | tail -n 1 | cut -c 1-40
```

```text
GUUAUGUUAGUCUACCUUGGUUGCAAGUUGUGGUGCUUGC
GUUAUGUUAGUCUACCUUGGUUGCAAGUUGUGGUGCUUGC
```

- When matching, U in a read or a tag counts as T, so DNA barcodes find RNA reads on either strand.

### 20. Lift SAM tags from FASTQ comments back onto records

Lift SAM tags from FASTQ comments, as `samtools fastq -T` and basecallers write them, back onto records.

**Data:** ten unmapped Nanopore reads with modified-base calls ([bc_anchored_10_reads.unmapped.bam](https://raw.githubusercontent.com/nanoporetech/modkit/5cecc3fb3a9336068d9e3c68d5c08d678153dd2c/tests/resources/bc_anchored_10_reads.unmapped.bam)).

Write them to FASTQ with every tag in the comment:

```bash
samtools fastq -T '*' modbam.unmapped.bam > modbam.fastq
head -n 1 modbam.fastq | tr '\t' '\n' | cut -c 1-60
```

```text
@068ce426-129e-4870-bd34-16cd78edaa43
NM:i:10
MD:Z:16^T45^C13^A0C9G1C2G2G12^G4
RG:Z:5598049b1b3264566b162bf035344e7ec610d608_dna_r10.4.1_e8
qs:i:10
ns:i:1542
ts:i:0
mx:i:4
ch:i:442
st:Z:2022-08-18T14:16:10.445+00:00
du:f:0.3855
rn:i:6335
f5:Z:merged-merged.pod5
sm:f:94.241
sd:f:26.357
sv:Z:quantile
mv:B:c,5,1,0,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,0,0,0,0
MM:Z:C+h?,4,1,11,0,0,2,0,2;C+m?,4,1,11,0,0,2,0,2;
ML:B:C,78,34,67,52,38,53,81,15,27,17,188,203,217,112,163,239
```

```bash
unmux modbam.fastq --out modbam.roundtrip.bam
```

```bash
squint --tags -n 1 modbam.roundtrip.bam
```

<img src="recipes/img/comment_tags.svg" width="100%" alt="squint's card for the first read after the round trip: its bases with a quality strip, then its tags, MM and ML among them, lifted from the FASTQ comment.">

- On all 10 reads the bases, qualities, and tags, MM and ML included, equal the original BAM's.
- RG:Z becomes the pool, as for any input, and NM and MD are left out, as an unmapped record has no alignment.
- A comment that is not a SAM tag, such as Illumina's `1:N:0:ACGT`, is not kept, and a malformed tag stops the run.

## Diagnostics

Ways to see what a run did and why.

### 21. Explain one read's assignment with --qc-tag

Explain where each read went: the option `--qc-tag` writes a JSON summary of its match to a tag, ZS by default.

**Data:** the pooled lane of [recipe 8](#8-undetermined-reads-and-a-phix-bin).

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

A fig2b read whose i7 had one mismatch, a fig2c read, a PhiX read, and a fig2b read the PhiX rule took:

```bash
gzip -dc fastq/N701_N504.R1.fastq.gz | grep '^@M03958:36:000000000-B85D5:1:1101:9622:1073 '
gzip -dc fastq/Undetermined.0.fastq.gz | grep '^@M04856:31:000000000-B34WN:1:1101:17469:1000 '
gzip -dc removed/PhiX.0.fastq.gz | grep '^@A00488:97:HTCHGDSXY:3:1101:1145:1000 '
gzip -dc removed/PhiX.0.fastq.gz | grep '^@M03958:36:000000000-B85D5:1:1101:19685:2435 '
```

```text
@M03958:36:000000000-B85D5:1:1101:9622:1073 ZS:Z:{"v":1,"outcome":"assigned","sample":"N701_N504","sub_sample":null,"groups":[{"g":"i7","tag":"ATTCCGCT","loc":"2:0:8","obs":"NTTCCGCT","sub":1,"ind":0},{"g":"i5","tag":"AGAGTAGA","loc":"3:0:8","obs":"NGAGTAGA","sub":1,"ind":0}]}
@M04856:31:000000000-B34WN:1:1101:17469:1000 ZS:Z:{"v":1,"outcome":"unassigned","reason":"no_sample","groups":[]}
@A00488:97:HTCHGDSXY:3:1101:1145:1000 ZS:Z:{"v":1,"outcome":"removed","rule":"phix","group":"phix","groups":[]}
@M03958:36:000000000-B85D5:1:1101:19685:2435 ZS:Z:{"v":1,"outcome":"removed","rule":"phix","group":"phix","groups":[{"g":"i7","tag":"TTCTCCGT","loc":"2:0:8","obs":"TTCTCCGT","sub":0,"ind":0},{"g":"i5","tag":"AGAGTAGA","loc":"3:0:8","obs":"AGAGTAGA","sub":0,"ind":0},{"g":"phix","tag":"TGCCGCGGATTGGTTTCGCTGAAT","loc":"0:199:223","obs":"ATTCAGCGAAAACAATCCGCGGCA","sub":1,"ind":0,"str":"-"}]}
```

- Each matched group lists its tag, where it matched (`loc`: file, start, and end), the bases, and the edits.
- A `str` field marks a match on the reverse strand, and a removed read gives the `--remove` rule that took it.
- The fig2c read matched neither index, so no sample claims it and its reason is `no_sample`.
- The PhiX read lists no groups: it holds 11 PhiX k-mers exactly, so `mode=nearest` settles on none of them.
- The whole-group rule `--remove phix` still removes it, on any match within `dist`.
- The last read holds one PhiX k-mer within one substitution, and its record says which.
- Such a record shows why a read was removed by mistake.

### 22. Read the metrics files

Read the three metrics files: each sample's reads, the reads no sample got and why, and the totals.

**Data:** the pooled lane of [recipe 8](#8-undetermined-reads-and-a-phix-bin), whose command wrote all three.

```bash
cat metrics.summary.tsv
```

| pool | lane1 |
| --- | --- |
| total_reads | 27000 |
| reads_assigned | 19997 |
| reads_pass_through | 0 |
| reads_unassigned | 5000 |
| reads_removed | 2003 |
| frac_assigned | 0.740630 |
| frac_bases_unextracted | 0.000000 |
| mean_read_len_by_input | 289,289,8,17 |

- A read is a template, here one pair, and each is assigned, passed through, unassigned, or removed.
- The column `frac_assigned` is the assigned share of the reads.
- The column `mean_read_len_by_input` gives each input's mean length, to catch an index read shorter than its tags.

```bash
head -n 4 metrics.per_sample.tsv
```

| pool | sample | sub_sample | reads | frac_of_pool | frac_bases_unextracted |
| --- | --- | --- | --- | --- | --- |
| lane1 | N701_N504 |  | 1763 | 0.065296 | 0.000000 |
| lane1 | N702_N504 |  | 3221 | 0.119296 | 0.000000 |
| lane1 | N703_N504 |  | 2383 | 0.088259 | 0.000000 |

- The column `frac_bases_unextracted` is the share of a sample's bases not in its output, here the index reads.

```bash
cat metrics.unassigned.tsv
```

| pool | reason | group | stream | reads | frac_of_pool |
| --- | --- | --- | --- | --- | --- |
| lane1 | no_sample |  |  | 5000 | 0.185185 |

- The per-sample reads add up to `reads_assigned` (19,997), and the reasons to `reads_unassigned` (5,000).
- With the 2,003 removed, they make up all 27,000 pairs of the pool, and each count equals the pairs in its files.
- A reason of `no_sample` means no sample claimed what the groups matched.
- A group with `minFindsPerGroup` adds rows that give the group and the bound it missed.
- Under `mode=nearest`, a `nearest_tie` row counts reads whose best match tied, as [recipe 24](#24-search-windows-wider-than-their-tags) counts by round.

### 23. The tag-collision check

See how unmux checks each group's tags before it reads a record, and what it refuses.

- It checks each group for pairs of tags that one read can match together within `dist`.
- Under `mode=nearest`, the default, a read that two tags match equally well is left unassigned.
- So under `mode=nearest` such pairs are only warned about.
- Under `mode=all`, such a read would go to one tag by tie-break.
- So `mode=all` refuses a pair that one read can match without an indel.
- A window that none of a group's tags fits in is refused too, as the group could never match.

**Data:** the 10x and SPLiT-seq inputs from [recipe 12](#12-10x-chromium-cell-barcodes-and-umis) and [recipe 13](#13-split-seq-barcodes-in-three-rounds).

With `mode=all`, unmux refuses the 10x command of [recipe 12](#12-10x-chromium-cell-barcodes-and-umis):

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --group "cb=cells.tsv" \
  --group "cb::loc=0:0:16,dist=1,mode=all" \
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

```text
[ERROR unmux] group `cb`: tags `AAACCTGAGAAACCAT` and `AAACCTGAGAAACCGC` can both match one read within dist=1 (the bases `AAACCTGAGAAACCGT` match both); with mode=all this silently mis-assigns reads: separate the tags, lower dist, or remove mode=all to leave such reads unassigned, with warnings that list the colliding pairs
```

- Cell barcodes are not designed to be far apart: some differ in two places, so one error can match both.
- Under `mode=nearest`, as [recipe 12](#12-10x-chromium-cell-barcodes-and-umis) runs it, such a read is left uncorrected, and unmux only warns.

With one indel allowed (`dist=1:1:2`) and `mode=all`, the SPLiT-seq command still runs:

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --group "round1=round1.tags.txt" \
  --group "round1::loc=1:78:86" \
  --group "round1::dist=1:1:2,mode=all" \
  --group "round1::minFindsPerGroup=1" \
  --group "round2=round2_3.tags.txt" \
  --group "round2::loc=1:48:56" \
  --group "round2::dist=1:1:2,mode=all" \
  --group "round2::minFindsPerGroup=1" \
  --group "round3=round2_3.tags.txt" \
  --group "round3::loc=1:10:18" \
  --group "round3::dist=1:1:2,mode=all" \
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

```text
[WARN  unmux::demux] group `round1`: tags `ACTCGTAA` and `AAACGATA` can both match one read within dist=1:1 (the bases `AATCGTA` match both); with mode=all such a read goes to one of the tags by tie-break
…
[WARN  unmux::demux] group `round1`: 813 more pairs of tags can both match one read within dist=1:1; with mode=all such a read goes to one of the tags by tie-break
[WARN  unmux::demux] group `round1`: 823 pairs of tags can match one read only through an indel; remove mode=all to leave such reads unassigned (recommended)
```

- The barcodes are at least 4 substitutions apart, so only an indel brings a read within reach of two.
- Pairs that only an indel brings together are warned about, and each round recommends removing `mode=all`.
- Rounds 2 and 3 warn the same way, and [recipe 24](#24-search-windows-wider-than-their-tags) compares the two modes in wider windows.

The README's SPLiT-seq command with the round-1 window one base short of the barcode, `loc=1:78:85`, is refused:

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --group "round1=round1.tags.txt" \
  --group "round1::loc=1:78:85" \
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

```text
[ERROR unmux] group `round1`: the loc window is at most 7 bp wide, and no tag can match in fewer than 8 bp, so `round1` could never match; widen loc to 8 bp
```

- For each refusal the workflow checks the exit status, the message, and that no file was written.
- For Illumina indexes and other sets designed to be far apart, such a warning means `dist` is too large.

### 24. Search windows wider than their tags

Widen each window by 1 bp so a barcode an indel shifted is still found, and weigh what that costs.

- In a window wider than its tags, a read with an error can match another tag, shifted, as well as its own.
- unmux estimates how often that happens and warns.

**Data:** the SPLiT-seq reads of [recipe 13](#13-split-seq-barcodes-in-three-rounds), of which 2,884 miss a round in the README's windows.

The README's command with each window 1 bp wider on both sides, one indel allowed, and `mode=all`:

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --group "round1=round1.tags.txt" \
  --group "round1::loc=1:77:87" \
  --group "round1::dist=1:1:2,mode=all" \
  --group "round1::minFindsPerGroup=1" \
  --group "round2=round2_3.tags.txt" \
  --group "round2::loc=1:47:57" \
  --group "round2::dist=1:1:2,mode=all" \
  --group "round2::minFindsPerGroup=1" \
  --group "round3=round2_3.tags.txt" \
  --group "round3::loc=1:9:19" \
  --group "round3::dist=1:1:2,mode=all" \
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

```text
[WARN  unmux::demux] group `round1`: the loc window is 2 bp wider than the tags, so for an estimated 15.7% of reads with an error in the barcode another tag matches at a shifted position as closely as the true tag, and the leftmost match wins; remove mode=all
[WARN  unmux::demux] group `round2`: the loc window is 2 bp wider than the tags, so for an estimated 15.7% of reads with an error in the barcode another tag matches at a shifted position as closely as the true tag, and the leftmost match wins; remove mode=all
[WARN  unmux::demux] group `round3`: the loc window is 2 bp wider than the tags, so for an estimated 15.7% of reads with an error in the barcode another tag matches at a shifted position as closely as the true tag, and the leftmost match wins; remove mode=all
```

- The run also prints 36 warnings about tag pairs one read can match only through an indel, as [recipe 23](#23-the-tag-collision-check) explains.

As the warnings advise, the next command sets `mode=nearest`, the default, in each round:

```bash
unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \
  --group "round1=round1.tags.txt" \
  --group "round1::loc=1:77:87" \
  --group "round1::dist=1:1:2,mode=nearest" \
  --group "round1::minFindsPerGroup=1" \
  --group "round2=round2_3.tags.txt" \
  --group "round2::loc=1:47:57" \
  --group "round2::dist=1:1:2,mode=nearest" \
  --group "round2::minFindsPerGroup=1" \
  --group "round3=round2_3.tags.txt" \
  --group "round3::loc=1:9:19" \
  --group "round3::dist=1:1:2,mode=nearest" \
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

- It warns about the same pairs, whose reads it leaves unassigned, but prints no window warning.
- Under `mode=nearest`, a window wider than its tags by twice the indel budget is as wide as unmux advises.

Real reads have no known truth, so the table scores each run against 568 called cells and the README's windows:

| Command | Written, each with a CB | CB of a called cell | Other CB | Unassigned | CB changed from the README windows |
| --- | ---: | ---: | ---: | ---: | ---: |
| README windows, `dist=1` | 7,116 | 5,453 | 1,663 | 2,884 |  |
| 1 bp wider, `dist=1:1:2,mode=all` | 9,238 | 6,266 | 2,972 | 762 | 106 |
| 1 bp wider, `dist=1:1:2,mode=nearest` | 8,168 | 6,159 | 2,009 | 1,832 | 1 |

- Under `mode=all` the wider windows find 813 more reads of called cells.
- But they also change the CB of 106 reads the README's windows assign, and add 1,309 reads of no called cell.
- Under `mode=nearest` they find 706 more reads of called cells, with 1 CB changes and 346 reads of no called cell.
- Each of the 1,070 reads that `mode=all` writes and `mode=nearest` does not ties between tags of a round.
- The `mode=all` run breaks the tie; `mode=nearest` takes no tag, so the round fails its bound, a `nearest_tie`.

unmux counts such reads at the end of the run by round, 1,142 in all, 72 of which `mode=all` leaves unassigned too:

```text
[INFO  unmux::metrics] metrics pool=sampleA: 1,142 reads unassigned as nearest_tie (round1=614, round2=455, round3=73)
```

- Under `mode=nearest`, only a find bound keeps a tied read out.
- Without `minFindsPerGroup=1` on the rounds, all 10,000 reads are written, and the 1,142 that tie have no CB.

## Data sources

Every download is pinned: GitHub files by commit, SRA runs by spot range, and NCBI by version.

| Data | Pinned URL |
| --- | --- |
| SRA run SRR390728, spots 1 to 2,000 | <https://www.ncbi.nlm.nih.gov/sra/SRR390728> |
| UDiTaS fig2b run, R1 (first 20,000 records) | <https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/data/fig2b/Undetermined_S0_L001_R1_001.fastq.gz> |
| UDiTaS fig2b run, R2 (first 20,000 records) | <https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/data/fig2b/Undetermined_S0_L001_R2_001.fastq.gz> |
| UDiTaS fig2b run, I1 (first 20,000 records) | <https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/data/fig2b/Undetermined_S0_L001_I1_001.fastq.gz> |
| UDiTaS fig2b run, I2 (first 20,000 records) | <https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/data/fig2b/Undetermined_S0_L001_I2_001.fastq.gz> |
| UDiTaS fig2b sample sheet | <https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/data/fig2b/sample_info.csv> |
| UDiTaS fig2c run, R1 (first 5,000 records) | <https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/data/fig2c/Undetermined_S0_L001_R1_001.fastq.gz> |
| UDiTaS fig2c run, R2 (first 5,000 records) | <https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/data/fig2c/Undetermined_S0_L001_R2_001.fastq.gz> |
| UDiTaS fig2c run, I1 (first 5,000 records) | <https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/data/fig2c/Undetermined_S0_L001_I1_001.fastq.gz> |
| UDiTaS fig2c run, I2 (first 5,000 records) | <https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/data/fig2c/Undetermined_S0_L001_I2_001.fastq.gz> |
| CHANGE-seq test reads TEST, r1 | <https://raw.githubusercontent.com/tsailabSJ/changeseq/742427fb1ee9e016d247fa263039f1cd349a42cf/test/data/input/TEST.r1.fastq.gz> |
| CHANGE-seq test reads TEST, r2 | <https://raw.githubusercontent.com/tsailabSJ/changeseq/742427fb1ee9e016d247fa263039f1cd349a42cf/test/data/input/TEST.r2.fastq.gz> |
| CHANGE-seq test reads TEST_control, r1 | <https://raw.githubusercontent.com/tsailabSJ/changeseq/742427fb1ee9e016d247fa263039f1cd349a42cf/test/data/input/TEST_control.r1.fastq.gz> |
| CHANGE-seq test reads TEST_control, r2 | <https://raw.githubusercontent.com/tsailabSJ/changeseq/742427fb1ee9e016d247fa263039f1cd349a42cf/test/data/input/TEST_control.r2.fastq.gz> |
| CHANGE-seq read merging, mergeReads() | <https://raw.githubusercontent.com/tsailabSJ/changeseq/742427fb1ee9e016d247fa263039f1cd349a42cf/changeseq/mergeReads.py> |
| SRA runs of BioProject PRJNA730334 batch VERD6, one per native barcode, spots 1 to 200 of each | <https://www.ncbi.nlm.nih.gov/bioproject/PRJNA730334> |
| PacBio pbAmpliconAnalysis_CYP2D6 HiFi reads before lima, first 10 MB | <https://downloads.pacbcloud.com/public/dataset/pbAmpliconAnalysis_CYP2D6/workflow_inputs/m64013e_210223_231140.hifi_reads.bam> |
| PacBio CYP2D6 barcode pairs and samples | <https://downloads.pacbcloud.com/public/dataset/pbAmpliconAnalysis_CYP2D6/workflow_inputs/biosamples.csv> |
| PacBio Sequel 96 barcodes v1 | <https://raw.githubusercontent.com/PacificBiosciences/hifi-amplicon-workflow/2964cd1fbddae04243d56914935881cca01f6d13/data/Sequel_96_barcodes_v1.fasta> |
| splitcode tutorial: SPLiT-seq processing | <https://raw.githubusercontent.com/pachterlab/splitcode-tutorial/68387770995199a9ac4ccadc25ee2f8e96cd24be/docs/source/tutorials_splitseq.rst> |
| splitcode tutorial round-1 random-hexamer barcodes | <https://raw.githubusercontent.com/pachterlab/splitcode-tutorial/68387770995199a9ac4ccadc25ee2f8e96cd24be/uploads/splitseq/r1_R.txt> |
| splitcode tutorial round-1 oligo-dT barcodes | <https://raw.githubusercontent.com/pachterlab/splitcode-tutorial/68387770995199a9ac4ccadc25ee2f8e96cd24be/uploads/splitseq/r1_T.txt> |
| splitcode tutorial round-2 and round-3 barcodes | <https://raw.githubusercontent.com/pachterlab/splitcode-tutorial/68387770995199a9ac4ccadc25ee2f8e96cd24be/uploads/splitseq/r2_r3.txt> |
| SRA runs DRR021959 to DRR021990 of study DRP001067, spots 1 to 250 of each | <https://www.ncbi.nlm.nih.gov/bioproject/PRJDB2148> |
| SRA run SRR13948565, spots 1,000,001 to 1,010,000 | <https://www.ncbi.nlm.nih.gov/sra/SRR13948565> |
| GEO GSM5169184, the cells split-pipe called in SRR13948565 | <https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5169nnn/GSM5169184/suppl/GSM5169184_C2C12_short_1k_cell_metadata.csv.gz> |
| nf-core/test-datasets (modules) 10x antibody reads, read 1 | <https://raw.githubusercontent.com/nf-core/test-datasets/e8d2f4f2af42cc757ed2448c2398e282e9990235/data/genomics/homo_sapiens/10xgenomics/cellranger/5k_cmvpos_tcells/fastqs/ab/subsampled_5k_human_antiCMV_T_TBNK_connect_AB_S2_L004_R1_001.fastq.gz> |
| nf-core/test-datasets (modules) 10x antibody reads, read 2 | <https://raw.githubusercontent.com/nf-core/test-datasets/e8d2f4f2af42cc757ed2448c2398e282e9990235/data/genomics/homo_sapiens/10xgenomics/cellranger/5k_cmvpos_tcells/fastqs/ab/subsampled_5k_human_antiCMV_T_TBNK_connect_AB_S2_L004_R2_001.fastq.gz> |
| nf-core/test-datasets (modules) antibody feature reference | <https://raw.githubusercontent.com/nf-core/test-datasets/e8d2f4f2af42cc757ed2448c2398e282e9990235/data/genomics/homo_sapiens/10xgenomics/cellranger/5k_cmvpos_tcells/5k_human_antiCMV_T_TBNK_connect_Multiplex_count_feature_reference.csv> |
| SRA run SRR1784313, spots 1 to 10,000 | <https://www.ncbi.nlm.nih.gov/sra/SRR1784313> |
| inDrops gel barcode 1 list, 8 to 11 bp | <https://raw.githubusercontent.com/indrops/indrops/eeaead84c004a1b279c6e15b8be9b686999c941c/ref/barcode_lists/gel_barcode1_list.txt> |
| inDrops gel barcode 2 list, 8 bp | <https://raw.githubusercontent.com/indrops/indrops/eeaead84c004a1b279c6e15b8be9b686999c941c/ref/barcode_lists/gel_barcode2_list.txt> |
| SRA run SRR27862880, spots 1 to 2,000 | <https://www.ncbi.nlm.nih.gov/sra/SRR27862880> |
| NCBI RefSeq NC_001422.1, the PhiX174 genome | <https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001422.1&rettype=fasta&retmode=text> |
| UDiTaS demultiplexing rules, demultiplex() | <https://raw.githubusercontent.com/editasmedicine/uditas/658ad062acf2b073dd42523704fae9c71e14bd8a/uditas/uditas_helpers.py> |
| samtools 1.25 test file test/split/split.sam | <https://raw.githubusercontent.com/samtools/samtools/7162950d0988480faeddeb49f03520737e13a9c4/test/split/split.sam> |
| modkit test file tests/resources/fwd_rev_modbase_records.bam | <https://raw.githubusercontent.com/nanoporetech/modkit/5cecc3fb3a9336068d9e3c68d5c08d678153dd2c/tests/resources/fwd_rev_modbase_records.bam> |
| modkit test file tests/resources/bc_anchored_10_reads.unmapped.bam | <https://raw.githubusercontent.com/nanoporetech/modkit/5cecc3fb3a9336068d9e3c68d5c08d678153dd2c/tests/resources/bc_anchored_10_reads.unmapped.bam> |
| nf-core/test-datasets (scrnaseq) 10x v2 read 1 | <https://raw.githubusercontent.com/nf-core/test-datasets/d934d6e8367fe2626184496b1889671cf2b02dab/testdata/S10_L001_R1_001.fastq.gz> |
| nf-core/test-datasets (scrnaseq) 10x v2 read 2 | <https://raw.githubusercontent.com/nf-core/test-datasets/d934d6e8367fe2626184496b1889671cf2b02dab/testdata/S10_L001_R2_001.fastq.gz> |
| nf-core/test-datasets (scrnaseq) 10x v2 barcode keeplist | <https://raw.githubusercontent.com/nf-core/test-datasets/d934d6e8367fe2626184496b1889671cf2b02dab/reference/kallisto/10xv2_whitelist.txt> |
| nf-core/test-datasets (fastquorum) sample sheet for SRR6109255 | <https://raw.githubusercontent.com/nf-core/test-datasets/2ca9f8176f1f40ec1124c5182c58524766c95411/testdata/samplesheets/samplesheet.tiny.csv> |
| nf-core/test-datasets (fastquorum) duplex reads SRR6109255, read 1 | <https://raw.githubusercontent.com/nf-core/test-datasets/2ca9f8176f1f40ec1124c5182c58524766c95411/testdata/fastqs/tiny/SRR6109255_1.fastq.gz> |
| nf-core/test-datasets (fastquorum) duplex reads SRR6109255, read 2 | <https://raw.githubusercontent.com/nf-core/test-datasets/2ca9f8176f1f40ec1124c5182c58524766c95411/testdata/fastqs/tiny/SRR6109255_2.fastq.gz> |
| nf-core/test-datasets (fastquorum) sample sheet for the fixed UMIs | <https://raw.githubusercontent.com/nf-core/test-datasets/2ca9f8176f1f40ec1124c5182c58524766c95411/testdata/samplesheets/samplesheet.nonrandom.csv> |
| nf-core/test-datasets (fastquorum) reads with fixed UMIs, read 1 | <https://raw.githubusercontent.com/nf-core/test-datasets/2ca9f8176f1f40ec1124c5182c58524766c95411/testdata/fastqs/synthetic-nonrandom-umi/synthetic_nonrandom_umi_1.fastq.gz> |
| nf-core/test-datasets (fastquorum) reads with fixed UMIs, read 2 | <https://raw.githubusercontent.com/nf-core/test-datasets/2ca9f8176f1f40ec1124c5182c58524766c95411/testdata/fastqs/synthetic-nonrandom-umi/synthetic_nonrandom_umi_2.fastq.gz> |
| nf-core/test-datasets (fastquorum) IDT xGen cfDNA UMI list | <https://raw.githubusercontent.com/nf-core/test-datasets/2ca9f8176f1f40ec1124c5182c58524766c95411/testdata/umis/idt-xgen-cfdna-umis.txt> |
| split-seq-pipeline ligation barcodes (rounds 2 and 3) | <https://raw.githubusercontent.com/yjzhang/split-seq-pipeline/c3923ea44a94a1fc0effe5ff8e2ca479c0bff934/split_seq/barcodes/bc_8nt_v1.csv> |
| split-seq-pipeline reverse-transcription barcodes (round 1) | <https://raw.githubusercontent.com/yjzhang/split-seq-pipeline/c3923ea44a94a1fc0effe5ff8e2ca479c0bff934/split_seq/barcodes/bc_8nt_v2.csv> |
| split-seq-pipeline read layout (amp_seq, chemistry v2) | <https://raw.githubusercontent.com/yjzhang/split-seq-pipeline/c3923ea44a94a1fc0effe5ff8e2ca479c0bff934/split_seq/tools.py> |
| dorado native barcodes NB01 to NB24 and their flanks | <https://raw.githubusercontent.com/nanoporetech/dorado/651980f48c21eb93a5c46c65e1f004136f02c07a/dorado/utils/barcode_kits.cpp> |
| dorado test read written with U bases | <https://raw.githubusercontent.com/nanoporetech/dorado/651980f48c21eb93a5c46c65e1f004136f02c07a/tests/data/bam_reader/fastq_with_us_and_tags.fq> |

## Regenerating this page

A Snakemake workflow in `docs/recipes/` fetches the inputs, runs every recipe and its checks, and writes this page.

pixi installs the tools it runs, pinned in `pixi.toml` and `pixi.lock`; the lima comparison also needs Docker.

```bash
make -C docs/recipes            # build unmux, run every recipe, and write docs/recipes.md
make -C docs/recipes check      # fail if the page would change
make -C docs/recipes check CACHE=/tmp/cookbook   # the same, from an empty cache
```

Each recipe has its own target, such as `results/uditas.json`, to run it and what it depends on:

```bash
pixi run snakemake --cores 8 results/uditas.json
```

- Its commands are in `rules/`, its checks in `scripts/checks/`, and its prose in `templates/`.
- A failed check stops the run and gives the recipe.
- The page also fails if an unmux command of the README's Quick Start or Examples is missing from it.

## Concordance at a glance

Each row counts, read by read, how unmux's calls compare with another tool's or with the truth.

A call is the sample, cell barcode, UMI, or record each side gives a read; a read pair counts once.

| Recipe | Compared with | Reads compared | Same call | Different call | unmux only | Other only | Neither | Agreement | Main reason for differences |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| [2](#2-paired-fastq-to-an-unmapped-bam) | samtools import | 2,000 | 2,000 | 0 | 0 | 0 | 0 | 100% | none; with `-r` for the read group |
| [2](#2-paired-fastq-to-an-unmapped-bam) | fgbio 4.1.1 FastqToBam | 2,000 | 2,000 | 0 | 0 | 0 | 0 | 100% | none; with the same read group |
| [2](#2-paired-fastq-to-an-unmapped-bam) | fgumi 0.9.0 extract | 2,000 | 2,000 | 0 | 0 | 0 | 0 | 100% | none; with the same read group |
| [3](#3-unmapped-bam-back-to-paired-fastq) | samtools fastq -T RG | 2,000 | 2,000 | 0 | 0 | 0 | 0 | 100% | none; samtools' tab before the tags read as a space |
| [4](#4-what-plain-sam-or-bam-pass-through-keeps-and-changes) | samtools reset | 2 | 2 | 0 | 0 | 0 | 0 | 100% | none; RG left out |
| [5](#5-split-an-aligned-bam-by-read-group) | samtools split | 17 | 17 | 0 | 0 | 0 | 0 | 100% | none; headers aside |
| [6](#6-join-read-pairs-end-to-end-for-change-seq) | mergeReads() of CHANGE-seq | 3,406 | 3,406 | 0 | 0 | 0 | 0 | 100% | none |
| [7](#7-dual-index-demultiplexing-with-a-sample-sheet) | UDiTaS's demultiplex() rules | 20,000 | 20,000 | 0 | 0 | 0 | 0 | 100% | none |
| [7](#7-dual-index-demultiplexing-with-a-sample-sheet) | fqtk 0.5.0 | 20,000 | 20,000 | 0 | 0 | 0 | 0 | 100% | none; with `--max-mismatches 2 --min-mismatch-delta 1` |
| [8](#8-undetermined-reads-and-a-phix-bin) | the run of each pair, and the UDiTaS rules within fig2b | 27,000 | 19,997 | 0 | 0 | 3 | 7,000 | 99.98% | fig2b pairs that match the PhiX k-mers (3) |
| [9](#9-inline-barcodes-into-unmapped-bams) | the run each read came from | 8,000 | 8,000 | 0 | 0 | 0 | 0 | 100% | none |
| [9](#9-inline-barcodes-into-unmapped-bams) | fqtk 0.5.0 | 8,000 | 8,000 | 0 | 0 | 0 | 0 | 100% | none; with `--max-mismatches 1 --min-mismatch-delta 1` |
| [10](#10-random-duplex-umis-into-rx) | fgbio 4.1.1 FastqToBam | 9,901 | 9,901 | 0 | 0 | 0 | 0 | 100% | none; with `--read-structures 10M1S+T 10M1S+T` |
| [10](#10-random-duplex-umis-into-rx) | fgumi 0.9.0 extract | 9,901 | 9,901 | 0 | 0 | 0 | 0 | 100% | none; with `--read-structures 10M1S+T 10M1S+T` |
| [11](#11-fixed-duplex-umis-corrected-to-a-list) | fgbio 4.1.1 CorrectUmis | 9,901 | 9,901 | 0 | 0 | 0 | 0 | 100% | none; with `--max-mismatches 1 --min-distance 1` |
| [11](#11-fixed-duplex-umis-corrected-to-a-list) | fgumi 0.9.0 correct | 9,901 | 9,901 | 0 | 0 | 0 | 0 | 100% | none; with `--max-mismatches 1 --min-distance 1` |
| [12](#12-10x-chromium-cell-barcodes-and-umis) | the whole 10x keeplist | 100,000 | 97,291 | 0 | 0 | 0 | 2,709 | 100% | none |
| [13](#13-split-seq-barcodes-in-three-rounds) | splitcode 0.31.6, tutorial files | 10,000 | 3,473 | 6 | 3,637 | 211 | 2,673 | 47.40% | 43 of the tutorial's 192 round-1 barcodes are this library's |
| [13](#13-split-seq-barcodes-in-three-rounds) | splitcode 0.31.6, this library's lists | 10,000 | 7,116 | 0 | 0 | 0 | 2,884 | 100% | none |
| [17](#17-nanopore-native-barcodes-at-both-ends) | the run each read came from | 4,800 | 4,748 | 0 | 0 | 52 | 0 | 98.91% | reads left unclassified (52) |
| [18](#18-pacbio-barcode-pairs-compared-with-lima) | lima 26.2.1 | 1,922 | 1,253 | 0 | 11 | 8 | 650 | 98.50% | lima's score filter (11); one end beyond unmux's budget (8) |

Agreement is the share of same calls among the reads that either side calls.
