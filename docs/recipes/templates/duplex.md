Use this for duplex sequencing libraries with a random UMI at the start of each read: one RX tag gets both UMIs, R1's first, the UMIs and spacers come off the reads, and the unmapped BAM is ready for fgbio's duplex workflow.

**Data:** the {{pairs}} read pairs of SRR6109255 in the nf-core/fastquorum test set ({{links}}). The sample sheet gives the read structure `{{structure}}`: in each read a 10 bp UMI and a 1 bp spacer, then the template. The spacer is a T in {{spacer_t}} of reads.

{{inputs_cmd}}

{{inputs}}

{{duplex}}

{{view_cmd}}

{{view}}

On all {{pairs}} pairs, RX is R1's first 10 bases, a hyphen, then R2's, QX holds their qualities joined by a space, and both reads start after their spacer, at base 11 counting from 0. The pool, and so the read group, is the common stem of the input names, `SRR6109255`.

In this sample {{swapped}} of the {{umi_pairs}} UMI pairs also appear swapped, as B-A for an A-B: {{molecules}} molecules read from both strands, in {{swapped_pairs}} read pairs. These are the pairs the paired strategy joins:

{{swap_cmd}}

{{swap}}

> [!IMPORTANT]
> Keep R1's UMI first. The read pairs from one strand of a molecule carry A-B and those from the other strand B-A, since their R1 starts from the other end. fgbio's paired strategy joins the two by that swap and tells the strands apart by it; sorting the two UMIs, or putting R2's first, would lose the strand.

> [!TIP]
> Next, align the reads, bring the tags back onto the alignments with fgbio ZipperBams, and run fgbio GroupReadsByUmi with `--strategy paired`, then CallDuplexConsensusReads.

**Compared with {{fgbio_version}} and {{fgumi_version}}.** Both take the sample sheet's read structure, `{{structure}}`, and write the UMIs to RX, with their qualities in QX when asked:

{{fg_cmd}}

{{fg_view_cmd}}

{{fg_view}}

Per read pair, the flags, bases, qualities and tags of both records against unmux's, whatever the order of the tags:

{{fg_table}}

The three write the same {{fg_pairs}} pairs: RX joins the two UMIs with a hyphen, QX their qualities with a space, and each read starts after its spacer. Only the order of the tags differs, and the header: fgbio and fgumi add `PL:illumina`, their default platform, to the read group, and fgbio adds no `@PG` line.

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

What fgbio and fgumi do that unmux does not: they can take a UMI from the read name, where an upstream tool put it, and fgumi can add the UMIs to the read names. unmux takes UMIs from the bases only, and can correct them to a list as it reads them, as in {{ref:duplex_fixed}}.
