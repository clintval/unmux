Move the UMI at the start of each read into one RX tag, R1's first, and trim it off, as fgbio expects.

**Data:** the {{pairs}} read pairs of SRR6109255 in the nf-core/fastquorum test set:

{{links}}

- The sample sheet gives the read structure `{{structure}}`: a 10 bp UMI and a 1 bp spacer, then the template.
- The spacer is a T in {{spacer_t}} of reads.

{{inputs}}

{{duplex}}

{{card}}

- On all {{pairs}} pairs, RX holds R1's UMI, a hyphen, then R2's, and QX their qualities joined by a space.
- Both reads start after their spacer, at base 11 counting from 0.
- Keep R1's UMI first: a molecule's two strands carry A-B and B-A, and fgbio tells them apart by the order.
- Next, align the reads, restore the tags with fgbio ZipperBams, and group them with `--strategy paired`.

In this sample {{swapped}} of the {{umi_pairs}} UMI pairs also appear swapped, as B-A for an A-B:

{{swap_cmd}}

{{swap}}

- They are {{molecules}} molecules read from both strands, in {{swapped_pairs}} read pairs, which the paired strategy joins.

{{fgbio_version}} and {{fgumi_version}} take the sheet's read structure and write the same {{fg_pairs}} pairs:

{{fg_cmd}}

{{fg_table}}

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
- unmux can also correct UMIs to a list as it reads them, as in {{ref:duplex_fixed}}.
