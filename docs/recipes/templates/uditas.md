Split an Illumina run into per-sample BAMs by its two index reads and a sample sheet.

**Data:** the first {{reads}} reads of the UDiTaS fig2b MiSeq run, with its sample sheet:

{{links}}

- Its {{samples}} samples share the i5 index N504, and each has its own i7.
- I1 is the 8 bp i7 index; I2 is the 8 bp i5 index, then a 10 bp UMI.

{{index}}

Build a sample sheet and a tag file per index from the run's `sample_info.csv`:

{{sheet}}

{{sheets}}

{{demux}}

{{counts}}

{{card}}

- Each index group searches only its own index read and corrects one substitution.
- A read goes to the sheet row that holds both its indexes; its UMI goes to RX, with qualities in QX.
- {{assigned}} of {{reads}} reads were assigned, checked against UDiTaS's `demultiplex()` rules in {{helpers}}.
{{masking}}
- Where two barcodes are one mismatch from a read, UDiTaS takes the first, and unmux leaves it unassigned.
- The i7 barcodes here are at least {{apart}} substitutions apart, so no read is one mismatch from two.

{{fqtk_version}} reads the barcodes at fixed positions, and each sample's two indexes joined in one column:

{{fqtk_sheet}}

{{fqtk_head}}

{{fqtk}}

- fqtk counts mismatches over the joined barcode, so `--max-mismatches 2` admits one in each index.
- `--min-mismatch-delta 1` takes the best sample when it beats the next by one, as `mode=nearest` does.
- With `--umi-in-name false` the read names stay as they are, so each read can be matched with unmux's.

{{fqtk_table}}

- With these settings fqtk makes unmux's call on all {{fqtk_reads}} reads.
- They would also admit two mismatches in one index, which unmux does not{{twice}}
- fqtk's defaults, one mismatch and a lead of two, leave unmatched the {{lost}} reads with a mismatch in each index.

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
