Demultiplex PacBio HiFi reads by a different barcode at each end, as lima does, and trim both off.

**Data:** the first {{reads}} HiFi reads of PacBio's CYP2D6 amplicon set, {{samples}} samples with two barcodes each:

{{links}}

- The reads were cut from the first 10 MB of the BAM by an HTTP range request, before lima ran on them.
- Each read starts with a few bases, a barcode, and the M13 primer, and ends with the same for the other barcode.

{{fetch}}

Keep the cut's complete records, and build a tag per barcode with its primer and a sheet with each pair both ways:

{{prep}}

{{heads}}

Run {{lima_version}} with its HiFi preset for a different barcode at each end:

{{lima}}

Then run unmux:

{{demux}}

{{card}}

unmux warns about tag pairs one read could match, listing {{listed}} per group, and the share left unassigned:

{{warn}}

Per read, against lima's report ({{lima_n}} reads with a sample):

| Call | Reads |
| --- | ---: |
| Same sample from lima and unmux | {{same}} |
| A sample from lima only | {{lima_only}} |
| A sample from unmux only | {{unmux_only}} |
| No sample from either | {{neither}} |

- The two never call different samples for one read.
- lima's ASYMMETRIC preset removes a read scoring 80 or less; the {{unmux_only_reads}} reads only unmux assigns score {{score_low}} to {{score_high}}.
- unmux needs a tag at both ends; in the {{lima_only_reads}} reads only lima assigns, `--qc-tag` found one {{lima_only_ends}}.
- There the other end holds no tag within the budget, rather than two that tie, as `minFindsPerGroup=1` shows.
- Of the {{neither_reads}} reads neither assigns, unmux found a tag {{neither_ends}}.
- lima passed fewer than two barcode regions in {{lima_short}} of them.
- The other {{both_ends}} hold two tags but no sample's pair: {{both_kinds}}.
- lima reports the same barcodes for them.{{missing}}
- Each trimmed read is cut within the windows: a median of {{front}} bases off the start and {{rear}} off the end.
- Both tools keep the tags PacBio wrote ({{pacbio_tags}}) on the reads they clip.
- lima adds its own tags, and unmux sets RG to the sample.
- Each cut is a {{tag_len}}-base tag and its pad.

How unmux expresses lima's settings:

| Setting | lima | unmux |
| --- | --- | --- |
| The same barcode at both ends | `--hifi-preset SYMMETRIC`, which sets `--same` | a sheet row with that barcode in both groups, as in {{ref:nanopore}} |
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
