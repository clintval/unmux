Keep only the reads of cells you have called, and write each cell's name to CB.

**Data:** the SPLiT-seq reads of {{ref:splitseq}} and the {{called}} cells split-pipe called in that library ({{geo_link}}).

- A cell's `cell_barcode` is its round-3 and round-2 barcodes, then its round-1 well.
- A well's oligo-dT and random-hexamer barcodes are rows w and w + 48 of the round-1 list.
- So the list gets a row for each, with the same `cell`:

{{cells_cmd}}

{{cells}}

{{match}}

{{card}}

- A `match=` group looks up the three corrected rounds, joined, in the list, and writes its `cell` column to CB.
- {{kept}} reads were kept, of {{names}} cells, and {{other}} went to other.unmapped.bam, both records of each pair.
- The kept reads are exactly those whose joined barcode is a called cell's, both primers under one name.
- {{corrected}} of them needed a correction in some round; `match=` joins each round as corrected.
- Without `minFindsPerGroup=1` on the `match=` group, reads of other barcodes are written too, without a CB.

unmux warns that CB, a column of cells.tsv, has no qualities for CY, and that {{share}} of the reads were unassigned:

{{warnings}}

- The attribute `CB::qual=none` silences the first warning.
