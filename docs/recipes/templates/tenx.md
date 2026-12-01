Use this to tag 10x Chromium reads with their cell barcode and UMI in an unmapped BAM, correcting each barcode to the 10x keeplist: CB holds the corrected barcode, CR and CY the barcode as read with its qualities, and UR, UY and UB the UMI.

**Data:** the {{reads}} 10x v2 read pairs of the nf-core/scrnaseq test set (R1: 16 bp barcode and 10 bp UMI; R2: cDNA) and the 10x v2 barcode keeplist of {{keeplist}} barcodes ({{links}}).

The command matches against the whole keeplist. unmux reads tag files with `id` and `seq` columns, so each barcode is numbered:

{{cells_cmd}}

{{tag}}

A read whose barcode was corrected and one with no keeplist barcode within one substitution, in file order:

{{view_cmd}}

{{view}}

Of {{reads}} reads, {{exact}} matched a keeplist barcode exactly, {{corrected}} were corrected, and {{none}} have no CB but keep CR, UR and UB: {{far}} with no keeplist barcode within one substitution{{tied}} On every read, CB agrees with a lookup of the barcode and its one-substitution neighbors in the whole keeplist, CR, CY, UR, UB and UY equal the R1 bases and qualities they come from, and the record holds R2.

unmux warns about pairs of keeplist barcodes that one read can match equally well, since `mode=nearest`, the default, leaves such a read uncorrected. It lists {{listed}} pairs and counts the rest until it has found {{limit}}:

{{warnings}}

> [!NOTE]
> unmux does not correct UMIs, so UB holds the same bases as UR; tools such as velocyto read UB.

> [!NOTE]
> The pool, and with it the read group, is `{{pool}}`: the common stem of the two file names, `{{stem}}`, without the read marker `R` and the `{{separator}}` before it. Set another with `--pool`.
