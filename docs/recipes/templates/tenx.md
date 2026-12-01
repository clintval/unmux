Correct 10x cell barcodes to the {{keeplist}}-barcode v2 keeplist and tag each read's UMI.

**Data:** the {{reads}} 10x v2 read pairs of the nf-core/scrnaseq test set, and the 10x v2 keeplist:

{{links}}

- R1 holds a 16 bp cell barcode and a 10 bp UMI; R2 holds the cDNA.

Number the keeplist's barcodes to give it the `id` and `seq` columns unmux reads:

{{cells_cmd}}

{{cells}}

{{tag}}

A read with no keeplist barcode within one substitution, then one whose barcode was corrected:

{{card}}

- CB holds the corrected barcode, CR and CY the barcode as read, and UR, UY, and UB the UMI.
- Of {{reads}} reads, {{exact}} matched a keeplist barcode exactly, {{corrected}} were corrected, and {{none}} have no CB.
- Those {{none}} keep CR, UR, and UB: {{far}} with no keeplist barcode within one substitution{{tied}}
- On every read, CB agrees with the workflow's own lookup, and CR, CY, UR, UB, and UY equal R1's bases.
- unmux does not correct UMIs, so UB holds the bases of UR; tools such as velocyto read UB.
- The read group is `{{pool}}`, the input names' stem `{{stem}}` less the read marker `R` and the `{{separator}}` before it.

unmux warns about keeplist barcodes one read can match equally well, which `mode=nearest` leaves uncorrected:

{{warnings}}

- It lists {{listed}} pairs and counts the rest until it has found {{limit}}.
