Parse inDrop reads, whose second barcode and UMI shift with an 8 to 11 bp first barcode.

**Data:** the first {{reads}} read pairs of SRA run {{run_link}}, from Klein et al. 2015, sequenced on a MiSeq.

- The cells are mouse ES cells two days after LIF withdrawal ([GSM1599497](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1599497)).
- R1 holds gel barcode 1 (8 to 11 bp), the 22 bp W1 linker, gel barcode 2 (8 bp), a 6 bp UMI, and poly-T.
- R2 holds the cDNA; the barcodes are the inDrops gel barcode lists:

{{links}}

{{fetch}}

W1 starts after 11 bases in read 1 and after 8 in read 67:

{{input}}

Make a tag file from each list:

{{prep_cmd}}

{{prep}}

{{tag}}

{{card}}

- Read 1 has an 11 bp barcode 1, and its barcodes and W1 match exactly.
- Read 67 has an 8 bp barcode 1, and its barcode 2, read as `GAATCCGC`, was corrected to `GAATACGC`.
- The barcode-1 list holds tags of 8 to 11 bp, and `anchor=5p` pins each at base 0.
- Each `next=` link searches the next group just past a match, in a window as wide as its tag.
- The stream `@bc2+0:6` takes the 6 bp just past barcode 2, wherever it falls.
- The inDrops lists give each barcode reverse-complemented, so the loop above turns them around.

{{lengths}}

- {{written}} of {{reads}} reads were written; the {{exact}} whose R1 parses exactly carry that parse's CB and RX.
- RX has 6 bases on every record; {{short}} reads whose R1 ends inside the UMI are unassigned as `short_stream`.

unmux warns about tag pairs one read can match within one substitution, then the share left unassigned:

{{warnings}}

- One read can match both tags of {{pairs2}} barcode-2 pairs and {{pairs1}} barcode-1 pairs; it lists {{listed}} of each.
- Of the {{unassigned}} reads unassigned, {{share}}, {{no_w1}} have no W1 within two substitutions after 8 to 11 bases.
