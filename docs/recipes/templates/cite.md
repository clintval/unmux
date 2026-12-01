Find each antibody barcode in R2, correct it, and tag the record with the antibody's name.

**Data:** the {{reads}} antibody read pairs of the 10x 5k anti-CMV T cell set, with its {{antibodies}} TotalSeq-C antibodies:

{{links}}

- R1 is a 16 bp cell barcode and the UMI; in R2, the 15 bp antibody barcode follows 10 other bases.

{{input}}

Give the feature reference the `id` and `seq` columns unmux reads:

{{prep_cmd}}

{{prep}}

{{tag}}

{{card}}

- The stream `@ab::id` writes the matched antibody's `id` to fx as text; fb holds the corrected barcode.
- The tags fb and fx follow Cell Ranger's names for a feature barcode and its feature.

{{count_cmd}}

{{count}}

- {{written}} of {{reads}} reads were written: those whose R2 bases 10 to 25 hold a panel barcode within one substitution.
- {{exact}} of them hold one exactly, and the panel's barcodes are at least {{gap}} substitutions apart.
