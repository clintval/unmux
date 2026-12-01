Use this for inDrop reads, whose first cell barcode is 8 to 11 bp long, so everything after it in R1 shifts with its length.

**Data:** the first {{reads}} read pairs of SRA run {{run_link}}, from Klein et al. 2015: mouse ES cells two days after LIF withdrawal ([GSM1599497](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1599497)), sequenced on a MiSeq. R1 holds gel barcode 1 (8 to 11 bp), the 22 bp W1 linker, gel barcode 2 (8 bp), a 6 bp UMI and poly-T; R2 holds the cDNA. The barcodes are the inDrops gel barcode lists ({{links}}).

{{fetch}}

W1 starts after 11 bases in read 1 and after 8 in read 67:

{{input_cmd}}

{{input}}

Make a tag file from each list:

{{prep_cmd}}

{{prep}}

{{tag}}

{{view_cmd}}

{{view}}

Read 1 has an 11 bp barcode 1, and its barcodes and W1 match exactly. Read 67 has an 8 bp barcode 1, and its barcode 2, read as `GAATCCGC` with a Q11 C at the fifth base, was corrected to `GAATACGC`.

The lengths of barcode 1 across the written reads:

{{lengths_cmd}}

{{lengths}}

- The barcode-1 list holds tags of 8 to 11 bp, and `anchor=5p` pins each at base 0, so all four lengths share one list.
- Each `next=` link searches the next group right after a match, in a window that must hold the whole target: `0-22` for W1 and `0-8` for barcode 2.
- The stream `@bc2+0:6` takes the 6 bp just past barcode 2, wherever it falls.
- The inDrops lists give each barcode as the reverse complement of what R1 reads, so the loop above reverses and complements them after dropping their carriage returns.
- The tag-pair warnings are expected with these lists: one read can match both tags of {{pairs2}} barcode-2 pairs within one substitution, and of {{pairs1}} barcode-1 pairs, counting a shorter tag against a longer one's first bases. Under `mode=nearest`, the default, such a read is left unassigned.

{{written}} of {{reads}} reads were written. The workflow parses R1 on its own: each of the {{exact}} reads whose R1 holds a listed barcode 1, W1 and a listed barcode 2, all exact, and then 6 more bases, is written with those barcodes in CB and those 6 bases in RX. On every record, each half of CB is a listed barcode within one substitution of R1 at its place, CY, RX and QX come from R1 at the same places, and the record holds R2. RX has 6 bases on every record; the {{short}} reads whose R1 ends before the UMI's 6 bases are unassigned as `short_stream`.

unmux lists the first {{listed}} pairs of each group and counts the rest, then warns that {{share}} of the reads were unassigned. Of these {{unassigned}} reads, {{no_w1}} have no W1 within two substitutions after 8 to 11 bases, so they lack the barcode layout of a bead:

{{warnings}}
