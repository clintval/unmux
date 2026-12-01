Demultiplex Nanopore reads by the native barcode at each end, and trim both barcodes off.

**Data:** 200 reads of each of 24 SRA runs from one MinION flow cell of SARS-CoV-2 ARTIC amplicons ({{project_link}}).

- The kits were SQK-LSK109 with EXP-NBD104 and EXP-NBD114, in batch VERD6.
- Guppy split the reads into one run per native barcode, so the barcode of every read is known.
- The {{reads}} reads are pooled one run after another:

{{fetch}}

Each tag is a native barcode and its flanks, from dorado ({{kit_links}}); the sheet wants one at both ends:

{{tags}}

{{demux}}

{{counts_cmd}}

{{counts}}

{{card}}

- The `front` group searches the first 150 bases, and `rear` the last 150 on both strands.
- A budget of 14 edits in a 46 bp tag suits these R9.4.1 reads; `@front..@rear` keeps the bases between.
- {{correct}} of {{reads}} reads ({{share}}) went to their run's barcode and {{wrong}} to another; {{unclassified}} are unclassified.
- Each trimmed read is cut within the windows: a median of {{front_cut}} bases off the front and {{rear_cut}} off the rear.
- With `dist=8:8:8`, {{tight_right}} reads go to their run's barcode, {{tight_wrong}} to another, and {{tight_unclassified}} are unclassified.

With a budget this large, unmux warns about tag pairs one read could match, listing {{listed}} per group:

{{warn}}

- The 150-base windows are over three times as wide as the tags, as long reads need, and draw no window warning.

A trim changes the basecaller's tags, here on the ten modkit reads of {{ref:comment_tags}}, trimmed by 20 bases:

{{mods_cmd}}

{{mods}}

{{left_out}}

- Per-base tags such as MM, ML, and mv describe each base, so a record that changes its bases leaves them out.
- Demultiplex without a template to keep the modification calls; the barcodes then stay in the reads.
