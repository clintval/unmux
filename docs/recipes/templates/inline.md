Demultiplex reads by an inline barcode at their start, as in RAD-seq, and trim it off.

**Data:** 250 reads of each of 32 RAD-seq runs of ground beetles, study {{study_link}} (Takahashi et al. 2014).

- Each run is one sample, so the sample of every read is known.
- Each 101 bp read starts with the sample's 5 bp barcode and the PstI site remnant TGCAG.
- The barcodes are those of each run's BioSample record, at least 3 substitutions apart.

{{fetch}}

{{barcodes}}

{{read}}

{{demux}}

A read whose barcode had one substitution:

{{card}}

- The `site` group requires the remnant right after the barcode; the insert keeps it, as RAD pipelines expect.
- BC and QT keep the barcode as read, here {{read_name}}'s, corrected to {{sample}}.
- All {{reads}} reads went to their run's sample, and {{site}} carry the remnant exactly.
- The submitter split these runs allowing one substitution, so no read has more errors than `dist=1` corrects.
- With `dist=0`, {{exact}} reads are assigned and the {{inexact}} with a substitution in the barcode are not.

The same pool through {{fqtk_version}}, with one mismatch and a lead of one, as `dist=1` and `mode=nearest` ask:

{{fqtk}}

{{fqtk_table}}

- fqtk makes unmux's call on {{fqtk_reads}} reads; {{ref:uditas}} maps its settings to unmux's.
- fqtk reads the barcode from a fixed read structure and has no check like the `site` group's.
