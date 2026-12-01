Pass aligned reads through with their alignments, or write an unmapped copy of them.

**Data:** two aligned Nanopore reads with MM/ML modification calls, one per strand ({{links}}).

With no `--template`, one aligned input written to SAM or BAM keeps its alignments:

{{convert}}

{{card_kept}}

- Each record keeps its flag, position, MAPQ, CIGAR, bases, qualities, and tags; only RG:Z becomes the pool.
- The header keeps `@HD`, `@SQ`, and `@PG`, adds unmux's `@PG`, and swaps `@RG` for the pool's, `{{platform}}` and all.
- Records kept with their alignments cannot go to CRAM: unmux refuses the run and asks for SAM or BAM.

Apart from RG:Z, the records equal the input's:

{{same_cmd}}

{{same}}

A template of the whole read writes an unmapped copy of each, as `samtools reset` does:

{{unmap}}

{{card_unmapped}}

- Each record becomes unmapped, and the reverse-strand read gets back its sequenced orientation.
- Alignment tags, here {{dropped}}, are dropped; per-read tags such as MM and ML are kept.
- The header holds `SO:unsorted GO:query`, the pool's read group, and unmux's `@PG`, with no `@SQ`.

Apart from RG:Z, which `samtools reset` leaves as it was, the records equal those it writes:

{{compare_cmd}}

{{compare}}

- To write aligned records to one file per read group, see {{ref:split_rg}}.
