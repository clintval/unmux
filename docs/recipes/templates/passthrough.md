Use this to pass aligned reads through unmux with their alignments, or to get an unmapped copy of them, to realign them or share them without the alignment, as `samtools reset` does.

**Data:** two aligned Nanopore reads with modified-base calls (MM/ML), one on each strand ({{links}}).

A single aligned input written to SAM or BAM with no `--template` keeps its alignments:

{{convert}}

The input's header without its {{sq}} `@SQ` lines, the first six columns of its records, and the tags of the first record:

{{before_cmd}}

{{before}}

The same for the output:

{{after_cmd}}

{{after}}

What changes:

- Each record keeps its flag, position, MAPQ and CIGAR, its bases and qualities in reference orientation, and its tags, the alignment tags {{dropped}} included; only RG:Z becomes the pool.
- The header keeps the input's `@HD`, `@SQ` and `@PG` lines and adds an unmux `@PG` line, while the pool's read group replaces the input's `@RG` line and its fields, such as `{{platform}}`.

Apart from RG:Z, the records equal the input's:

{{same_cmd}}

{{same}}

Records kept with their alignments cannot be written to CRAM: unmux refuses such a run before it writes a file and asks for SAM or BAM, which `samtools view -C` can convert afterwards.

**An unmapped copy.** A record that a template builds is unmapped, as its bases are new, so a template of the whole read gives an unmapped copy of each:

{{unmap}}

{{unmapped_cmd}}

{{unmapped}}

What changes:

- Each record becomes unmapped: flag 4, no position or CIGAR, MAPQ 0. The read on the reverse strand (flag 16) gets back its sequenced orientation, bases and qualities.
- Tags that describe the alignment are dropped, here {{dropped}}; per-read tags such as MM, ML and the basecaller's tags are kept.
- The header declares `SO:unsorted GO:query` in `@HD` and holds only the pool's read group and an unmux `@PG` line; the input's `@SQ`, `@RG` and `@PG` lines are not kept.

Apart from RG:Z, which `samtools reset` leaves as it was, the records equal those it writes, tags and all:

{{compare_cmd}}

{{compare}}

The workflow also checks that MM and ML are unchanged on both records and that the reverse-strand read is the reverse complement of its aligned SEQ.

> [!TIP]
> To write aligned records to one file per read group, each under its own input `@RG` line, use a read-group split, as in {{ref:split_rg}}.
