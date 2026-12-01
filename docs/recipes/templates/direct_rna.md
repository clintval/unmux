Store direct RNA reads, which basecallers can write with U for uracil, in an unmapped BAM.

**Data:** a dorado test read written with U, with SAM tags in its FASTQ comment ({{links}}).

{{head}}

{{convert}}

{{card}}

- BAM has no code for U, so all {{u}} U bases are stored as T, as `samtools import` stores them.
- The comment's tags become SAM tags, as in {{ref:comment_tags}}, and RG:Z becomes the pool.

SAM and FASTQ output keep the U as read:

{{text_cmd}}

{{text}}

- When matching, U in a read or a tag counts as T, so DNA barcodes find RNA reads on either strand.
