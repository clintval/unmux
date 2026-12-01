Lift SAM tags from FASTQ comments, as `samtools fastq -T` and basecallers write them, back onto records.

**Data:** ten unmapped Nanopore reads with modified-base calls ({{links}}).

Write them to FASTQ with every tag in the comment:

{{prep}}

{{header}}

{{convert}}

{{card}}

- On all {{reads}} reads the bases, qualities, and tags, MM and ML included, equal the original BAM's.
- RG:Z becomes the pool, as for any input, and NM and MD are left out, as an unmapped record has no alignment.
- A comment that is not a SAM tag, such as Illumina's `1:N:0:ACGT`, is not kept, and a malformed tag stops the run.
