Use this when reads went through FASTQ with their SAM tags in the name comment, as `samtools fastq -T` and basecallers write them, and the tags, MM and ML among them, should be SAM tags again.

**Data:** ten unmapped Nanopore reads with modified-base calls ({{links}}), written to FASTQ with every tag in the comment:

{{prep}}

{{header}}

{{convert}}

{{view_cmd}}

{{view}}

On all {{reads}} reads the bases, qualities and tags, MM and ML included, equal the original BAM's, except RG:Z, which becomes the pool as for any input, and NM and MD, which are left out. NM, MD and the other alignment tags describe an alignment that an unmapped record does not have, so unmux drops them from a FASTQ comment as it does from a SAM or BAM record: the round trip gives the records that unmux writes from the BAM itself, but for the pool in RG.

> [!NOTE]
> A comment that is not a SAM tag, such as Illumina's `1:N:0:ACGT`, is not kept, and a malformed tag stops the run.
