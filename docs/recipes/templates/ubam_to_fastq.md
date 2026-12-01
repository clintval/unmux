Write the reads of an unmapped BAM back to FASTQ, one file per read of the pair.

**Data:** the unmapped BAM from {{ref:fastq_to_ubam}}.

{{convert}}

{{listing}}

- The placeholder `%ordinal` writes one file per read of the pair.
- Each record's tags, here the read group, go into the FASTQ comment.
- Bases and qualities equal the original FASTQ for all {{pairs}} pairs.

The files match `samtools fastq -T RG` once its tab before the tags is read as a space:

{{compare_cmd}}

{{compare}}
