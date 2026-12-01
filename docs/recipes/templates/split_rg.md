Write each read group of an aligned SAM or BAM to its own file, keeping every alignment.

**Data:** {{total}} aligned records in two read groups, some with no read group or one the header lacks ({{links}}).

{{split}}

{{counts}}

- Each file keeps the input's header and records, with only its own `@RG` line.
- Records with no read group, or one the header lacks, go to `unknown.bam`.

The records are those `samtools split` writes:

{{compare_cmd}}

{{compare}}

The headers differ only in where `@SQ` sits and in unmux's `@PG` line:

{{hdiff_cmd}}

{{hdiff}}

- With `--group "rg=@RG::SM"` the files are per sample, and `@RG::SM::LB` adds a library level.
