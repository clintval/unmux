Store read pairs as one unmapped BAM, with a read group on every record.

**Data:** the first {{pairs}} read pairs of SRA run {{run_link}}, as `sampleA_R1.fastq.gz` and `sampleA_R2.fastq.gz`:

{{fetch}}

{{convert}}

{{header}}

{{card}}

- Each record keeps its read's name, bases and qualities, with flags 77 and 141 and MAPQ 0.
- The read group takes its name from the input names; set it with `--pool`.

Given the same read group, `samtools import` writes the same records:

{{compare_cmd}}

{{compare}}

Given the same read group, {{fgbio_version}} and {{fgumi_version}} write them too:

{{fg_cmd}}

{{fg_compare}}

{{fg_table}}

How unmux expresses their settings, with their read structures in {{ref:duplex}}:

| fgbio FastqToBam | fgumi extract | unmux |
| --- | --- | --- |
| `--input`, one FASTQ per read | `--inputs` | the inputs, in order |
| no `--read-structures`, for one or two FASTQs of template reads | the same | no `--extract` or `--template`, so each input is one read of the pair |
| `--sample`, `--library` and `--read-group-id` | the same | `--pool`, one value for ID, SM, and LB |
| `--platform`, `illumina` by default, and the other `@RG` fields, such as `--platform-unit` | the same | `--rg-tag`, such as `PL=ILLUMINA` or `PU=run1.lane1`, with no PL by default |
| no equivalent | `--interleaved`, both reads of a pair in one FASTQ | found from the mate names, and turned off with `--per-record` |
| `--sort`, records in name order | no equivalent | no equivalent: records keep the input order |
| `--comment`, `@CO` header lines | the same | no equivalent |

- The headers differ only in their `@PG` lines: fgumi and unmux each add one, and fgbio none.
- fgbio and fgumi can add `@CO` header lines, and FastqToBam can sort by name; unmux keeps the input order.
