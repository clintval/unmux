Use this to store raw read pairs as one unmapped BAM (uBAM), the input many alignment workflows such as GATK's expect, with a read group on every record.

**Data:** the first {{pairs}} read pairs of SRA run {{run_link}}, fetched with fg-sra:

{{fetch}}

{{convert}}

The log reports what unmux read and wrote:

{{log}}

{{view_cmd}}

{{view}}

Every record carries `RG:Z:SRR390728`. The pool, which becomes the read group's ID, SM and LB, defaults to the common stem of the input names; set it with `--pool`.

Each of the {{records}} records has the name, bases and qualities of its FASTQ read, flags 77 and 141 for the two reads of a pair, MAPQ 0, and no tag but RG.

Given the same read group with `-r`, `samtools import` writes the same records:

{{compare_cmd}}

{{compare}}

**Compared with {{fgbio_version}} and {{fgumi_version}}.** Both make an unmapped BAM from FASTQ, and with no read structures each FASTQ is one read of the pair. Given the same read group, they write the records unmux writes:

{{fg_cmd}}

{{fg_compare}}

Per read pair, against unmux:

{{fg_table}}

The headers differ only in their `@PG` lines: fgumi and unmux each add one, which fgbio leaves out.

How unmux expresses their settings, with their read structures in {{ref:duplex}}:

| fgbio FastqToBam | fgumi extract | unmux |
| --- | --- | --- |
| `--input`, one FASTQ per read | `--inputs` | the inputs, in order |
| no `--read-structures`, for one or two FASTQs of template reads | the same | no `--extract` or `--template`, so each input is one read of the pair |
| `--sample`, `--library` and `--read-group-id` | the same | `--pool`, one value for ID, SM and LB |
| `--platform`, `illumina` by default, and the other `@RG` fields, such as `--platform-unit` | the same | `--rg-tag`, such as `PL=ILLUMINA` or `PU=run1.lane1`, with no PL by default |
| no equivalent | `--interleaved`, both reads of a pair in one FASTQ | found from the mate names, and turned off with `--per-record` |
| `--sort`, records in name order | no equivalent | no equivalent: records keep the input order |
| `--comment`, `@CO` header lines | the same | no equivalent |

What fgbio and fgumi do that unmux does not: they can add `@CO` lines to the header, and FastqToBam can sort the records by name, where unmux keeps the order of the input.
