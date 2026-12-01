See how unmux checks each group's tags before it reads a record, and what it refuses.

- It checks each group for pairs of tags that one read can match together within `dist`.
- Under `mode=nearest`, the default, a read that two tags match equally well is left unassigned.
- So under `mode=nearest` such pairs are only warned about.
- Under `mode=all`, such a read would go to one tag by tie-break.
- So `mode=all` refuses a pair that one read can match without an indel.
- A window that none of a group's tags fits in is refused too, as the group could never match.

**Data:** the 10x and SPLiT-seq inputs from {{ref:tenx}} and {{ref:splitseq}}.

With `mode=all`, unmux refuses the 10x command of {{ref:tenx}}:

{{tenx_all}}

{{error}}

- Cell barcodes are not designed to be far apart: some differ in two places, so one error can match both.
- Under `mode=nearest`, as {{ref:tenx}} runs it, such a read is left uncorrected, and unmux only warns.

With one indel allowed (`dist=1:1:2`) and `mode=all`, the SPLiT-seq command still runs:

{{indel}}

{{indel_warnings}}

- The barcodes are at least {{apart}} substitutions apart, so only an indel brings a read within reach of two.
- Pairs that only an indel brings together are warned about, and each round recommends removing `mode=all`.
- Rounds 2 and 3 warn the same way, and {{ref:wide}} compares the two modes in wider windows.

The README's SPLiT-seq command with the round-1 window one base short of the barcode, `loc=1:78:85`, is refused:

{{narrow}}

{{narrow_error}}

- For each refusal the workflow checks the exit status, the message, and that no file was written.
- For Illumina indexes and other sets designed to be far apart, such a warning means `dist` is too large.
