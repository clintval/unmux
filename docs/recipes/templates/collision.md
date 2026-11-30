Before it reads a record, unmux checks the tags of each group for pairs that one read can match together within `dist`, and refuses a window that none of the group's tags fits in. What it does with such a pair depends on the mode. Under `mode=nearest`, the default, a read that two tags match equally well is left unassigned, so the pairs are only warned about; under `mode=all` such a read would go to one of the tags by tie-break, so that mode refuses a pair that one read can match without an indel.

**Data:** the 10x and SPLiT-seq inputs from {{ref:tenx}} and {{ref:splitseq}}.

The 10x command of {{ref:tenx}} with `mode=all`. Cell barcodes are not designed to be far apart, so some differ in only two places, and a read with one error between them matches both:

{{tenx_all}}

{{error}}

Without a mode, the same command runs under `mode=nearest`, the default: it writes the {{reads}} records of {{ref:tenx}}, which sets `mode=nearest`, and prints the same warnings, {{listed}} pairs listed and the rest counted.

The SPLiT-seq command with one indel allowed (`dist=1:1:2`) and `mode=all`. Its barcodes are at least {{apart}} substitutions apart, so a substitution alone never brings a read within reach of two, but an insertion or deletion can. Pairs that only an indel brings together do not stop the run, even under `mode=all`: they are warned about, and each round ends with a warning that recommends removing `mode=all`:

{{indel}}

{{indel_warnings}}

Rounds 2 and 3 warn the same way, and {{ref:wide}} compares the two modes in windows wider than the tags.

A window that no tag fits in is refused too, as its group could never match. The README command of {{ref:splitseq}} with the round-1 window one base short of the barcode, `loc=1:78:85`:

{{narrow}}

{{narrow_error}}

For each refusal the workflow checks the exit status, the message, and that no file was written or changed.

> [!TIP]
> For a set designed to be far apart, such as Illumina indexes, a warning about pairs of its tags usually means `dist` is too large for the set.
