Use this for duplex kits with a fixed set of UMIs, such as IDT xGen cfDNA: each read's UMI is corrected to the list, RX gets the corrected pair, and OX keeps the bases as read with their qualities in BZ.

**Data:** the nf-core/fastquorum test set for fixed UMIs and the UMI list ({{links}}). Its {{pairs}} read pairs are those of {{ref:duplex}} with the first 11 bases of each read, the random UMI and the base after it, replaced by 8 bases of quality I: one of the {{umis}} IDT xGen cfDNA UMIs or, in {{corrected}} of the {{reads}} reads, one substitution away from one. The rest of each read is unchanged. The read structure is `{{structure}}`: an 8 bp UMI, then the template.

{{inputs_cmd}}

{{inputs}}

The list holds one UMI per line, so give it the `id` and `seq` columns unmux reads:

{{prep_cmd}}

{{prep}}

{{fixed}}

A pair whose R1 UMI had one substitution:

{{view_cmd}}

{{view}}

On all {{pairs}} pairs RX holds the two list UMIs and OX the bases as read, with BZ their qualities. {{corrected_r1}} R1 UMIs and {{corrected_r2}} R2 UMIs had one substitution and were corrected. Every UMI in this data is within one substitution of the list, so no pair is left uncorrected here.

To see what happens to a UMI that cannot be corrected, allow none (`dist=0`):

<details>
<summary>The command</summary>

{{exact}}

</details>

{{counted_cmd}}

{{counted}}

The {{either}} pairs with a substitution in either UMI are still written, with OX and BZ but no RX: a tag is left out when any stream in it is missing.

> [!TIP]
> To set such pairs aside instead, add `minFindsPerGroup=1` to both groups and give `--unassigned`.

The {{umis}} UMIs are at least {{apart}} substitutions apart, so `dist=1` corrects without ties. With `dist=2`, a read can be two substitutions from two list UMIs that are four or fewer apart, as {{close_pairs}} pairs are. unmux warns about each such pair and runs: under `mode=nearest`, the default, it corrects a UMI only when its nearest list UMI is at least `delta` substitutions closer than the next, one by default, and leaves a tied UMI uncorrected, so its pair gets no RX.

<details>
<summary>The command</summary>

{{wide}}

</details>

{{wide_warn}}

It lists {{listed}} pairs for each group and counts the rest. No UMI in this data ties: each is within one substitution of one list UMI, and the {{near2}} that are also two from a second one are nearer the first by one, so every record equals its `dist=1` record.

**Compared with {{fgbio_version}} and {{fgumi_version}}.** Both correct UMIs already in the RX tag of a BAM, so first write the UMIs as read to RX, with the extracts of the commands above:

{{raw}}

Then correct them to the list with one mismatch and a lead of one over the next-best UMI, as `dist=1` and the `delta` of `mode=nearest` allow:

{{correct}}

To compare what they reject, the same again with no mismatch, beside the `minFindsPerGroup=1` run that the tip above describes:

<details>
<summary>The commands</summary>

{{exact_cmds}}

</details>

Per read pair, the corrected RX against unmux's, from `dist=1` for one mismatch and from the `minFindsPerGroup=1` run for none; a pair that a tool rejects or sets aside has no call:

{{fg_table}}

With one mismatch both make unmux's call on all {{pairs}} pairs and reject none. With no mismatch both reject the {{either}} pairs that unmux sets aside and give the other {{exact_kept}} unmux's RX:

{{rejects_cmd}}

{{rejects}}

The tags differ in two ways. CorrectUmis and fgumi write OX only on the {{ox}} pairs whose UMIs they corrected, where it equals unmux's, while this recipe's command writes OX on every pair. They leave the qualities of the UMIs in QX, which unmux writes as BZ, the quality tag of OX.

How unmux expresses their settings:

| fgbio CorrectUmis | fgumi correct | unmux |
| --- | --- | --- |
| `--umi-files`, one UMI per line, or `--umis` | the same | a tag file with `id` and `seq` columns, or an inline set such as `{AAC,ACG}` |
| `--umi-tag`, the tag to correct, RX by default | `--target umi` for RX, or `barcode` for BC | a group for the bases of each UMI in the read, such as `umi1::loc=0:0:8` |
| the UMIs of a hyphenated RX, split apart and each corrected | the same | one group per UMI, joined by `--tag "RX=fixed1+fixed2"` |
| `--max-mismatches`, for each UMI | the same, 2 by default | `dist`, for each group, 0 by default |
| `--min-distance`, how many more mismatches the next-best UMI must have | the same | `delta` under `mode=nearest`, 1 by default, counted only against list UMIs within `dist` |
| a no-call counts as a mismatch | the same | an N in the read counts as a substitution |
| `--rejects`, the pairs with a UMI it could not correct | the same | `minFindsPerGroup=1` and `--unassigned`; without them such a pair is written with no RX |
| OX, the UMIs as read, on corrected records, unless `--dont-store-original-umis` | the same, unless `--dont-store-original` | `--tag "OX=seen1+seen2"`, on every record, with BZ |
| `--metrics`, the reads of each UMI | the same | no equivalent |
| `--min-corrected`, a failure when too few reads are kept | the same | no equivalent |

> [!NOTE]
> The options `--min-distance` and `delta` agree at 1 but not above it, as `--min-distance` weighs the next-best list UMI however far it is, and `delta` only one within `dist`. With `--min-distance 2`, CorrectUmis and fgumi reject the {{lead2}} pairs with a UMI two substitutions from a second list UMI, while unmux with `dist=1,delta=2` corrects all {{pairs}}, since that second UMI is beyond `dist=1`.

What CorrectUmis and fgumi correct do that unmux does not: they correct UMIs already in a BAM's tag, so they can run after alignment, count the reads of each list UMI, and fail a run that keeps too few. unmux corrects each UMI as it reads it from the FASTQ.
