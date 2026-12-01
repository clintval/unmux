Correct each read's UMI to a fixed list, as for IDT xGen cfDNA, keeping the UMIs as read in OX.

**Data:** the nf-core/fastquorum test set for fixed UMIs, and the UMI list:

{{links}}

- Its {{pairs}} pairs are those of {{ref:duplex}}, with each read's first 11 bases replaced by an 8 bp UMI.
- Each UMI is one of the {{umis}} IDT xGen cfDNA UMIs or, in {{corrected}} of the {{reads}} reads, one substitution away.
- The read structure is `{{structure}}`: an 8 bp UMI, then the template.

{{inputs}}

Number the list's UMIs to give it the `id` and `seq` columns unmux reads:

{{prep_cmd}}

{{prep}}

{{fixed}}

A pair whose R1 UMI had one substitution:

{{card}}

- On all {{pairs}} pairs RX holds the two list UMIs, and OX the bases as read, with their qualities in BZ.
- {{corrected_r1}} R1 UMIs and {{corrected_r2}} R2 UMIs had one substitution and were corrected.
- Every UMI here is within one substitution of the list, so no pair is left uncorrected.

To see what happens to a UMI that cannot be corrected, allow none (`dist=0`):

{{exact}}

{{counted_cmd}}

{{counted}}

- The {{either}} pairs with a substitution in either UMI are written with OX and BZ but no RX.
- A tag is left out when any stream in it is missing.
- To set such pairs aside, add `minFindsPerGroup=1` to both groups and give `--unassigned`.

With `dist=2`, a read can be two substitutions from two list UMIs, and unmux warns about each such pair:

{{wide}}

{{wide_warn}}

- The {{umis}} UMIs are at least {{apart}} substitutions apart, so `dist=1` corrects without ties.
- With `dist=2`, {{close_pairs}} pairs of list UMIs can tie; unmux lists {{listed}} per group and counts the rest.
- Under `mode=nearest`, a UMI is corrected only when its nearest list UMI is `delta` closer than the next.
- No UMI here ties: the {{near2}} two from a second list UMI are nearer the first, so records match `dist=1`.

{{fgbio_version}} and {{fgumi_version}} correct UMIs already in RX, so first write the UMIs as read:

{{raw}}

Then correct them with one mismatch and a lead of one, as `dist=1` and `mode=nearest` allow:

{{correct}}

And again with no mismatch, beside a `minFindsPerGroup=1` run of unmux:

{{exact_cmds}}

{{fg_table}}

- With one mismatch both make unmux's call on all {{pairs}} pairs and reject none.
- With no mismatch both reject the {{either}} pairs unmux sets aside and give the other {{exact_kept}} unmux's RX.

{{rejects_cmd}}

{{rejects}}

- CorrectUmis and fgumi write OX only on the {{ox}} pairs they corrected; this recipe writes OX on every pair.
- They leave the UMI qualities in QX, which unmux writes as BZ, the quality tag of OX.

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

- At 1, `--min-distance` and `delta` agree; above it, `--min-distance` weighs the next list UMI however far it is.
- At `--min-distance 2` they reject {{lead2}} pairs two from a second UMI; `dist=1,delta=2` keeps all {{pairs}}.
- They correct UMIs already in a BAM, so they can run after alignment and count each UMI's reads.
- unmux corrects each UMI as it reads it.
