Widening a window lets a barcode that an insertion or deletion shifted still be found. But in a window wider than its tags, a read with an error in its barcode can also match another tag, shifted, as closely as its own. unmux estimates how often that happens and warns.

**Data:** the SPLiT-seq reads of {{ref:splitseq}}, of which {{missing_round}} miss a round in the README windows.

The README command with each window 1 bp wider on both sides, one indel allowed, and `mode=all`:

{{wide_all}}

{{warned}}

The run also prints {{pairs}} warnings about tag pairs that one read can match only through an indel, as {{ref:collision}} explains. As the warnings advise, the next command sets `mode=nearest`, the default, in each round:

{{wide_nearest}}

It warns about the same pairs, whose reads it leaves unassigned, but prints no window warning: under `mode=nearest`, a window wider than the tags by twice the indel budget is as wide as unmux advises.

Real reads have no known truth, so the table scores each run two ways: against the {{called}} cells split-pipe called, whose barcodes a correct CB most likely belongs to, and against the README windows, which take no shifted match:

{{table}}

Under `mode=all` the wider windows find {{more_cells}} more reads of called cells, but they also change the CB of {{changed_all}} reads that the README windows assign, and add {{extra_other}} reads whose CB is no called cell's. Under `mode=nearest` they find {{more_nearest}} more reads of called cells, while {{changed_nearest}} CB changes and {{extra_other_nearest}} reads whose CB is no called cell's are added. Each of the {{tie_broken}} reads that `mode=all` writes and `mode=nearest` does not ties between tags of a round: `mode=all` breaks the tie, while `mode=nearest` takes none of them, so the round fails its `minFindsPerGroup=1` and the read is unassigned as `nearest_tie`. unmux counts such reads at the end of the run by the round that failed, {{tied}} in all, including {{also}} that `mode=all` leaves unassigned too:

{{ties}}

> [!WARNING]
> Under `mode=nearest`, only a find bound keeps a tied read out. Without `minFindsPerGroup=1` on the rounds, the same command writes all {{reads}} reads, and the {{tied}} that tie in a round, like those that miss one, have no CB.
