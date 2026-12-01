Widen each window by 1 bp so a barcode an indel shifted is still found, and weigh what that costs.

- In a window wider than its tags, a read with an error can match another tag, shifted, as well as its own.
- unmux estimates how often that happens and warns.

**Data:** the SPLiT-seq reads of {{ref:splitseq}}, of which {{missing_round}} miss a round in the README's windows.

The README's command with each window 1 bp wider on both sides, one indel allowed, and `mode=all`:

{{wide_all}}

{{warned}}

- The run also prints {{pairs}} warnings about tag pairs one read can match only through an indel, as {{ref:collision}} explains.

As the warnings advise, the next command sets `mode=nearest`, the default, in each round:

{{wide_nearest}}

- It warns about the same pairs, whose reads it leaves unassigned, but prints no window warning.
- Under `mode=nearest`, a window wider than its tags by twice the indel budget is as wide as unmux advises.

Real reads have no known truth, so the table scores each run against {{called}} called cells and the README's windows:

{{table}}

- Under `mode=all` the wider windows find {{more_cells}} more reads of called cells.
- But they also change the CB of {{changed_all}} reads the README's windows assign, and add {{extra_other}} reads of no called cell.
- Under `mode=nearest` they find {{more_nearest}} more reads of called cells, with {{changed_nearest}} CB changes and {{extra_other_nearest}} reads of no called cell.
- Each of the {{tie_broken}} reads that `mode=all` writes and `mode=nearest` does not ties between tags of a round.
- The `mode=all` run breaks the tie; `mode=nearest` takes no tag, so the round fails its bound, a `nearest_tie`.

unmux counts such reads at the end of the run by round, {{tied}} in all, {{also}} of which `mode=all` leaves unassigned too:

{{ties}}

- Under `mode=nearest`, only a find bound keeps a tied read out.
- Without `minFindsPerGroup=1` on the rounds, all {{reads}} reads are written, and the {{tied}} that tie have no CB.
