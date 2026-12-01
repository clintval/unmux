Read the three metrics files: each sample's reads, the reads no sample got and why, and the totals.

**Data:** the pooled lane of {{ref:bins}}, whose command wrote all three.

{{summary_cmd}}

{{summary}}

- A read is a template, here one pair, and each is assigned, passed through, unassigned, or removed.
- The column `frac_assigned` is the assigned share of the reads.
- The column `mean_read_len_by_input` gives each input's mean length, to catch an index read shorter than its tags.

{{per_cmd}}

{{per}}

- The column `frac_bases_unextracted` is the share of a sample's bases not in its output, here the index reads.

{{unassigned_cmd}}

{{unassigned}}

- The per-sample reads add up to `reads_assigned` ({{assigned}}), and the reasons to `reads_unassigned` ({{un}}).
- With the {{removed}} removed, they make up all {{total}} pairs of the pool, and each count equals the pairs in its files.
- A reason of `no_sample` means no sample claimed what the groups matched.
- A group with `minFindsPerGroup` adds rows that give the group and the bound it missed.
- Under `mode=nearest`, a `nearest_tie` row counts reads whose best match tied, as {{ref:wide}} counts by round.
