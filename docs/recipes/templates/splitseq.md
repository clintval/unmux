Correct SPLiT-seq's three cell barcodes on R2, join them in `CB`, and tag each read's UMI, as the README does.

**Data:** {{reads}} read pairs of SRA run {{run_link}}, LR-Split-seq's C2C12_short_1k library (Rebboah et al. 2021).

- The Parse Biosciences v1 kit made it, and R2 has the split-seq-pipeline's chemistry v2 layout.
- R2 holds a 10 bp UMI, round 3, linker 1, round 2, linker 2, and round 1, N the UMI and I a barcode:

```text
{{amp}}
```

The barcodes are the pipeline's published lists:

{{links}}

{{fetch}}

{{r2}}

Make the two tag files from the published lists:

{{tags_cmd}}

{{tags}}

{{demux}}

{{card}}

- CB joins the three corrected barcodes with `-`, and CY their qualities with spaces; RX and QX hold the UMI.
- A read that misses any round fails `minFindsPerGroup=1` and is dropped.
- {{written}} of {{reads}} reads were written, each with the CB, CY, RX, and QX of the workflow's own lookup.
- {{in_cells}} of them belong to {{kept_cells}} of the {{called}} cells split-pipe called in this library ({{geo_link}}).
- The barcodes are at least {{apart}} substitutions apart, so under `mode=nearest` no window is near two.
- Without `--pool`, every record gets `RG:Z:{{pool}}`, from `{{stem}}`, the input names' stem less its read marker.

unmux warns that {{share}} of the reads were unassigned, the {{dropped}} that miss a round:

{{warnings}}

- Each round-1 well primes with an oligo-dT and a random-hexamer barcode, so a cell gets two CBs.
- {{both}} called cells appear under both here; a cell list joins them, as in {{ref:match}}.

{{splitcode}} reads this layout in its SPLiT-seq tutorial ({{rst_link}}), with these barcode files:

{{splitcode_links}}

Its config.txt:

{{config}}

{{splitcode_cmd}}

- As the tutorial gives it, with one `-o` file, splitcode stops with `Error: Incorrect number of output files`.
- A second `-o` name, whose file stays empty, is the only change; output_R2.fastq.gz then holds the rounds.
- The tutorial's round-1 files hold {{tutorial1}} barcodes, {{shared}} of them among this library's {{library1}}.

A second run puts this library's oligo-dT and random-hexamer barcodes in r1_T.txt and r1_R.txt:

{{lists_cmd}}

{{agreement}}

- With this library's lists, splitcode makes unmux's call on every read: {{library_same}} with a CB and {{library_neither}} without.
- With the tutorial's files, {{outside}} of the {{unmux_only}} reads only unmux calls have a round-1 barcode outside its lists.{{two}}
- The {{other_only}} reads only splitcode calls hold a tutorial round-1 barcode, {{other_exact}} exactly, far from this library's.
- The {{differ}} calls that differ agree on rounds 2 and 3.
- Their round 1 is one off this library's barcode and {{differ_round1}}, which splitcode takes.

How unmux expresses splitcode's settings:

| splitcode | unmux |
| --- | --- |
| tag files such as `r1_R.txt$`, one tag per line, each its own id (`r1_R-0`, `r1_R-1`, …), in group `round1` | `--group "round1=round1.tags.txt"`, one tag file for both primers, with an `id` column |
| `distances` 1 | `dist=1` |
| `locations` 1,78,86 | `loc=1:78:86` |
| `minFindsG` 1 for round 1, and 2 for rounds 2 and 3 together | `minFindsPerGroup=1` on each round |
| `@extract 1:0<umi[10]>` | `--extract "umi=1:0:10"` and `--tag "RX=umi"` |
| `@extract <output_R2{*}>`, the corrected tags stitched together | `--tag "CB=bc1+bc2+bc3"` |
| `--select=0`, writing R1 only | `--template "cdna"` |
| without `--min-delta`, bases within `distances` of two tags with different ids match neither, even when one is closer | `mode=nearest` with `delta` above `dist`, such as `dist=1,delta=2` |
| `--min-delta N-1`, which takes the closest tag when the error counts of any two of the tags the bases match differ by more than N-1, so among three or more it can take one of two that tie | `mode=nearest` with `delta=N`, which takes the best match when it beats the runner-up by at least N; the default, `delta=1`, corresponds to `--min-delta 0` |
| each start position judged on its own, from left to right, with the search going on past each match, so two tags that match a wide window at different positions are no tie | closer to `mode=all`, where every match counts and the leftmost of equally close ones wins, than to `mode=nearest`, which compares the matches across the window and leaves a tie unassigned |
| `--keep-grp`, files of tag-group arrangements to keep | `--sample-sheet` |
| `--subs`, such as to turn R barcodes into T barcodes | a `match=` group with a column, as in {{ref:match}} |
| `--revcomp` | `bothStrands=true` |
| `next` and `previous`, with the bases between | `next=` |
| `--partial5` and `--partial3` | `partial5` and `partial3` |
| `--qtrim` and `--filter-len` | no equivalent |
| `--assign` and `--mapping`, an ID for each combination of tags | no equivalent |

- splitcode trims bases by quality, filters reads by length, and can give each combination of tags a short ID.
- It also nests configurations and remultiplexes reads.
