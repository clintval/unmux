Keep the reads that match no sample, as `bcl-convert` writes Undetermined files, and bin spike-ins such as PhiX.

**Data:** a lane pooled from three real runs, so the origin of every read is known:

- the {{fig2b}} fig2b reads of {{ref:uditas}};
- the first {{fig2c}} reads of the fig2c run, whose i5 the fig2b sheet lacks ({{fig2c_link}});
- {{phix_run}} read pairs of the PhiX control run {{run_link}}, fetched with fg-sra:

{{fetch}}

- SRA kept the PhiX run's index only in its spot group, `GGGGGGGG+AGATCTCG`, so its I1 and I2 are built from it.

The PhiX tags are 24-mers taken every 12 bases of the PhiX174 genome, {{phix_link}}:

{{kmers}}

{{phix}}

{{demux}}

{{listing_cmd}}

{{listing}}

{{unassigned}}

- The `phix` group looks for the 24-mers on either strand of R1, and `--remove` bins the reads it matches.
- A rule on a whole group removes a read on any match within `dist`, even where two tags tie.
- The `--unassigned` pattern keeps the reads that match no sample, one file per input with `%source`.
- The PhiX bin holds all {{phix_run}} PhiX pairs and {{kept_out}} UDiTaS pairs, {{exact}} exact and {{near}} one substitution off.
- Two or more tags tie for the closest in {{tied}} of the binned pairs.
- Undetermined holds the other {{undetermined}} fig2c pairs, and the samples the other {{assigned}} fig2b pairs.
- With `dist=0` in the `phix` group, the bin takes {{exact_phix}} PhiX pairs and {{exact_others}} others.
- With `minFindsPerGroup=1` on both index groups, the metrics give i7 for {{fails_i7}} pairs and i5 for {{fails_i5}}.
- Pass the `--out` pattern itself to `--unassigned` to keep unassigned reads in the `--out` files.
