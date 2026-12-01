Explain where each read went: the option `--qc-tag` writes a JSON summary of its match to a tag, ZS by default.

**Data:** the pooled lane of {{ref:bins}}.

{{command}}

A fig2b read whose i7 had one mismatch, a fig2c read, a PhiX read, and a fig2b read the PhiX rule took:

{{show_cmd}}

{{show}}

- Each matched group lists its tag, where it matched (`loc`: file, start, and end), the bases, and the edits.
- A `str` field marks a match on the reverse strand, and a removed read gives the `--remove` rule that took it.
- The fig2c read {{why}}, so no sample claims it and its reason is `no_sample`.
- The PhiX read lists no groups: it holds {{kmers}} PhiX k-mers exactly, so `mode=nearest` settles on none of them.
- The whole-group rule `--remove phix` still removes it, on any match within `dist`.
- The last read holds one PhiX k-mer within one substitution, and its record says which.
- Such a record shows why a read was removed by mistake.
