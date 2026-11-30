Use this to see why a read went where it did. The `--qc-tag` option writes a JSON summary of the match into a tag, ZS unless another is given, in the FASTQ comment or on the SAM record.

**Data:** the pooled lane of {{ref:bins}}.

{{command}}

A fig2b read whose i7 had one mismatch, a fig2c read, a PhiX read, and the fig2b read the PhiX rule took with one substitution:

{{show_cmd}}

{{show}}

Each matched group lists the tag it matched, where (`loc` is file, start and end), the observed bases, and the substitutions and indels it took; a `str` field marks a match on the reverse strand. The fig2c read {{why}}, so no sample claims it and its reason is `no_sample`. A removed read gives the `--remove` rule that took it. The PhiX read lists no groups: neither index matched, and the read holds {{kmers}} of the PhiX k-mers exactly, so under `mode=nearest`, the default, the `phix` group settles on none of them, and the whole-group rule `--remove phix` removes a read on any match within `dist`. The last read holds only one PhiX k-mer within one substitution, the one its record gives: such a record is how to find out why a read was removed by mistake. The workflow checks each record's outcome against the file it is in.
