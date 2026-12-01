"""Paired FASTQ to an unmapped BAM: every record against its FASTQ read, samtools import, fgbio FastqToBam and fgumi extract."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cookbook as cb


def header(ctx, w, path):
    return [line.split("\t") for line in ctx.sh(w, f"samtools view --no-PG -H {path}").out.splitlines()]


def fg_comparison(ctx, w, runs, mine):
    fgbio = f"{cb.tool_version(runs['fgbio_version'], 'fgbio')} FastqToBam"
    fgumi = f"{cb.tool_version(runs['fgumi_version'], 'fgumi')} extract"
    cb.check(runs["fg_compare"].out.split("\n")[:2] == ["fgbio identical", "fgumi identical"],
             f"fgbio and fgumi write the records unmux writes ({runs['fg_compare'].out.strip()!r})")
    rows = [cb.concord(fgbio, mine, cb.by_name(ctx, w, "fgbio.unmapped.bam"), "with the same read group"),
            cb.concord(fgumi, mine, cb.by_name(ctx, w, "fgumi.unmapped.bam"), "with the same read group")]
    cb.check(all(r["same"] == r["reads"] == len(mine) for r in rows), "fgbio and fgumi make unmux's call on every read")
    ours, theirs, its = (header(ctx, w, f"{t}.unmapped.bam") for t in ("sampleA", "fgbio", "fgumi"))
    cb.check(ours[0] == theirs[0] == its[0] == ["@HD", "VN:1.6", "SO:unsorted", "GO:query"],
             f"the three mark the file SO:unsorted GO:query ({ours[0]}, {theirs[0]}, {its[0]})")
    cb.check(ours[1] == theirs[1] == its[1] and ours[1][0] == "@RG", "the three write the same @RG line")
    cb.check([h[1] for h in ours if h[0] == "@PG"] == ["ID:unmux"] and not any(h[0] == "@PG" for h in theirs)
             and [h[1] for h in its if h[0] == "@PG"] == ["ID:fgumi"], "unmux and fgumi add a @PG line and fgbio none")
    cb.check(len(ours) == len(theirs) + 1 == len(its), "the headers hold nothing else")
    values = {
        "fgbio_version": fgbio,
        "fgumi_version": fgumi,
        "fg_cmd": cb.fence("\n".join(runs[k].command for k in ("fgbio", "fgumi", "fg_compare")), "bash"),
        "fg_compare": cb.fence(runs["fg_compare"].out, "text"),
        "fg_table": cb.agreement_table("the other tool", [("fgbio FastqToBam", rows[0]), ("fgumi extract", rows[1])]),
    }
    return values, rows


def body(ctx, w, runs, templates):
    run, same = runs["convert"], runs["compare"]
    records = cb.sam_records(ctx, w, "sampleA.unmapped.bam")
    mates = [list(cb.read_fastq(w / f"sampleA_R{r}.fastq.gz")) for r in (1, 2)]
    cb.check(len(records) == 2 * len(mates[0]), "one record per read")
    for k, (fields, tags) in enumerate(records):
        name, seq, qual = mates[k % 2][k // 2]
        cb.check((fields[0], fields[9], fields[10]) == (name, seq, qual), f"record {k} equals its FASTQ read")
        cb.check(int(fields[1]) == (77 if k % 2 == 0 else 141) and fields[4] == "0" and tags == {"RG": "sampleA"},
                 f"record {k}: flags 77 or 141, MAPQ 0 and only RG")
    cb.check(runs["header"].out.splitlines() == ["@HD\tVN:1.6\tSO:unsorted\tGO:query", "@RG\tID:sampleA\tSM:sampleA\tLB:sampleA\tPL:ILLUMINA"],
             "the header holds only @HD, the pool's read group and the @PG lines")
    cb.check(same.out.strip() == "identical", f"the records equal those of samtools import ({same.out.strip()!r})")
    mine = cb.by_name(ctx, w, "sampleA.unmapped.bam")
    rows = [cb.concord("samtools import", mine, cb.by_name(ctx, w, "samtools.unmapped.bam"), "with `-r` for the read group")]
    fg_values, fg_rows = fg_comparison(ctx, w, runs, mine)
    values = {
        "pairs": cb.fmt(len(mates[0])),
        "run_link": cb.link("SRR390728", ctx.sources[("sra-SRR390728", "SRR390728_1.fastq")].url),
        "fetch": cb.fence(cb.fetch_command(ctx, "sra-SRR390728", "SRR390728_1.fastq"), "bash"),
        "convert": cb.fence(run.command, "bash"),
        "header": cb.console(runs["header"]),
        "card": cb.card(ctx, runs["card"], "fastq_to_ubam", "squint's card for read pair SRR390728.1: R1 and R2, each 36 bases over a cycle axis with a quality strip and the read group sampleA."),
        "compare_cmd": cb.fence(same.command, "bash"),
        "compare": cb.fence(same.out, "text"),
        **fg_values,
    }
    return values, rows + fg_rows


cb.main("fastq_to_ubam", body)
