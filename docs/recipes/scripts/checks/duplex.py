"""Random duplex UMIs into RX: every record against its read pair, fgbio FastqToBam and fgumi extract, and the swapped pairs counted."""

import collections
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cookbook as cb
import fastquorum


def swapped(umi_pair):
    a, b = umi_pair.split("-")
    return f"{b}-{a}"


def pairs_of(ctx, w, path):
    """Each read pair by name: the flags, bases, qualities and tags of its records, the tags in any order."""
    pairs = collections.defaultdict(list)
    for fields, tags in cb.sam_records(ctx, w, path):
        pairs[fields[0]].append((fields[1], fields[9], fields[10], tuple(sorted(tags.items()))))
    return {name: tuple(records) for name, records in pairs.items()}


def header(ctx, w, path):
    return [line.split("\t") for line in ctx.sh(w, f"samtools view --no-PG -H {path}").out.splitlines()]


def fg_comparison(ctx, w, runs):
    fgbio = f"{cb.tool_version(runs['fgbio_version'], 'fgbio')} FastqToBam"
    fgumi = f"{cb.tool_version(runs['fgumi_version'], 'fgumi')} extract"
    mine = pairs_of(ctx, w, "SRR6109255.unmapped.bam")
    note = "with `--read-structures 10M1S+T 10M1S+T`"
    rows = [cb.concord(fgbio, mine, pairs_of(ctx, w, "fgbio.unmapped.bam"), note),
            cb.concord(fgumi, mine, pairs_of(ctx, w, "fgumi.unmapped.bam"), note)]
    cb.check(all(r["same"] == r["reads"] == len(mine) for r in rows),
             "fgbio and fgumi write each pair's flags, bases, qualities, RX, QX and RG as unmux does")
    order = [[t.split(":")[0] for t in f[11:]] for f, _ in (cb.sam_records(ctx, w, p)[0] for p in
             ("SRR6109255.unmapped.bam", "fgbio.unmapped.bam", "fgumi.unmapped.bam"))]
    cb.check(order == [["RX", "QX", "RG"], ["RG", "QX", "RX"], ["RG", "RX", "QX"]], f"each tool writes the tags in its own order ({order})")
    ours, theirs, its = (header(ctx, w, f"{t}.unmapped.bam") for t in ("SRR6109255", "fgbio", "fgumi"))
    cb.check(ours[1] == ["@RG", "ID:SRR6109255", "SM:SRR6109255", "LB:SRR6109255"]
             and theirs[1] == its[1] == ours[1] + ["PL:illumina"], "fgbio and fgumi add PL:illumina to the read group")
    cb.check(ours[0] == theirs[0] == its[0] == ["@HD", "VN:1.6", "SO:unsorted", "GO:query"],
             f"the three mark the file SO:unsorted GO:query ({ours[0]}, {theirs[0]}, {its[0]})")
    cb.check([h[1] for h in ours[2:]] == ["ID:unmux"] and len(theirs) == 2 and [h[1] for h in its[2:]] == ["ID:fgumi"],
             "the headers hold nothing else but a @PG line from unmux and from fgumi")
    values = {
        "fgbio_version": fgbio,
        "fgumi_version": fgumi,
        "fg_cmd": cb.fence(runs["fgbio"].command + "\n" + runs["fgumi"].command, "bash"),
        "fg_view_cmd": cb.fence(runs["fg_view"].command, "bash"),
        "fg_view": cb.fence(runs["fg_view"].out, "text"),
        "fg_table": cb.agreement_table("the other tool", [("fgbio FastqToBam", rows[0]), ("fgumi extract", rows[1])]),
        "fg_pairs": cb.fmt(len(mine)),
    }
    return values, rows


def body(ctx, w, runs, templates):
    structure = fastquorum.read_structure(ctx.fetch("fastquorum", "samplesheet.tiny.csv"), "SRR6109255_1.fastq.gz")
    cb.check(structure == "10M1S+T 10M1S+T", f"the test sheet gives the read structure 10M1S+T 10M1S+T ({structure})")
    r1 = list(cb.read_fastq(w / "SRR6109255_1.fastq.gz"))
    r2 = list(cb.read_fastq(w / "SRR6109255_2.fastq.gz"))
    records = cb.sam_records(ctx, w, "SRR6109255.unmapped.bam")
    cb.check(len(records) == 2 * len(r1) == 2 * len(r2), "one record for each read of each pair")
    pairs = collections.Counter()
    for k, (a, b) in enumerate(zip(r1, r2)):
        (f1, t1), (f2, t2) = records[2 * k], records[2 * k + 1]
        rx, qx = f"{a[1][:10]}-{b[1][:10]}", f"{a[2][:10]} {b[2][:10]}"
        cb.check(f1[0] == f2[0] == a[0].split()[0] and int(f1[1]) & 64 and int(f2[1]) & 128,
                 f"{a[0].split()[0]}: the records are the pair, first then second")
        cb.check(t1["RX"] == t2["RX"] == rx and t1["QX"] == t2["QX"] == qx,
                 f"{f1[0]}: RX and QX hold the UMI of R1, then of R2 ({rx}, {qx})")
        cb.check((f1[9], f1[10], f2[9], f2[10]) == (a[1][11:], a[2][11:], b[1][11:], b[2][11:]),
                 f"{f1[0]}: each record holds its read after the UMI and skipped base")
        pairs[rx] += 1
    both = {p for p in pairs if swapped(p) in pairs and swapped(p) != p}
    count = runs["swap"]
    cb.check(int(count.out) == len(both), f"the shell pipeline counts the swapped UMI pairs ({count.out.strip()} and {len(both)})")
    spacers = collections.Counter(s[10] for _, s, _ in r1 + r2)
    files = [("fastquorum", n) for n in ("SRR6109255_1.fastq.gz", "SRR6109255_2.fastq.gz", "samplesheet.tiny.csv")]
    fg_values, fg_rows = fg_comparison(ctx, w, runs)
    values = {
        "pairs": cb.fmt(len(r1)),
        "links": cb.source_links(ctx, *files),
        "structure": structure,
        "spacer_t": cb.pct(spacers["T"], len(r1) + len(r2)),
        "inputs_cmd": cb.fence(runs["inputs"].command, "bash"),
        "inputs": cb.fence(runs["inputs"].out, "text"),
        "duplex": cb.fence(runs["duplex"].command, "bash"),
        "view_cmd": cb.fence(runs["view"].command, "bash"),
        "view": cb.fence(runs["view"].out, "text"),
        "swapped": cb.fmt(len(both)),
        "umi_pairs": cb.fmt(len(pairs)),
        "molecules": cb.fmt(len(both) // 2),
        "swapped_pairs": cb.fmt(sum(pairs[p] for p in both)),
        "swap_cmd": cb.fence(count.command, "bash"),
        "swap": cb.fence(count.out, "text"),
        **fg_values,
    }
    return values, fg_rows


cb.main("duplex", body)
