"""10x Chromium cell barcodes and UMIs: CB against a lookup in the whole keeplist, and CR, CY, UR, UB and UY against R1."""

import collections
import os
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cookbook as cb

FILES = ("S10_L001_R1_001.fastq.gz", "S10_L001_R2_001.fastq.gz", "10xv2_whitelist.txt")
READS = ("sampleA_R1.fastq.gz", "sampleA_R2.fastq.gz")


def body(ctx, w, runs, templates):
    run = runs["tag"]
    rows = cb.read_tsv(w / "cells.tsv")
    listed = [line.strip() for line in (w / "10xv2_whitelist.txt").read_text().splitlines() if line.strip()]
    keep = set(listed)
    cb.check(len(keep) == len(listed) and [row["seq"] for row in rows] == listed and [row["id"] for row in rows] == [str(n) for n in range(1, len(rows) + 1)],
             "cells.tsv holds every keeplist barcode once, in order, numbered from 1")
    records = cb.sam_records(ctx, w, "sampleA.unmapped.bam")
    r1 = {name.split()[0]: (seq, qual) for name, seq, qual in cb.read_fastq(w / READS[0])}
    r2 = {name.split()[0]: (seq, qual) for name, seq, qual in cb.read_fastq(w / READS[1])}
    cb.check(len(records) == len(r1), "one record per read pair")
    stem = os.path.commonprefix([name.split(".")[0] for name in READS])
    pool = re.sub(r"[_.-]*R$", "", stem)
    header = ctx.sh(w, "samtools view -H sampleA.unmapped.bam").out
    cb.check(f"@RG\tID:{pool}\t" in header, f"the read group is {pool}, the stem of the file names without the read marker")

    def neighbors(observed):
        return {observed[:p] + b + observed[p + 1:] for p in range(16) for b in cb.BASES if b != observed[p]}

    def oracle(observed):
        if observed in keep:
            return observed, "exact"
        hits = neighbors(observed) & keep
        return (hits.pop(), "corrected") if len(hits) == 1 else (None, "tied" if hits else "far")

    agree = exact = corrected = 0
    kinds = collections.Counter()
    mine, theirs = {}, {}
    pick_fixed = pick_none = None
    for fields, tags in records:
        seq, qual = r1[fields[0]]
        want, kind = oracle(seq[:16])
        kinds[kind] += 1
        got = tags.get("CB")
        agree += got == want
        mine[fields[0]], theirs[fields[0]] = got, want
        cb.check(tags["CR"] == seq[:16] and tags["CY"] == qual[:16], f"{fields[0]}: CR and CY are R1 bases 0 to 16")
        cb.check(tags["UR"] == tags["UB"] == seq[16:26] and tags["UY"] == qual[16:26], f"{fields[0]}: UR, UB and UY are R1 bases 16 to 26")
        cb.check((fields[9], fields[10]) == r2[fields[0]], f"{fields[0]}: the record is R2")
        cb.check(tags["RG"] == pool, f"{fields[0]}: the read group is the pool {pool}")
        if got is None:
            pick_none = pick_none or (fields[0] if kind == "far" else None)
        elif got == seq[:16]:
            exact += 1
        else:
            corrected += 1
            pick_fixed = pick_fixed or fields[0]
    cb.check(agree == len(records), f"CB agrees with the whole keeplist on every read ({agree} of {len(records)})")
    none = kinds["far"] + kinds["tied"]
    view_cmd = templates["card"].replace("{{fixed}}", str(pick_fixed)).replace("{{none}}", str(pick_none))
    view = ctx.draw(w, view_cmd)
    shown = [line for line in run.err.split("\n") if "WARN" in line]
    pairs = [line for line in shown if "group `cb`: tags `" in line and "mode=nearest leaves ambiguous reads unassigned" in line]
    rest = re.search(r"group `cb`: at least (\d+) more pairs \(counting stopped at (\d+)\)", shown[-1] if shown else "")
    cb.check(rest is not None and len(shown) == len(pairs) + 1 and int(rest.group(1)) + len(pairs) == int(rest.group(2)),
             "unmux warns only about pairs of keeplist barcodes: some listed, then a count of the rest up to its limit")
    excerpt = "\n".join(shown[:3] + (["…"] + shown[-1:] if len(shown) > 4 else shown[3:]))
    values = {
        "reads": cb.fmt(len(records)),
        "links": cb.source_list(ctx, *(("nfcore", name) for name in FILES)),
        "keeplist": cb.fmt(len(keep)),
        "cells_cmd": cb.fence(runs["cells"].command, "bash"),
        "cells": cb.tsv_head(w / "cells.tsv"),
        "tag": cb.fence(run.command, "bash"),
        "card": cb.card(ctx, view, "tenx", "squint's cards for two 10x reads: one with no keeplist barcode near, so no CB, then "
                        "one whose barcode was corrected, CB beside CR and its quality strip, each with its UMI in UR and UB."),
        "exact": cb.fmt(exact),
        "corrected": cb.fmt(corrected),
        "none": cb.fmt(none),
        "far": cb.fmt(kinds["far"]),
        "tied": f" and {cb.fmt(kinds['tied'])} with two or more." if kinds["tied"] else ".",
        "listed": cb.fmt(len(pairs)),
        "limit": cb.fmt(int(rest.group(2))),
        "warnings": cb.fence(excerpt, "text"),
        "pool": pool,
        "stem": stem,
        "separator": stem[len(pool):-1],
    }
    return values, [cb.concord("the whole 10x keeplist", mine, theirs, "")]


cb.main("tenx", body)
