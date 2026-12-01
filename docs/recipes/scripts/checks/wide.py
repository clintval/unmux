"""Search windows wider than their tags: the README windows against windows 1 bp wider under each mode."""

import collections
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cookbook as cb
import splitseq


def names(ctx, w, path):
    return {f[0] for f, _ in cb.sam_records(ctx, w, path)}


def pair_lines(run):
    return [line for line in run.err.split("\n") if "WARN" in line and ": tags `" in line]


def pairs_of(lines):
    return [re.search(r"group `\w+`: tags `\w+` and `\w+`", line).group(0) for line in lines]


def body(ctx, w, runs, templates):
    cells = splitseq.called_cells(ctx, w)
    base = ctx.work("splitseq")
    near = w / "nearest"
    reference = {f[0]: t.get("CB") for f, t in cb.sam_records(ctx, base, "splitseq.unmapped.bam")}
    oracle = splitseq.splitseq_oracle(w, splitseq.README_READS["R2.fastq.gz"])
    total = len(oracle)
    rows = [
        ("README windows, `dist=1`", splitseq.splitseq_scores(ctx, base, "splitseq.unmapped.bam", cells)),
        ("1 bp wider, `dist=1:1:2,mode=all`", splitseq.splitseq_scores(ctx, w, "splitseq.unmapped.bam", cells, reference)),
        ("1 bp wider, `dist=1:1:2,mode=nearest`", splitseq.splitseq_scores(ctx, near, "splitseq.unmapped.bam", cells, reference)),
    ]
    for label, (written, found, _, _) in rows:
        cb.check(written == found, f"{label}: every written read has a CB")
    table = "\n".join([
        "| Command | Written, each with a CB | CB of a called cell | Other CB | Unassigned | CB changed from the README windows |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ] + [f"| {label} | {cb.fmt(n)} | {cb.fmt(inc)} | {cb.fmt(n - inc)} | {cb.fmt(total - n)} | "
         + ("" if label.startswith("README") else cb.fmt(chg)) + " |" for label, (n, _, inc, chg) in rows])
    (_, readme), (_, wide_all), (_, wide_nearest) = rows

    run, run2 = runs["wide_all"], runs["wide_nearest"]
    warned = [line for line in run.err.split("\n") if "wider than" in line]
    cb.check(len(warned) == 3 and all("the leftmost match wins; remove mode=all" in line for line in warned),
             "under mode=all, each round warns about its window and advises removing mode=all")
    through = [line for line in run.err.split("\n") if "only through an indel; remove mode=all" in line]
    pairs = pair_lines(run) + [line for line in run.err.split("\n") if "WARN" in line and "more pairs" in line] + through
    cb.check(len(through) == 3 and len(pairs) + len(warned) == run.err.count("WARN"), "the rest of the mode=all warnings are about tag pairs")
    cb.check(pairs_of(pair_lines(run2)) == pairs_of(pair_lines(run)) and "wider than" not in run2.err,
             "mode=nearest lists the same pairs and gives no window warning")

    all_written, near_written = names(ctx, w, "splitseq.unmapped.bam"), names(ctx, near, "splitseq.unmapped.bam")
    cb.check(near_written <= all_written, "every read mode=nearest writes, mode=all writes too")
    reasons = {}
    for fields, tags in cb.sam_records(ctx, near, "qc.unassigned.bam"):
        qc = json.loads(tags["ZS"])
        why = (qc["reason"], qc["group"], qc.get("found"))
        cb.check(reasons.setdefault(fields[0], why) == why, "one reason per read")
    cb.check(set(reasons) == set(oracle) - near_written and names(ctx, near, "qc.unmapped.bam") == near_written,
             "the QC run writes the reads of the mode=nearest run and leaves the rest unassigned")
    tied = {n: group for n, (reason, group, _) in reasons.items() if reason == "nearest_tie"}
    by_round = collections.Counter(tied.values())
    cb.check(all(why[0] == "nearest_tie" or why[::2] == ("find_constraint", 0) for why in reasons.values()),
             "a read mode=nearest leaves unassigned ties in a round or finds nothing in one")
    tie_broken = all_written - near_written
    cb.check(tie_broken <= set(tied), "each read that mode=all writes and mode=nearest does not is unassigned as nearest_tie")
    info = cb.log_lines(run2.err, ["unassigned as nearest_tie"])
    counted = re.search(r"([\d,]+) reads unassigned as nearest_tie \((.*)\)", info)
    listed = {group: int(n.replace(",", "")) for group, n in (part.split("=") for part in counted.group(2).split(", "))}
    cb.check(int(counted.group(1).replace(",", "")) == len(tied) and listed == dict(by_round),
             "the nearest_tie line of the log counts the QC run's tied reads by round")
    metrics = {r["group"]: int(r["reads"]) for r in cb.read_tsv(near / "qc.metrics.unassigned.tsv") if r["reason"] == "nearest_tie"}
    cb.check(metrics == dict(by_round), "the unassigned metrics give a nearest_tie row per round with its reads")

    unbound = {f[0]: t.get("CB") for f, t in cb.sam_records(ctx, near, "unbound.unmapped.bam")}
    nearest_cb = {f[0]: t["CB"] for f, t in cb.sam_records(ctx, near, "splitseq.unmapped.bam")}
    cb.check(set(unbound) == set(oracle) and {n: c for n, c in unbound.items() if c} == nearest_cb,
             "without find bounds, mode=nearest writes every read, with a CB only on the reads the bounded run writes")
    cb.check(all(unbound[n] is None for n in tied), "without find bounds, a read that ties in a round is written with no CB")
    values = {
        "missing_round": cb.fmt(sum(1 for v in oracle.values() if not v)),
        "wide_all": cb.fence(run.command, "bash"),
        "warned": cb.fence("\n".join(warned), "text"),
        "pairs": cb.fmt(len(pairs)),
        "wide_nearest": cb.details("The command", cb.fence(run2.command, "bash")),
        "called": cb.fmt(len(set(cells.values()))),
        "table": table,
        "more_cells": cb.fmt(wide_all[2] - readme[2]),
        "changed_all": cb.fmt(wide_all[3]),
        "extra_other": cb.fmt((wide_all[1] - wide_all[2]) - (readme[1] - readme[2])),
        "more_nearest": cb.fmt(wide_nearest[2] - readme[2]),
        "changed_nearest": cb.fmt(wide_nearest[3]),
        "extra_other_nearest": cb.fmt((wide_nearest[1] - wide_nearest[2]) - (readme[1] - readme[2])),
        "tie_broken": cb.fmt(len(tie_broken)),
        "ties": cb.fence(info, "text"),
        "also": cb.fmt(len(tied) - len(tie_broken)),
        "reads": cb.fmt(total),
        "tied": cb.fmt(len(tied)),
    }
    return values, []


cb.main("wide", body)
