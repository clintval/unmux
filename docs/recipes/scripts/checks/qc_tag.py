"""Explain one read's assignment with --qc-tag: four reads of the PhiX-bin lane, each with the outcome of its file."""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cookbook as cb


def within(seq, tag, most):
    """Whether the tag or its reverse complement is within `most` substitutions of some bases of seq."""
    return any(cb.hamming(seq[p:p + len(t)], t) <= most for t in (tag, cb.revcomp(tag)) for p in range(len(seq) - len(t) + 1))


def body(ctx, w, runs, templates):
    barcodes = {row["id"]: row["seq"] for row in cb.read_tsv(w / "i7.tsv")}
    i5s = [row["seq"] for row in cb.read_tsv(w / "i5.tsv")]
    kmers = [row["seq"] for row in cb.read_tsv(w / "phix.tsv")]
    fixed = sample = None
    i1 = {n.split()[0]: s for n, s, _ in cb.read_fastq(w / "I1.fastq.gz")}
    i2 = {n.split()[0]: s for n, s, _ in cb.read_fastq(w / "I2.fastq.gz")}
    for path in sorted((w / "fastq").glob("N*.R1.fastq.gz")):
        i7 = barcodes[path.name.split("_")[0]]
        hit = next((n.split()[0] for n, _, _ in cb.read_fastq(path) if cb.hamming(i1[n.split()[0]], i7) == 1), None)
        if hit:
            fixed, sample = hit, path.name.split(".")[0]
            break
    other = next(n.split()[0] for n, _, _ in cb.read_fastq(w / "fastq" / "Undetermined.0.fastq.gz"))
    removed = {h.split()[0]: (s, json.loads(h.split("ZS:Z:", 1)[1])) for h, s, _ in cb.read_fastq(w / "removed" / "PhiX.0.fastq.gz")}
    phix = next(n for n in removed if n.startswith("A00488"))
    stray = next(n for n, (_, qc) in removed.items() if n.startswith("M03958")
                 and any(g["g"] == "phix" for g in qc["groups"]) and all(g["sub"] > 0 for g in qc["groups"] if g["g"] == "phix"))
    show = (templates["show"].replace("{{sample}}", sample).replace("{{fixed}}", fixed).replace("{{other}}", other)
            .replace("{{phix}}", phix).replace("{{stray}}", stray))
    out = ctx.sh(w, show)
    lines = out.out.splitlines()
    cb.check(len(lines) == 4, "one header line per read shown")
    shown = [json.loads(line.split("ZS:Z:", 1)[1]) for line in lines]
    cb.check([qc["outcome"] for qc in shown] == ["assigned", "unassigned", "removed", "removed"], "each read's QC outcome is its file's")
    cb.check(shown[0]["sample"] == sample, "the assigned read's QC sample")
    matched = [g["g"] for g in shown[1]["groups"]]
    why = {(): "matched neither index", ("i7",): "matched an i7 of the sheet but not its i5"}[tuple(matched)]
    cb.check(all(qc["rule"] == qc["group"] == "phix" for qc in shown[2:]), "each removed read gives the rule that removed it")
    seq, qc = removed[phix]
    exact = sum(within(seq, k, 0) for k in kmers)
    cb.check(qc["groups"] == [] and exact >= 2, "the PhiX read's QC lists no group, and the read holds several PhiX k-mers exactly")
    cb.check(not any(cb.hamming(i1[phix][:8], t) <= 1 for t in barcodes.values()) and not any(cb.hamming(i2[phix][:8], t) <= 1 for t in i5s),
             "neither index read of the PhiX read is within one substitution of an index of the sheet")
    seq, qc = removed[stray]
    near = [k for k in kmers if within(seq, k, 1)]
    hit = next(g for g in qc["groups"] if g["g"] == "phix")
    cb.check(near == [hit["tag"]] and hit["sub"] == 1 and hit.get("str") == "-",
             "the fig2b read in the PhiX bin holds one PhiX k-mer, on the reverse strand with one substitution")
    values = {
        "command": cb.fence(runs["qc"].command, "bash"),
        "show_cmd": cb.fence(show, "bash"),
        "show": cb.fence(out.out, "text"),
        "why": why,
        "kmers": cb.fmt(exact),
    }
    return values, []


cb.main("qc_tag", body)
