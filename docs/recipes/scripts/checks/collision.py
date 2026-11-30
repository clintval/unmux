"""The tag-collision check: what unmux refuses before it reads a record, and the colliding pairs it only warns about."""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cookbook as cb


def snapshot(w):
    return {p.relative_to(w).as_posix(): cb.sha256(p) if p.is_file() else "directory" for p in sorted(w.rglob("*"))}


def refused(ctx, w, command, expected):
    before = snapshot(w)
    run = ctx.sh(w, command, ok=(1,))
    error = cb.log_lines(run.err, ["ERROR"])
    cb.check(expected in error, f"the refusal says: {expected}")
    cb.check(snapshot(w) == before, "the refused run wrote and changed no file")
    return error


def warnings(run):
    return [line for line in run.err.split("\n") if "WARN" in line]


def body(ctx, w, runs, templates):
    error = refused(ctx, w / "tenx", templates["tenx_all"], "with mode=all this silently mis-assigns reads")
    a, b, bases = re.search(r"tags `([ACGT]+)` and `([ACGT]+)` can both match one read within dist=1 \(the bases `([ACGT]+)`", error).groups()
    cb.check(cb.hamming(a, b) == 2 and cb.hamming(bases, a) == cb.hamming(bases, b) == 1,
             "the refused pair differs in two places, and the bases given are one substitution from each")
    rounds =[[r["seq"] for r in cb.read_tsv(w / "splitseq" / name)] for name in ("round1.tags.txt", "round2_3.tags.txt")]
    apart = min(cb.hamming(x, y) for seqs in rounds for i, x in enumerate(seqs) for y in seqs[i + 1:])
    cb.check(apart >= 3, "one substitution never brings a SPLiT-seq read within reach of two barcodes of a round")
    indel = warnings(runs["indel"])
    by_round = {r: [line for line in indel if f"group `{r}`" in line] for r in ("round1", "round2", "round3")}
    cb.check(sum(map(len, by_round.values())) == len(indel), "every warning of the SPLiT-seq run is about a round's tags")
    for r, lines in by_round.items():
        pairs = [line for line in lines if f"group `{r}`: tags `" in line]
        more = re.search(r"(\d+) more pairs", lines[-2])
        total = re.search(r"(\d+) pairs of tags can match one read only through an indel; remove mode=all", lines[-1])
        cb.check(len(lines) == len(pairs) + 2 and more is not None and total is not None
                 and all("with mode=all such a read goes to one of the tags by tie-break" in line for line in lines[:-1]),
                 f"{r}: under mode=all, colliding pairs listed, the rest counted, and a last warning to remove mode=all")
        cb.check(int(more.group(1)) + len(pairs) == int(total.group(1)),
                 f"{r}: the pairs listed and counted are the pairs only an indel brings together")
    round1 = by_round["round1"]
    excerpt = [round1[0], "…", round1[-2], round1[-1]]
    narrow = refused(ctx, w / "splitseq", templates["narrow"], "could never match; widen loc to 8 bp")
    values = {
        "tenx_all": cb.fence(templates["tenx_all"], "bash"),
        "error": cb.fence(error, "text"),
        "apart": str(apart),
        "indel": cb.details("The command", cb.fence(runs["indel"].command, "bash")),
        "indel_warnings": cb.fence("\n".join(excerpt), "text"),
        "narrow": cb.details("The command", cb.fence(templates["narrow"], "bash")),
        "narrow_error": cb.fence(narrow, "text"),
    }
    return values, []


cb.main("collision", body)
