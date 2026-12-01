"""Plain SAM or BAM pass-through keeps each alignment, and a whole-read template gives unmapped records like samtools reset."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cookbook as cb


def without_rg(ctx, w, path):
    """Each record by name with its eleven fields and its tags in order, RG left out."""
    return {f[0]: (tuple(f[:11]), tuple(t for t in f[11:] if not t.startswith("RG:"))) for f, _ in cb.sam_records(ctx, w, path)}


def header(ctx, w, path):
    return [line.split("\t") for line in ctx.sh(w, f"samtools view --no-PG -H {path}").out.splitlines()]


def lines(head, kind):
    return [h for h in head if h[0] == kind]


def kept_records(ctx, w, runs, aligned):
    """The records written as read keep their alignment and tags, and only RG and the @RG and @PG lines change."""
    kept = cb.sam_records(ctx, w, "modbam.kept.bam")
    pool = kept[0][1]["RG"]
    cb.check(runs["same"].out.strip() == "identical", f"apart from RG the kept records equal the input's ({runs['same'].out.strip()!r})")
    cb.check(len(kept) == len(aligned) and all(k[0][:11] == a[0][:11] for k, a in zip(kept, aligned)),
             "each kept record keeps its flag, position, MAPQ, CIGAR, bases and qualities")
    cb.check(all(k[1]["RG"] == pool != a[1]["RG"] for k, a in zip(kept, aligned)), "each kept record's RG becomes the pool")
    given, written = header(ctx, w, "modbam.aligned.bam"), header(ctx, w, "modbam.kept.bam")
    cb.check(written[0] == given[0] and lines(written, "@SQ") == lines(given, "@SQ") and lines(written, "@CO") == lines(given, "@CO"),
             "the kept header keeps the input's @HD, @SQ and @CO lines")
    cb.check(lines(written, "@PG")[:-1] == lines(given, "@PG") and lines(written, "@PG")[-1][1] == "ID:unmux",
             "the kept header keeps the input's @PG lines and adds unmux's")
    platform = next(f for f in lines(given, "@RG")[0] if f.startswith("PL:"))
    cb.check(lines(written, "@RG") == [["@RG", f"ID:{pool}", f"SM:{pool}", f"LB:{pool}"]],
             f"the pool's read group replaces the input's, {platform} included")
    cram = runs["cram"]
    cb.check(cram.code == 1 and "writing aligned records to CRAM is not supported" in cram.err
             and not (w / "modbam.kept.cram").exists(), "kept records headed for CRAM are refused before any file is written")
    return {"platform": platform}


def body(ctx, w, runs, templates):
    aligned = cb.sam_records(ctx, w, "modbam.aligned.bam")
    kept_values = kept_records(ctx, w, runs, aligned)
    same = runs["compare"]
    cb.check(same.out.strip() == "identical", f"apart from RG the records equal what samtools reset writes ({same.out.strip()!r})")
    unmapped = cb.sam_records(ctx, w, "modbam.unmapped.bam")
    cb.check(all(a[1]["MM"] == u[1]["MM"] and a[1]["ML"] == u[1]["ML"] for a, u in zip(aligned, unmapped)),
             "MM and ML are unchanged on both records")
    cb.check(all(u[0][9] == (cb.revcomp(a[0][9]) if int(a[0][1]) & 16 else a[0][9]) for a, u in zip(aligned, unmapped)),
             "the reverse-strand read is the reverse complement of its aligned SEQ")
    cb.check(all(u[0][1:9] == ["4", "*", "0", "0", "*", "*", "0", "0"] for u in unmapped),
             "each record is unmapped: flag 4, no position or CIGAR, MAPQ 0")
    head = header(ctx, w, "modbam.unmapped.bam")
    cb.check(head[0] == ["@HD", "VN:1.6", "SO:unsorted", "GO:query"] and [h[0] for h in head[1:]] == ["@RG", "@PG"],
             f"the unmapped header holds @HD, the pool's read group and unmux's @PG line ({[h[0] for h in head]})")
    pool = unmapped[0][1]["RG"]
    reset = cb.sam_records(ctx, w, "reset.bam")
    cb.check(all(u[1]["RG"] == pool for u in unmapped) and all(r[1]["RG"] == a[1]["RG"] != pool for r, a in zip(reset, aligned)),
             "unmux sets RG to the pool where samtools reset keeps the input's")
    row = cb.concord("samtools reset", without_rg(ctx, w, "modbam.unmapped.bam"), without_rg(ctx, w, "reset.bam"), "RG left out")
    dropped = sorted(set(aligned[0][1]) - set(unmapped[0][1]))
    values = {
        "links": cb.source_links(ctx, ("modkit", "fwd_rev_modbase_records.bam")),
        "convert": cb.fence(runs["convert"].command, "bash"),
        "card_kept": cb.card(ctx, runs["card_kept"], "passthrough_kept", "squint's picture of the first read kept with its alignment: the read over the reference with its quality, 5hmC and 5mC strips, and its record's CIGAR and NM."),
        "same_cmd": cb.fence(runs["same"].command, "bash"),
        "same": cb.fence(runs["same"].out, "text"),
        "unmap": cb.fence(runs["unmap"].command, "bash"),
        "card_unmapped": cb.card(ctx, runs["card_unmapped"], "passthrough_unmapped", "squint's card for the unmapped copy of the first read: its bases over a cycle axis with a quality strip, then its tags, MM and ML among them."),
        "dropped": ", ".join(dropped),
        "compare_cmd": cb.fence(same.command, "bash"),
        "compare": cb.fence(same.out, "text"),
        **kept_values,
    }
    return values, [row]


cb.main("passthrough", body)
