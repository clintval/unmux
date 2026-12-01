"""Lift SAM tags from FASTQ comments: every record of the round trip against the original BAM's, tags included."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cookbook as cb

ALIGNMENT = {"NM", "MD"}


def without(tags, names):
    return {k: v for k, v in tags.items() if k not in names}


def body(ctx, w, runs, templates):
    original = cb.sam_records(ctx, w, "modbam.unmapped.bam")
    back = cb.sam_records(ctx, w, "modbam.roundtrip.bam")
    direct = cb.sam_records(ctx, w, "direct.bam")
    cb.check(len(original) == len(back) == len(direct), "the round trip keeps every record")
    for (fa, ta), (fb, tb), (fd, td) in zip(original, back, direct):
        cb.check(fa[0] == fb[0] and fa[9] == fb[9] and fa[10] == fb[10],
                 f"{fa[0]}: the name, bases and qualities survive the round trip")
        cb.check(ALIGNMENT <= set(ta) and not ALIGNMENT & set(tb), f"{fa[0]}: the round trip drops the comment's NM and MD")
        cb.check(without(ta, ALIGNMENT | {"RG"}) == without(tb, {"RG"}),
                 f"{fa[0]}: every other tag but RG survives the round trip")
        cb.check(tb["RG"] == "modbam" != ta["RG"], f"{fa[0]}: RG is the new pool's read group")
        cb.check(fb[:11] == fd[:11] and without(tb, {"RG"}) == without(td, {"RG"}),
                 f"{fa[0]}: the round trip writes the record unmux writes from the BAM, but for the pool in RG")
    values = {
        "links": cb.source_links(ctx, ("modkit", "bc_anchored_10_reads.unmapped.bam")),
        "prep": cb.fence(runs["prep"].command, "bash"),
        "header": cb.fence(runs["prep"].out, "text"),
        "convert": cb.fence(runs["convert"].command, "bash"),
        "card": cb.card(ctx, runs["card"], "comment_tags", "squint's card for the first read after the round trip: its bases with "
                        "a quality strip, then its tags, MM and ML among them, lifted from the FASTQ comment."),
        "reads": cb.fmt(len(back)),
    }
    return values, []


cb.main("comment_tags", body)
