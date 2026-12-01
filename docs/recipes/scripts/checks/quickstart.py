"""The README's Quick Start: three reads sorted by the 8 bp barcode at their start, one substitution allowed."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cookbook as cb
import illumina

BARCODES = {"s1": "ACGTACGT", "s2": "TGCATGCA"}


def body(ctx, w, runs, templates):
    reads = {name: (seq, qual) for name, seq, qual in illumina.QUICKSTART_READS}
    assigned = [line.split("\t") for line in runs["assigned"].out.splitlines()]
    unassigned = [line.split("\t") for line in runs["unassigned"].out.splitlines()]
    cb.check([row[0] for row in assigned] == ["s1.sam:r1", "s2.sam:r2"], "r1 goes to s1 and r2, one substitution off, to s2")
    cb.check([row[0] for row in unassigned] == ["r3"], "r3 matches neither barcode and is unassigned")
    for row in assigned:
        sample, name = row[0].split(".sam:")
        seq, qual = reads[name]
        tags = {t.split(":")[0]: t.split(":", 2)[2] for t in row[2:]}
        cb.check(row[1] == seq[8:] and tags == {"BC": BARCODES[sample], "QT": qual[:8], "RG": sample},
                 f"{name}: the record is the insert, with its sample's barcode in BC, the qualities as read in QT and the sample's RG")
    cb.check(unassigned[0][1:] == [reads["r3"][0], "RG:Z:reads"], "r3 keeps all its bases, in the pool's read group")
    values = {
        "reads": cb.console(runs["reads"]),
        "sort": cb.fence(runs["sort"].command, "bash"),
        "assigned": cb.console(runs["assigned"]),
        "unassigned": cb.console(runs["unassigned"]),
    }
    return values, []


cb.main("quickstart", body)
