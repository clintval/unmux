"""Fixed duplex UMIs corrected to a list: RX, OX and BZ against the nearest list UMI, dist=0 and dist=2, and CorrectUmis."""

import itertools
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cookbook as cb
import fastquorum


def umi_calls(ctx, w, kept, rejected=None):
    """Each read pair's RX by name, None where the pair has no RX or is in the rejected file."""
    calls = {}
    records = [(f, t.get("RX")) for f, t in cb.sam_records(ctx, w, kept)]
    records += [(f, None) for f, _ in cb.sam_records(ctx, w, rejected)] if rejected else []
    for fields, rx in records:
        cb.check(calls.setdefault(fields[0], rx) == rx, f"{kept}: both records of {fields[0]} have one RX, in one file")
    return calls


def runners_up(umis, r1, r2):
    """How far each of a pair's two UMIs is from its second-nearest list UMI, by read name."""
    ups = {}
    for a, b in zip(r1, r2):
        second = []
        for seen in (a[1][:8], b[1][:8]):
            distances = sorted(cb.hamming(seen, u) for u in umis)
            cb.check(distances[0] <= 1 and distances[1] >= 2,
                     f"{seen} is within one substitution of a list UMI and at least two from any other ({distances[:2]})")
            second.append(distances[1])
        ups[a[0].split()[0]] = tuple(second)
    return ups


def wide_run(ctx, w, runs, umis, ups):
    """With dist=2: the warned pairs of list UMIs, the UMIs a second list UMI is also within reach of, and the records."""
    wide = runs["wide"]
    close = sum(1 for a, b in itertools.combinations(umis, 2) if cb.hamming(a, b) <= 4)
    warn, listed = cb.pair_warnings(wide.err)
    for group in ("umi1", "umi2"):
        more = re.search(rf"group `{group}`: (\d+) more pairs of tags can both match one read within dist=2", wide.err)
        named = len(re.findall(rf"group `{group}`: tags `", wide.err))
        cb.check(more is not None and named == listed and named + int(more.group(1)) == close,
                 f"group {group}: unmux warns about the {close} pairs of list UMIs within four substitutions")
    cb.check(cb.by_name(ctx, w, "sampleA.dist2.bam") == cb.by_name(ctx, w, "sampleA.unmapped.bam"),
             "with dist=2 every record equals its dist=1 record")
    values = {
        "close_pairs": str(close),
        "wide": cb.fence(wide.command, "bash"),
        "wide_warn": cb.fence(warn, "text"),
        "listed": str(listed),
        "near2": cb.fmt(sum(second.count(2) for second in ups.values())),
    }
    return values


def lead_of_two(ctx, w, mine, ups):
    """With a lead of two, fgbio and fgumi reject the pairs with a UMI two from a second list UMI, and unmux does not."""
    lead2 = {name for name, second in ups.items() if 2 in second}
    for tool in ("fgbio", "fgumi"):
        rejected = {f[0] for f, _ in cb.sam_records(ctx, w, f"{tool}.lead2.rejects.bam")}
        calls = umi_calls(ctx, w, f"{tool}.lead2.bam", f"{tool}.lead2.rejects.bam")
        cb.check(rejected == lead2 and all(calls[n] == mine[n] for n in mine if n not in lead2),
                 f"with --min-distance 2 {tool} rejects the pairs with a UMI two from a second list UMI, and only those")
    cb.check(umi_calls(ctx, w, "sampleA.delta2.bam") == mine, "with dist=1,delta=2 unmux corrects every pair as delta=1 does")
    return {"lead2": cb.fmt(len(lead2))}


def fg_comparison(ctx, w, runs, pairs, either, ups):
    fgbio = f"{cb.tool_version(runs['fgbio_version'], 'fgbio')} CorrectUmis"
    fgumi = f"{cb.tool_version(runs['fgumi_version'], 'fgumi')} correct"
    raw = cb.sam_records(ctx, w, "sampleA.raw.bam")
    ours = cb.sam_records(ctx, w, "sampleA.unmapped.bam")
    cb.check(len(raw) == len(ours) and all(r[0][0] == o[0][0] and r[1]["RX"] == o[1]["OX"] and r[1]["QX"] == o[1]["BZ"]
                                            for r, o in zip(raw, ours)),
             "the input of CorrectUmis holds in RX and QX the UMIs as read and their qualities, as OX and BZ do")
    mine = umi_calls(ctx, w, "sampleA.unmapped.bam")
    kept = umi_calls(ctx, w, "sampleA.kept.bam", "sampleA.aside.bam")
    rows, exact, oxen = [], [], []
    for tool, label in (("fgbio", fgbio), ("fgumi", fgumi)):
        theirs = umi_calls(ctx, w, f"{tool}.corrected.bam", f"{tool}.rejects.bam")
        rows.append(cb.concord(label, mine, theirs, "with `--max-mismatches 1 --min-distance 1`"))
        exact.append(cb.concord(label, kept, umi_calls(ctx, w, f"{tool}.exact.bam", f"{tool}.exact.rejects.bam"), ""))
        corrected = {(f[0], f[1]): t for f, t in cb.sam_records(ctx, w, f"{tool}.corrected.bam")}
        cb.check(len(corrected) == len(ours) and all(("OX" in corrected[f[0], f[1]]) == (t["OX"] != t["RX"]) for f, t in ours),
                 f"{tool} writes OX on the records whose UMIs it corrected and no others")
        cb.check(all(corrected[f[0], f[1]].get("OX", t["OX"]) == t["OX"] and corrected[f[0], f[1]]["QX"] == t["BZ"]
                     for f, t in ours), f"{tool}'s OX and QX equal unmux's OX and BZ")
        oxen.append(sum(1 for f, t in cb.sam_records(ctx, w, f"{tool}.corrected.bam", "-f 64") if "OX" in t))
    cb.check(all(r["same"] == r["reads"] == pairs for r in rows), "with one mismatch both tools make unmux's call on every pair")
    cb.check(all(e["same"] == pairs - either and e["neither"] == either == e["reads"] - e["same"] for e in exact),
             "with none both reject the pairs unmux sets aside and give the others unmux's RX")
    cb.check(oxen == [either, either], f"both write OX on the {either} pairs with a substitution in either UMI ({oxen})")
    rejects = runs["rejects"].out.split()
    cb.check(rejects == ["sampleA.aside.bam", str(either), "fgbio.exact.rejects.bam", str(either),
                         "fgumi.exact.rejects.bam", str(either)], f"the listing counts the pairs set aside ({rejects})")
    columns = [("CorrectUmis, one mismatch", rows[0]), ("fgumi correct, one mismatch", rows[1]),
               ("CorrectUmis, no mismatch", exact[0]), ("fgumi correct, no mismatch", exact[1])]
    values = {
        "fgbio_version": fgbio,
        "fgumi_version": fgumi,
        "raw": cb.fence(runs["raw"].command, "bash"),
        "correct": cb.fence(runs["fgbio"].command + "\n" + runs["fgumi"].command, "bash"),
        "exact_cmds": cb.fence("\n".join(runs[k].command for k in ("aside", "fgbio_exact", "fgumi_exact")), "bash"),
        "fg_table": cb.agreement_table("the other tool", columns),
        "rejects_cmd": cb.fence(runs["rejects"].command, "bash"),
        "rejects": cb.fence(runs["rejects"].out, "text"),
        "exact_kept": cb.fmt(pairs - either),
        "ox": cb.fmt(oxen[0]),
        **lead_of_two(ctx, w, mine, ups),
    }
    return values, rows


def body(ctx, w, runs, templates):
    sheet = ctx.fetch("fastquorum", "samplesheet.nonrandom.csv")
    structure = fastquorum.read_structure(sheet, "synthetic_nonrandom_umi_1.fastq.gz")
    cb.check(structure == "8M+T 8M+T", f"the test sheet gives the read structure 8M+T 8M+T ({structure})")
    umis = [row["seq"] for row in cb.read_tsv(w / "umis.tsv")]
    apart = min(cb.hamming(a, b) for a, b in itertools.combinations(umis, 2))
    cb.check(apart == 3, f"the list UMIs are at least 3 substitutions apart ({apart})")
    r1 = list(cb.read_fastq(w / "sampleA_R1.fastq.gz"))
    r2 = list(cb.read_fastq(w / "sampleA_R2.fastq.gz"))
    for made, end in ((r1, 1), (r2, 2)):
        real = list(cb.read_fastq(ctx.fetch("fastquorum", f"SRR6109255_{end}.fastq.gz")))
        cb.check([m[0] for m in made] == [r[0] for r in real], f"the R{end} reads are those of SRR6109255, in order")
        cb.check(all(m[1][8:] == r[1][11:] and m[2][8:] == r[2][11:] and m[2][:8] == "I" * 8 for m, r in zip(made, real)),
                 f"each R{end} read is 8 bases of quality I and the SRR6109255 read after its first 11 bases")
    records = cb.sam_records(ctx, w, "sampleA.unmapped.bam")
    cb.check(len(records) == 2 * len(r1), "one record for each read of each pair")

    def nearest(seen):
        best = sorted((cb.hamming(seen, u), u) for u in umis)
        cb.check(best[0][0] <= 1 and best[1][0] > best[0][0],
                 f"the UMI {seen} is within one substitution of one list UMI only ({best[:2]})")
        return best[0][1]

    fixed = [0, 0]
    pick = None
    for k, (a, b) in enumerate(zip(r1, r2)):
        (f1, t1), (f2, t2) = records[2 * k], records[2 * k + 1]
        n1, n2 = nearest(a[1][:8]), nearest(b[1][:8])
        fixed[0] += n1 != a[1][:8]
        fixed[1] += n2 != b[1][:8]
        for t in (t1, t2):
            cb.check(t["RX"] == f"{n1}-{n2}" and t["OX"] == f"{a[1][:8]}-{b[1][:8]}" and "QX" not in t,
                     f"{f1[0]}: RX holds the corrected UMIs, OX the UMIs as read, and no QX is written")
            cb.check(t["BZ"] == f"{a[2][:8]} {b[2][:8]}", f"{f1[0]}: BZ holds the qualities of the UMIs as read")
        cb.check((f1[9], f2[9]) == (a[1][8:], b[1][8:]), f"{f1[0]}: each record holds its read after the UMI")
        if pick is None and n1 != a[1][:8]:
            pick = f1[0]
    view = ctx.draw(w, templates["card"].replace("{{pick}}", pick))
    counted = runs["counted"]
    either = sum(1 for a, b in zip(r1, r2) if a[1][:8] not in umis or b[1][:8] not in umis)
    exact_records = cb.sam_records(ctx, w, "sampleA.exact.bam")
    cb.check(all("OX" in t and "BZ" in t for _, t in exact_records), "with dist=0 every record still has OX and BZ")
    cb.check(counted.out.split() == [str(len(r1)), str(len(r1) - either)],
             f"with dist=0 every pair is written and only those with both UMIs on the list have RX ({counted.out.split()})")
    kept = cb.sam_records(ctx, w, "sampleA.kept.bam", "-f 64")
    set_aside = cb.sam_records(ctx, w, "sampleA.aside.bam", "-f 64")
    cb.check(len(set_aside) == either and len(kept) == len(r1) - either and all("RX" in t for _, t in kept),
             "with minFindsPerGroup=1 the pairs without a corrected UMI go to --unassigned")
    ups = runners_up(umis, r1, r2)
    fg_values, fg_rows = fg_comparison(ctx, w, runs, len(r1), either, ups)
    names = ("synthetic_nonrandom_umi_1.fastq.gz", "synthetic_nonrandom_umi_2.fastq.gz", "idt-xgen-cfdna-umis.txt",
             "samplesheet.nonrandom.csv")
    values = {
        "links": cb.source_list(ctx, *(("fastquorum", n) for n in names)),
        "pairs": cb.fmt(len(r1)),
        "umis": str(len(umis)),
        "apart": str(apart),
        "corrected": cb.fmt(fixed[0] + fixed[1]),
        "reads": cb.fmt(2 * len(r1)),
        "structure": structure,
        "inputs": cb.console(runs["inputs"]),
        "prep_cmd": cb.fence(runs["prep"].command, "bash"),
        "prep": cb.tsv_head(w / "umis.tsv"),
        "fixed": cb.fence(runs["fixed"].command, "bash"),
        "card": cb.card(ctx, view, "duplex_fixed", f"squint's card for read pair {pick}: both reads, each with the corrected "
                        "UMIs in RX and the UMIs as read in OX, with their qualities in BZ."),
        "corrected_r1": cb.fmt(fixed[0]),
        "corrected_r2": cb.fmt(fixed[1]),
        "exact": cb.fence(runs["exact"].command, "bash"),
        "counted_cmd": cb.fence(counted.command, "bash"),
        "counted": cb.fence(counted.out, "text"),
        "either": cb.fmt(either),
        **wide_run(ctx, w, runs, umis, ups),
        **fg_values,
    }
    return values, fg_rows


cb.main("duplex_fixed", body)
