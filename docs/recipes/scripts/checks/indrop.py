"""inDrop barcodes at a variable position: CB and RX against an exact parse of R1, the expected counts, and the warnings."""

import collections
import itertools
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cookbook as cb

KEY = "sra-SRR1784313"
READS = ("sampleA_R1.fastq.gz", "sampleA_R2.fastq.gz")
LISTS = ("gel_barcode1_list.txt", "gel_barcode2_list.txt")
W1 = "GAGTGATTGCTTGTGACGCCTT"
RECORDS = 7002
LENGTHS = {8: 2079, 9: 1511, 10: 1602, 11: 1810}
SHOWN = {
    "SRR1784313.1": {"CB": "TGAAGGAGCTT-TGTGGCTA", "CY": "8-6-A9,,9CE F9E8,:C,", "RX": "TCATTT", "QX": "CE,EFF", "RG": "sampleA"},
    "SRR1784313.67": {"CB": "TGACCAGT-GAATACGC", "CY": "@--@@98; ,,;C,;7,", "RX": "CTCCGA", "QX": "@8@F:6", "RG": "sampleA"},
}


def tag_lists(w):
    """Each gel barcode list reversed and complemented, as R1 reads it, checked against the tag file the prep loop made."""
    lists = []
    for n, name in enumerate(LISTS, 1):
        raw = (w / name).read_bytes()
        cb.check(raw.count(b"\r\n") == raw.count(b"\n") == 384, f"{name} holds 384 barcodes, each line ending in CRLF")
        tags = [cb.revcomp(line) for line in raw.decode().split()]
        cb.check(len(set(tags)) == len(tags), f"{name} lists each barcode once")
        rows = [(row["id"], row["seq"]) for row in cb.read_tsv(w / f"gel_barcode{n}.tsv")]
        cb.check(rows == [(f"bc{n}-{i:03d}", tag) for i, tag in enumerate(tags, 1)],
                 f"gel_barcode{n}.tsv holds {name} reversed and complemented, in order")
        lists.append(tags)
    return lists


def pairs(tags):
    """Pairs of tags that one read can match within one substitution each, a shorter tag against a longer one's first bases."""
    count = 0
    for a, b in itertools.combinations(tags, 2):
        shorter, longer = sorted((a, b), key=len)
        count += cb.hamming(shorter, longer[:len(shorter)]) <= 2
    return count


def parse(seq, bc1, bc2):
    """An exact listed barcode 1, then W1, then an exact listed barcode 2 and 6 more bases, as (CB, RX), or None."""
    for size in (8, 9, 10, 11):
        first, second, umi = seq[:size], seq[size + 22:size + 30], seq[size + 30:size + 36]
        if first in bc1 and seq[size:size + 22] == W1 and second in bc2 and len(umi) == 6:
            return f"{first}-{second}", umi
    return None


def ends_early(seq, bc1, bc2):
    """An exact listed barcode 1, then W1, then an exact listed barcode 2, with fewer than 6 bases after it."""
    return any(seq[:size] in bc1 and seq[size:size + 22] == W1 and seq[size + 22:size + 30] in bc2 and len(seq) < size + 36
               for size in (8, 9, 10, 11))


def body(ctx, w, runs, templates):
    run = runs["tag"]
    first, second = tag_lists(w)
    cb.check(collections.Counter(map(len, first)) == {8: 96, 9: 96, 10: 96, 11: 96} and {len(t) for t in second} == {8},
             "the first list holds 96 barcodes each of 8, 9, 10 and 11 bp, and the second 384 of 8 bp")
    bc1, bc2 = set(first), set(second)
    r1 = {n.split()[0]: (s, q) for n, s, q in cb.read_fastq(w / READS[0])}
    r2 = {n.split()[0]: (s, q) for n, s, q in cb.read_fastq(w / READS[1])}
    records = cb.sam_records(ctx, w, "sampleA.unmapped.bam")
    tags = {fields[0]: t for fields, t in records}
    cb.check(len(tags) == len(records), "one record per read pair")

    exact = {}
    for name, (seq, _) in r1.items():
        found = parse(seq, bc1, bc2)
        if found:
            exact[name] = found
            cb.check(name in tags and (tags[name]["CB"], tags[name]["RX"]) == found,
                     f"{name}: written with CB {found[0]} and RX {found[1]}, as an exact parse of R1 gives")

    shape = re.compile(r"[ACGT]{8,11}-[ACGT]{8}")
    for fields, t in records:
        name = fields[0]
        seq, qual = r1[name]
        cb.check(shape.fullmatch(t["CB"]) is not None, f"{name}: CB is an 8 to 11 bp barcode, a dash and an 8 bp barcode")
        one, two = t["CB"].split("-")
        size = len(one)
        cb.check(len(t["RX"]) == 6, f"{name}: RX is 6 bp")
        cb.check(one in bc1 and two in bc2, f"{name}: each half of CB is a listed barcode")
        cb.check(cb.hamming(one, seq[:size]) <= 1 and cb.hamming(W1, seq[size:size + 22]) <= 2
                 and cb.hamming(two, seq[size + 22:size + 30]) <= 1 and len(seq) > size + 30,
                 f"{name}: barcode 1, W1 and barcode 2 are in R1 where CB puts them, within their dist")
        cb.check(t["CY"] == f"{qual[:size]} {qual[size + 22:size + 30]}", f"{name}: CY holds the qualities of both barcodes")
        cb.check((t["RX"], t["QX"]) == (seq[size + 30:size + 36], qual[size + 30:size + 36]), f"{name}: RX and QX follow barcode 2")
        cb.check((fields[1], fields[9], fields[10], t["RG"]) == ("4", *r2[name], "sampleA"), f"{name}: the record is R2")
        cb.check(set(t) == {"CB", "CY", "RX", "QX", "RG"}, f"{name}: the record has no tag but CB, CY, RX, QX and RG")

    short = [name for name, (seq, _) in r1.items() if ends_early(seq, bc1, bc2)]
    cb.check(short and not any(name in tags for name in short),
             f"the {len(short)} reads whose R1 ends before the UMI's 6 bases are unassigned, not written with a shorter RX")
    cb.check(len(records) == RECORDS, f"{cb.fmt(RECORDS)} reads are written ({cb.fmt(len(records))})")
    lengths = collections.Counter(len(t["CB"].split("-")[0]) for t in tags.values())
    cb.check(lengths == LENGTHS, f"the first barcodes have the expected lengths ({dict(sorted(lengths.items()))})")
    cb.check([line.split() for line in runs["lengths"].out.splitlines()] == [[str(n), str(k)] for k, n in sorted(LENGTHS.items())],
             "the tally of first-barcode lengths agrees")
    cb.check({name: tags.get(name) for name in SHOWN} == SHOWN, "reads 1 and 67 have the tags shown")
    cb.check(all(name in runs["card"].out for name in SHOWN) and runs["card"].out.count("unmapped") == len(SHOWN),
             "the squint card draws reads 1 and 67")
    cb.check("SRR1784313.1" in exact and len(exact["SRR1784313.1"][0].split("-")[0]) == 11,
             "read 1 matches an 11 bp barcode 1, W1 and barcode 2 exactly")
    seq, qual = r1["SRR1784313.67"]
    cb.check(seq[:8] in bc1 and seq[30:38] == "GAATCCGC" and seq[34] == "C" and ord(qual[34]) - 33 == 11,
             "read 67 has an 8 bp barcode 1 and reads barcode 2 as GAATCCGC, with a Q11 C at its fifth base")

    warn, listed = cb.pair_warnings(run.err)
    counted = {}
    for group in ("bc1", "bc2"):
        shown = len(re.findall(f"group `{group}`: tags `", run.err))
        more = re.search(f"group `{group}`: (\\d+) more pairs of tags", run.err)
        cb.check(shown == listed and more is not None, f"unmux lists {listed} pairs of {group} tags and counts the rest")
        counted[group] = shown + int(more.group(1))
    cb.check(counted == {"bc1": pairs(first), "bc2": pairs(second)}, f"unmux counts the pairs of tags one read can match ({counted})")
    missing = [name for name in r1 if name not in tags]
    share = cb.pct(len(missing), len(r1))
    *pair_lines, last = [line for line in run.err.split("\n") if "WARN" in line] or [""]
    cb.check(all(re.search(r"group `bc[12]`: (tags `|\d+ more pairs)", line) for line in pair_lines)
             and f"metrics pool=sampleA: {share} of reads were unassigned" in last,
             "unmux warns only about tag pairs in the two lists and then the unassigned share")
    no_w1 = sum(1 for name in missing if all(cb.hamming(W1, r1[name][0][size:size + 22]) > 2 for size in (8, 9, 10, 11)))
    cb.check(2 * no_w1 > len(missing), f"most unassigned reads have no W1 within two substitutions ({no_w1} of {len(missing)})")

    values = {
        "reads": cb.fmt(len(r1)),
        "run_link": cb.link("SRR1784313", ctx.sources[(KEY, "SRR1784313_1.fastq")].url),
        "fetch": cb.fence(cb.fetch_command(ctx, KEY, "SRR1784313_1.fastq"), "bash"),
        "links": cb.source_list(ctx, *(("indrops", name) for name in LISTS)),
        "input": cb.console(runs["input"]),
        "prep_cmd": cb.fence(runs["prep"].command, "bash"),
        "prep": cb.tsv_head(w / "gel_barcode1.tsv") + "\n\n" + cb.tsv_head(w / "gel_barcode2.tsv"),
        "tag": cb.fence(run.command, "bash"),
        "card": cb.card(ctx, runs["card"], "indrop", "squint's cards for inDrop reads 1 and 67: each read's cDNA with a quality "
                        "strip, then CB joining both barcodes with their qualities, the read group, and the 6 bp UMI in RX."),
        "lengths": cb.console(runs["lengths"]),
        "pairs1": cb.fmt(counted["bc1"]),
        "pairs2": cb.fmt(counted["bc2"]),
        "written": cb.fmt(len(records)),
        "exact": cb.fmt(len(exact)),
        "short": cb.fmt(len(short)),
        "listed": str(listed),
        "share": share,
        "unassigned": cb.fmt(len(missing)),
        "no_w1": cb.fmt(no_w1),
        "warnings": cb.fence(warn, "text"),
    }
    return values, []


cb.main("indrop", body)
