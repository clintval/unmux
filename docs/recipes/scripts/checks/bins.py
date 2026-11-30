"""Undetermined reads and a PhiX bin: every pair of a lane pooled from three runs against the run it came from."""

import collections
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cookbook as cb
import illumina


def phix_reads(ctx, names_and_reads):
    """Names of read pairs with an exact PhiX 24-mer, either strand, in R1."""
    phix = cb.read_fasta(ctx.fetch("ncbi", "NC_001422.1.fasta"))
    kmers = {s[i:i + 24] for s in (phix, cb.revcomp(phix)) for i in range(len(s) - 23)}
    return {n for n, seq in names_and_reads if any(seq[i:i + 24] in kmers for i in range(len(seq) - 23))}


def closest_tags(tags, names_and_reads, dist):
    """The closest tags of each read that a tag matches within dist substitutions (0 or 1), anywhere and on either strand."""
    size = {len(seq) for seq in tags.values()}
    cb.check(len(size) == 1, "the PhiX tags have one length")
    size = size.pop()
    within = [collections.defaultdict(set) for _ in range(dist + 1)]
    for tag, seq in tags.items():
        for strand in (seq, cb.revcomp(seq)):
            within[0][strand].add(tag)
            for i in range(size * dist):
                for base in "ACGTN".replace(strand[i], ""):
                    within[1][strand[:i] + base + strand[i + 1:]].add(tag)
    closest = {}
    for name, seq in names_and_reads:
        windows = [seq[i:i + size] for i in range(len(seq) - size + 1)]
        found = [set().union(*(table.get(window, ()) for window in windows)) for table in within]
        best = next((hits for hits in found if hits), None)
        if best:
            closest[name] = best
    return closest


def names(path):
    return {name.split()[0] for name, _, _ in cb.read_fastq(path)}


def samples(directory):
    return {name.split()[0]: path.name.split(".")[0]
            for path in sorted(directory.glob("N*.R1.fastq.gz")) for name, _, _ in cb.read_fastq(path)}


def body(ctx, w, runs, templates):
    origin, files = illumina.bins_pool(ctx)
    removed = names(w / "removed" / "PhiX.0.fastq.gz")
    undetermined = names(w / "fastq" / "Undetermined.0.fastq.gz")
    assigned = samples(w / "fastq")
    r1 = [(n.split()[0], s) for n, s, _ in files["R1"]]
    phix = phix_reads(ctx, r1)
    with open(w / "sample_info.csv", newline="") as fh:
        rows = list(csv.DictReader(fh))
    i1 = [(n.split()[0], s, q) for n, s, q in cb.read_fastq(ctx.fetch("uditas", "Undetermined_S0_L001_I1_001.fastq"))]
    i2 = [(n.split()[0], s, q) for n, s, q in cb.read_fastq(ctx.fetch("uditas", "Undetermined_S0_L001_I2_001.fastq"))]
    expected = illumina.uditas_calls(i1, i2, rows, masked=False)
    by_origin = collections.Counter(origin.values())
    removed_by = collections.Counter(origin[n] for n in removed)
    cb.check(len(assigned) + len(removed) + len(undetermined) == len(origin), "each pair is in exactly one output")
    cb.check(removed_by["phix-run"] == by_origin["phix-run"], "every pair of the PhiX run is in the PhiX bin")
    cb.check(all(origin[n] == "uditas" and expected[n] == s for n, s in assigned.items()), "fig2b reads go to their sheet sample")
    cb.check(all(origin[n] == "uditas-fig2c" for n in undetermined), "Undetermined holds only fig2c pairs")
    cb.check(len(undetermined) == by_origin["uditas-fig2c"] - removed_by["uditas-fig2c"], "every fig2c pair not removed is undetermined")
    cb.check(len(assigned) == by_origin["uditas"] - removed_by["uditas"], "every fig2b pair not removed is assigned")
    tags = {row["id"]: row["seq"] for row in cb.read_tsv(w / "phix.tsv")}
    closest = closest_tags(tags, r1, 1)
    cb.check(set(closest) == removed, "the PhiX bin holds every pair whose R1 has a 24-mer within one substitution of a tag, tied or not")
    tied = sum(1 for hits in closest.values() if len(hits) > 1)
    kept_out = sorted(n for n in removed if origin[n] != "phix-run")
    exact = sum(1 for n in kept_out if n in phix)
    exact_bin = names(w / "exact" / "removed.PhiX.0.fastq.gz")
    cb.check(set(closest_tags(tags, r1, 0)) == exact_bin, "with dist=0 the PhiX bin holds every pair whose R1 holds a tag exactly")
    exact_removed = collections.Counter(origin[n] for n in exact_bin)
    strict = w / "strict"
    cb.check(names(strict / "removed.PhiX.0.fastq.gz") == removed and names(strict / "Undetermined.0.fastq.gz") == undetermined
             and samples(strict) == assigned, "with minFindsPerGroup on the index groups, every pair goes to the same output")
    i7 = [row["seq"] for row in cb.read_tsv(w / "i7.tsv")]
    i5 = [row["seq"] for row in cb.read_tsv(w / "i5.tsv")]
    index7 = {n.split()[0]: s for n, s, _ in files["I1"]}
    index5 = {n.split()[0]: s[:8] for n, s, _ in files["I2"]}

    def near(seq, barcodes):
        return any(cb.hamming(seq, barcode) <= 1 for barcode in barcodes)

    cb.check(not any(near(index7[n], i7) or near(index5[n], i5) for n, o in origin.items() if o == "phix-run"),
             "the PhiX run's pairs match neither index")
    fails_i7 = sum(1 for n in undetermined if not near(index7[n], i7))
    fails_i5 = sum(1 for n in undetermined if near(index7[n], i7) and not near(index5[n], i5))
    reasons = {(row["reason"], row["group"]): int(row["reads"]) for row in cb.read_tsv(strict / "metrics.unassigned.tsv")}
    cb.check(reasons == {("min_finds_per_group", "i7"): fails_i7, ("min_finds_per_group", "i5"): fails_i5},
             "with minFindsPerGroup, each undetermined pair is counted under the first index group it fails")
    truth = {n: expected[n] if o == "uditas" and expected[n] not in ("mismatched_adapters", "not_in_exp_list") else None
             for n, o in origin.items()}
    truth_row = cb.concord("the run of each pair, and the UDiTaS rules within fig2b", {n: assigned.get(n) for n in origin}, truth,
                           f"fig2b pairs that match the PhiX k-mers ({cb.fmt(len(kept_out))})")
    values = {
        "fig2b": cb.fmt(by_origin["uditas"]),
        "fig2c": cb.fmt(by_origin["uditas-fig2c"]),
        "fig2c_link": cb.source_links(ctx, ("uditas-fig2c", "Undetermined_S0_L001_R1_001.fastq")),
        "phix_run": cb.fmt(by_origin["phix-run"]),
        "run_link": cb.link("SRR27862880", ctx.sources[("sra-SRR27862880", "SRR27862880_1.fastq")].url),
        "fetch": cb.fence(cb.fetch_command(ctx, "sra-SRR27862880", "SRR27862880_1.fastq"), "bash"),
        "phix_link": cb.link("NC_001422.1", ctx.sources[("ncbi", "NC_001422.1.fasta")].url),
        "kmers": cb.fence(runs["kmers"].command, "bash"),
        "demux": cb.fence(runs["demux"].command, "bash"),
        "listing_cmd": cb.fence(runs["listing"].command, "bash"),
        "listing": cb.fence(runs["listing"].out, "text"),
        "unassigned_cmd": cb.fence(runs["unassigned"].command, "bash"),
        "unassigned": cb.fence(runs["unassigned"].out, "tsv"),
        "kept_out": cb.fmt(len(kept_out)),
        "exact": cb.fmt(exact),
        "near": cb.fmt(len(kept_out) - exact),
        "tied": cb.fmt(tied),
        "undetermined": cb.fmt(len(undetermined)),
        "assigned": cb.fmt(len(assigned)),
        "exact_phix": cb.fmt(exact_removed["phix-run"]),
        "exact_others": cb.fmt(sum(exact_removed.values()) - exact_removed["phix-run"]),
        "fails_i7": cb.fmt(fails_i7),
        "fails_i5": cb.fmt(fails_i5),
    }
    return values, [truth_row]


cb.main("bins", body)
