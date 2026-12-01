"""Fill a recipe's template from its results, or assemble docs/recipes.md from every recipe."""

import json
import re
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cookbook as cb

PLACEHOLDER = re.compile(r"\{\{([a-z0-9_]+)\}\}")


def fragment(template, results, out):
    text = Path(template).read_text()
    values = json.loads(Path(results).read_text())["values"]
    wanted = set(PLACEHOLDER.findall(text))
    if wanted - set(values):
        raise SystemExit(f"{template}: no value for {sorted(wanted - set(values))}")
    if set(values) - wanted:
        raise SystemExit(f"{template}: no place for {sorted(set(values) - wanted)}")
    Path(out).write_text(PLACEHOLDER.sub(lambda m: values[m.group(1)], text).strip("\n") + "\n")


def page(order, results, versions, out):
    sections = yaml.safe_load(Path(order).read_text())
    versions = json.loads(Path(versions).read_text())
    results = Path(results)
    lines = [
        "# unmux cookbook",
        "",
        "Recipes for common unmux jobs, each with the data it ran on, its command, and what it wrote.",
        "",
        f"Every command ran with {versions['unmux']}, {versions['samtools']}, and {versions['squint']}.",
        "",
        "Every output is copied from that run, and the workflow in [`docs/recipes/`](recipes/) rewrites this page.",
        "",
        "Commands are bash and run in a directory that holds their inputs.",
        "",
        "Records are drawn with [squint](https://github.com/clintval/squint), installed with bioconda as unmux is.",
        "",
        "Logs appear without timestamps, and an excerpt that skips lines marks the gap with ….",
        "",
        "## Contents",
        "",
    ]
    numbered, anchors, n = [], {}, 0
    for section in sections:
        items = []
        for recipe in section["recipes"]:
            n += 1
            items.append((n, recipe, json.loads((results / f"{recipe['key']}.json").read_text())))
            anchors[recipe["key"]] = f"[recipe {n}](#{cb.slug(f'{n}. {recipe['title']}')})"
        numbered.append((section, items))
    for section, items in numbered:
        lines.append(f"- [{section['section']}](#{cb.slug(section['section'])})")
        for n, recipe, _ in items:
            title = f"{n}. {recipe['title']}"
            lines.append(f"  - [{title}](#{cb.slug(title)})")
    lines.append("- [Data sources](#data-sources)")
    lines.append("- [Regenerating this page](#regenerating-this-page)")
    lines.append("- [Concordance at a glance](#concordance-at-a-glance)")
    concordance = ["", "## Concordance at a glance", "",
                   "Each row counts, read by read, how unmux's calls compare with another tool's or with the truth.", "",
                   "A call is the sample, cell barcode, UMI, or record each side gives a read; a read pair counts once.", "",
                   ("| Recipe | Compared with | Reads compared | Same call | Different call | unmux only | Other only "
                    "| Neither | Agreement | Main reason for differences |"),
                   "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |"]
    for _, items in numbered:
        for n, recipe, result in items:
            for row in result["concordance"]:
                clean = row["different"] == row["unmux"] == row["other"] == 0
                note = ("none" + (f"; {row['note']}" if row["note"] else "")) if clean else row["note"]
                cells = [f"[{n}](#{cb.slug(f'{n}. {recipe['title']}')})", row["with"], cb.fmt(row["reads"]),
                         *(cb.fmt(row[kind]) for kind in cb.CONCORDANCE), cb.agreement(row), note]
                concordance.append("| " + " | ".join(cells) + " |")
    concordance += ["", "Agreement is the share of same calls among the reads that either side calls.", ""]
    used = set()
    for section, items in numbered:
        lines += ["", f"## {section['section']}", ""]
        if section.get("intro"):
            lines += [section["intro"], ""]
        for n, recipe, result in items:
            used |= {tuple(u) for u in result["used"]}
            lines += [f"### {n}. {recipe['title']}", ""]
            lines += [(results / f"{recipe['key']}.md").read_text().rstrip("\n"), ""]
    lines += ["## Data sources", "",
              "Every download is pinned: GitHub files by commit, SRA runs by spot range, and NCBI by version.", "",
              "| Data | Pinned URL |", "| --- | --- |"]
    rows = []
    for source in cb.SOURCES:
        row = f"| {source.label} | <{source.url}> |"
        if (source.key, source.name) in used and row not in rows:
            rows.append(row)
    lines += rows
    lines += ["", "## Regenerating this page", "",
              "A Snakemake workflow in `docs/recipes/` fetches the inputs, runs every recipe and its checks, and writes this page.", "",
              "pixi installs the tools it runs, pinned in `pixi.toml` and `pixi.lock`; the lima comparison also needs Docker.", "",
              cb.fence("make -C docs/recipes            # build unmux, run every recipe, and write docs/recipes.md\n"
                       "make -C docs/recipes check      # fail if the page would change\n"
                       "make -C docs/recipes check CACHE=/tmp/cookbook   # the same, from an empty cache", "bash"),
              "", "Each recipe has its own target, such as `results/uditas.json`, to run it and what it depends on:", "",
              cb.fence("pixi run snakemake --cores 8 results/uditas.json", "bash"), "",
              "- Its commands are in `rules/`, its checks in `scripts/checks/`, and its prose in `templates/`.",
              "- A failed check stops the run and gives the recipe.",
              "- The page also fails if an unmux command of the README's Quick Start or Examples is missing from it.", ""]
    lines += concordance
    text = re.sub(r"\n{3,}", "\n\n", "\n".join(lines))
    text = re.sub(r"\{\{ref:([a-z_]+)\}\}", lambda m: anchors.get(m.group(1), f"recipe {m.group(1)}"), text)
    Path(out).write_text(text)


if __name__ == "__main__":
    {"fragment": fragment, "page": page}[sys.argv[1]](*sys.argv[2:])
