import splitseq

TENX_INPUTS = [
    ("nfcore", "S10_L001_R1_001.fastq.gz", "sampleA_R1.fastq.gz"),
    ("nfcore", "S10_L001_R2_001.fastq.gz", "sampleA_R2.fastq.gz"),
    ("nfcore", "10xv2_whitelist.txt", "10xv2_whitelist.txt"),
]
CELLS_COMMAND = """awk 'BEGIN { print "id\\tseq" } { print NR "\\t" $1 }' 10xv2_whitelist.txt > cells.tsv"""
TENX_COMMAND = """unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \\
  --group "cb=cells.tsv" \\
  --group "cb::loc=0:0:16,dist=1" \\
  --extract "cell=@cb" \\
  --extract "barcode=0:0:16" \\
  --extract "umi=0:16:26" \\
  --extract "cdna=1:0:end" \\
  --template cdna \\
  --tag "CB=cell" \\
  --tag "CR=barcode" \\
  --tag "UR=umi" --tag "UR::qual=UY" \\
  --tag "UB=umi" \\
  --out sampleA.unmapped.bam"""
TENX = {"cells": CELLS_COMMAND, "tag": TENX_COMMAND}
TENX_TEMPLATES = {"view": "samtools view sampleA.unmapped.bam | grep -E '^({{fixed}}|{{none}})[[:space:]]' | cut -f 1,2,12-"}


rule tenx_fetch:
    input:
        downloads(TENX_INPUTS),
    output:
        [work("tenx", path) for _, _, path in TENX_INPUTS],
    log:
        logfile("tenx.fetch"),
    params:
        inputs=TENX_INPUTS,
        recipe="tenx",
        copies=[],
        after=[],
    run:
        cookbook.stage_rule(CACHE, params, log)


rule tenx_run:
    input:
        rules.tenx_fetch.output,
        TOOLS,
    output:
        run=work("tenx", "run.json"),
        cells=work("tenx", "cells.tsv"),
        bam=work("tenx", "sampleA.unmapped.bam"),
    threads: 8
    log:
        logfile("tenx.run"),
    params:
        commands=TENX,
        templates=TENX_TEMPLATES,
        used=TENX_INPUTS,
        recipe="tenx",
    run:
        cookbook.record_rule(CACHE, output, params, log)


SPLITSEQ_INPUTS = splitseq.README_INPUTS + [
    ("splitseq", "tools.py", None),
    ("splitcode", "tutorials_splitseq.rst", None),
    ("splitcode", "r1_R.txt", None),
    ("splitcode", "r1_T.txt", None),
    ("splitcode", "r2_r3.txt", None),
]
SPLITSEQ_COMMAND = """unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \\
  --group "round1=round1.tags.txt" \\
  --group "round1::loc=1:78:86" \\
  --group "round1::dist=1" \\
  --group "round1::minFindsPerGroup=1" \\
  --group "round2=round2_3.tags.txt" \\
  --group "round2::loc=1:48:56" \\
  --group "round2::dist=1" \\
  --group "round2::minFindsPerGroup=1" \\
  --group "round3=round2_3.tags.txt" \\
  --group "round3::loc=1:10:18" \\
  --group "round3::dist=1" \\
  --group "round3::minFindsPerGroup=1" \\
  --extract "cdna=0:0:end" \\
  --extract "umi=1:0:10" \\
  --extract "bc1=@round1" \\
  --extract "bc2=@round2" \\
  --extract "bc3=@round3" \\
  --template "cdna" \\
  --tag "CB=bc1+bc2+bc3" \\
  --tag "CB::qual=CY" \\
  --tag "CB::sep=-" \\
  --tag "CB::qual-sep=%20" \\
  --tag "RX=umi" \\
  --tag "RX::qual=QX" \\
  --out sampleA.unmapped.bam"""
SPLITCODE_COMMAND = """splitcode -c config.txt --nFastqs=2 --select=0 \\
--gzip -o output_R1.fastq.gz,unused_R2.fastq.gz R1.fastq.gz R2.fastq.gz"""
SPLITCODE_LISTS = """awk -F , '$1 < 48 { print $2 }' bc_8nt_v2.csv > r1_T.txt
awk -F , '$1 >= 48 { print $2 }' bc_8nt_v2.csv > r1_R.txt"""
SPLITSEQ = {
    "tags": f"{splitseq.SPLITSEQ_TAGS}\nhead -n 3 round1.tags.txt",
    "demux": SPLITSEQ_COMMAND,
    "view": "samtools view sampleA.unmapped.bam | head -n 2 | cut -f 1,2,12-",
    "splitcode_version": "splitcode --version",
    "as_written": {
        "command": SPLITCODE_COMMAND.replace(",unused_R2.fastq.gz", ""),
        "ok": [1],
        "cwd": "splitcode-tutorial",
    },
    "tutorial": {"command": SPLITCODE_COMMAND, "cwd": "splitcode-tutorial"},
    "lists": {"command": SPLITCODE_LISTS, "cwd": "splitcode-library"},
    "library": {"command": SPLITCODE_COMMAND, "cwd": "splitcode-library"},
}


rule splitseq_fetch:
    input:
        downloads(SPLITSEQ_INPUTS),
    output:
        [work("splitseq", path) for path in [*splitseq.README_STAGED, *splitseq.SPLITCODE_STAGED]],
    log:
        logfile("splitseq.fetch"),
    params:
        inputs=SPLITSEQ_INPUTS,
        recipe="splitseq",
        copies=[],
        after=[("splitseq.splitseq_inputs", ""), ("splitseq.splitcode_inputs", "")],
    run:
        cookbook.stage_rule(CACHE, params, log)


rule splitseq_run:
    input:
        rules.splitseq_fetch.output,
        TOOLS,
    output:
        run=work("splitseq", "run.json"),
        bam=work("splitseq", "sampleA.unmapped.bam"),
    threads: 8
    log:
        logfile("splitseq.run"),
    params:
        commands=SPLITSEQ,
        used=SPLITSEQ_INPUTS,
        recipe="splitseq",
        templates={},
    run:
        cookbook.record_rule(CACHE, output, params, log)


MATCH_INPUTS = splitseq.INPUTS
MATCH_COMMAND = """unmux R1.fastq.gz R2.fastq.gz \\
  --pool C2C12_short_1k \\
  --group "round1=round1.tags.txt" --group "round1::loc=1:78:86,dist=1" \\
  --group "round2=round2_3.tags.txt" --group "round2::loc=1:48:56,dist=1" \\
  --group "round3=round2_3.tags.txt" --group "round3::loc=1:10:18,dist=1" \\
  --group "cells=cells.tsv" \\
  --group "cells::match=bc1+bc2+bc3,minFindsPerGroup=1" \\
  --extract "bc1=@round1" --extract "bc2=@round2" --extract "bc3=@round3" \\
  --extract "name=@cells::cell" \\
  --extract "cdna=0:0:end" --extract "umi=1:0:10" \\
  --template cdna \\
  --tag "CB=name" \\
  --tag "RX=umi" \\
  --out cells.unmapped.bam \\
  --unassigned other.unmapped.bam"""
MATCH = {
    "cells": f"{splitseq.SPLITSEQ_CELLS}\nhead -n 3 cells.tsv",
    "match": MATCH_COMMAND,
    "view": "samtools view cells.unmapped.bam | head -n 2 | cut -f 1,2,12-",
}


rule match_fetch:
    input:
        downloads(MATCH_INPUTS),
    output:
        [work("match", path) for path in splitseq.STAGED],
    log:
        logfile("match.fetch"),
    params:
        inputs=MATCH_INPUTS,
        recipe="match",
        copies=[],
        after=[("splitseq.splitseq_inputs", "")],
    run:
        cookbook.stage_rule(CACHE, params, log)


rule match_run:
    input:
        rules.match_fetch.output,
        TOOLS,
    output:
        run=work("match", "run.json"),
    threads: 8
    log:
        logfile("match.run"),
    params:
        commands=MATCH,
        used=MATCH_INPUTS,
        recipe="match",
        templates={},
    run:
        cookbook.record_rule(CACHE, output, params, log)


CITE_NAMES = (
    "subsampled_5k_human_antiCMV_T_TBNK_connect_AB_S2_L004_R1_001.fastq.gz",
    "subsampled_5k_human_antiCMV_T_TBNK_connect_AB_S2_L004_R2_001.fastq.gz",
    "5k_human_antiCMV_T_TBNK_connect_Multiplex_count_feature_reference.csv",
)
CITE_INPUTS = [
    ("nfcore-modules", CITE_NAMES[0], "sampleA_R1.fastq.gz"),
    ("nfcore-modules", CITE_NAMES[1], "sampleA_R2.fastq.gz"),
    ("nfcore-modules", CITE_NAMES[2], CITE_NAMES[2]),
]
CITE_PREP = """awk -F , 'NR == 1 { print "id\\tseq"; next } { print $1 "\\t" $5 }' \\
  5k_human_antiCMV_T_TBNK_connect_Multiplex_count_feature_reference.csv > antibodies.tsv"""
CITE_COMMAND = """unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \\
  --group "ab=antibodies.tsv" \\
  --group "ab::loc=1:10:25,dist=1,minFindsPerGroup=1" \\
  --extract "cell=0:0:16" \\
  --extract "umi=0:16:end" \\
  --extract "barcode=@ab" \\
  --extract "antibody=@ab::id" \\
  --extract "r2=1:0:end" \\
  --template r2 \\
  --tag "CR=cell" \\
  --tag "UR=umi" --tag "UR::qual=UY" \\
  --tag "fb=barcode" \\
  --tag "fx=antibody" \\
  --out sampleA.unmapped.bam"""
CITE = {
    "prep": f"{CITE_PREP}\nhead -n 3 5k_human_antiCMV_T_TBNK_connect_Multiplex_count_feature_reference.csv\nhead -n 3 antibodies.tsv",
    "input": "gzip -dc sampleA_R2.fastq.gz | head -n 2",
    "tag": CITE_COMMAND,
    "view": "samtools view sampleA.unmapped.bam | head -n 2 | cut -f 1,2,12-",
    "count": (
        "samtools view sampleA.unmapped.bam | grep -o 'fx:Z:[^[:space:]]*' \\\n"
        "  | sort | uniq -c | awk '{ print $1, $2 }' | sort -k1,1nr -k2,2 | head -n 5"
    ),
}


rule cite_fetch:
    input:
        downloads(CITE_INPUTS),
    output:
        [work("cite", path) for _, _, path in CITE_INPUTS],
    log:
        logfile("cite.fetch"),
    params:
        inputs=CITE_INPUTS,
        recipe="cite",
        copies=[],
        after=[],
    run:
        cookbook.stage_rule(CACHE, params, log)


rule cite_run:
    input:
        rules.cite_fetch.output,
        TOOLS,
    output:
        run=work("cite", "run.json"),
    threads: 8
    log:
        logfile("cite.run"),
    params:
        commands=CITE,
        used=CITE_INPUTS,
        recipe="cite",
        templates={},
    run:
        cookbook.record_rule(CACHE, output, params, log)


INDROP_INPUTS = [
    ("sra-SRR1784313", "SRR1784313_1.fastq", "sampleA_R1.fastq.gz"),
    ("sra-SRR1784313", "SRR1784313_2.fastq", "sampleA_R2.fastq.gz"),
    ("indrops", "gel_barcode1_list.txt", "gel_barcode1_list.txt"),
    ("indrops", "gel_barcode2_list.txt", "gel_barcode2_list.txt"),
]
INDROP_PREP = """for n in 1 2; do
  tr -d '\\r' < gel_barcode${n}_list.txt | rev | tr ACGT TGCA \\
    | awk -v n=$n 'BEGIN { print "id\\tseq" } { printf "bc%d-%03d\\t%s\\n", n, NR, $1 }' > gel_barcode${n}.tsv
done"""
INDROP_COMMAND = """unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \\
  --group "bc1=gel_barcode1.tsv" \\
  --group "bc1::loc=0:0:11,anchor=5p,dist=1,next=w1:0-22,minFindsPerGroup=1" \\
  --group "w1={GAGTGATTGCTTGTGACGCCTT}" \\
  --group "w1::dist=2,next=bc2:0-8,minFindsPerGroup=1" \\
  --group "bc2=gel_barcode2.tsv" \\
  --group "bc2::dist=1,minFindsPerGroup=1" \\
  --extract "bc1=@bc1" \\
  --extract "bc2=@bc2" \\
  --extract "umi=@bc2+0:6" \\
  --extract "cdna=1:0:end" \\
  --template cdna \\
  --tag "CB=bc1+bc2" \\
  --tag "RX=umi" \\
  --out sampleA.unmapped.bam"""
INDROP = {
    "input": "gzip -dc sampleA_R1.fastq.gz | paste - - - - | grep -E '^@SRR1784313\\.(1|67)[[:space:]]' | cut -f 1,2",
    "prep": f"{INDROP_PREP}\nhead -n 3 gel_barcode1.tsv",
    "tag": INDROP_COMMAND,
    "view": "samtools view sampleA.unmapped.bam | grep -E '^SRR1784313\\.(1|67)[[:space:]]' | cut -f 1,2,12-",
    "lengths": "samtools view sampleA.unmapped.bam | grep -o 'CB:Z:[ACGT]*' | awk '{ print length($0) - 5 }' | sort -n | uniq -c",
}


rule indrop_fetch:
    input:
        downloads(INDROP_INPUTS),
    output:
        [work("indrop", path) for _, _, path in INDROP_INPUTS],
    log:
        logfile("indrop.fetch"),
    params:
        inputs=INDROP_INPUTS,
        recipe="indrop",
        copies=[],
        after=[],
    run:
        cookbook.stage_rule(CACHE, params, log)


rule indrop_run:
    input:
        rules.indrop_fetch.output,
        TOOLS,
    output:
        run=work("indrop", "run.json"),
    threads: 8
    log:
        logfile("indrop.run"),
    params:
        commands=INDROP,
        used=INDROP_INPUTS,
        recipe="indrop",
        templates={},
    run:
        cookbook.record_rule(CACHE, output, params, log)
