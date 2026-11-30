DUPLEX_INPUTS = [
    ("fastquorum", "SRR6109255_1.fastq.gz", "SRR6109255_1.fastq.gz"),
    ("fastquorum", "SRR6109255_2.fastq.gz", "SRR6109255_2.fastq.gz"),
    ("fastquorum", "samplesheet.tiny.csv", None),
]
DUPLEX_COMMAND = """unmux SRR6109255_1.fastq.gz SRR6109255_2.fastq.gz \\
  --extract "umi1=0:0:10" --extract "umi2=1:0:10" \\
  --extract "r1=0:11:end" --extract "r2=1:11:end" \\
  --template r1 r2 \\
  --tag "RX=umi1+umi2" \\
  --out SRR6109255.unmapped.bam"""
SWAP_COMMAND = """samtools view -f 64 SRR6109255.unmapped.bam | grep -o 'RX:Z:[^[:space:]]*' | cut -c 6- \\
  | sort -u > umi_pairs.txt
awk 'BEGIN { FS = "-" } { print $2 "-" $1 }' umi_pairs.txt | sort | comm -12 - umi_pairs.txt \\
  | awk 'END { print NR }'"""
DUPLEX_FG = "--sample SRR6109255 --library SRR6109255 --read-group-id SRR6109255"
DUPLEX = {
    "inputs": "gzip -dc SRR6109255_1.fastq.gz | head -n 4 | cut -c 1-60\ngzip -dc SRR6109255_2.fastq.gz | head -n 4 | cut -c 1-60",
    "duplex": DUPLEX_COMMAND,
    "view": "samtools view SRR6109255.unmapped.bam | head -n 2 | cut -f 1,2,12-\nsamtools view SRR6109255.unmapped.bam | head -n 2 | cut -f 10 | cut -c 1-49",
    "swap": SWAP_COMMAND,
    "fgbio_version": "fgbio --version",
    "fgumi_version": "fgumi --version",
    "fgbio": (
        "fgbio FastqToBam --input SRR6109255_1.fastq.gz SRR6109255_2.fastq.gz \\\n"
        "  --read-structures 10M1S+T 10M1S+T --umi-qual-tag QX \\\n"
        f"  {DUPLEX_FG} \\\n  --output fgbio.unmapped.bam"
    ),
    "fgumi": (
        "fgumi extract --inputs SRR6109255_1.fastq.gz SRR6109255_2.fastq.gz \\\n"
        "  --read-structures 10M1S+T 10M1S+T --store-umi-quals \\\n"
        f"  {DUPLEX_FG} \\\n  --output fgumi.unmapped.bam"
    ),
    "fg_view": (
        "samtools view fgbio.unmapped.bam | head -n 1 | cut -f 1,2,12-\n"
        "samtools view fgumi.unmapped.bam | head -n 1 | cut -f 1,2,12-"
    ),
}


rule duplex_fetch:
    input:
        downloads(DUPLEX_INPUTS),
    output:
        [work("duplex", path) for _, _, path in DUPLEX_INPUTS if path],
    log:
        logfile("duplex.fetch"),
    params:
        inputs=DUPLEX_INPUTS,
        recipe="duplex",
        copies=[],
        after=[],
    run:
        cookbook.stage_rule(CACHE, params, log)


rule duplex_run:
    input:
        rules.duplex_fetch.output,
        TOOLS,
    output:
        run=work("duplex", "run.json"),
    threads: 8
    log:
        logfile("duplex.run"),
    params:
        commands=DUPLEX,
        templates={},
        used=DUPLEX_INPUTS,
        recipe="duplex",
    run:
        cookbook.record_rule(CACHE, output, params, log)


DUPLEX_FIXED_INPUTS = [
    ("fastquorum", "synthetic_nonrandom_umi_1.fastq.gz", "synthetic_nonrandom_umi_1.fastq.gz"),
    ("fastquorum", "synthetic_nonrandom_umi_2.fastq.gz", "synthetic_nonrandom_umi_2.fastq.gz"),
    ("fastquorum", "idt-xgen-cfdna-umis.txt", "idt-xgen-cfdna-umis.txt"),
    ("fastquorum", "samplesheet.nonrandom.csv", None),
    ("fastquorum", "SRR6109255_1.fastq.gz", None),
    ("fastquorum", "SRR6109255_2.fastq.gz", None),
]
UMI_PREP = """awk 'BEGIN { print "id\\tseq" } { print $1 "\\t" $1 }' idt-xgen-cfdna-umis.txt > umis.tsv"""
FIXED_COMMAND = """unmux synthetic_nonrandom_umi_1.fastq.gz synthetic_nonrandom_umi_2.fastq.gz \\
  --group "umi1=umis.tsv" --group "umi1::loc=0:0:8,dist=1" \\
  --group "umi2=umis.tsv" --group "umi2::loc=1:0:8,dist=1" \\
  --extract "fixed1=@umi1" --extract "fixed2=@umi2" \\
  --extract "seen1=0:0:8" --extract "seen2=1:0:8" \\
  --extract "r1=0:8:end" --extract "r2=1:8:end" \\
  --template r1 r2 \\
  --tag "RX=fixed1+fixed2" --tag "RX::qual=none" \\
  --tag "OX=seen1+seen2" \\
  --out umis.unmapped.bam"""
DUPLEX_FIXED_EXACT = FIXED_COMMAND.replace("dist=1", "dist=0").replace("umis.unmapped.bam", "umis.exact.bam")
DUPLEX_FIXED_RAW = """unmux synthetic_nonrandom_umi_1.fastq.gz synthetic_nonrandom_umi_2.fastq.gz \\
  --extract "seen1=0:0:8" --extract "seen2=1:0:8" \\
  --extract "r1=0:8:end" --extract "r2=1:8:end" \\
  --template r1 r2 \\
  --tag "RX=seen1+seen2" \\
  --out umis.raw.bam"""
CORRECT_UMIS = """fgbio CorrectUmis --input umis.raw.bam --output fgbio.{0}.bam --rejects fgbio.{1}.bam \\
  --umi-files idt-xgen-cfdna-umis.txt --max-mismatches {2} --min-distance {3}"""
FGUMI_CORRECT = CORRECT_UMIS.replace("fgbio CorrectUmis", "fgumi correct").replace("fgbio.", "fgumi.")
DUPLEX_FIXED = {
    "prep": f"{UMI_PREP}\nhead -n 3 umis.tsv",
    "inputs": "gzip -dc synthetic_nonrandom_umi_1.fastq.gz | head -n 4 | cut -c 1-60",
    "fixed": FIXED_COMMAND,
    "exact": DUPLEX_FIXED_EXACT,
    "counted": "samtools view -c -f 64 umis.exact.bam\nsamtools view -c -f 64 -d RX umis.exact.bam",
    "wide": FIXED_COMMAND.replace("dist=1", "dist=2").replace("umis.unmapped.bam", "umis.dist2.bam"),
    "aside": DUPLEX_FIXED_EXACT.replace("dist=0", "dist=0,minFindsPerGroup=1").replace(
        "--out umis.exact.bam", "--out umis.kept.bam \\\n  --unassigned umis.aside.bam"
    ),
    "raw": DUPLEX_FIXED_RAW,
    "fgbio_version": "fgbio --version",
    "fgumi_version": "fgumi --version",
    "fgbio": CORRECT_UMIS.format("corrected", "rejects", 1, 1),
    "fgumi": FGUMI_CORRECT.format("corrected", "rejects", 1, 1),
    "fgbio_exact": CORRECT_UMIS.format("exact", "exact.rejects", 0, 1),
    "fgumi_exact": FGUMI_CORRECT.format("exact", "exact.rejects", 0, 1),
    "rejects": (
        "for f in umis.aside.bam fgbio.exact.rejects.bam fgumi.exact.rejects.bam; do\n"
        '  echo "$f $(samtools view -c -f 64 "$f")"\n'
        "done"
    ),
    "fgbio_lead2": CORRECT_UMIS.format("lead2", "lead2.rejects", 1, 2),
    "fgumi_lead2": FGUMI_CORRECT.format("lead2", "lead2.rejects", 1, 2),
    "delta2": FIXED_COMMAND.replace("dist=1", "dist=1,delta=2").replace("umis.unmapped.bam", "umis.delta2.bam"),
}
DUPLEX_FIXED_TEMPLATES = {"view": "samtools view umis.unmapped.bam | awk '$1 == \"{{pick}}\"' | cut -f 1,2,12-"}


rule duplex_fixed_fetch:
    input:
        downloads(DUPLEX_FIXED_INPUTS),
    output:
        [work("duplex_fixed", path) for _, _, path in DUPLEX_FIXED_INPUTS if path],
    log:
        logfile("duplex_fixed.fetch"),
    params:
        inputs=DUPLEX_FIXED_INPUTS,
        recipe="duplex_fixed",
        copies=[],
        after=[],
    run:
        cookbook.stage_rule(CACHE, params, log)


rule duplex_fixed_run:
    input:
        rules.duplex_fixed_fetch.output,
        TOOLS,
    output:
        run=work("duplex_fixed", "run.json"),
    threads: 8
    log:
        logfile("duplex_fixed.run"),
    params:
        commands=DUPLEX_FIXED,
        templates=DUPLEX_FIXED_TEMPLATES,
        used=DUPLEX_FIXED_INPUTS,
        recipe="duplex_fixed",
    run:
        cookbook.record_rule(CACHE, output, params, log)
