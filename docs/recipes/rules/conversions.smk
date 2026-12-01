FASTQ_TO_UBAM_INPUTS = [
    ("sra-SRR390728", "SRR390728_1.fastq", "sampleA_R1.fastq.gz"),
    ("sra-SRR390728", "SRR390728_2.fastq", "sampleA_R2.fastq.gz"),
]
FASTQ_TO_UBAM_FG = "--sample sampleA --library sampleA --read-group-id sampleA --platform ILLUMINA"
FASTQ_TO_UBAM = {
    "convert": "unmux sampleA_R1.fastq.gz sampleA_R2.fastq.gz \\\n  --rg-tag PL=ILLUMINA \\\n  --out sampleA.unmapped.bam",
    "header": "samtools view -H --no-PG sampleA.unmapped.bam | grep -v '^@PG'",
    "card": "squint --tags -n 1 sampleA.unmapped.bam",
    "compare": (
        "samtools import -r ID:sampleA -r SM:sampleA -r LB:sampleA -r PL:ILLUMINA \\\n"
        "  -1 sampleA_R1.fastq.gz -2 sampleA_R2.fastq.gz -o samtools.unmapped.bam\n"
        "diff <(samtools view samtools.unmapped.bam) <(samtools view sampleA.unmapped.bam) && echo identical"
    ),
    "fgbio_version": "fgbio --version",
    "fgumi_version": "fgumi --version",
    "fgbio": (
        "fgbio FastqToBam --input sampleA_R1.fastq.gz sampleA_R2.fastq.gz \\\n"
        f"  {FASTQ_TO_UBAM_FG} \\\n  --output fgbio.unmapped.bam"
    ),
    "fgumi": (
        "fgumi extract --inputs sampleA_R1.fastq.gz sampleA_R2.fastq.gz \\\n"
        f"  {FASTQ_TO_UBAM_FG} \\\n  --output fgumi.unmapped.bam"
    ),
    "fg_compare": (
        "for tool in fgbio fgumi; do\n"
        '  diff <(samtools view $tool.unmapped.bam) <(samtools view sampleA.unmapped.bam) && echo "$tool identical"\n'
        "done"
    ),
}


rule fastq_to_ubam_fetch:
    input:
        downloads(FASTQ_TO_UBAM_INPUTS),
    output:
        [work("fastq_to_ubam", path) for _, _, path in FASTQ_TO_UBAM_INPUTS],
    log:
        logfile("fastq_to_ubam.fetch"),
    params:
        inputs=FASTQ_TO_UBAM_INPUTS,
        recipe="fastq_to_ubam",
        copies=[],
        after=[],
    run:
        cookbook.stage_rule(CACHE, params, log)


rule fastq_to_ubam_run:
    input:
        rules.fastq_to_ubam_fetch.output,
        TOOLS,
    output:
        run=work("fastq_to_ubam", "run.json"),
        bam=work("fastq_to_ubam", "sampleA.unmapped.bam"),
    threads: 8
    log:
        logfile("fastq_to_ubam.run"),
    params:
        commands=FASTQ_TO_UBAM,
        used=FASTQ_TO_UBAM_INPUTS,
        recipe="fastq_to_ubam",
        templates={},
    run:
        cookbook.record_rule(CACHE, output, params, log)


UBAM_TO_FASTQ = {
    "convert": 'unmux sampleA.unmapped.bam --out "sampleA.R%ordinal.fastq.gz"',
    "listing": "ls sampleA.R*.fastq.gz",
    "view": "gzip -dc sampleA.R1.fastq.gz | head -n 4",
    "compare": (
        "samtools fastq -T RG -1 samtools.R1.fastq.gz -2 samtools.R2.fastq.gz sampleA.unmapped.bam\n"
        "for r in 1 2; do\n"
        "  diff <(gzip -dc samtools.R$r.fastq.gz | tr '\\t' ' ') <(gzip -dc sampleA.R$r.fastq.gz) && echo \"R$r identical\"\n"
        "done"
    ),
}


rule ubam_to_fastq_fetch:
    input:
        bam=rules.fastq_to_ubam_run.output.bam,
        reads=rules.fastq_to_ubam_fetch.output,
    output:
        work("ubam_to_fastq", "sampleA.unmapped.bam"),
    log:
        logfile("ubam_to_fastq.fetch"),
    params:
        recipe="ubam_to_fastq",
        inputs=[],
        copies=lambda wildcards, input: list([(input.bam, "sampleA.unmapped.bam")]),
        after=[],
    run:
        cookbook.stage_rule(CACHE, params, log)


rule ubam_to_fastq_run:
    input:
        rules.ubam_to_fastq_fetch.output,
        TOOLS,
    output:
        run=work("ubam_to_fastq", "run.json"),
    threads: 8
    log:
        logfile("ubam_to_fastq.run"),
    params:
        commands=UBAM_TO_FASTQ,
        recipe="ubam_to_fastq",
        templates={},
        used=[],
    run:
        cookbook.record_rule(CACHE, output, params, log)


PASSTHROUGH_INPUTS = [("modkit", "fwd_rev_modbase_records.bam", "modbam.aligned.bam")]
PASSTHROUGH = {
    "convert": "unmux modbam.aligned.bam --out modbam.kept.bam",
    "same": "diff <(samtools view -x RG modbam.aligned.bam) <(samtools view -x RG modbam.kept.bam) && echo identical",
    "card_kept": "squint -n 1 modbam.kept.bam",
    "cram": {"command": "unmux modbam.aligned.bam --out modbam.kept.cram", "ok": [1]},
    "unmap": 'unmux modbam.aligned.bam --extract "read=0:0:end" --template read --out modbam.unmapped.bam',
    "card_unmapped": "squint -n 1 modbam.unmapped.bam",
    "compare": (
        "samtools reset -o reset.bam modbam.aligned.bam\n"
        "diff <(samtools view -x RG reset.bam) <(samtools view -x RG modbam.unmapped.bam) && echo identical"
    ),
}


rule passthrough_fetch:
    input:
        downloads(PASSTHROUGH_INPUTS),
    output:
        work("passthrough", "modbam.aligned.bam"),
    log:
        logfile("passthrough.fetch"),
    params:
        inputs=PASSTHROUGH_INPUTS,
        recipe="passthrough",
        copies=[],
        after=[],
    run:
        cookbook.stage_rule(CACHE, params, log)


rule passthrough_run:
    input:
        rules.passthrough_fetch.output,
        TOOLS,
    output:
        run=work("passthrough", "run.json"),
    threads: 8
    log:
        logfile("passthrough.run"),
    params:
        commands=PASSTHROUGH,
        used=PASSTHROUGH_INPUTS,
        recipe="passthrough",
        templates={},
    run:
        cookbook.record_rule(CACHE, output, params, log)


SPLIT_RG_INPUTS = [("samtools", "split.sam", "sampleA.sam")]
SPLIT_RG = {
    "split": 'unmux sampleA.sam \\\n  --group "rg=@RG" \\\n  --sample-from-group rg \\\n  --out "by_rg/%sample.bam" \\\n  --unassigned by_rg/unknown.bam',
    "counts": 'for f in by_rg/*.bam; do echo "$f $(samtools view -c "$f")"; done',
    "header": "samtools view -H --no-PG by_rg/grp1.bam | grep -v -e '^@CO' -e '^@PG'",
    "compare": (
        'samtools split --no-PG -u unknown.samtools.bam -f "%!.samtools.bam" sampleA.sam\n'
        "for rg in grp1 grp2 unknown; do\n"
        '  diff <(samtools view by_rg/$rg.bam) <(samtools view $rg.samtools.bam) && echo "$rg identical"\n'
        "done"
    ),
    "hdiff": {
        "command": "diff <(samtools view --no-PG -H by_rg/grp1.bam) <(samtools view --no-PG -H grp1.samtools.bam)",
        "ok": [0, 1],
    },
    "total": "grep -vc '^@' sampleA.sam",
}


rule split_rg_fetch:
    input:
        downloads(SPLIT_RG_INPUTS),
    output:
        work("split_rg", "sampleA.sam"),
    log:
        logfile("split_rg.fetch"),
    params:
        inputs=SPLIT_RG_INPUTS,
        recipe="split_rg",
        copies=[],
        after=[],
    run:
        cookbook.stage_rule(CACHE, params, log)


rule split_rg_run:
    input:
        rules.split_rg_fetch.output,
        TOOLS,
    output:
        run=work("split_rg", "run.json"),
    threads: 8
    log:
        logfile("split_rg.run"),
    params:
        commands=SPLIT_RG,
        used=SPLIT_RG_INPUTS,
        recipe="split_rg",
        templates={},
    run:
        cookbook.record_rule(CACHE, output, params, log)


CHANGESEQ_INPUTS = [
    *[("changeseq", f"{s}.{r}.fastq.gz", f"{s}.{r}.fastq.gz") for s in ("TEST", "TEST_control") for r in ("r1", "r2")],
    ("changeseq", "mergeReads.py", None),
]
CHANGESEQ = {
    "r1": "gzip -dc TEST.r1.fastq.gz | head -n 2 | cut -c 1-70",
    "r2": "gzip -dc TEST.r2.fastq.gz | head -n 2 | cut -c 1-70",
    "merge": """unmux TEST.r1.fastq.gz TEST.r2.fastq.gz \\
  --extract "r1=0:0:end" --extract "r2=1:0:end" \\
  --template "~r1+r2" \\
  --out TEST_merged.fastq.gz
unmux TEST_control.r1.fastq.gz TEST_control.r2.fastq.gz \\
  --extract "r1=0:0:end" --extract "r2=1:0:end" \\
  --template "~r1+r2" \\
  --out control_TEST_merged.fastq.gz""",
    "card": "samtools import -0 TEST_merged.fastq.gz | squint -n 1",
}


rule changeseq_fetch:
    input:
        downloads(CHANGESEQ_INPUTS),
    output:
        [work("changeseq", path) for _, _, path in CHANGESEQ_INPUTS if path],
    log:
        logfile("changeseq.fetch"),
    params:
        inputs=CHANGESEQ_INPUTS,
        recipe="changeseq",
        copies=[],
        after=[],
    run:
        cookbook.stage_rule(CACHE, params, log)


rule changeseq_run:
    input:
        rules.changeseq_fetch.output,
        TOOLS,
    output:
        run=work("changeseq", "run.json"),
    threads: 8
    log:
        logfile("changeseq.run"),
    params:
        commands=CHANGESEQ,
        used=CHANGESEQ_INPUTS,
        recipe="changeseq",
        templates={},
    run:
        cookbook.record_rule(CACHE, output, params, log)
