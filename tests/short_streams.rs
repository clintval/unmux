//! Integration: a read too short for a fixed-length stream that it uses is unassigned as `short_stream`.

use std::fs;
use std::path::Path;

use assert_cmd::Command;

/// What one run wrote.
struct Outputs {
    /// The records of `out.sam`, as `name bases tags` without the `--qc-tag` slug.
    out: Vec<String>,
    /// The records of `un.sam`, as `name slug`.
    unassigned: Vec<String>,
    /// The rows of the `--metrics-unassigned` TSV, header included.
    reasons: Vec<String>,
    /// The records of `rm.sam`, as `name slug`, when a `--remove` rule wrote it.
    removed: Vec<String>,
}

/// The fields of each record of the SAM file at `path`, or none when it is absent.
fn sam_records(path: &Path) -> Vec<Vec<String>> {
    let Ok(text) = fs::read_to_string(path) else {
        return Vec::new();
    };
    text.lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect()
}

/// The `--qc-tag` slug of a record's fields.
fn slug(fields: &[String]) -> &str {
    fields
        .iter()
        .find_map(|field| field.strip_prefix("ZS:Z:"))
        .expect("a --qc-tag slug")
}

/// The input and outputs of every run, each record with a `--qc-tag` slug.
const OUTPUTS: &str =
    "r.fq --pool p --out out.sam --unassigned un.sam --qc-tag --metrics-unassigned un.tsv";

/// Run unmux on `reads`, FASTQ records of `(name, bases)` with quality `I`, written as `r.fq`.
fn run(reads: &[(&str, &str)], args: &str) -> Outputs {
    let dir = tempfile::tempdir().unwrap();
    let fastq: String = reads
        .iter()
        .map(|(name, bases)| format!("@{name}\n{bases}\n+\n{}\n", "I".repeat(bases.len())))
        .collect();
    fs::write(dir.path().join("r.fq"), fastq).unwrap();
    Command::cargo_bin("unmux")
        .unwrap()
        .current_dir(dir.path())
        .args(OUTPUTS.split_whitespace())
        .args(args.split_whitespace())
        .assert()
        .success();
    let out = sam_records(&dir.path().join("out.sam"))
        .iter()
        .map(|fields| {
            let tags = fields[11..].iter().filter(|tag| !tag.starts_with("ZS:Z:"));
            [&fields[0], &fields[9]]
                .into_iter()
                .chain(tags)
                .map(String::as_str)
                .collect::<Vec<_>>()
                .join(" ")
        })
        .collect();
    let slugs = |name: &str| -> Vec<String> {
        sam_records(&dir.path().join(name))
            .iter()
            .map(|fields| format!("{} {}", fields[0], slug(fields)))
            .collect()
    };
    let reasons = fs::read_to_string(dir.path().join("un.tsv"))
        .unwrap()
        .lines()
        .map(str::to_string)
        .collect();
    Outputs {
        out,
        unassigned: slugs("un.sam"),
        reasons,
        removed: slugs("rm.sam"),
    }
}

const HEADER: &str = "pool\treason\tgroup\tstream\treads\tfrac_of_pool";

#[test]
fn a_fixed_window_the_read_ends_inside_is_unassigned_as_short_stream() {
    let outputs = run(
        &[("long", "ACGTACGTACGTACGTAAAA"), ("short", "ACGTACGTACG")],
        "--extract umi=0:8:14 --extract ins=0:0:end --template ins --tag RX=umi",
    );
    assert_eq!(
        outputs.out,
        ["long ACGTACGTACGTACGTAAAA RX:Z:ACGTAC QX:Z:IIIIII RG:Z:p"]
    );
    assert_eq!(
        outputs.unassigned,
        [
            r#"short {"v":1,"outcome":"unassigned","reason":"short_stream","stream":"umi","length":6,"found":3,"groups":[]}"#
        ]
    );
    assert_eq!(
        outputs.reasons,
        [HEADER, "p\tshort_stream\t\tumi\t1\t0.500000"]
    );
}

#[test]
fn a_read_that_just_holds_a_fixed_window_is_assigned() {
    let outputs = run(
        &[("fits", "ACGTACGTACGTAC"), ("short", "ACGTACGTACGTA")],
        "--extract umi=0:8:14 --extract ins=0:0:end --template ins --tag RX=umi",
    );
    assert_eq!(
        outputs.out,
        ["fits ACGTACGTACGTAC RX:Z:ACGTAC QX:Z:IIIIII RG:Z:p"]
    );
    assert_eq!(
        outputs.unassigned,
        [
            r#"short {"v":1,"outcome":"unassigned","reason":"short_stream","stream":"umi","length":6,"found":5,"groups":[]}"#
        ]
    );
}

#[test]
fn an_anchored_stream_past_the_read_end_is_short() {
    let outputs = run(
        &[
            ("long", "ACGTACGTTTGGCCAA"),
            ("fits", "ACGTACGTTTGGCC"),
            ("short", "ACGTACGTTTG"),
        ],
        "--group bc={ACGTACGT} --group bc::loc=0:0:8,minFindsPerGroup=1 \
         --extract umi=@bc+0:6 --extract ins=0:0:end --template ins --tag RX=umi",
    );
    assert_eq!(
        outputs.out,
        [
            "long ACGTACGTTTGGCCAA RX:Z:TTGGCC QX:Z:IIIIII RG:Z:p",
            "fits ACGTACGTTTGGCC RX:Z:TTGGCC QX:Z:IIIIII RG:Z:p",
        ]
    );
    assert_eq!(
        outputs.unassigned,
        [
            r#"short {"v":1,"outcome":"unassigned","reason":"short_stream","stream":"umi","length":6,"found":3,"groups":[{"g":"bc","tag":"ACGTACGT","loc":"0:0:8","obs":"ACGTACGT","sub":0,"ind":0}]}"#
        ]
    );
}

#[test]
fn an_anchored_stream_before_the_read_start_is_short() {
    let outputs = run(
        &[("fits", "AACCGTGGGGCCCCTT"), ("short", "CGTGGGGCCCCTT")],
        "--group bc={GGGGCCCC} --extract up=@bc-1:5 --extract ins=0:0:end --template ins \
         --tag RX=up",
    );
    assert_eq!(
        outputs.out,
        ["fits AACCGTGGGGCCCCTT RX:Z:AACCG QX:Z:IIIII RG:Z:p"]
    );
    assert_eq!(
        outputs.unassigned,
        [
            r#"short {"v":1,"outcome":"unassigned","reason":"short_stream","stream":"up","length":5,"found":2,"groups":[{"g":"bc","tag":"GGGGCCCC","loc":"0:3:11","obs":"GGGGCCCC","sub":0,"ind":0}]}"#
        ]
    );
}

#[test]
fn a_stream_from_a_reverse_strand_match_is_short_where_it_steps_off_the_read() {
    // CGGGTTTT is the reverse complement of the tag, so `+` steps toward the record start.
    let toward_start = run(
        &[
            ("fwd", "AAAACCCGTTACGG"),
            ("rev", "GTACGTCGGGTTTTACGT"),
            ("short", "CGTCGGGTTTTACGT"),
        ],
        "--group bc={AAAACCCG} --group bc::bothStrands=true --extract umi=@bc+0:6 \
         --extract ins=0:0:end --template ins --tag RX=umi",
    );
    assert_eq!(
        toward_start.out,
        [
            "fwd AAAACCCGTTACGG RX:Z:TTACGG QX:Z:IIIIII RG:Z:p",
            "rev GTACGTCGGGTTTTACGT RX:Z:ACGTAC QX:Z:IIIIII RG:Z:p",
        ]
    );
    assert_eq!(
        toward_start.unassigned,
        [
            r#"short {"v":1,"outcome":"unassigned","reason":"short_stream","stream":"umi","length":6,"found":3,"groups":[{"g":"bc","tag":"AAAACCCG","loc":"0:3:11","obs":"CGGGTTTT","sub":0,"ind":0,"str":"-"}]}"#
        ]
    );
    let toward_end = run(
        &[
            ("rev", "GTACGTCGGGTTTTACGTAC"),
            ("short", "GTACGTCGGGTTTTAC"),
        ],
        "--group bc={AAAACCCG} --group bc::bothStrands=true --extract dn=@bc-0:6 \
         --extract ins=0:0:end --template ins --tag RX=dn",
    );
    assert_eq!(
        toward_end.out,
        ["rev GTACGTCGGGTTTTACGTAC RX:Z:GTACGT QX:Z:IIIIII RG:Z:p"]
    );
    assert_eq!(
        toward_end.unassigned,
        [
            r#"short {"v":1,"outcome":"unassigned","reason":"short_stream","stream":"dn","length":6,"found":2,"groups":[{"g":"bc","tag":"AAAACCCG","loc":"0:6:14","obs":"CGGGTTTT","sub":0,"ind":0,"str":"-"}]}"#
        ]
    );
}

#[test]
fn streams_whose_length_the_read_decides_are_unaffected() {
    let outputs = run(
        &[("r", "TTACGTACGTAGGCC")],
        "--group bc={ACGTACGT} --group e={GGCC} --extract a=0:12:end --extract b=0:1:-3 \
         --extract m=0:-10:20 --extract s=@bc --extract r=@bc+0:end --extract l=@bc-0:end \
         --extract g=@bc..@e --extract n=@bc::id --extract ins=0:0:end --template ins \
         --tag XA=a --tag XB=b --tag XM=m --tag XS=s --tag XR=r --tag XL=l --tag XG=g --tag XN=n",
    );
    assert_eq!(
        outputs.out,
        [
            "r TTACGTACGTAGGCC XA:Z:GCC XB:Z:TACGTACGTAG XM:Z:TACGTAGGCC XS:Z:ACGTACGT \
             XR:Z:AGGCC XL:Z:TT XG:Z:A XN:Z:ACGTACGT RG:Z:p"
        ]
    );
    assert!(outputs.unassigned.is_empty());
    assert_eq!(outputs.reasons, [HEADER]);
}

#[test]
fn a_slice_from_the_read_end_is_short_on_a_read_shorter_than_it() {
    let outputs = run(
        &[
            ("long", "TTACGTACGTAC"),
            ("ten", "ACGTACGTAC"),
            ("six", "ACGTAC"),
        ],
        "--extract tail=0:-10:end --extract ins=0:0:end --template ins --tag RX=tail",
    );
    assert_eq!(
        outputs.out,
        [
            "long TTACGTACGTAC RX:Z:ACGTACGTAC QX:Z:IIIIIIIIII RG:Z:p",
            "ten ACGTACGTAC RX:Z:ACGTACGTAC QX:Z:IIIIIIIIII RG:Z:p",
        ]
    );
    assert_eq!(
        outputs.unassigned,
        [
            r#"six {"v":1,"outcome":"unassigned","reason":"short_stream","stream":"tail","length":10,"found":6,"groups":[]}"#
        ]
    );
    assert_eq!(
        outputs.reasons,
        [HEADER, "p\tshort_stream\t\ttail\t1\t0.333333"]
    );
}

#[test]
fn a_slice_between_two_offsets_from_the_read_end_is_short_on_a_short_read() {
    let outputs = run(
        &[
            ("long", "TTACGTACGTAC"),
            ("eight", "ACGTACGT"),
            ("seven", "ACGTACG"),
        ],
        "--extract mid=0:-8:-2 --extract ins=0:0:end --template ins --tag RX=mid",
    );
    assert_eq!(
        outputs.out,
        [
            "long TTACGTACGTAC RX:Z:GTACGT QX:Z:IIIIII RG:Z:p",
            "eight ACGTACGT RX:Z:ACGTAC QX:Z:IIIIII RG:Z:p",
        ]
    );
    assert_eq!(
        outputs.unassigned,
        [
            r#"seven {"v":1,"outcome":"unassigned","reason":"short_stream","stream":"mid","length":6,"found":5,"groups":[]}"#
        ]
    );
}

#[test]
fn a_short_stream_nothing_takes_leaves_the_read_assigned() {
    let outputs = run(
        &[("short", "ACGTACGTACG")],
        "--extract umi=0:8:14 --extract ins=0:0:end --template ins",
    );
    assert_eq!(outputs.out, ["short ACGTACGTACG RG:Z:p"]);
    assert!(outputs.unassigned.is_empty());
}

#[test]
fn a_short_stream_a_match_group_joins_is_unassigned_as_short_stream() {
    // An indel budget would match the 7 bp join to s1.
    let outputs = run(
        &[
            ("s1", "AAAACCCCTTGG"),
            ("short", "AAAACCC"),
            ("s2", "GGGGTTTTAACC"),
        ],
        "--group bc={s1=AAAACCCC,s2=GGGGTTTT} --group bc::match=x+y,dist=0:1 \
         --extract x=0:0:4 --extract y=0:4:8 --extract ins=0:0:end --template ins \
         --sample-from-group bc",
    );
    assert_eq!(
        outputs.out,
        ["s1 AAAACCCCTTGG RG:Z:s1", "s2 GGGGTTTTAACC RG:Z:s2"]
    );
    assert_eq!(
        outputs.unassigned,
        [
            r#"short {"v":1,"outcome":"unassigned","reason":"short_stream","stream":"y","length":4,"found":3,"groups":[]}"#
        ]
    );
    assert_eq!(
        outputs.reasons,
        [HEADER, "p\tshort_stream\t\ty\t1\t0.333333"]
    );
}

#[test]
fn a_tag_does_not_fall_back_past_a_short_stream() {
    let reads = [
        ("full", "ACGTACGTAAAAAA"),
        ("short", "ACGTACGTAAA"),
        ("absent", "TTTTTTTTAAAAAA"),
    ];
    let streams = "--group bc={ACGTACGT} --group bc::loc=0:0:8 --extract umi=@bc+0:6 \
                   --extract alt=0:0:4 --extract ins=0:0:end --template ins";
    let short_first = run(&reads, &format!("{streams} --tag RX=umi|alt"));
    assert_eq!(
        short_first.out,
        [
            "full ACGTACGTAAAAAA RX:Z:AAAAAA QX:Z:IIIIII RG:Z:p",
            "absent TTTTTTTTAAAAAA RX:Z:TTTT QX:Z:IIII RG:Z:p",
        ]
    );
    assert_eq!(
        short_first.unassigned,
        [
            r#"short {"v":1,"outcome":"unassigned","reason":"short_stream","stream":"umi","length":6,"found":3,"groups":[{"g":"bc","tag":"ACGTACGT","loc":"0:0:8","obs":"ACGTACGT","sub":0,"ind":0}]}"#
        ]
    );
    let short_last = run(&reads, &format!("{streams} --tag RX=alt|umi"));
    assert_eq!(
        short_last.out,
        [
            "full ACGTACGTAAAAAA RX:Z:ACGT QX:Z:IIII RG:Z:p",
            "short ACGTACGTAAA RX:Z:ACGT QX:Z:IIII RG:Z:p",
            "absent TTTTTTTTAAAAAA RX:Z:TTTT QX:Z:IIII RG:Z:p",
        ]
    );
    assert!(short_last.unassigned.is_empty());
}

#[test]
fn an_absent_template_stream_comes_before_a_short_one() {
    let outputs = run(
        &[("both", "TTTTTTTTAAA"), ("short", "ACGTACGTAAA")],
        "--group bc={ACGTACGT} --group bc::loc=0:0:8 --extract cb=@bc --extract umi=0:8:14 \
         --template cb+umi",
    );
    assert!(outputs.out.is_empty());
    assert_eq!(
        outputs.unassigned,
        [
            r#"both {"v":1,"outcome":"unassigned","reason":"missing_stream","stream":"cb","groups":[]}"#,
            r#"short {"v":1,"outcome":"unassigned","reason":"short_stream","stream":"umi","length":6,"found":3,"groups":[{"g":"bc","tag":"ACGTACGT","loc":"0:0:8","obs":"ACGTACGT","sub":0,"ind":0}]}"#,
        ]
    );
    assert_eq!(
        outputs.reasons,
        [
            HEADER,
            "p\tmissing_stream\t\tcb\t1\t0.500000",
            "p\tshort_stream\t\tumi\t1\t0.500000",
        ]
    );
}

#[test]
fn a_find_bound_a_remove_rule_and_no_sample_come_before_a_short_stream() {
    // Every read but the first is too short for the umi.
    let outputs = run(
        &[
            ("full", "ACGTACGTAAAAAA"),
            ("short", "ACGTACGTAAA"),
            ("unclaimed", "TTTTTTTTAAA"),
            ("unmatched", "CCCCCCCCAAA"),
            ("removed", "GGGGGGGGAAA"),
        ],
        "--group bc={a=ACGTACGT,b=TTTTTTTT} --group bc::loc=0:0:8,minFindsPerGroup=1 \
         --group px={GGGGGGGG} --group px::loc=0:0:8 --remove px=rm.sam --sample S=bc::a \
         --extract umi=0:8:14 --extract ins=0:0:end --template ins --tag RX=umi",
    );
    assert_eq!(
        outputs.out,
        ["full ACGTACGTAAAAAA RX:Z:AAAAAA QX:Z:IIIIII RG:Z:S"]
    );
    assert_eq!(
        outputs.unassigned,
        [
            r#"short {"v":1,"outcome":"unassigned","reason":"short_stream","stream":"umi","length":6,"found":3,"groups":[{"g":"bc","tag":"ACGTACGT","loc":"0:0:8","obs":"ACGTACGT","sub":0,"ind":0}]}"#,
            r#"unclaimed {"v":1,"outcome":"unassigned","reason":"no_sample","groups":[{"g":"bc","tag":"TTTTTTTT","loc":"0:0:8","obs":"TTTTTTTT","sub":0,"ind":0}]}"#,
            r#"unmatched {"v":1,"outcome":"unassigned","reason":"find_constraint","group":"bc","constraint":"min_finds_per_group","found":0,"limit":1,"groups":[]}"#,
        ]
    );
    assert_eq!(
        outputs.removed,
        [
            r#"removed {"v":1,"outcome":"removed","rule":"px","group":"px","groups":[{"g":"px","tag":"GGGGGGGG","loc":"0:0:8","obs":"GGGGGGGG","sub":0,"ind":0}]}"#
        ]
    );
    assert_eq!(
        outputs.reasons,
        [
            HEADER,
            "p\tmin_finds_per_group\tbc\t\t1\t0.200000",
            "p\tshort_stream\t\tumi\t1\t0.200000",
            "p\tno_sample\t\t\t1\t0.200000",
        ]
    );
}

#[test]
fn the_first_group_to_fail_decides_between_a_find_bound_and_a_short_match_stream() {
    let reads = [("short", "AAAACCC")];
    let joined = "--group bc={s1=AAAACCCC} --group bc::match=x+y --extract x=0:0:4 \
                  --extract y=0:4:8";
    let index = "--group i7={CCCC} --group i7::loc=0:8:12,minFindsPerGroup=1";
    let rest = "--extract ins=0:0:end --template ins --sample-from-group bc";
    let joined_first = run(&reads, &format!("{joined} {index} {rest}"));
    assert_eq!(
        joined_first.unassigned,
        [
            r#"short {"v":1,"outcome":"unassigned","reason":"short_stream","stream":"y","length":4,"found":3,"groups":[]}"#
        ]
    );
    let index_first = run(&reads, &format!("{index} {joined} {rest}"));
    assert_eq!(
        index_first.unassigned,
        [
            r#"short {"v":1,"outcome":"unassigned","reason":"find_constraint","group":"i7","constraint":"min_finds_per_group","found":0,"limit":1,"groups":[]}"#
        ]
    );
}
