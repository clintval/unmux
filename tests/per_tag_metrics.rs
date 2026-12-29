//! Integration: `--metrics-per-tag` counts the reads that matched each tag of each group.

use std::fs;
use std::path::Path;

use assert_cmd::Command;
use rstest::rstest;
use tempfile::TempDir;

const HEADER: &str = "pool\tgroup\tid\tseq\treads\treads_exact\treads_one_edit\t\
     reads_two_edits\treads_more_edits\tfrac_of_pool";

const TAGS: &str = "id\tseq\none\tACGTACGT\ntwo\tCCGGAACC\nthree\tGGTTCAAG\n";

/// Pairs that match exactly, with an edit, and not at all, on either read or both.
const PAIRS: [(&str, &str); 5] = [
    ("ACGTACGTT", "CCGGAACCT"),
    ("ACGAACGTT", "GGTTCAAGA"),
    ("GAGAGAGAT", "CCGGAACCT"),
    ("GGTTCATGT", "GAGAGAGAT"),
    ("GAGAGAGAT", "GAGAGAGAT"),
];

/// Match a tag at the start of each read of a pair, and the T after the second.
const PAIRED: &str = "r1.fq r2.fq \
     --group a=tags.tsv --group a::loc=0:0:8,anchor=5p,dist=1,minFindsPerGroup=1 \
     --group b=tags.tsv --group b::loc=1:0:8,anchor=5p,dist=1,minFindsPerGroup=1,next=t:0-1 \
     --group t={T} --group t::dist=1 --out out.sam";

fn fastq<'a>(reads: impl IntoIterator<Item = &'a str>) -> String {
    let record = |(index, start)| {
        let bases = format!("{start}GATTACAGATTACAGATTACA");
        format!("@q{index}\n{bases}\n+\n{}\n", "I".repeat(bases.len()))
    };
    reads.into_iter().enumerate().map(record).collect()
}

/// A directory with `tags.tsv` and the reads of `pairs`, repeated `copies` times.
fn directory(pairs: &[(&str, &str)], copies: usize) -> TempDir {
    let dir = tempfile::tempdir().unwrap();
    let pairs = pairs.repeat(copies);
    let write = |name: &str, text: String| fs::write(dir.path().join(name), text).unwrap();
    write("tags.tsv", TAGS.to_string());
    write("r1.fq", fastq(pairs.iter().map(|pair| pair.0)));
    write("r2.fq", fastq(pairs.iter().map(|pair| pair.1)));
    dir
}

fn unmux(dir: &Path, args: &str) -> assert_cmd::assert::Assert {
    Command::cargo_bin("unmux")
        .unwrap()
        .current_dir(dir)
        .args(args.split_whitespace())
        .assert()
}

/// The rows of the table that a run with `args` writes, without the header.
fn per_tag(dir: &Path, args: &str) -> Vec<String> {
    unmux(dir, &format!("{args} --pool p --metrics-per-tag %pool.tsv")).success();
    let text = fs::read_to_string(dir.join("p.tsv")).unwrap();
    let mut lines = text.lines().map(str::to_string);
    assert_eq!(lines.next().as_deref(), Some(HEADER));
    lines.collect()
}

#[rstest]
#[case::one_thread("--threads 1")]
#[case::two_threads("--threads 2")]
#[case::eight_threads("--threads 8")]
fn every_tag_of_every_group_has_a_row(#[case] threads: &str) {
    let dir = directory(&PAIRS, 1000);
    assert_eq!(
        per_tag(dir.path(), &format!("{PAIRED} {threads}")),
        [
            "p\ta\tone\tACGTACGT\t2000\t1000\t1000\t0\t0\t0.400000",
            "p\ta\ttwo\tCCGGAACC\t0\t0\t0\t0\t0\t0.000000",
            "p\ta\tthree\tGGTTCAAG\t1000\t0\t1000\t0\t0\t0.200000",
            "p\tb\tone\tACGTACGT\t0\t0\t0\t0\t0\t0.000000",
            "p\tb\ttwo\tCCGGAACC\t2000\t2000\t0\t0\t0\t0.400000",
            "p\tb\tthree\tGGTTCAAG\t1000\t1000\t0\t0\t0\t0.200000",
            "p\tt\tT\tT\t3000\t2000\t1000\t0\t0\t0.600000",
        ]
    );
}

#[test]
fn groups_are_in_the_order_given() {
    let dir = directory(&PAIRS[1..2], 1);
    let args = "r1.fq r2.fq --group z={x=GATTACA} \
         --group y={ACGTACGT} --group y::loc=0:0:8,dist=1,next=z:0-9 --out out.sam";
    assert_eq!(
        per_tag(dir.path(), args),
        [
            "p\tz\tx\tGATTACA\t1\t1\t0\t0\t0\t1.000000",
            "p\ty\tACGTACGT\tACGTACGT\t1\t0\t1\t0\t0\t1.000000",
        ]
    );
}

#[test]
fn substituted_inserted_and_deleted_bases_are_edits() {
    let dir = tempfile::tempdir().unwrap();
    let reads = [
        "ACGTTGCAACT",
        "ACGATGCAACT",
        "ACGATGCTACT",
        "ACGATGCTAGT",
        "ACGTGCAACT",
        "ACGTTGACAACT",
        "TCGTGCAACT",
        "ACGATGCTAGA",
        "ACGATGCTAGC",
        "TCGATGCTAGT",
        "GGGGGGGGGGG",
    ];
    fs::write(dir.path().join("r1.fq"), fastq(reads)).unwrap();
    let args = "r1.fq --group a={u=ACGTTGCAACT} \
         --group a::loc=0:0:12,anchor=5p,dist=4:1:4 --out out.sam";
    assert_eq!(
        per_tag(dir.path(), args),
        ["p\ta\tu\tACGTTGCAACT\t10\t1\t3\t2\t4\t0.909091"]
    );
}

#[test]
fn a_tie_counts_for_neither_tag() {
    let dir = tempfile::tempdir().unwrap();
    fs::write(dir.path().join("r1.fq"), fastq(["ACGTACCA", "ACGTACGA"])).unwrap();
    let args = "r1.fq --group a={ACGTACGA,ACGTACCC} \
         --group a::loc=0:0:8,anchor=5p,dist=1 --out out.sam";
    assert_eq!(
        per_tag(dir.path(), args),
        [
            "p\ta\tACGTACGA\tACGTACGA\t1\t1\t0\t0\t0\t0.500000",
            "p\ta\tACGTACCC\tACGTACCC\t0\t0\t0\t0\t0\t0.000000",
        ]
    );
}

#[rstest]
#[case::unassigned("--group x={GGGGGGGGGGGG} --group x::minFindsPerGroup=1")]
#[case::removed("--group x={GATTACAG} --remove x")]
fn unassigned_and_removed_reads_count(#[case] args: &str) {
    let dir = directory(&PAIRS, 1);
    let expected = per_tag(dir.path(), PAIRED);
    let rows = per_tag(dir.path(), &format!("{args} {PAIRED}"));
    assert_eq!(rows[1..], expected);
}

#[test]
fn a_group_that_matches_joined_streams_counts() {
    let dir = directory(&PAIRS[..1], 1);
    let args = "r1.fq r2.fq --extract x=0:0:4 --extract y=1:0:4 \
         --group j={ACGTCCGG,ACGTCCGA} --group j::match=x+y --out out.sam";
    assert_eq!(
        per_tag(dir.path(), args),
        [
            "p\tj\tACGTCCGG\tACGTCCGG\t1\t1\t0\t0\t0\t1.000000",
            "p\tj\tACGTCCGA\tACGTCCGA\t0\t0\t0\t0\t0\t0.000000",
        ]
    );
}

#[test]
fn read_groups_have_no_rows_and_supplementary_alignments_do_not_count() {
    let dir = tempfile::tempdir().unwrap();
    let sam = "@SQ\tSN:chr1\tLN:1000\n@RG\tID:rg1\tSM:s1\n\
         q\t0\tchr1\t1\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII\tRG:Z:rg1\n\
         q\t2048\tchr1\t101\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII\tRG:Z:rg1\n";
    fs::write(dir.path().join("in.sam"), sam).unwrap();
    let split = "in.sam --group rg=@RG --sample-from-group rg --out %sample.sam";
    assert_eq!(per_tag(dir.path(), split), Vec::<String>::new());
    assert_eq!(
        per_tag(dir.path(), &format!("{split} --group a={{ACGTACGT}}")),
        ["p\ta\tACGTACGT\tACGTACGT\t1\t1\t0\t0\t0\t1.000000"]
    );
}

#[rstest]
#[case::the_only_use_of_a_group("--group a={ACGT} --group a::loc=0:0:4", &["ACGT\tACGT\t1\t1\t0"])]
#[case::mode_all_keeps_one_tag("--group a={x=ACGT,y=GATT} --group a::mode=all", &["x\tACGT\t1\t1\t0", "y\tGATT\t0\t0\t0"])]
#[case::a_failed_find_constraint("--group a={x=ACGT,y=GATT} --group a::mode=all,findOne=true", &["x\tACGT\t0\t0\t0", "y\tGATT\t0\t0\t0"])]
#[case::a_truncated_tag("--group a={x=CCCCACGT} --group a::loc=0:0:8,partial5=4", &["x\tCCCCACGT\t1\t1\t0"])]
#[case::a_link_to_a_group_that_failed("--group a={x=CCCC} --group a::loc=0:0:4,next=b:0-4 --group b={y=GATT}", &["x\tCCCC\t0\t0\t0", "y\tGATT\t0\t0\t0"])]
fn a_read_counts_for_the_tag_a_group_matched(#[case] groups: &str, #[case] expected: &[&str]) {
    let dir = directory(&[("ACGT", "")], 1);
    let rows = per_tag(dir.path(), &format!("r1.fq {groups} --out out.sam"));
    let columns = |row: &String| {
        row.split('\t')
            .skip(2)
            .take(5)
            .collect::<Vec<_>>()
            .join("\t")
    };
    assert_eq!(rows.iter().map(columns).collect::<Vec<_>>(), expected);
}

#[test]
fn counting_is_a_use_of_a_group() {
    let dir = directory(&PAIRS, 1);
    let args = "r1.fq --group a=tags.tsv --out out.sam";
    let warning = predicates::str::contains("nothing consumes its matches");
    unmux(dir.path(), args).success().stderr(warning.clone());
    unmux(dir.path(), &format!("{args} --metrics-per-tag p.tsv"))
        .success()
        .stderr(predicates::prelude::PredicateBooleanExt::not(warning));
}

#[test]
fn an_empty_input_has_rows_of_zeros() {
    let dir = directory(&[], 1);
    assert_eq!(
        per_tag(dir.path(), PAIRED)[0],
        "p\ta\tone\tACGTACGT\t0\t0\t0\t0\t0\t0.000000"
    );
}

#[test]
fn the_other_outputs_do_not_change() {
    let dir = directory(&PAIRS, 10);
    let args = format!("{PAIRED} --unassigned un.sam --metrics-unassigned un.tsv --qc-tag");
    let outputs = || {
        ["out.sam", "un.sam", "un.tsv"].map(|name| {
            let text = fs::read_to_string(dir.path().join(name)).unwrap();
            let lines = text.lines().filter(|line| !line.starts_with("@PG"));
            lines.map(str::to_string).collect::<Vec<_>>()
        })
    };
    unmux(dir.path(), &format!("{args} --pool p")).success();
    let without = outputs();
    per_tag(dir.path(), &args);
    assert_eq!(outputs(), without);
}

#[test]
fn a_tag_file_is_not_overwritten() {
    let dir = directory(&PAIRS, 1);
    let run = unmux(dir.path(), &format!("{PAIRED} --metrics-per-tag tags.tsv")).failure();
    let stderr = String::from_utf8(run.get_output().stderr.clone()).unwrap();
    assert!(stderr.contains("--metrics-per-tag"), "{stderr}");
    assert_eq!(
        fs::read_to_string(dir.path().join("tags.tsv")).unwrap(),
        TAGS
    );
}
