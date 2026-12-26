//! Integration: paired FASTQ files that differ in whether they end with a newline.

use std::fs;
use std::io::Write;
use std::path::Path;

use assert_cmd::Command;
use flate2::{write::GzEncoder, Compression};
use rstest::rstest;

/// `records` FASTQ records of `length` bases.
fn fastq(records: usize, length: usize) -> String {
    let (bases, quals) = ("A".repeat(length), "I".repeat(length));
    (0..records)
        .map(|i| format!("@r{i}\n{bases}\n+\n{quals}\n"))
        .collect()
}

fn unmux(dir: &Path, inputs: &[&str]) -> assert_cmd::assert::Assert {
    Command::cargo_bin("unmux")
        .unwrap()
        .current_dir(dir)
        .args(inputs)
        .args(["--out", "out.sam"])
        .assert()
}

fn records(dir: &Path) -> usize {
    let sam = fs::read_to_string(dir.join("out.sam")).unwrap();
    sam.lines().filter(|line| !line.starts_with('@')).count()
}

#[rstest]
fn pairs_are_read_whichever_file_lacks_the_final_newline(
    #[values((2047, 4), (2048, 4), (2049, 4), (4096, 4), (35, 60_000))] size: (usize, usize),
    #[values(["whole.fq", "cut.fq"], ["cut.fq", "whole.fq"], ["cut.fq", "cut.fq"])] inputs: [&str;
        2],
) {
    let dir = tempfile::tempdir().unwrap();
    let whole = fastq(size.0, size.1);
    fs::write(dir.path().join("whole.fq"), &whole).unwrap();
    fs::write(dir.path().join("cut.fq"), whole.trim_end()).unwrap();
    unmux(dir.path(), &inputs).success();
    assert_eq!(records(dir.path()), 2 * size.0);
}

#[test]
fn gzipped_pairs_are_read_when_the_second_file_lacks_the_final_newline() {
    let dir = tempfile::tempdir().unwrap();
    let whole = fastq(2048, 4);
    for (name, text) in [("r1.fq.gz", whole.as_str()), ("r2.fq.gz", whole.trim_end())] {
        let file = fs::File::create(dir.path().join(name)).unwrap();
        let mut gzip = GzEncoder::new(file, Compression::fast());
        gzip.write_all(text.as_bytes()).unwrap();
        gzip.finish().unwrap();
    }
    unmux(dir.path(), &["r1.fq.gz", "r2.fq.gz"]).success();
    assert_eq!(records(dir.path()), 4096);
}

#[test]
fn a_shorter_second_file_without_the_final_newline_is_an_unequal_record_count() {
    let dir = tempfile::tempdir().unwrap();
    fs::write(dir.path().join("r1.fq"), fastq(2050, 4)).unwrap();
    fs::write(dir.path().join("r2.fq"), fastq(2048, 4).trim_end()).unwrap();
    let failure = unmux(dir.path(), &["r1.fq", "r2.fq"]).failure();
    let stderr = String::from_utf8_lossy(&failure.get_output().stderr).into_owned();
    assert!(stderr.contains("unequal record counts"), "{stderr}");
}
