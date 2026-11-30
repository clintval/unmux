//! The `@HD` line of CRAM output, which the cucumber header steps cannot decode.

use std::fs;

use assert_cmd::Command;
use noodles::{cram, sam};
use rstest::rstest;
use tempfile::TempDir;

const INTERLEAVED: &str = "@q1/1\nACGTAAAA\n+\nIIIIIIII\n@q1/2\nCCCCGGGG\n+\nJJJJJJJJ\n\
                           @q2/1\nTTTTAAAA\n+\nIIIIIIII\n@q2/2\nCCCCGGGG\n+\nJJJJJJJJ\n";

/// The `@HD` line of the CRAM that `unmux inter.fq ARGS --out out.cram` writes.
fn cram_hd_line(args: &[&str]) -> String {
    let dir = TempDir::new().unwrap();
    fs::write(dir.path().join("inter.fq"), INTERLEAVED).unwrap();
    Command::cargo_bin("unmux")
        .unwrap()
        .current_dir(dir.path())
        .arg("inter.fq")
        .args(args)
        .args(["--out", "out.cram"])
        .assert()
        .success();
    let mut reader = cram::io::Reader::new(fs::File::open(dir.path().join("out.cram")).unwrap());
    let header = reader.read_header().unwrap();
    let mut writer = sam::io::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    let text = String::from_utf8(writer.into_inner()).unwrap();
    text.lines().next().unwrap().to_string()
}

#[rstest]
#[case::mates_together(&[], "@HD\tVN:1.6\tSO:unsorted\tGO:query")]
#[case::mates_together_at_eight_threads(&["--threads", "8"], "@HD\tVN:1.6\tSO:unsorted\tGO:query")]
#[case::each_record_alone(&["--per-record"], "@HD\tVN:1.6\tSO:unsorted")]
fn cram_output_declares_its_sort_and_group_order(#[case] args: &[&str], #[case] expected: &str) {
    assert_eq!(cram_hd_line(args), expected);
}
