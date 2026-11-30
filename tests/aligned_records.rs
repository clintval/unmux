//! Records of an aligned BAM keep their alignments in SAM and BAM output, decoded with noodles.

use std::fs;
use std::path::Path;

use assert_cmd::Command;
use noodles::sam::alignment::io::Write as _;
use noodles::{bam, sam};
use rstest::rstest;
use tempfile::TempDir;

/// Name-grouped pairs, the second with its last mate first, aligned to `tests/data/ref.fa`.
const ALIGNED: &str = "@HD\tVN:1.6\tSO:unsorted\tGO:query\n\
     @SQ\tSN:chr1\tLN:3000\tM5:e1a82f39b96c07c57c14cfb6ec9e0caa\n\
     @RG\tID:x\tSM:y\n\
     q1\t99\tchr1\t1\t60\t8M\t=\t33\t40\tTTTCCTCA\tABCDEFGH\tMC:Z:8M\tMD:Z:8\tNM:i:0\tRG:Z:x\n\
     q1\t147\tchr1\t33\t60\t8M\t=\t1\t-40\tTGTAGGCG\tHGFEDCBA\tMC:Z:8M\tMD:Z:8\tNM:i:0\tRG:Z:x\n\
     q2\t163\tchr1\t17\t37\t8M\t=\t41\t32\tAAAAGCAT\tABCDEFGH\tMC:Z:8M\tMD:Z:4C3\tNM:i:1\tRG:Z:x\n\
     q2\t83\tchr1\t41\t37\t8M\t=\t17\t-32\tAAATAGTA\tIIIIIIII\tMC:Z:8M\tMD:Z:8\tNM:i:0\tRG:Z:x\n";

/// Write the SAM text `ALIGNED` to `path` as BAM.
fn write_bam(path: &Path) {
    let mut reader = sam::io::Reader::new(ALIGNED.as_bytes());
    let header = reader.read_header().unwrap();
    let mut writer = bam::io::Writer::new(fs::File::create(path).unwrap());
    writer.write_header(&header).unwrap();
    for record in reader.record_bufs(&header) {
        writer
            .write_alignment_record(&header, &record.unwrap())
            .unwrap();
    }
    writer.try_finish().unwrap();
}

/// The header and record lines of a SAM or BAM file, as SAM text without `@PG` lines.
fn sam_text(path: &Path) -> String {
    let bytes = fs::read(path).unwrap();
    let mut writer = sam::io::Writer::new(Vec::new());
    if path.extension().is_some_and(|ext| ext == "bam") {
        let mut reader = bam::io::Reader::new(&bytes[..]);
        let header = reader.read_header().unwrap();
        writer.write_header(&header).unwrap();
        for record in reader.records() {
            writer
                .write_alignment_record(&header, &record.unwrap())
                .unwrap();
        }
    } else {
        writer.get_mut().extend_from_slice(&bytes);
    }
    let text = String::from_utf8(writer.into_inner()).unwrap();
    text.lines()
        .filter(|line| !line.starts_with("@PG"))
        .map(|line| format!("{line}\n"))
        .collect()
}

#[rstest]
#[case::sam("out.sam", "1")]
#[case::bam("out.bam", "1")]
#[case::bam_at_eight_threads("out.bam", "8")]
fn an_aligned_bam_keeps_its_alignments(#[case] out: &str, #[case] threads: &str) {
    let dir = TempDir::new().unwrap();
    write_bam(&dir.path().join("in.bam"));
    Command::cargo_bin("unmux")
        .unwrap()
        .current_dir(dir.path())
        .args(["in.bam", "--pool", "p", "--out", out, "--threads", threads])
        .assert()
        .success();
    let expected = ALIGNED
        .replace("@RG\tID:x\tSM:y", "@RG\tID:p\tSM:p\tLB:p")
        .replace("RG:Z:x", "RG:Z:p");
    assert_eq!(sam_text(&dir.path().join(out)), expected);
}

#[test]
fn a_cram_input_on_stdout_is_bam_that_keeps_its_alignments() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let output = Command::cargo_bin("unmux")
        .unwrap()
        .arg(data.join("aligned.htslib-3.1.cram"))
        .arg("--reference")
        .arg(data.join("ref.fa"))
        .args(["--per-record", "--pool", "p"])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let mut reader = bam::io::Reader::new(&output.stdout[..]);
    let header = reader.read_header().unwrap();
    let mut writer = sam::io::Writer::new(Vec::new());
    let first = reader.records().next().unwrap().unwrap();
    writer.write_alignment_record(&header, &first).unwrap();
    let line = String::from_utf8(writer.into_inner()).unwrap();
    assert!(
        line.starts_with("b6141\t99\tchr1\t1\t60\t60M\t=\t35\t94\t"),
        "{line}"
    );
}

#[test]
fn an_aligned_bam_is_refused_for_cram_output() {
    let dir = TempDir::new().unwrap();
    write_bam(&dir.path().join("in.bam"));
    let output = Command::cargo_bin("unmux")
        .unwrap()
        .current_dir(dir.path())
        .args(["in.bam", "--pool", "p", "--out", "out.cram"])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(1), "{stderr}");
    assert!(
        stderr.contains("writing aligned records to CRAM is not supported"),
        "{stderr}"
    );
    assert!(!dir.path().join("out.cram").exists());
}
