//! Integration: each record unmux writes to CRAM carries one read group, as noodles decodes it.

use std::fs;
use std::path::Path;

use assert_cmd::Command;
use noodles::sam::alignment::io::Write as _;
use noodles::{cram, fasta, sam};

/// Run unmux in `dir` with the whitespace-separated `args`, which must succeed.
fn unmux(dir: &Path, args: &str) {
    Command::cargo_bin("unmux")
        .unwrap()
        .current_dir(dir)
        .args(args.split_whitespace())
        .assert()
        .success();
}

/// The `@RG` ids of the CRAM at `path` and its records as SAM text, as noodles decodes them (MAPQ 255).
fn read_groups_and_records(path: &Path) -> (Vec<String>, String) {
    let mut reader = cram::io::Reader::new(fs::File::open(path).unwrap());
    let header = reader.read_header().unwrap();
    let ids = header
        .read_groups()
        .keys()
        .map(ToString::to_string)
        .collect();
    let mut writer = sam::io::Writer::new(Vec::new());
    let mut container = cram::io::reader::Container::default();
    while reader.read_container(&mut container).unwrap() != 0 {
        let compression_header = container.compression_header().unwrap();
        for slice in container.slices() {
            let slice = slice.unwrap();
            let (core, external) = slice.decode_blocks().unwrap();
            let repository = fasta::Repository::default();
            let records = slice
                .records(&repository, &header, &compression_header, &core, &external)
                .unwrap();
            for record in &records {
                writer.write_alignment_record(&header, &record).unwrap();
            }
        }
    }
    (ids, String::from_utf8(writer.into_inner()).unwrap())
}

/// The test file `name`, copied into `dir`.
fn test_file(dir: &Path, name: &str) {
    let source = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(name);
    fs::copy(source, dir.join(name)).unwrap();
}

#[test]
fn fastq_written_to_cram_carries_one_read_group_per_record() {
    let dir = tempfile::tempdir().unwrap();
    fs::write(
        dir.path().join("reads.fq"),
        "@r1 XY:Z:a\nACGT\n+\nIIII\n@r2\nGGCC\n+\nJJJJ\n",
    )
    .unwrap();
    unmux(dir.path(), "reads.fq --pool p --out out.cram");
    let (ids, records) = read_groups_and_records(&dir.path().join("out.cram"));
    assert_eq!(ids, ["p"]);
    assert_eq!(
        records,
        "r1\t4\t*\t0\t255\t*\t*\t0\t0\tACGT\tIIII\tXY:Z:a\tRG:Z:p\n\
         r2\t4\t*\t0\t255\t*\t*\t0\t0\tGGCC\tJJJJ\tRG:Z:p\n"
    );
}

#[test]
fn a_read_group_split_to_cram_carries_one_read_group_per_record() {
    for input in ["read-groups.sam", "read-groups.htslib-3.1.cram"] {
        let dir = tempfile::tempdir().unwrap();
        test_file(dir.path(), input);
        let args = format!("{input} --group rg=@RG --sample-from-group rg --out out/%sample.cram");
        unmux(dir.path(), &args);
        let (ids, records) = read_groups_and_records(&dir.path().join("out/rg1.cram"));
        assert_eq!(ids, ["rg1"], "{input}");
        assert_eq!(
            records,
            "r1\t4\t*\t0\t255\t*\t*\t0\t0\tACGT\tIIII\tXY:Z:a\tRG:Z:rg1\n\
             r3\t4\t*\t0\t255\t*\t*\t0\t0\tTTAA\tIIII\tRG:Z:rg1\n",
            "{input}"
        );
        let (ids, records) = read_groups_and_records(&dir.path().join("out/rg2.cram"));
        assert_eq!(ids, ["rg2"], "{input}");
        assert_eq!(
            records, "r2\t4\t*\t0\t255\t*\t*\t0\t0\tGGCC\tIIII\tXY:Z:b\tRG:Z:rg2\n",
            "{input}"
        );
    }
}

#[test]
fn cram_input_passed_through_to_cram_carries_one_read_group_per_record() {
    let dir = tempfile::tempdir().unwrap();
    test_file(dir.path(), "read-groups.htslib-3.1.cram");
    unmux(
        dir.path(),
        "read-groups.htslib-3.1.cram --pool p --out out.cram",
    );
    let (ids, records) = read_groups_and_records(&dir.path().join("out.cram"));
    assert_eq!(ids, ["p"]);
    assert_eq!(
        records,
        "r1\t4\t*\t0\t255\t*\t*\t0\t0\tACGT\tIIII\tXY:Z:a\tRG:Z:p\n\
         r2\t4\t*\t0\t255\t*\t*\t0\t0\tGGCC\tIIII\tXY:Z:b\tRG:Z:p\n\
         r3\t4\t*\t0\t255\t*\t*\t0\t0\tTTAA\tIIII\tRG:Z:p\n"
    );
    unmux(dir.path(), "out.cram --pool q --out again.cram");
    let (_, again) = read_groups_and_records(&dir.path().join("again.cram"));
    assert_eq!(again, records.replace("RG:Z:p", "RG:Z:q"));
}
