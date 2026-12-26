//! Integration tests for `--trim-adapters`.

use std::fs;
use std::path::Path;

use assert_cmd::Command;
use tempfile::TempDir;

/// The TruSeq adapters after the insert in R1 and R2.
const TRUSEQ_R1: &str = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAATCACGATCTCGTATGCCGTCTTCTGCTTG";
const TRUSEQ_R2: &str = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTAAAAA";

/// Both reads start with an 8 bp UMI. The rest is template.
const UMIS: &str =
    "--extract u1=0:0:8 --extract t1=0:8:end --extract u2=1:0:8 --extract t2=1:8:end \
                    --template t1 t2 --tag RX=u1+u2 --tag RX::qual=none";

fn revcomp(bases: &str) -> String {
    let complement = |base| match base {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        _ => 'A',
    };
    bases.chars().rev().map(complement).collect()
}

/// `len` pseudorandom bases.
fn bases(seed: u64, len: usize) -> String {
    let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
    (0..len)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            char::from(b"ACGT"[(state >> 33) as usize % 4])
        })
        .collect()
}

/// 100 bp reads of `insert`, with a prefix on each read.
fn pair(r1_prefix: &str, insert: &str, r2_prefix: &str) -> (String, String) {
    let molecule = format!("{r1_prefix}{insert}{}", revcomp(r2_prefix));
    let read = |molecule: &str, adapter: &str| format!("{molecule}{adapter}{}", "G".repeat(100));
    let mut r1 = read(&molecule, TRUSEQ_R1);
    let mut r2 = read(&revcomp(&molecule), TRUSEQ_R2);
    r1.truncate(100);
    r2.truncate(100);
    (r1, r2)
}

fn fastq<'a>(reads: impl IntoIterator<Item = (String, &'a String)>) -> String {
    reads
        .into_iter()
        .map(|(name, bases)| format!("@{name}\n{bases}\n+\n{}\n", "I".repeat(bases.len())))
        .collect()
}

/// Write `pairs` to `r1.fq` and `r2.fq`, with names `p0`, `p1`, and so on.
fn directory(pairs: &[(String, String)]) -> TempDir {
    let dir = tempfile::tempdir().unwrap();
    let name = |index: usize| format!("p{index}");
    let r1 = pairs.iter().enumerate().map(|(i, (r1, _))| (name(i), r1));
    let r2 = pairs.iter().enumerate().map(|(i, (_, r2))| (name(i), r2));
    fs::write(dir.path().join("r1.fq"), fastq(r1)).unwrap();
    fs::write(dir.path().join("r2.fq"), fastq(r2)).unwrap();
    dir
}

fn unmux(dir: &Path, args: &str) -> assert_cmd::assert::Assert {
    Command::cargo_bin("unmux")
        .unwrap()
        .current_dir(dir)
        .args(args.split_whitespace())
        .assert()
}

/// The fields of each record in a SAM file.
fn records(dir: &Path, name: &str) -> Vec<Vec<String>> {
    fs::read_to_string(dir.join(name))
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect()
}

/// The bases of each record in a SAM file.
fn sequences(dir: &Path, name: &str) -> Vec<String> {
    let bases = |fields: Vec<String>| fields[9].clone();
    records(dir, name).into_iter().map(bases).collect()
}

fn failure(dir: &Path, args: &str) -> String {
    let output = unmux(dir, args).failure().get_output().stderr.clone();
    String::from_utf8(output).unwrap()
}

#[test]
fn a_template_ends_before_its_mates_umi_and_the_adapter() {
    let (u1, u2) = (bases(1, 8), bases(2, 8));
    let (short, tiny, long) = (bases(3, 50), bases(4, 20), bases(5, 160));
    let pairs = [&short, &tiny, &long].map(|insert| pair(&u1, insert, &u2));
    let dir = directory(&pairs);
    for kit in ["auto", "truseq", "nextera+truseq", "all"] {
        unmux(
            dir.path(),
            &format!("r1.fq r2.fq {UMIS} --trim-adapters kit={kit} --out out.sam"),
        )
        .success();
        let expected = [
            short.clone(),
            revcomp(&short),
            tiny.clone(),
            revcomp(&tiny),
            long[..92].to_string(),
            revcomp(&long)[..92].to_string(),
        ];
        assert_eq!(sequences(dir.path(), "out.sam"), expected, "kit={kit}");
        for fields in records(dir.path(), "out.sam") {
            assert_eq!(fields[10].len(), fields[9].len());
            assert!(fields.contains(&format!("RX:Z:{u1}-{u2}")), "{fields:?}");
        }
    }
}

#[test]
fn umis_confirm_a_low_quality_read_through_with_two_adapter_bases() {
    let (r1, r2) = pair(&bases(1, 8), &bases(3, 82), &bases(2, 8));
    let misread = |read: &str| {
        let mut read: Vec<char> = read.chars().collect();
        for at in [13, 22, 28, 31, 40, 49, 55, 58] {
            read[at] = if read[at] == 'A' { 'C' } else { 'A' };
        }
        read.into_iter().collect::<String>()
    };
    let dir = directory(&[(misread(&r1), misread(&r2))]);
    unmux(
        dir.path(),
        &format!("r1.fq r2.fq {UMIS} --trim-adapters kit=truseq --out out.sam"),
    )
    .success();
    let lengths: Vec<_> = sequences(dir.path(), "out.sam")
        .iter()
        .map(String::len)
        .collect();
    assert_eq!(lengths, [82, 82]);
}

#[test]
fn a_template_is_whole_without_the_flag() {
    let dir = directory(&[pair(&bases(1, 8), &bases(3, 50), &bases(2, 8))]);
    unmux(dir.path(), &format!("r1.fq r2.fq {UMIS} --out out.sam")).success();
    let lengths: Vec<usize> = sequences(dir.path(), "out.sam")
        .iter()
        .map(String::len)
        .collect();
    assert_eq!(lengths, [92, 92]);
}

#[test]
fn a_umi_length_may_vary_by_read() {
    let insert = bases(9, 45);
    let prefix = |seed: u64, stagger: usize| format!("{}TGACT", bases(seed, 8 + stagger));
    let staggers = [(0, 3), (1, 0), (2, 2), (3, 1)];
    let pairs: Vec<_> = staggers
        .iter()
        .map(|&(a, b)| pair(&prefix(21, a), &insert, &prefix(22, b)))
        .collect();
    let dir = directory(&pairs);
    unmux(
        dir.path(),
        "r1.fq r2.fq --group a={A=TGACT} --group a::loc=0:8:16 --group b={B=TGACT} \
         --group b::loc=1:8:16 --extract t1=@a+0:end --extract t2=@b+0:end --template t1 t2 \
         --trim-adapters kit=auto --out out.sam",
    )
    .success();
    let expected: Vec<String> = staggers
        .iter()
        .flat_map(|_| [insert.clone(), revcomp(&insert)])
        .collect();
    assert_eq!(sequences(dir.path(), "out.sam"), expected);
}

#[test]
fn whole_reads_are_trimmed_without_a_template() {
    let insert = bases(6, 70);
    let dir = directory(&[pair("", &insert, "")]);
    unmux(
        dir.path(),
        "r1.fq r2.fq --trim-adapters kit=auto --out out.sam",
    )
    .success();
    assert_eq!(
        sequences(dir.path(), "out.sam"),
        [insert.clone(), revcomp(&insert)]
    );
}

#[test]
fn a_lone_read_is_trimmed_by_sequence() {
    let insert = bases(7, 60);
    let dir = directory(&[pair("", &insert, "")]);
    fs::write(dir.path().join("a.fa"), format!(">a\n{TRUSEQ_R1}\n")).unwrap();
    let r1 = &TRUSEQ_R1[..20];
    for adapter in [
        "kit=truseq".to_string(),
        format!("0={r1}"),
        "fasta=a.fa".to_string(),
    ] {
        unmux(
            dir.path(),
            &format!("r1.fq --trim-adapters {adapter} --out out.sam"),
        )
        .success();
        assert_eq!(
            sequences(dir.path(), "out.sam"),
            std::slice::from_ref(&insert),
            "{adapter}"
        );
    }
    let error = failure(dir.path(), "r1.fq --trim-adapters kit=auto --out out.sam");
    assert!(error.contains("needs two templates"), "{error}");
    let error = failure(dir.path(), "r1.fq --trim-adapters 1=ACGTACGT --out out.sam");
    assert!(error.contains("only read 0"), "{error}");
}

#[test]
fn adapters_are_matched_to_templates_by_name() {
    let (first, second) = ("CATTGCATGACCGTAAGCTT", "GGTACCTTAGACGATTCAGC");
    let insert = bases(9, 22);
    let r1 = format!("{insert}{first}{}", bases(10, 50));
    let r2 = format!("{}{second}{}", revcomp(&insert), bases(11, 50));
    let dir = directory(&[(r1.clone(), r2.clone())]);
    for (templates, adapters, expected) in [
        ("a b", format!("a={first},b={second}"), [22, 22]),
        ("b a", format!("a={first},b={second}"), [22, 22]),
        ("b a", format!("a={first}"), [92, 22]),
    ] {
        unmux(
            dir.path(),
            &format!(
                "r1.fq r2.fq --extract a=0:0:end --extract b=1:0:end --template {templates} \
                 --trim-adapters {adapters} --out out.sam"
            ),
        )
        .success();
        let lengths: Vec<_> = sequences(dir.path(), "out.sam")
            .iter()
            .map(String::len)
            .collect();
        assert_eq!(lengths, expected, "{templates}: {adapters}");
    }
}

#[test]
fn a_record_left_too_short_is_unassigned_untrimmed() {
    let (u1, u2) = (bases(1, 8), bases(2, 8));
    let pairs = [14, 15, 0].map(|len| pair(&u1, &bases(8, len), &u2));
    let dir = directory(&pairs);
    let args = format!(
        "r1.fq r2.fq {UMIS} --pool p --qc-tag --unassigned un.sam --out out.sam \
         --metrics-unassigned un.tsv --metrics-summary sum.tsv --metrics-per-sample ps.tsv"
    );
    unmux(dir.path(), &format!("{args} --trim-adapters kit=truseq")).success();
    let kept: Vec<_> = records(dir.path(), "out.sam")
        .into_iter()
        .map(|fields| (fields[0].clone(), fields[9].len()))
        .collect();
    assert_eq!(kept, [("p1".to_string(), 15), ("p1".to_string(), 15)]);
    let whole = [&pairs[0].0, &pairs[0].1, &pairs[2].0, &pairs[2].1];
    assert_eq!(sequences(dir.path(), "un.sam"), whole.map(String::clone));
    let slug = r#"ZS:Z:{"v":1,"outcome":"unassigned","reason":"short_template","stream":"t1","length":15,"found":14,"trim":{"by":"overlap","adapter":["0:30","1:30"],"cut":["0:22","1:22"]},"groups":[]}"#;
    assert!(records(dir.path(), "un.sam")[0].contains(&slug.to_string()));
    assert_eq!(
        fs::read_to_string(dir.path().join("un.tsv")).unwrap(),
        "pool\treason\tgroup\tstream\treads\tfrac_of_pool\np\tshort_template\t\tt1\t2\t0.666667\n"
    );
    let summary = fs::read_to_string(dir.path().join("sum.tsv")).unwrap();
    assert!(summary.lines().next().unwrap().ends_with(
        "\treads_trimmed\treads_trimmed_by_overlap\treads_trimmed_by_sequence\tbases_trimmed"
    ));
    assert!(summary.trim_end().ends_with("\t1\t1\t0\t154"), "{summary}");

    unmux(
        dir.path(),
        &format!("{args} --trim-adapters kit=truseq,minLength=0"),
    )
    .success();
    let lengths: Vec<usize> = records(dir.path(), "out.sam")
        .iter()
        .map(|fields| if fields[9] == "*" { 0 } else { fields[9].len() })
        .collect();
    assert_eq!(lengths, [14, 14, 15, 15, 0, 0]);
}

#[test]
fn trimmed_bases_are_counted_by_sample() {
    let pairs = [
        pair("AAAACCCC", &bases(3, 50), "ACGTTGCA"),
        pair("GGGGTTTT", &bases(4, 200), "ACGTTGCA"),
    ];
    let dir = directory(&pairs);
    unmux(
        dir.path(),
        &format!(
            "r1.fq r2.fq {UMIS} --group bc={{a=AAAACCCC,b=GGGGTTTT}} --group bc::loc=0:0:8 \
             --sample-from-group bc --out %sample.sam --metrics-per-sample ps.tsv \
             --trim-adapters kit=auto"
        ),
    )
    .success();
    let rows = fs::read_to_string(dir.path().join("ps.tsv")).unwrap();
    let trimmed: Vec<_> = rows
        .lines()
        .map(|row| row.split('\t').skip(6).collect::<Vec<_>>())
        .collect();
    assert_eq!(
        trimmed,
        [
            [
                "reads_trimmed",
                "reads_trimmed_by_overlap",
                "reads_trimmed_by_sequence",
                "bases_trimmed"
            ],
            ["1", "1", "0", "84"],
            ["0", "0", "0", "0"]
        ]
    );
}

#[test]
fn qc_positions_point_into_the_raw_reads() {
    let (u1, u2) = (bases(1, 8), bases(2, 8));
    let pairs = [50, 4, 80, 200].map(|len| pair(&u1, &bases(3, len), &u2));
    let dir = directory(&pairs);
    unmux(
        dir.path(),
        &format!(
            "r1.fq r2.fq {UMIS} --qc-tag --out out.sam --trim-adapters kit=truseq,minLength=0"
        ),
    )
    .success();
    let trims: Vec<_> = records(dir.path(), "out.sam")
        .iter()
        .step_by(2)
        .map(|fields| {
            let slug = fields.iter().find(|field| field.starts_with("ZS:Z:"));
            let trim = slug.unwrap().split_once("\"trim\":");
            trim.map(|(_, trim)| trim.split_once(",\"groups\"").unwrap().0.to_string())
        })
        .collect();
    let trim = |by, adapter, cut| {
        Some(format!(
            r#"{{"by":"{by}","adapter":["0:{adapter}","1:{adapter}"],"cut":["0:{cut}","1:{cut}"]}}"#
        ))
    };
    assert_eq!(
        trims,
        [
            trim("overlap", 66, 58),
            trim("sequence", 20, 12),
            trim("overlap", 96, 88),
            None
        ]
    );
    for (read, adapter) in [(&pairs[0].0, TRUSEQ_R1), (&pairs[0].1, TRUSEQ_R2)] {
        assert_eq!(read[66..], adapter[..34]);
    }
}

#[test]
fn per_base_tags_are_cut_with_the_read() {
    let insert = bases(3, 40);
    let (r1, r2) = pair("", &insert, "");
    let entries: Vec<String> = (0..100).map(|entry| entry.to_string()).collect();
    let record = |flag, bases: &str| {
        format!(
            "p\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{bases}\t{}\tip:B:C,{}\tXX:Z:kept\n",
            "I".repeat(100),
            entries.join(",")
        )
    };
    let dir = tempfile::tempdir().unwrap();
    let header = "@HD\tVN:1.6\tSO:unsorted\n";
    fs::write(
        dir.path().join("in.sam"),
        format!("{header}{}{}", record(77, &r1), record(141, &r2)),
    )
    .unwrap();
    for (template, start) in [
        ("", 0),
        ("--extract a=0:5:end --extract b=1:0:end --template a b", 5),
    ] {
        unmux(
            dir.path(),
            &format!("in.sam {template} --trim-adapters kit=auto --out out.sam"),
        )
        .success();
        let first = &records(dir.path(), "out.sam")[0];
        assert_eq!(first[9], insert[start..]);
        let tag = format!("ip:B:C,{}", entries[start..40].join(","));
        assert!(first.contains(&tag), "{first:?}");
        assert!(first.contains(&"XX:Z:kept".to_string()), "{first:?}");
    }
}

#[test]
fn records_that_keep_an_alignment_are_refused() {
    let dir = tempfile::tempdir().unwrap();
    let sam = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n\
               r\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n";
    fs::write(dir.path().join("in.sam"), sam).unwrap();
    let args = "in.sam --trim-adapters kit=truseq,minLength=0";
    let error = failure(dir.path(), &format!("{args} --out out.bam"));
    assert!(error.contains("keep their alignment"), "{error}");
    unmux(dir.path(), &format!("{args} --out out.fq")).success();
}

#[test]
fn an_output_over_the_adapter_fasta_is_refused() {
    let dir = directory(&[pair("", &bases(3, 40), "")]);
    fs::write(dir.path().join("a.fa"), format!(">a\n{TRUSEQ_R1}\n")).unwrap();
    let args = "r1.fq r2.fq --trim-adapters fasta=a.fa --out a.fa";
    let error = failure(dir.path(), args);
    assert!(error.contains("adapter FASTA"), "{error}");
    let fasta = fs::read_to_string(dir.path().join("a.fa")).unwrap();
    assert_eq!(fasta, format!(">a\n{TRUSEQ_R1}\n"));
}

#[test]
fn records_past_those_learned_from_keep_their_order_for_any_thread_count() {
    let pairs: Vec<_> = (0..66_000)
        .map(|index| {
            let insert = bases(index % 97 + 1, 20 + (index % 90) as usize);
            pair("ACGTTGCA", &insert, "TTGCACGT")
        })
        .collect();
    let dir = directory(&pairs);
    let outputs = [1, 4].map(|threads| {
        let args = format!(
            "r1.fq r2.fq {UMIS} --trim-adapters kit=auto --threads {threads} --out out.sam"
        );
        unmux(dir.path(), &args).success();
        records(dir.path(), "out.sam")
    });
    assert!(outputs[0] == outputs[1]);
    assert_eq!(outputs[0].len(), 2 * pairs.len());
    for (index, fields) in outputs[0].iter().enumerate() {
        assert_eq!(fields[0], format!("p{}", index / 2));
        assert_eq!(fields[9].len(), (20 + index / 2 % 90).min(92));
    }
}
