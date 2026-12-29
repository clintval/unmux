//! Integration tests for `--trim-adapters`.

use std::fs;
use std::path::Path;

use assert_cmd::Command;
use tempfile::TempDir;

/// The TruSeq adapters after the insert in R1 and R2.
const TRUSEQ_R1: &str = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAATCACGATCTCGTATGCCGTCTTCTGCTTG";
const TRUSEQ_R2: &str = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTAAAAA";

const MGI: [&str; 2] = [
    "AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA",
    "AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG",
];

const NEXTERA: [&str; 2] = ["CTGTCTCTTATACACATCT"; 2];

/// Both reads start with an 8 bp UMI. The rest is template.
const UMIS: &str = "--extract u1=0:0:8 --extract t1=0:8:end --extract u2=1:0:8 --extract t2=1:8:end \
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
    pair_of([TRUSEQ_R1, TRUSEQ_R2], r1_prefix, insert, r2_prefix)
}

/// A [`pair`] with the R1 and R2 `adapters` of another kit.
fn pair_of(
    adapters: [&str; 2],
    r1_prefix: &str,
    insert: &str,
    r2_prefix: &str,
) -> (String, String) {
    let molecule = format!("{r1_prefix}{insert}{}", revcomp(r2_prefix));
    let read = |molecule: &str, adapter: &str| format!("{molecule}{adapter}{}", "G".repeat(100));
    let mut r1 = read(&molecule, adapters[0]);
    let mut r2 = read(&revcomp(&molecule), adapters[1]);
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

/// The length of each record's bases in a SAM file.
fn lengths(dir: &Path, name: &str) -> Vec<usize> {
    let length = |bases: String| if bases == "*" { 0 } else { bases.len() };
    sequences(dir, name).into_iter().map(length).collect()
}

fn failure(dir: &Path, args: &str) -> String {
    let output = unmux(dir, args).failure().get_output().stderr.clone();
    String::from_utf8(output).unwrap()
}

fn success(dir: &Path, args: &str) -> String {
    let output = unmux(dir, args).success().get_output().stderr.clone();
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
    let r1 = &TRUSEQ_R1[..20];
    for adapter in ["kit=truseq".to_string(), format!("0={r1}")] {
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
    assert!(error.contains("needs a pair of reads"), "{error}");
    let error = failure(
        dir.path(),
        "r1.fq --trim-adapters 1=ACGTACGTACGT --out out.sam",
    );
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
    unmux(
        dir.path(),
        &format!("{args} --trim-adapters kit=truseq,minLength=15"),
    )
    .success();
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
fn a_record_with_an_empty_template_is_unassigned_unless_min_length_is_0() {
    let dimer = pair("", "", "");
    let pairs = [
        pair("", &bases(3, 40), ""),
        pair("", "C", ""),
        dimer.clone(),
        (dimer.0, bases(4, 100)),
    ];
    let dir = directory(&pairs);
    let found = |args: &str, written: &str| {
        let bins = "--pool p --unassigned un.sam --metrics-unassigned un.tsv";
        success(dir.path(), &format!("{args} {bins}"));
        success(dir.path(), &format!("{written} --out back.sam"));
        let reasons = fs::read_to_string(dir.path().join("un.tsv")).unwrap();
        let reasons: Vec<_> = reasons.lines().skip(1).map(str::to_string).collect();
        let kept = lengths(dir.path(), "back.sam");
        (kept, lengths(dir.path(), "un.sam"), reasons)
    };
    let short = "p\tshort_template\t\t0\t2\t0.500000".to_string();
    for (out, written) in [
        ("out.sam", "out.sam"),
        ("out.bam", "out.bam"),
        ("out.%ordinal.fq", "out.1.fq out.2.fq"),
    ] {
        let args = format!("r1.fq r2.fq --out {out} --trim-adapters");
        let unassigned = (vec![40, 40, 1, 1], vec![100; 4], vec![short.clone()]);
        assert_eq!(found(&args, written), unassigned, "{out}");
        let kept = (vec![40, 40, 1, 1, 0, 0, 0, 100], vec![], vec![]);
        let args = format!("{args} kit=auto,minLength=0");
        assert_eq!(found(&args, written), kept, "{out}");
    }
    let args = "r1.fq --out out.sam --trim-adapters kit=truseq";
    let unassigned = (vec![40, 1], vec![100; 2], vec![short]);
    assert_eq!(found(args, "out.sam"), unassigned);
    let args = format!("{args},minLength=0");
    assert_eq!(found(&args, "out.sam"), (vec![40, 1, 0, 0], vec![], vec![]));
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
        &format!("r1.fq r2.fq {UMIS} --qc-tag --out out.sam --trim-adapters kit=truseq"),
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
    let args = "in.sam --trim-adapters kit=truseq";
    let error = failure(dir.path(), &format!("{args} --out out.bam"));
    assert!(error.contains("keep their alignment"), "{error}");
    unmux(dir.path(), &format!("{args} --out out.fq")).success();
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

#[test]
fn kit_adapters_are_matched_to_reads_in_any_order() {
    let (u1, u2) = (bases(1, 8), bases(2, 8));
    let pairs = [50, 10, 84].map(|len| pair_of(MGI, &u1, &bases(3, len), &u2));
    let dir = directory(&pairs);
    for kit in ["auto", "mgi", "all"] {
        for (inputs, templates) in [
            ("r1.fq r2.fq", "t1 t2"),
            ("r1.fq r2.fq", "t2 t1"),
            ("r2.fq r1.fq", "t1 t2"),
            ("r2.fq r1.fq", "t2 t1"),
        ] {
            let umis = UMIS.replace("t1 t2", templates);
            let trim = format!("--trim-adapters kit={kit}");
            unmux(dir.path(), &format!("{inputs} {umis} {trim} --out out.sam")).success();
            let found = lengths(dir.path(), "out.sam");
            assert_eq!(
                found,
                [50, 50, 10, 10, 84, 84],
                "{kit}: {inputs} {templates}"
            );
        }
    }
}

#[test]
fn an_adapter_stays_with_its_template_when_read_2_comes_first() {
    let insert = bases(3, 12);
    let (r1, _) = pair_of(MGI, "", &insert, "");
    let r2 = format!("{}{}", revcomp(&insert), "CATTGCATGACCGTAAGCTT".repeat(4));
    let mut pairs: Vec<_> = (0..4)
        .map(|seed| pair_of(MGI, "", &bases(seed + 5, 40), ""))
        .collect();
    pairs.push((r1, r2));
    let dir = directory(&pairs);
    unmux(
        dir.path(),
        "r2.fq r1.fq --trim-adapters kit=mgi,0=CATTGCATGACC --out out.sam",
    )
    .success();
    let found = lengths(dir.path(), "out.sam");
    assert_eq!(found, [40, 40, 40, 40, 40, 40, 40, 40, 12, 12]);
}

#[test]
fn a_lone_template_warns_when_it_ends_in_the_other_reads_start() {
    let (u1, u2) = (bases(1, 8), bases(2, 8));
    let pairs = [50, 200, 30].map(|len| pair(&u1, &bases(3, len), &u2));
    let dir = directory(&pairs);
    let trim = "--trim-adapters kit=truseq --out out.sam";
    let one = UMIS.replace("t1 t2", "t1");
    let warning = "2 of 2 trimmed templates end with the start of another read";
    let log = success(dir.path(), &format!("r1.fq r2.fq {one} {trim}"));
    assert!(log.contains(warning), "{log}");
    let log = success(dir.path(), &format!("r1.fq r2.fq {UMIS} {trim}"));
    assert!(!log.contains("start of another read"), "{log}");
    fs::write(
        dir.path().join("i1.fq"),
        fastq((0..3).map(|i| (format!("p{i}"), &pairs[0].0))),
    )
    .unwrap();
    let log = success(dir.path(), &format!("r1.fq i1.fq {one} {trim}"));
    assert!(!log.contains("start of another read"), "{log}");
}

#[test]
fn adapters_that_would_match_by_chance_or_never_are_refused() {
    let dir = directory(&[pair("", &bases(3, 40), "")]);
    let (short, codes, share) = (
        "an adapter needs at least 12 bases",
        "the first 16 bases of an adapter can only be A, C, G, or T",
        "at most a quarter of an adapter can be N or another IUPAC code",
    );
    let sixteen = "AGATCGGAAGAGCACA";
    for (adapter, message) in [
        (
            "0=AGATCGGAAGA".to_string(),
            format!("0=AGATCGGAAGA: {short}"),
        ),
        ("0=NNNNAGATCGGAAGAGC".to_string(), codes.to_string()),
        ("0=AGATCGGNNNNNNNNNNNNN".to_string(), codes.to_string()),
        ("0=CATTRCATGACCGTAAGC".to_string(), codes.to_string()),
        (format!("0={sixteen}NNNNNN"), share.to_string()),
    ] {
        for inputs in ["r1.fq", "r1.fq r2.fq"] {
            let args = format!("{inputs} --trim-adapters {adapter} --out out.sam");
            let error = failure(dir.path(), &args);
            assert!(error.contains(&message), "{adapter}: {error}");
            assert!(error.contains("--trim-adapters "), "{adapter}: {error}");
        }
    }
    for adapter in ["AGATCGGAAGAG", "AGATCGGAAGAGCACANNNNN"] {
        let args = format!("r1.fq --trim-adapters 0={adapter} --out out.sam");
        unmux(dir.path(), &args).success();
        assert_eq!(lengths(dir.path(), "out.sam"), [40], "{adapter}");
    }
}

/// Pairs whose read 1 is only a 28 bp barcode and UMI, with a cDNA of each length in read 2.
fn barcoded(lengths: &[usize]) -> Vec<(String, String)> {
    let barcoded = |(seed, &len)| {
        let (mut r1, r2) = pair(&bases(seed, 28), &bases(seed + 1000, len), "");
        r1.truncate(28);
        (r1, r2)
    };
    (1..).zip(lengths).map(barcoded).collect()
}

#[test]
fn a_read_too_short_to_line_up_leaves_its_mate_trimmed() {
    let dir = directory(&barcoded(&[1, 20, 40, 66, 200]));
    let templates = "--extract bc=0:0:28 --extract rest=0:28:end --extract cdna=1:0:end \
                     --template rest cdna --tag CB=bc";
    for kit in ["truseq", "auto", "all"] {
        let trim = format!("--trim-adapters kit={kit},minLength=0 --out out.sam");
        unmux(dir.path(), &format!("r1.fq r2.fq {trim}")).success();
        let found = lengths(dir.path(), "out.sam");
        assert_eq!(found, [28, 29, 28, 48, 28, 68, 28, 94, 28, 100], "{kit}");
        unmux(dir.path(), &format!("r1.fq r2.fq {templates} {trim}")).success();
        let found = lengths(dir.path(), "out.sam");
        assert_eq!(found, [0, 1, 0, 20, 0, 40, 0, 66, 0, 100], "{kit}");
    }
}

#[test]
fn the_kit_is_found_in_pairs_too_short_to_line_up() {
    let pairs = [barcoded(&[40; 120]), vec![pair("", &bases(3, 200), ""); 30]].concat();
    let dir = directory(&pairs);
    let trim = "--trim-adapters kit=auto --out out.sam";
    let log = success(dir.path(), &format!("r1.fq r2.fq {trim}"));
    assert!(
        log.contains("kit=auto: found truseq adapters in the first 150 records"),
        "{log}"
    );
}

#[test]
fn a_lone_template_warning_gives_settings_that_work() {
    let dir = directory(&barcoded(&[40, 50]));
    let args = "r1.fq r2.fq --extract cdna=1:0:end --template cdna --trim-adapters kit=truseq";
    let log = success(dir.path(), &format!("{args} --out out.sam"));
    let advice = "add a --template for the bases after it, and set minLength=0 if there are none";
    assert!(log.contains(advice), "{log}");
    let followed = args.replace("--template", "--extract rest=0:28:end --template rest");
    let log = success(dir.path(), &format!("{followed},minLength=0 --out out.sam"));
    assert!(!log.contains("start of another read"), "{log}");
    assert_eq!(lengths(dir.path(), "out.sam"), [0, 40, 0, 50]);
}

#[test]
fn kit_adapters_are_matched_in_any_order_when_every_insert_is_short() {
    for adapters in [[TRUSEQ_R1, TRUSEQ_R2], MGI, NEXTERA] {
        let pairs: Vec<_> = (1..=120)
            .map(|seed| pair_of(adapters, "", &bases(seed, 20), ""))
            .collect();
        let dir = directory(&pairs);
        for inputs in ["r1.fq r2.fq", "r2.fq r1.fq"] {
            for kit in ["auto", "all", "truseq+mgi+nextera"] {
                let trim = format!("--trim-adapters kit={kit} --out out.sam");
                unmux(dir.path(), &format!("{inputs} {trim}")).success();
                let found = lengths(dir.path(), "out.sam");
                assert_eq!(found, vec![20; 240], "{kit}: {inputs}");
            }
        }
    }
}

#[test]
fn a_template_on_a_file_that_was_not_given_is_refused() {
    let dir = directory(&[pair("", &bases(3, 40), "")]);
    let args = "r1.fq --group g={ACGTACGT} --group g::loc=1:0:8,minFindsPerGroup=0 \
                --extract t=@g+0:end --template t --trim-adapters kit=truseq --out out.sam";
    let error = failure(dir.path(), args);
    let message = "--template t comes from input file 1, which has no read";
    assert!(error.contains(message), "{error}");
}

#[test]
fn a_kit_that_is_not_set_is_reported() {
    let truseq = |seed| pair("", &bases(seed, 40), "");
    let dir = directory(&(1..=20).map(truseq).collect::<Vec<_>>());
    let trim = |adapter: &str| {
        let args = format!("r1.fq r2.fq --trim-adapters {adapter} --out out.sam");
        success(dir.path(), &args)
    };
    for (adapter, advice) in [
        ("kit=nextera", "kit=nextera+truseq"),
        ("kit=mgi+nextera", "kit=mgi+nextera+truseq"),
        ("0=CATTGCATGACCG,1=GGTACCTTAGACG", "kit=truseq"),
    ] {
        let warning = format!(
            "the first 20 records have adapters from other kits: truseq (20 records); they are \
             cut only where a pair lines up, so to cut them all, set {advice}"
        );
        let log = trim(adapter);
        assert!(log.contains(&warning), "{adapter}: {log}");
        assert_eq!(lengths(dir.path(), "out.sam"), [40; 40], "{adapter}");
    }
    for adapter in [
        "kit=truseq",
        "kit=TruSeq",
        "kit=all",
        "kit=auto",
        "0=AGATCGGAAGAGC",
    ] {
        let log = trim(adapter);
        assert!(!log.contains("from other kits"), "{adapter}: {log}");
    }
    let few = directory(&(1..=9).map(truseq).collect::<Vec<_>>());
    let args = "r1.fq r2.fq --trim-adapters kit=nextera --out out.sam";
    assert!(!success(few.path(), args).contains("from other kits"));
}

#[test]
fn an_empty_input_is_trimmed_to_an_empty_output() {
    let dir = tempfile::tempdir().unwrap();
    fs::write(dir.path().join("empty.fq"), "").unwrap();
    fs::write(dir.path().join("empty.sam"), "@HD\tVN:1.6\n").unwrap();
    for input in ["empty.fq", "empty.sam", "empty.fq empty.fq"] {
        for templates in ["", UMIS] {
            for kit in ["", "kit=truseq"] {
                let args = format!("{input} {templates} --trim-adapters {kit} --out out.sam");
                success(dir.path(), &args);
                assert!(records(dir.path(), "out.sam").is_empty(), "{args}");
            }
        }
    }
}

#[test]
fn kit_auto_warns_about_kits_it_leaves_out() {
    let mut pairs = vec![pair("", &bases(3, 40), ""); 1_200];
    pairs.extend(vec![pair_of(NEXTERA, "", &bases(4, 40), ""); 11]);
    let dir = directory(&pairs);
    let auto = "r1.fq r2.fq --trim-adapters kit=auto --out out.sam";
    let log = success(dir.path(), auto);
    let warning = "kit=auto: found truseq adapters in the first 1,211 records";
    assert!(log.contains(warning), "{log}");
    let warning = "left out nextera (11 records), under 1% of the adapters found; to look for \
                   every kit found, set kit=truseq+nextera";
    assert!(log.contains(warning), "{log}");
    assert!(!log.contains("chelae_lib"), "{log}");

    let dir = directory(&pairs[..200]);
    let log = success(dir.path(), auto);
    assert!(!log.contains("left out"), "{log}");
}

#[test]
fn kit_auto_warns_when_it_finds_no_known_adapter() {
    let adapters = ["CATTGCATGACCGTAAGCTTCCA", "GGTACCTTAGACGATTCAGCTTG"];
    let dir = directory(&[pair_of(adapters, "", &bases(3, 40), "")]);
    let args = "r1.fq r2.fq --out out.sam --trim-adapters kit=auto";
    let warning = "WARN  unmux::trim] --trim-adapters kit=auto: found no known adapters";
    let log = success(dir.path(), args);
    assert!(log.contains(warning), "{log}");
    let given = format!("{args},0={},1={}", adapters[0], adapters[1]);
    let log = success(dir.path(), &given);
    assert!(!log.contains("WARN"), "{log}");
    assert_eq!(lengths(dir.path(), "out.sam"), [40, 40]);
}

#[test]
fn a_template_without_its_anchor_leaves_its_mate_trimmed() {
    let (from, to) = ("GATTACAGATTACA", "CCGGGATGGATTGC");
    let molecules = [
        format!("{from}{}{to}{}", bases(3, 20), bases(4, 12)),
        format!("{from}{}", bases(5, 46)),
    ];
    let dir = directory(&molecules.each_ref().map(|molecule| pair("", molecule, "")));
    unmux(
        dir.path(),
        &format!(
            "r1.fq r2.fq --group a={{{from}}} --group a::loc=0:0:14 --group b={{{to}}} \
             --group b::loc=0:14:60 --group b::minFindsPerGroup=0 --extract t1=@a..@b \
             --extract t2=1:0:end --template t1 t2 --trim-adapters kit=truseq,minLength=0 \
             --out out.sam"
        ),
    )
    .success();
    assert_eq!(lengths(dir.path(), "out.sam"), [20, 46, 0, 60]);
}

#[test]
fn min_length_applies_to_whole_and_untrimmed_reads() {
    let dir = tempfile::tempdir().unwrap();
    let (short, long) = (bases(3, 10), bases(4, 30));
    fs::write(
        dir.path().join("r1.fq"),
        fastq([("a".into(), &long), ("b".into(), &long)]),
    )
    .unwrap();
    fs::write(
        dir.path().join("r2.fq"),
        fastq([("a".into(), &long), ("b".into(), &short)]),
    )
    .unwrap();
    let args = "r1.fq r2.fq --trim-adapters kit=truseq,minLength=15 --pool p --qc-tag \
                --out out.sam --unassigned un.sam --metrics-unassigned un.tsv";
    unmux(dir.path(), args).success();
    assert_eq!(lengths(dir.path(), "out.sam"), [30, 30]);
    assert_eq!(lengths(dir.path(), "un.sam"), [30, 10]);
    let slug = r#""reason":"short_template","stream":"1","length":15,"found":10"#;
    let unassigned = fs::read_to_string(dir.path().join("un.sam")).unwrap();
    assert!(unassigned.contains(slug), "{unassigned}");
    let reasons = fs::read_to_string(dir.path().join("un.tsv")).unwrap();
    assert!(
        reasons.contains("\np\tshort_template\t\t1\t1\t"),
        "{reasons}"
    );
}

#[test]
fn every_input_layout_is_trimmed_alike() {
    let (u1, u2) = (bases(1, 8), bases(2, 8));
    let pairs = [50, 12, 84, 200].map(|len| pair_of(MGI, &u1, &bases(3, len), &u2));
    let dir = directory(&pairs);
    let both = pairs.iter().enumerate().flat_map(|(i, (r1, r2))| {
        let name = format!("p{i}");
        [(name.clone(), r1), (name, r2)]
    });
    fs::write(dir.path().join("both.fq"), fastq(both)).unwrap();
    unmux(dir.path(), "r1.fq r2.fq --out both.bam").success();
    let trim = "--trim-adapters kit=mgi --out out.sam";
    for inputs in ["r1.fq r2.fq", "both.fq", "both.bam"] {
        unmux(dir.path(), &format!("{inputs} {UMIS} {trim}")).success();
        let found = lengths(dir.path(), "out.sam");
        assert_eq!(found, [50, 50, 12, 12, 84, 84, 92, 92], "{inputs}");
    }
}

/// 200 pairs that read into the adapter, as `r1.fq`, `r2.fq`, and `pairs.fq` with both reads.
fn read_through_directory() -> TempDir {
    let insert = |seed| bases(seed, 40 + seed as usize % 80);
    let pairs: Vec<_> = (1..=200).map(|seed| pair("", &insert(seed), "")).collect();
    let dir = directory(&pairs);
    let reads = pairs
        .iter()
        .enumerate()
        .flat_map(|(i, (r1, r2))| [(format!("p{i}"), r1), (format!("p{i}"), r2)]);
    fs::write(dir.path().join("pairs.fq"), fastq(reads)).unwrap();
    dir
}

#[test]
fn trimming_without_settings_finds_the_kit() {
    let dir = read_through_directory();
    success(
        dir.path(),
        "r1.fq r2.fq --trim-adapters kit=auto --pool lib --out kit.sam",
    );
    let expected = records(dir.path(), "kit.sam");
    assert!(lengths(dir.path(), "kit.sam").iter().any(|&len| len < 100));
    for args in [
        "--trim-adapters r1.fq r2.fq --out out.sam",
        "r1.fq --trim-adapters r2.fq --out out.sam",
        "r1.fq r2.fq --trim-adapters --out out.sam",
        "r1.fq r2.fq --trim-adapters --out=out.sam",
        "r1.fq r2.fq --out out.sam --trim-adapters",
        "--trim-adapters pairs.fq --out out.sam",
    ] {
        success(dir.path(), &format!("--pool lib {args}"));
        assert_eq!(records(dir.path(), "out.sam"), expected, "{args}");
    }
    success(
        dir.path(),
        "--trim-adapters --trim-adapters minLength=60 r1.fq r2.fq --out out.sam",
    );
    let shortest = lengths(dir.path(), "out.sam").into_iter().min();
    assert_eq!(shortest, Some(60));

    for args in [
        "--trim-adapters r1.fq --out out.sam",
        "r1.fq --trim-adapters --out=out.sam",
    ] {
        let error = failure(dir.path(), args);
        assert!(error.contains("needs a pair of reads"), "{error}");
    }
}

#[test]
fn pairs_are_trimmed_from_standard_input_to_standard_output() {
    let dir = read_through_directory();
    let pairs = fs::read(dir.path().join("pairs.fq")).unwrap();
    let stream = |args: &str| {
        let mut command = Command::cargo_bin("unmux").unwrap();
        command.args(args.split_whitespace()).write_stdin(&*pairs);
        let output = command.assert().success().get_output().stdout.clone();
        String::from_utf8(output).unwrap()
    };
    let trimmed = stream("--trim-adapters");
    let bases: Vec<&str> = trimmed.lines().skip(1).step_by(4).collect();
    success(
        dir.path(),
        "r1.fq r2.fq --trim-adapters kit=auto --out kit.sam",
    );
    assert_eq!(bases, sequences(dir.path(), "kit.sam"));
    assert_eq!(stream("--trim-adapters -"), trimmed);
}
