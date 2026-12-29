//! The limits and defaults that `unmux --help` gives, checked against what unmux does.

use std::collections::BTreeSet;
use std::fs;
use std::path::Path;

use assert_cmd::Command;
use tempfile::TempDir;
use unmux::chelae::adapter_db::{NEXTERA, TRUSEQ};

/// A 100 bp insert.
const INSERT: &str = "GATTCAGGCATTACGGTCCATGATTGCAACGTACCGGTTTAGCATCAGGACTTGCATACGGTTACCATTGCGAATCTGGACACTTGTCAGCCATAGTGCA";

/// The help as one line, so that a value is found wherever its line wraps.
fn help() -> String {
    let output = unmux(Path::new("."), "--help").success();
    let help = String::from_utf8(output.get_output().stdout.clone()).unwrap();
    help.split_whitespace().collect::<Vec<_>>().join(" ")
}

/// The text of the help between `before` and `after`.
fn value(before: &str, after: &str) -> String {
    let help = help();
    let mut found = help.split(before).skip(1);
    let value = found.next().and_then(|rest| rest.split_once(after));
    let (value, _) = value.unwrap_or_else(|| panic!("no `{before}...{after}` in the help"));
    assert!(
        found.next().is_none(),
        "more than one `{before}` in the help"
    );
    value.to_string()
}

fn number(before: &str, after: &str) -> usize {
    value(before, after).parse().unwrap()
}

fn unmux(dir: &Path, args: &str) -> assert_cmd::assert::Assert {
    Command::cargo_bin("unmux")
        .unwrap()
        .env("NO_COLOR", "1")
        .current_dir(dir)
        .args(args.split_whitespace())
        .assert()
}

fn log(dir: &Path, args: &str) -> String {
    String::from_utf8(unmux(dir, args).success().get_output().stderr.clone()).unwrap()
}

/// A directory with each of `files` as a FASTQ of `reads`.
fn directory(files: &[(&str, Vec<String>)]) -> TempDir {
    let dir = tempfile::tempdir().unwrap();
    for (name, reads) in files {
        let record = |(index, bases): (usize, &String)| {
            format!("@q{index}\n{bases}\n+\n{}\n", "I".repeat(bases.len()))
        };
        let text: String = reads.iter().enumerate().map(record).collect();
        fs::write(dir.path().join(name), text).unwrap();
    }
    dir
}

/// The fields of each record in `out.sam`.
fn records(dir: &Path) -> Vec<Vec<String>> {
    let text = fs::read_to_string(dir.join("out.sam")).unwrap();
    let records = text.lines().filter(|line| !line.starts_with('@'));
    records
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect()
}

/// The length of the last `count` reads in `out.sam`.
fn last_lengths(dir: &Path, count: usize) -> Vec<usize> {
    let records = records(dir);
    let last = &records[records.len() - count..];
    last.iter().map(|fields| fields[9].len()).collect()
}

fn text(bases: &[u8]) -> String {
    String::from_utf8(bases.to_vec()).unwrap()
}

/// 100 bp reads of the first `len` bases of the insert, then the adapters.
fn pair(adapters: [&[u8]; 2], len: usize) -> [String; 2] {
    let insert = &INSERT[..len];
    let reverse = insert.bytes().rev().map(|base| match base {
        b'A' => 'T',
        b'C' => 'G',
        b'G' => 'C',
        _ => 'A',
    });
    let inserts = [insert.to_string(), reverse.collect()];
    let mut reads = inserts.into_iter().zip(adapters);
    [(); 2].map(|()| {
        let (insert, adapter) = reads.next().unwrap();
        let read = format!("{insert}{}{}", text(adapter), "G".repeat(100));
        read[..100].to_string()
    })
}

fn paired_directory(pairs: Vec<[String; 2]>) -> TempDir {
    let (r1, r2) = pairs.into_iter().map(|[r1, r2]| (r1, r2)).unzip();
    directory(&[("r1.fq", r1), ("r2.fq", r2)])
}

const TRUSEQ_PAIR: [&[u8]; 2] = [
    TRUSEQ.seq_r1,
    match TRUSEQ.seq_r2 {
        Some(seq) => seq,
        None => &[],
    },
];

const NEXTERA_PAIR: [&[u8]; 2] = [NEXTERA.seq_r1; 2];

#[test]
fn the_fewest_adapter_bases_to_find() {
    let row = value("adapter it needs: ", " technical sequences:");
    let words: Vec<_> = row.split_whitespace().collect();
    let [in_pairs, "base", "or", "more", alone, "bases", "or", "more"] = words[..] else {
        panic!("{row}");
    };
    let (in_pairs, alone): (usize, usize) = (in_pairs.parse().unwrap(), alone.parse().unwrap());

    let read = |bases: usize| format!("{}{}", &INSERT[..60], text(&TRUSEQ.seq_r1[..bases]));
    let dir = directory(&[("r1.fq", vec![read(alone - 1), read(alone)])]);
    log(dir.path(), "r1.fq --trim-adapters kit=truseq --out out.sam");
    assert_eq!(last_lengths(dir.path(), 2), [60 + alone - 1, 60]);

    let mut pairs = vec![pair(TRUSEQ_PAIR, 40); 200];
    pairs.push(pair(TRUSEQ_PAIR, 100 - in_pairs));
    let dir = paired_directory(pairs);
    log(
        dir.path(),
        "r1.fq r2.fq --trim-adapters kit=auto --out out.sam",
    );
    assert_eq!(last_lengths(dir.path(), 2), [100 - in_pairs; 2]);
}

#[test]
fn the_adapters_to_accept() {
    let shortest = number("as it appears in the read: ", " bases or more");
    let plain = number("only A, C, G, and T in the first ", " ");
    let dir = directory(&[("r1.fq", vec![INSERT.to_string()])]);
    let run = |adapter: &str| {
        let args = format!("r1.fq --trim-adapters 0={adapter} --out out.sam");
        unmux(dir.path(), &args)
    };
    let adapter = text(TRUSEQ.seq_r1);
    run(&adapter[..shortest - 1]).failure();
    run(&adapter[..shortest]).success();
    let with_code = |at: usize| format!("{}N{}", &adapter[..at], &adapter[at + 1..]);
    run(&with_code(plain - 1)).failure();
    run(&with_code(plain)).success();
}

#[test]
fn the_kits_to_look_for() {
    let row = value(" kit=truseq or ", " kit=truseq+nextera ");
    let listed: BTreeSet<&str> = row.split(", ").chain(["truseq"]).collect();
    let kits = unmux::chelae::adapter_db::ALL_KITS
        .iter()
        .map(|kit| kit.name);
    assert_eq!(listed, kits.chain(["all"]).collect());
    let error = unmux(Path::new("."), "r1.fq --trim-adapters kit=x").failure();
    let error = String::from_utf8(error.get_output().stderr.clone()).unwrap();
    for kit in listed {
        assert!(error.contains(kit), "{kit}: {error}");
    }
}

#[test]
fn the_share_of_the_adapters_that_keeps_a_kit() {
    let percent = number(
        "kit=auto cuts each kit that has at least ",
        "% of the adapters",
    );
    for (rare, found) in [
        (10 * percent, "found truseq, nextera adapters"),
        (10 * percent - 1, "found truseq adapters"),
    ] {
        let mut pairs = vec![pair(TRUSEQ_PAIR, 40); 1000 - rare];
        pairs.extend(vec![pair(NEXTERA_PAIR, 40); rare]);
        let dir = paired_directory(pairs);
        let log = log(
            dir.path(),
            "r1.fq r2.fq --trim-adapters kit=auto --out out.sam",
        );
        assert!(log.contains(found), "{rare} of 1,000: {log}");
    }
}

#[test]
fn the_mismatch_rates_between_lined_up_reads() {
    let highest: f64 = value("some pairs above it, up to ", ", still pass")
        .parse()
        .unwrap();
    let insert = 60;
    let most = (highest * insert as f64).round() as usize;
    let with_mismatches = |count: usize| {
        let [mut r1, r2] = pair(TRUSEQ_PAIR, insert);
        for at in (insert - 2 * count..insert).step_by(2) {
            let other = if r1.as_bytes()[at] == b'A' { "C" } else { "A" };
            r1.replace_range(at..=at, other);
        }
        [r1, r2]
    };
    let dir = paired_directory(vec![with_mismatches(most), with_mismatches(most + 1)]);
    log(
        dir.path(),
        "r1.fq r2.fq --trim-adapters kit=truseq --out out.sam",
    );
    assert_eq!(last_lengths(dir.path(), 4), [insert, insert, 100, 100]);
}

#[test]
fn the_unassigned_share_that_warns() {
    let percent = number("warns when unassigned fraction reaches ≥", "%");
    let warning = format!("of reads were unassigned (>= {percent}%)");
    for (unassigned, warns) in [(percent, true), (percent - 1, false)] {
        let mut reads = vec!["ACGTACGTTT".to_string(); 100 - unassigned];
        reads.extend(vec!["TTTTTTTTTT".to_string(); unassigned]);
        let dir = directory(&[("r1.fq", reads)]);
        let args = "r1.fq --group bc={a=ACGTACGT} --group bc::loc=0:0:8 --sample s=bc::a \
                    --out out.sam";
        let log = log(dir.path(), args);
        assert_eq!(log.contains(&warning), warns, "{unassigned}%: {log}");
    }
}

#[test]
fn the_defaults_of_a_group() {
    let dist = number("allow 1 substitution (default: ", ")");
    let delta = number("...by ≥ 2 (default: ", ")");
    let mode = value("as its true tag: under mode=", ", the default,");
    let row = format!("bc::mode={mode} default: ");
    assert!(help().contains(&row), "no `{row}` in the help");

    let reads = ["AAAACCCC", "AAAACCCG", "AAAACCGT"].map(str::to_string);
    let dir = directory(&[("r1.fq", reads.to_vec())]);
    let assigned = |attrs: &str| {
        let args = format!(
            "r1.fq --group bc={{a=AAAACCCC,b=AAAACGGG}} --group bc::loc=0:0:8{attrs} \
             --sample s=bc --tag BC=bc --extract bc=@bc --out out.sam"
        );
        let run = unmux(dir.path(), &args);
        run.get_output()
            .status
            .success()
            .then(|| records(dir.path()))
    };
    let next = dist + 1;
    assert_eq!(assigned(""), assigned(&format!(",dist={dist}")));
    assert_ne!(assigned(""), assigned(&format!(",dist={next}")));
    let default = assigned(",dist=2");
    assert_eq!(
        default,
        assigned(&format!(",dist=2,mode={mode},delta={delta}"))
    );
    assert_ne!(default, assigned(&format!(",dist=2,delta={}", delta + 1)));
    assert_ne!(default, assigned(",dist=2,mode=all"));
}

#[test]
fn the_separators_of_a_joined_tag() {
    let sep = value("joins sequences with sep (default: '", "')");
    let qual_sep = value("qualities with qual-sep (default: a ", ")");
    assert_eq!(qual_sep, "space");
    let dir = directory(&[("r1.fq", vec!["ACGTTT".to_string()])]);
    let args = "r1.fq --extract a=0:0:2 --extract b=0:2:4 --tag CB=a+b --out out.sam";
    log(dir.path(), args);
    let fields = &records(dir.path())[0];
    assert!(fields.contains(&format!("CB:Z:AC{sep}GT")), "{fields:?}");
    assert!(fields.contains(&"CY:Z:II II".to_string()), "{fields:?}");
}

#[test]
fn the_default_qc_tag() {
    let tag = value("Bare --qc-tag uses tag ", ";");
    assert_eq!(value("--qc-tag JSON in tag ", " (the default)"), tag);
    let dir = directory(&[("r1.fq", vec!["ACGT".to_string()])]);
    log(dir.path(), "r1.fq --out out.sam --qc-tag");
    let fields = &records(dir.path())[0];
    let start = format!("{tag}:Z:{{");
    assert!(
        fields.iter().any(|field| field.starts_with(&start)),
        "{fields:?}"
    );
}
