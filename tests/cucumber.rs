//! Cucumber behavior specs for unmux.
//!
//! Every feature file under `tests/features/` is an executable acceptance spec:
//! it drives the real `unmux` binary on small fixtures and asserts on its exit
//! code, stdout/stderr, output files, and (via the `noodles`-backed `the BAM
//! header of "..."` steps) BAM/CRAM header internals such as the `@PG`
//! provenance record and per-sample `@RG` read groups. The engine itself is
//! also validated by the inline unit tests in `src/lib`. The `@narrative`
//! filter in `main` is retained so any future prose-only spec can be parked as
//! documentation, but at present nothing is tagged.
//!
//! Each scenario runs in its own temporary working directory: `Given a file
//! "..." containing:` writes a fixture there, the `I run` step executes the
//! binary with that directory as the cwd, and the file-oriented `Then` steps
//! inspect what it wrote.

use std::collections::HashSet;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Output;
use std::time::{Duration, Instant};

use assert_cmd::Command;
use cucumber::gherkin::Step;
use cucumber::{given, then, when, World};
use noodles::{bam, sam};
use tempfile::TempDir;

/// Decode a BAM file's header and re-render it as SAM header text
/// (`@HD`/`@RG`/`@PG` lines). This is what the header-assertion steps inspect;
/// it is the one thing the plain-text harness cannot do (BAM headers are
/// BGZF-framed binary), so `noodles` reads them the same way the binary wrote
/// them.
fn bam_header_text(path: &Path) -> String {
    let file = std::fs::File::open(path).unwrap_or_else(|_| panic!("open BAM file {path:?}"));
    let mut reader = bam::io::Reader::new(file);
    let header = reader
        .read_header()
        .unwrap_or_else(|e| panic!("read BAM header {path:?}: {e}"));
    let mut buf = Vec::new();
    let mut writer = sam::io::Writer::new(&mut buf);
    writer
        .write_header(&header)
        .unwrap_or_else(|e| panic!("serialize BAM header {path:?}: {e}"));
    String::from_utf8_lossy(&buf).into_owned()
}

/// Shared state across steps: the scenario's working directory and the most
/// recent invocation.
#[derive(Debug, Default, World)]
struct SassWorld {
    /// Per-scenario working directory, created lazily on first use and removed
    /// at scenario end.
    dir: Option<TempDir>,
    /// Arguments of the most recent invocation.
    args: Vec<String>,
    /// Exit code of the most recent invocation.
    code: Option<i32>,
    /// Captured stdout (lossy UTF-8).
    stdout: String,
    /// Captured stderr (lossy UTF-8).
    stderr: String,
    /// Named pipes held open for the scenario, so a run writing to one never blocks.
    pipes: Vec<fs::File>,
    /// How long the most recent timed invocation ran, and how long it was allowed.
    timed: Option<(Duration, Duration)>,
}

impl SassWorld {
    /// The scenario's working directory, created on first use.
    fn work_dir(&mut self) -> PathBuf {
        self.dir
            .get_or_insert_with(|| TempDir::new().expect("create a temp working directory"))
            .path()
            .to_path_buf()
    }
}

/// The alignment records of a SAM or BAM file (by extension) as SAM text lines,
/// header excluded, in file order.
fn record_lines(path: &Path) -> String {
    use noodles::sam::alignment::io::Write as _;
    if path.extension().is_some_and(|ext| ext == "bam") {
        let file = std::fs::File::open(path).unwrap_or_else(|_| panic!("open BAM file {path:?}"));
        let mut reader = bam::io::Reader::new(file);
        let header = reader.read_header().expect("read BAM header");
        let mut buf = Vec::new();
        let mut writer = sam::io::Writer::new(&mut buf);
        for record in reader.records() {
            let record = record.expect("read BAM record");
            writer
                .write_alignment_record(&header, &record)
                .expect("render BAM record as SAM");
        }
        String::from_utf8_lossy(&buf).into_owned()
    } else {
        let text = fs::read_to_string(path).unwrap_or_else(|_| panic!("read SAM file {path:?}"));
        text.lines()
            .filter(|line| !line.starts_with('@'))
            .map(|line| format!("{line}\n"))
            .collect()
    }
}

fn run_unmux(dir: &Path, args: &[String]) -> Output {
    run_unmux_with_stdin(dir, args, Vec::new())
}

fn run_unmux_with_stdin(dir: &Path, args: &[String], stdin: Vec<u8>) -> Output {
    Command::cargo_bin("unmux")
        .expect("binary `unmux` builds")
        .current_dir(dir)
        .args(args)
        .write_stdin(stdin)
        .output()
        .expect("unmux runs")
}

#[given(regex = r#"^a file "([^"]+)" containing:$"#)]
async fn given_file(world: &mut SassWorld, name: String, step: &Step) {
    let dir = world.work_dir();
    // Gherkin dedents the docstring but keeps the newline after the opening
    // `"""` (a leading blank line) and the indentation before the closing one;
    // trim that framing and end with one newline so the fixture is a clean
    // FASTX/SAM file.
    let content = format!("{}\n", step.docstring.clone().unwrap_or_default().trim());
    let path = dir.join(&name);
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).expect("create fixture parent directory");
    }
    fs::write(&path, content).expect("write fixture file");
}

#[given(regex = r#"^a file "([^"]+)" with (\d+) copies of each record of:$"#)]
async fn given_repeated_records(world: &mut SassWorld, name: String, copies: usize, step: &Step) {
    let docstring = step.docstring.clone().unwrap_or_default();
    let mut content = String::new();
    for line in docstring.trim().lines() {
        let repeats = if line.starts_with('@') { 1 } else { copies };
        for _ in 0..repeats {
            content.push_str(line);
            content.push('\n');
        }
    }
    fs::write(world.work_dir().join(&name), content).expect("write fixture file");
}

#[given(regex = r#"^a tag file "([^"]+)" of (\d+) distinct random (\d+) bp tags$"#)]
async fn given_random_tags(world: &mut SassWorld, name: String, count: usize, len: usize) {
    write_random_tags(world, &name, count, len, "");
}

#[given(
    regex = r#"^a tag file "([^"]+)" of (\d+) distinct random (\d+) bp tags after "([ACGT]+)"$"#
)]
async fn given_prefixed_random_tags(
    world: &mut SassWorld,
    name: String,
    count: usize,
    len: usize,
    prefix: String,
) {
    write_random_tags(world, &name, count, len, &prefix);
}

#[given(
    regex = r#"^a tag file "([^"]+)" of (\d+) distinct random (\d+) bp tags and then tag (\d+) again$"#
)]
async fn given_random_tags_and_a_repeat(
    world: &mut SassWorld,
    name: String,
    count: usize,
    len: usize,
    again: usize,
) {
    write_random_tags(world, &name, count, len, "");
    let path = world.work_dir().join(&name);
    let table = fs::read_to_string(&path).expect("read tag file");
    let seq = table
        .lines()
        .nth(again + 1)
        .and_then(|line| line.split('\t').nth(1))
        .expect("a tag to repeat")
        .to_string();
    fs::write(&path, format!("{table}c{count}\t{seq}\n")).expect("write tag file");
}

/// Write `count` distinct tags, each `prefix` and then `len` random bases from a fixed seed.
fn write_random_tags(world: &mut SassWorld, name: &str, count: usize, len: usize, prefix: &str) {
    assert!(len <= 32, "one draw holds at most 32 bases");
    let mut state: u64 = 0x5eed_ce11;
    let mut seen = HashSet::with_capacity(count);
    let mut content = String::from("id\tseq\n");
    while seen.len() < count {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^= z >> 31;
        let random = (0..len).map(|at| char::from(b"ACGT"[(z >> (2 * at) & 3) as usize]));
        let tag: String = prefix.chars().chain(random).collect();
        if seen.insert(tag.clone()) {
            content.push_str(&format!("c{}\t{tag}\n", seen.len() - 1));
        }
    }
    fs::write(world.work_dir().join(name), content).expect("write tag file");
}

#[given(
    regex = r#"^a file "([^"]+)" of (\d+) reads, each a tag of "([^"]+)" with one base (changed|deleted|inserted)$"#
)]
async fn given_reads_from_tags(
    world: &mut SassWorld,
    name: String,
    count: usize,
    tags: String,
    edit: String,
) {
    let dir = world.work_dir();
    let table = fs::read_to_string(dir.join(&tags)).expect("read tag file");
    let seqs: Vec<&str> = table
        .lines()
        .skip(1)
        .map(|line| line.split('\t').nth(1).expect("a seq column"))
        .collect();
    let following = |base: u8| match base {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
    let mut content = String::new();
    for read in 0..count {
        // Read i is tag i edited at its base i modulo the tag length, with the next of ACGT for a new base.
        let mut bases = seqs[read % seqs.len()].as_bytes().to_vec();
        let at = read % bases.len();
        match edit.as_str() {
            "changed" => bases[at] = following(bases[at]),
            "deleted" => drop(bases.remove(at)),
            _ => bases.insert(at, following(bases[at])),
        }
        let quals = "I".repeat(bases.len());
        let bases = String::from_utf8(bases).expect("ASCII bases");
        content.push_str(&format!("@r{read}\n{bases}\n+\n{quals}\n"));
    }
    fs::write(dir.join(&name), content).expect("write reads");
}

#[given(regex = r#"^the test file "([^"]+)"$"#)]
async fn given_test_file(world: &mut SassWorld, name: String) {
    let source = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(&name);
    fs::copy(&source, world.work_dir().join(&name))
        .unwrap_or_else(|_| panic!("copy test file {source:?}"));
}

#[given(regex = r#"^a copy of the test file "([^"]+)" named "([^"]+)"$"#)]
async fn given_test_file_copy(world: &mut SassWorld, source: String, name: String) {
    copy_test_file(world, &source, &name, None);
}

#[given(
    regex = r#"^a copy of the test file "([^"]+)" named "([^"]+)" with "([^"]+)" replaced by "([^"]*)"$"#
)]
async fn given_edited_test_file_copy(
    world: &mut SassWorld,
    source: String,
    name: String,
    old: String,
    new: String,
) {
    copy_test_file(world, &source, &name, Some((&old, &new)));
}

/// Copy a `tests/data` file into the work directory, replacing the first `old` with `new`.
fn copy_test_file(world: &mut SassWorld, source: &str, name: &str, edit: Option<(&str, &str)>) {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(source);
    let mut content =
        fs::read_to_string(&path).unwrap_or_else(|_| panic!("read test file {path:?}"));
    if let Some((old, new)) = edit {
        assert!(content.contains(old), "{source:?} does not contain {old:?}");
        content = content.replacen(old, new, 1);
    }
    fs::write(world.work_dir().join(name), content).expect("write edited test file");
}

#[given(regex = r#"^an empty file "([^"]+)"$"#)]
async fn given_empty_file(world: &mut SassWorld, name: String) {
    let dir = world.work_dir();
    let path = dir.join(&name);
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).expect("create fixture parent directory");
    }
    fs::write(&path, b"").expect("write empty fixture file");
}

#[cfg(unix)]
#[given(regex = r#"^a named pipe "([^"]+)"$"#)]
async fn given_named_pipe(world: &mut SassWorld, name: String) {
    let path = world.work_dir().join(&name);
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).expect("create the named pipe's parent directory");
    }
    let made = std::process::Command::new("mkfifo")
        .arg(&path)
        .status()
        .expect("run mkfifo");
    assert!(made.success(), "mkfifo {name:?} failed");
    let pipe = fs::OpenOptions::new()
        .read(true)
        .write(true)
        .open(&path)
        .expect("open the named pipe for reading and writing");
    world.pipes.push(pipe);
}

#[when(regex = r"^I run `unmux ?(.*)`$")]
async fn i_run(world: &mut SassWorld, arg_line: String) {
    let dir = world.work_dir();
    let args: Vec<String> = arg_line.split_whitespace().map(str::to_owned).collect();
    let out = run_unmux(&dir, &args);
    world.code = out.status.code();
    world.stdout = String::from_utf8_lossy(&out.stdout).into_owned();
    world.stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    world.args = args;
}

#[when(regex = r"^I run `unmux ?(.*)` allowing (\d+) seconds$")]
async fn i_run_allowing(world: &mut SassWorld, arg_line: String, seconds: u64) {
    let dir = world.work_dir();
    let args: Vec<String> = arg_line.split_whitespace().map(str::to_owned).collect();
    let allowed = Duration::from_secs(seconds);
    let started = Instant::now();
    let out = Command::cargo_bin("unmux")
        .expect("binary `unmux` builds")
        .current_dir(&dir)
        .args(&args)
        .timeout(allowed)
        .output()
        .expect("unmux runs");
    world.timed = Some((started.elapsed(), allowed));
    world.code = out.status.code();
    world.stdout = String::from_utf8_lossy(&out.stdout).into_owned();
    world.stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    world.args = args;
}

#[then(regex = r"^the run finished in the time allowed$")]
async fn finished_in_time(world: &mut SassWorld) {
    let (ran, allowed) = world.timed.expect("a timed run");
    assert!(
        ran < allowed && world.code.is_some(),
        "unmux was stopped after {ran:.1?}, past the {allowed:?} allowed\nargs={:?}",
        world.args
    );
}

#[when(regex = r#"^I run `unmux ?(.*)` with "([^"]+)" on stdin$"#)]
async fn i_run_with_stdin(world: &mut SassWorld, arg_line: String, stdin: String) {
    let dir = world.work_dir();
    let args: Vec<String> = arg_line.split_whitespace().map(str::to_owned).collect();
    let bytes = fs::read(dir.join(&stdin)).unwrap_or_else(|_| panic!("read stdin file {stdin:?}"));
    let out = run_unmux_with_stdin(&dir, &args, bytes);
    world.code = out.status.code();
    world.stdout = String::from_utf8_lossy(&out.stdout).into_owned();
    world.stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    world.args = args;
}

#[then(regex = r"^the exit code is (\d+)$")]
async fn exit_code_is(world: &mut SassWorld, expected: i32) {
    assert_eq!(
        world.code,
        Some(expected),
        "args={:?}\nstderr:\n{}",
        world.args,
        world.stderr
    );
}

#[then(regex = r#"^stdout contains "(.*)"$"#)]
async fn stdout_contains(world: &mut SassWorld, needle: String) {
    assert!(
        world.stdout.contains(&needle),
        "stdout did not contain {needle:?}\nstdout:\n{}",
        world.stdout
    );
}

#[then(regex = r#"^stderr contains "(.*)"$"#)]
async fn stderr_contains(world: &mut SassWorld, needle: String) {
    assert!(
        world.stderr.contains(&needle),
        "stderr did not contain {needle:?}\nstderr:\n{}",
        world.stderr
    );
}

#[then(regex = r#"^stderr contains "(.*)" exactly (\d+) times?$"#)]
async fn stderr_contains_times(world: &mut SassWorld, needle: String, expected: usize) {
    let found = world.stderr.matches(&needle).count();
    assert_eq!(
        found, expected,
        "stderr held {needle:?} {found} times\nstderr:\n{}",
        world.stderr
    );
}

#[then(regex = r#"^stderr contains "(.*)" exactly once$"#)]
async fn stderr_contains_once(world: &mut SassWorld, needle: String) {
    let count = world.stderr.matches(&needle).count();
    assert_eq!(
        count, 1,
        "stderr contained {needle:?} {count} times\nstderr:\n{}",
        world.stderr
    );
}

#[then(regex = r#"^a file "([^"]+)" exists$"#)]
async fn file_exists(world: &mut SassWorld, name: String) {
    let path = world.work_dir().join(&name);
    assert!(path.exists(), "expected output file {name:?} to exist");
}

#[then(regex = r#"^the file "([^"]+)" is gzip-compressed$"#)]
async fn file_is_gzip(world: &mut SassWorld, name: String) {
    let path = world.work_dir().join(&name);
    let bytes = fs::read(&path).unwrap_or_else(|_| panic!("read output file {name:?}"));
    // gzip and BGZF (the BAM/`.gz` container) both begin with the gzip magic 1f
    // 8b.
    assert!(
        bytes.len() >= 2 && bytes[0] == 0x1f && bytes[1] == 0x8b,
        "{name:?} is not gzip/BGZF (first bytes: {:02x?})",
        bytes.get(..2)
    );
}

#[then(regex = r#"^the file "([^"]+)" contains "(.*)"$"#)]
async fn file_contains(world: &mut SassWorld, name: String, needle: String) {
    let path = world.work_dir().join(&name);
    let bytes = fs::read(&path).unwrap_or_else(|_| panic!("read output file {name:?}"));
    let content = String::from_utf8_lossy(&bytes);
    assert!(
        content.contains(&needle),
        "{name:?} did not contain {needle:?}\ncontent:\n{content}"
    );
}

#[then(regex = r#"^the file "([^"]+)" is:$"#)]
async fn file_is(world: &mut SassWorld, name: String, step: &Step) {
    let path = world.work_dir().join(&name);
    let content = fs::read_to_string(&path).unwrap_or_else(|_| panic!("read output file {name:?}"));
    // The same docstring framing trim as `a file "..." containing:`.
    let expected = format!("{}\n", step.docstring.clone().unwrap_or_default().trim());
    assert_eq!(
        content, expected,
        "{name:?} differs from the expected content"
    );
}

#[then(regex = r#"^the records of "([^"]+)" are:$"#)]
async fn records_are(world: &mut SassWorld, name: String, step: &Step) {
    let actual = record_lines(&world.work_dir().join(&name));
    let expected = format!("{}\n", step.docstring.clone().unwrap_or_default().trim());
    assert_eq!(actual, expected, "the records of {name:?} differ");
}

#[then(
    regex = r#"^the records of "([^"]+)" are the "([^"]+)" records of the test file "([^"]+)"$"#
)]
async fn records_match_test_file(
    world: &mut SassWorld,
    name: String,
    needle: String,
    file: String,
) {
    let actual = record_lines(&world.work_dir().join(&name));
    let source = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(&file);
    let expected: String = record_lines(&source)
        .lines()
        .filter(|line| line.contains(&needle))
        .map(|line| format!("{line}\n"))
        .collect();
    assert!(!expected.is_empty(), "no {needle:?} records in {file:?}");
    assert_eq!(
        actual, expected,
        "the records of {name:?} differ from {file:?}"
    );
}

#[then(regex = r#"^stderr does not contain "(.*)"$"#)]
async fn stderr_lacks(world: &mut SassWorld, needle: String) {
    assert!(
        !world.stderr.contains(&needle),
        "stderr unexpectedly contained {needle:?}\nstderr:\n{}",
        world.stderr
    );
}

#[then(regex = r#"^stdout does not contain "(.*)"$"#)]
async fn stdout_lacks(world: &mut SassWorld, needle: String) {
    assert!(
        !world.stdout.contains(&needle),
        "stdout unexpectedly contained {needle:?}\nstdout:\n{}",
        world.stdout
    );
}

#[then(regex = r#"^the file "([^"]+)" does not contain "(.*)"$"#)]
async fn file_lacks(world: &mut SassWorld, name: String, needle: String) {
    let path = world.work_dir().join(&name);
    let bytes = fs::read(&path).unwrap_or_else(|_| panic!("read output file {name:?}"));
    let content = String::from_utf8_lossy(&bytes);
    assert!(
        !content.contains(&needle),
        "{name:?} unexpectedly contained {needle:?}\ncontent:\n{content}"
    );
}

#[then(regex = r#"^a file "([^"]+)" does not exist$"#)]
async fn file_absent(world: &mut SassWorld, name: String) {
    let path = world.work_dir().join(&name);
    assert!(!path.exists(), "file {name:?} unexpectedly exists");
}

#[then(regex = r#"^the directory "([^"]+)" holds exactly "([^"]*)"$"#)]
async fn directory_holds(world: &mut SassWorld, name: String, entries: String) {
    let dir = world.work_dir().join(&name);
    let mut actual: Vec<String> = fs::read_dir(&dir)
        .unwrap_or_else(|_| panic!("read directory {name:?}"))
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    actual.sort();
    let mut expected: Vec<String> = entries.split(", ").map(str::to_string).collect();
    expected.sort();
    assert_eq!(actual, expected, "the entries of directory {name:?} differ");
}

#[then(regex = r#"^the file "([^"]+)" is larger than the file "([^"]+)"$"#)]
async fn file_larger_than(world: &mut SassWorld, bigger: String, smaller: String) {
    let dir = world.work_dir();
    let big = fs::metadata(dir.join(&bigger))
        .unwrap_or_else(|_| panic!("read output file {bigger:?}"))
        .len();
    let small = fs::metadata(dir.join(&smaller))
        .unwrap_or_else(|_| panic!("read output file {smaller:?}"))
        .len();
    assert!(
        big > small,
        "expected {bigger:?} ({big} bytes) to be larger than {smaller:?} ({small} bytes)"
    );
}

#[then(regex = r#"^the files "([^"]+)" and "([^"]+)" are identical$"#)]
async fn files_identical(world: &mut SassWorld, first: String, second: String) {
    let dir = world.work_dir();
    let read = |name: &str| {
        fs::read_to_string(dir.join(name)).unwrap_or_else(|_| panic!("read output file {name:?}"))
    };
    assert_eq!(
        read(&first),
        read(&second),
        "{first:?} and {second:?} differ"
    );
}

#[then(regex = r#"^the BAM header of "([^"]+)" contains "(.*)"$"#)]
async fn bam_header_contains(world: &mut SassWorld, name: String, needle: String) {
    let header = bam_header_text(&world.work_dir().join(&name));
    assert!(
        header.contains(&needle),
        "BAM header of {name:?} did not contain {needle:?}\nheader:\n{header}"
    );
}

#[then(regex = r#"^the BAM header of "([^"]+)" does not contain "(.*)"$"#)]
async fn bam_header_lacks(world: &mut SassWorld, name: String, needle: String) {
    let header = bam_header_text(&world.work_dir().join(&name));
    assert!(
        !header.contains(&needle),
        "BAM header of {name:?} unexpectedly contained {needle:?}\nheader:\n{header}"
    );
}

#[then(regex = r#"^the BAM header of "([^"]+)" has exactly (\d+) @PG lines?$"#)]
async fn bam_header_pg_count(world: &mut SassWorld, name: String, expected: usize) {
    let header = bam_header_text(&world.work_dir().join(&name));
    let count = header.lines().filter(|l| l.starts_with("@PG")).count();
    assert_eq!(
        count, expected,
        "expected {expected} @PG line(s) in {name:?}, found {count}\nheader:\n{header}"
    );
}

#[then(regex = r#"^the BAM header of "([^"]+)" records the running unmux version$"#)]
async fn bam_header_version(world: &mut SassWorld, name: String) {
    let header = bam_header_text(&world.work_dir().join(&name));
    // The @PG VN field must be the binary's own version. Bin and test share one
    // Cargo package, so the test's CARGO_PKG_VERSION is the running unmux
    // version; this keeps the assertion correct across bumps.
    let want = format!("VN:{}", env!("CARGO_PKG_VERSION"));
    let pg = header
        .lines()
        .find(|l| l.starts_with("@PG"))
        .unwrap_or_else(|| panic!("{name:?} has no @PG line\nheader:\n{header}"));
    assert!(
        pg.split('\t').any(|f| f == want),
        "expected @PG to carry {want:?} in {name:?}\n@PG: {pg}"
    );
}

fn main() {
    futures::executor::block_on(SassWorld::cucumber().filter_run_and_exit(
        "tests/features",
        |feature, _rule, scenario| {
            let parked = |tags: &[String]| tags.iter().any(|t| t == "narrative");
            !(parked(&feature.tags) || parked(&scenario.tags))
        },
    ));
}
