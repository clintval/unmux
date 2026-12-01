//! The README holds the text of `unmux --help`; set `UNMUX_UPDATE_README=1` to refresh it.

use std::fs;
use std::path::Path;

use assert_cmd::Command;

const START: &str = "<!-- help:start -->\n\n```console\n❯ unmux --help\n";
const END: &str = "```\n\n<!-- help:end -->";

/// The output of `unmux --help` without color, as a reader who pipes it sees it.
fn plain_help() -> String {
    let output = Command::cargo_bin("unmux")
        .unwrap()
        .env("NO_COLOR", "1")
        .arg("--help")
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    String::from_utf8(output).unwrap()
}

#[test]
fn the_readme_holds_the_current_help() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("README.md");
    let readme = fs::read_to_string(&path).unwrap();
    let from = readme
        .find(START)
        .expect("README.md has no help:start marker")
        + START.len();
    let to = from
        + readme[from..]
            .find(END)
            .expect("README.md has no help:end marker");
    let help = plain_help();
    if std::env::var_os("UNMUX_UPDATE_README").is_some() {
        fs::write(&path, format!("{}{help}{}", &readme[..from], &readme[to..])).unwrap();
        return;
    }
    assert!(
        readme[from..to] == help,
        "README.md holds a stale `unmux --help`; rerun with UNMUX_UPDATE_README=1 to refresh it"
    );
}
