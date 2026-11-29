//! Tag sets: the finite, known set of barcodes a group matches against. A set
//! comes from a `--group NAME=FILE` (a headered, tab-delimited file) or an
//! inline `{...}` declaration, and is the closed set that selector tokens
//! (`group::id-or-seq`) and sheet cells resolve against.
//!
//! A tag file is a headered TSV with `#` comments skipped, an id column (header
//! `id`, `tag`, `name`, `sample_id`, or `sample`; no ID may repeat, though IDs
//! that differ only by case are distinct) and a sequence column (header
//! `seq`, `sequence`, or `barcode`), plus an optional `sub_sample` column
//! consumed by `--sample-from-group` to set read-group `LB`. Any other column is
//! ignored unless an `--extract NAME=@group::COLUMN` reads it.

use std::collections::HashMap;
use std::path::Path;

use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use rayon::{ThreadPool, ThreadPoolBuilder};

use crate::grammar::InlineTag;

/// One tag of a set: an id, its sequence, and an optional sub_sample (`LB`)
/// carried from a file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TagEntry {
    /// The tag id (matches a selector token; doubles as the `SM` for
    /// `--sample-from-group`).
    pub id: String,
    /// The tag sequence (DNA / IUPAC).
    pub seq: String,
    /// An optional sub_sample id from the file's `sub_sample` column.
    pub sub_sample: Option<String>,
}

/// A group's tag set, in declaration / file order.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct TagSet {
    /// The tags, in order.
    pub entries: Vec<TagEntry>,
}

impl TagSet {
    /// Build a tag set from an inline `{...}` declaration (no sub_samples).
    pub fn from_inline(tags: &[InlineTag]) -> Self {
        Self {
            entries: tags
                .iter()
                .map(|t| TagEntry {
                    id: t.id.clone(),
                    seq: t.seq.clone(),
                    sub_sample: None,
                })
                .collect(),
        }
    }

    /// The tag sequences as bytes, in order, for handing to the matcher.
    pub fn seqs(&self) -> Vec<Vec<u8>> {
        self.entries
            .iter()
            .map(|t| t.seq.as_bytes().to_vec())
            .collect()
    }

    /// Resolve a selector token (a tag id or a tag sequence) to its entry
    /// index, or `None` if the token names neither. An id match is preferred
    /// over a sequence match.
    pub fn resolve(&self, token: &str) -> Option<usize> {
        if let Some(i) = self.entries.iter().position(|t| t.id == token) {
            return Some(i);
        }
        self.entries.iter().position(|t| t.seq == token)
    }
}

const BYTE_ORDER_MARK: char = '\u{feff}';

/// The values of the tag-file columns that `@group::COLUMN` extracts read, keyed
/// by the column as the extract spells it, each holding one value per tag.
pub type TagColumns = HashMap<String, Vec<String>>;

/// Load a group's tag set from a headered, tab-delimited file.
pub fn load_tag_file(path: &Path) -> Result<TagSet> {
    load_tag_file_columns(path, &[], 1).map(|(tag_set, _)| tag_set)
}

/// The fewest bytes a tag file needs for its rows to be read across threads.
const PARALLEL_BYTES: usize = 1 << 20;

/// Load a group's tag set along with the values of its `wanted` columns, reading a large file across `threads`.
pub fn load_tag_file_columns(
    path: &Path,
    wanted: &[&str],
    threads: usize,
) -> Result<(TagSet, TagColumns)> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("failed to read tag file: {}", path.display()))?;
    let pool = (threads > 1 && text.len() >= PARALLEL_BYTES)
        .then(|| ThreadPoolBuilder::new().num_threads(threads).build().ok())
        .flatten();
    parse_marked_tag_table(&text, wanted, pool.as_ref())
        .with_context(|| format!("failed to parse tag file: {}", path.display()))
}

/// The headers of the id column. A file may have only one of them.
const ID_COLUMNS: &[&str] = &["id", "tag", "name", "sample_id", "sample"];

/// The headers of the sequence column. A file may have only one of them.
const SEQ_COLUMNS: &[&str] = &["seq", "sequence", "barcode"];

/// Whether a column reference is the tag ID, by any header the id column may have.
pub(crate) fn is_id_column(column: &str) -> bool {
    ID_COLUMNS.contains(&column.to_lowercase().as_str())
}

/// Whether a column reference is the tag sequence, by any header the sequence
/// column may have.
pub(crate) fn is_seq_column(column: &str) -> bool {
    SEQ_COLUMNS.contains(&column.to_lowercase().as_str())
}

/// Whether `value` can be a SAM/BAM/CRAM `Z` tag value: printable ASCII and
/// spaces.
pub(crate) fn is_column_value(value: &str) -> bool {
    value.bytes().all(|byte| matches!(byte, b' '..=b'~'))
}

/// Parse a tag table that may start with a UTF-8 byte order mark. The mark is
/// part of the first header cell for a table whose header resolves with it, since
/// stripping it there could change which columns are the id, sequence, and
/// sub_sample.
fn parse_marked_tag_table(
    text: &str,
    wanted: &[&str],
    pool: Option<&ThreadPool>,
) -> Result<(TagSet, TagColumns)> {
    let header_resolves = table_rows(text)
        .next()
        .is_some_and(|(_, header)| header_columns(header).is_ok());
    match text.strip_prefix(BYTE_ORDER_MARK) {
        Some(unmarked) if !header_resolves => parse_tag_table(unmarked, wanted, pool),
        _ => parse_tag_table(text, wanted, pool),
    }
}

/// The rows of a tag table with their file line numbers, skipping blank lines
/// and `#` comments.
fn table_rows(text: &str) -> impl Iterator<Item = (usize, &str)> {
    lines(text)
        .enumerate()
        .map(|(index, line)| (index + 1, line))
        .filter(|&(_, line)| is_row(line))
}

/// The lines of `text` as [`str::lines`] splits them, each without its trailing carriage returns.
fn lines(text: &str) -> impl Iterator<Item = &str> {
    let mut ends = memchr::memchr_iter(b'\n', text.as_bytes());
    let mut start = 0;
    std::iter::from_fn(move || {
        let end = ends.next().or((start < text.len()).then_some(text.len()))?;
        let line = &text[start..end];
        start = end + 1;
        Some(line.trim_end_matches('\r'))
    })
}

/// Whether a line holds a row, being neither blank nor a `#` comment.
fn is_row(line: &str) -> bool {
    match line.as_bytes().first() {
        Some(&first) if first.is_ascii() && first != b'#' && !char::from(first).is_whitespace() => {
            true
        }
        _ => !line.trim().is_empty() && !line.trim_start().starts_with('#'),
    }
}

/// The id, sequence, and optional sub_sample column indices of a header row.
fn header_columns(header: &str) -> Result<(usize, usize, Option<usize>)> {
    let columns: Vec<String> = header
        .split('\t')
        .map(|c| c.trim().to_lowercase())
        .collect();

    // `id` is the generic primary; `sample_id`/`sample` are accepted so a
    // sample-demux sheet (e.g. a `--sample-metadata`-style sheet whose id
    // column is `sample_id`) loads directly as a tag set.
    let id_col = find_column(&columns, ID_COLUMNS)?
        .context("tag file has no id column (expected one of: id, tag, name, sample_id, sample)")?;
    let seq_col = find_column(&columns, SEQ_COLUMNS)?
        .context("tag file has no sequence column (expected one of: seq, sequence, barcode)")?;
    let sub_sample_col = find_column(&columns, &["sub_sample"])?;
    Ok((id_col, seq_col, sub_sample_col))
}

/// Parse the text of a tag table (headered TSV; blank lines and `#` comments
/// skipped), keeping the values of its `wanted` columns. Each row must have its
/// own ID.
fn parse_tag_table(
    text: &str,
    wanted: &[&str],
    pool: Option<&ThreadPool>,
) -> Result<(TagSet, TagColumns)> {
    let mut rows = table_rows(text);
    let (header_line, header) = rows
        .next()
        .context("tag file is empty (a header row is required)")?;
    let (id_col, seq_col, sub_sample_col) = header_columns(header)?;
    let wanted = wanted
        .iter()
        .map(|&name| Ok((name, find_wanted_column(header, name, id_col, seq_col)?)))
        .collect::<Result<Vec<(&str, usize)>>>()?;
    let widest = [id_col, seq_col]
        .into_iter()
        .chain(sub_sample_col)
        .chain(wanted.iter().map(|&(_, index)| index))
        .max()
        .unwrap_or_default();
    let layout = Layout {
        id_col,
        seq_col,
        sub_sample_col,
        widest,
        wanted: &wanted,
    };
    let header_end = header.as_ptr() as usize - text.as_ptr() as usize + header.len();
    let body = memchr::memchr(b'\n', &text.as_bytes()[header_end..])
        .map_or("", |at| &text[header_end + at + 1..]);
    let Read {
        entries,
        values,
        fault,
    } = match pool {
        Some(pool) => read_across(body, header_line + 1, &layout, pool),
        None => read_rows(body, header_line + 1, &layout),
    };
    // Any repeat among the tags read comes before the fault the reading stopped at.
    if let Some((first, repeat)) = first_repeat(&entries, pool) {
        let mut lines = table_rows(text).skip(1).map(|(line, _)| line);
        let (first_line, line) = (lines.nth(first), lines.nth(repeat - first - 1));
        let id = &entries[repeat].id;
        bail!(
            "line {} repeats tag ID {id:?} from line {}; each tag needs its own ID \
             (pool tags with `--sample NAME=GROUP::ID1,ID2`)",
            line.unwrap_or_default(),
            first_line.unwrap_or_default()
        );
    }
    if let Some(err) = fault {
        return Err(err);
    }
    if entries.is_empty() {
        bail!("tag file has a header but no tag rows");
    }
    let values = wanted
        .iter()
        .zip(values)
        .map(|(&(name, _), column)| (name.to_string(), column))
        .collect();
    Ok((TagSet { entries }, values))
}

/// Where a table holds the cells of its tags and of the columns kept.
struct Layout<'a> {
    id_col: usize,
    seq_col: usize,
    sub_sample_col: Option<usize>,
    widest: usize,
    wanted: &'a [(&'a str, usize)],
}

/// The tags of some rows and their values of the columns kept, up to a row that is refused.
struct Read {
    entries: Vec<TagEntry>,
    values: Vec<Vec<String>>,
    fault: Option<anyhow::Error>,
}

/// The rows of `text`, whose first line is line `first` of the file, read in order until one is refused.
fn read_rows(text: &str, first: usize, layout: &Layout) -> Read {
    let mut read = Read {
        entries: Vec::with_capacity(memchr::memchr_iter(b'\n', text.as_bytes()).count() + 1),
        values: vec![Vec::new(); layout.wanted.len()],
        fault: None,
    };
    let mut cells: Vec<&str> = Vec::new();
    for (index, row) in lines(text).enumerate().filter(|&(_, line)| is_row(line)) {
        let line = first + index;
        cells.clear();
        cells.extend(row.splitn(layout.widest + 2, '\t'));
        let (id, seq) = match tag_cells(line, &cells, layout.id_col, layout.seq_col) {
            Ok(tag) => tag,
            Err(err) => {
                read.fault = Some(err);
                break;
            }
        };
        let sub_sample = layout
            .sub_sample_col
            .and_then(|c| cell(&cells, c))
            .filter(|s| !s.is_empty())
            .map(str::to_string);
        read.entries.push(TagEntry {
            id: id.to_string(),
            seq: seq.to_string(),
            sub_sample,
        });
        if let Err(err) = keep_values(line, &cells, (id, seq), layout, &mut read.values) {
            read.fault = Some(err);
            break;
        }
    }
    read
}

/// The rows of `text` read as [`read_rows`] reads them, in pieces of whole lines across `pool`, a wave at a time.
fn read_across(text: &str, first: usize, layout: &Layout, pool: &ThreadPool) -> Read {
    let threads = pool.current_num_threads();
    let pieces = 8 * threads;
    let mut ends = Vec::with_capacity(pieces + 1);
    ends.push(0);
    for piece in 1..=pieces {
        let from = (text.len() * piece / pieces).max(ends[ends.len() - 1]);
        let end =
            memchr::memchr(b'\n', &text.as_bytes()[from..]).map_or(text.len(), |at| from + at + 1);
        if end > ends[ends.len() - 1] {
            ends.push(end);
        }
    }
    let texts: Vec<&str> = ends.windows(2).map(|end| &text[end[0]..end[1]]).collect();
    let breaks: Vec<usize> = pool.install(|| {
        texts
            .par_iter()
            .map(|text| memchr::memchr_iter(b'\n', text.as_bytes()).count())
            .collect()
    });
    let firsts = breaks.iter().scan(first, |line, breaks| {
        let at = *line;
        *line += breaks;
        Some(at)
    });
    let pieces: Vec<(&str, usize)> = texts.into_iter().zip(firsts).collect();
    let mut joined = Read {
        entries: Vec::with_capacity(breaks.iter().sum::<usize>() + 1),
        values: vec![Vec::new(); layout.wanted.len()],
        fault: None,
    };
    for wave in pieces.chunks(threads) {
        let reads: Vec<Read> = pool.install(|| {
            wave.par_iter()
                .map(|&(text, first)| read_rows(text, first, layout))
                .collect()
        });
        for read in reads {
            joined.entries.extend(read.entries);
            for (column, values) in joined.values.iter_mut().zip(read.values) {
                column.extend(values);
            }
            if read.fault.is_some() {
                joined.fault = read.fault;
                return joined;
            }
        }
    }
    joined
}

/// The trimmed id and sequence of a row's cells, which must both be there and not be empty.
fn tag_cells<'a>(
    line: usize,
    cells: &[&'a str],
    id_col: usize,
    seq_col: usize,
) -> Result<(&'a str, &'a str)> {
    let id =
        cell(cells, id_col).with_context(|| format!("line {line} is missing its id column"))?;
    let seq = cell(cells, seq_col)
        .with_context(|| format!("line {line} is missing its sequence column"))?;
    if id.is_empty() || seq.is_empty() {
        bail!("line {line} has an empty id or sequence");
    }
    Ok((id, seq))
}

/// Keep a row's value of each wanted column: its cell trimmed of spaces, or the sequence when blank.
fn keep_values(
    line: usize,
    cells: &[&str],
    (id, seq): (&str, &str),
    layout: &Layout,
    values: &mut [Vec<String>],
) -> Result<()> {
    for (&(name, index), column) in layout.wanted.iter().zip(values) {
        let value = if index == layout.id_col {
            Some(id)
        } else {
            cells.get(index).map(|cell| cell.trim_matches(' '))
        };
        let value = match value.filter(|value| !value.is_empty()) {
            Some(value) if !is_column_value(value) => bail!(
                "line {line}: value {value:?} in column {name:?} may hold only printable \
                 ASCII and spaces"
            ),
            Some(value) => value,
            None => seq,
        };
        column.push(value.to_string());
    }
    Ok(())
}

/// The first tag whose ID an earlier tag has, after the first tag with that ID, found across any `pool`.
fn first_repeat(entries: &[TagEntry], pool: Option<&ThreadPool>) -> Option<(usize, usize)> {
    let hasher = ahash::RandomState::with_seeds(1, 2, 3, 4);
    if let Some(pool) = pool {
        return pool.install(|| {
            let mut hashed: Vec<(u64, usize)> = entries
                .par_iter()
                .enumerate()
                .map(|(row, entry)| (hasher.hash_one(entry.id.as_str()), row))
                .collect();
            hashed.par_sort_unstable();
            hashed
                .par_iter()
                .enumerate()
                .filter_map(|(at, &(hash, row))| {
                    let from = hashed[..at].partition_point(|&(other, _)| other < hash);
                    let earlier = hashed[from..at]
                        .iter()
                        .find(|&&(_, earlier)| entries[earlier].id == entries[row].id);
                    earlier.map(|&(_, earlier)| (earlier, row))
                })
                .min_by_key(|&(_, row)| row)
        });
    }
    // Tags are spread by the leading bits of their ID's hash into runs of about a thousand.
    let bits = entries
        .len()
        .checked_ilog2()
        .unwrap_or_default()
        .saturating_sub(10);
    let hashed = |entry: &TagEntry| {
        let hash = hasher.hash_one(entry.id.as_str());
        (
            hash.checked_shr(64 - bits).unwrap_or_default() as usize,
            hash,
        )
    };
    let mut starts = vec![0; (1 << bits) + 1];
    for entry in entries {
        starts[hashed(entry).0 + 1] += 1;
    }
    for at in 1..starts.len() {
        starts[at] += starts[at - 1];
    }
    let mut next = starts.clone();
    let mut slots = vec![(0, 0); entries.len()];
    for (row, entry) in entries.iter().enumerate() {
        let (run, hash) = hashed(entry);
        slots[next[run]] = (hash, row);
        next[run] += 1;
    }
    let mut first: Option<(usize, usize)> = None;
    for run in starts.windows(2) {
        let held = &mut slots[run[0]..run[1]];
        held.sort_unstable();
        let mut from = 0;
        for at in 0..held.len() {
            if held[at].0 != held[from].0 {
                from = at;
            }
            let row = held[at].1;
            let earlier = held[from..at]
                .iter()
                .find(|&&(_, earlier)| entries[earlier].id == entries[row].id);
            if let Some(&(_, earlier)) =
                earlier.filter(|_| first.is_none_or(|(_, seen)| row < seen))
            {
                first = Some((earlier, row));
            }
        }
    }
    first
}

/// Find the column an `@group::COLUMN` extract reads. Any header of the id or
/// sequence column is that column whatever its header, and any other name matches
/// a header exactly or else regardless of case.
fn find_wanted_column(header: &str, name: &str, id_col: usize, seq_col: usize) -> Result<usize> {
    if is_id_column(name) {
        return Ok(id_col);
    }
    if is_seq_column(name) {
        return Ok(seq_col);
    }
    let columns: Vec<&str> = header
        .trim_start_matches(BYTE_ORDER_MARK)
        .split('\t')
        .map(str::trim)
        .collect();
    match find_header(&columns, name)? {
        Some(index) => Ok(index),
        None => bail!(
            "no column {name:?}; the columns are: {}",
            known_columns(&columns)
        ),
    }
}

/// Find the one header that is `name` exactly, or else regardless of case.
/// `Ok(None)` when none matches; an error when more than one does.
pub(crate) fn find_header(columns: &[&str], name: &str) -> Result<Option<usize>> {
    let positions = |matches: &dyn Fn(&str) -> bool| -> Vec<usize> {
        (0..columns.len())
            .filter(|&index| matches(columns[index]))
            .collect()
    };
    let mut found = positions(&|column| column == name);
    if found.is_empty() {
        found = positions(&|column| column.to_lowercase() == name.to_lowercase());
    }
    match found.as_slice() {
        [index] => Ok(Some(*index)),
        [] => Ok(None),
        _ => bail!("more than one column {name:?}"),
    }
}

/// The non-empty headers, escaped and comma-joined, for an error message.
pub(crate) fn known_columns(columns: &[&str]) -> String {
    columns
        .iter()
        .filter(|column| !column.is_empty())
        .map(|column| column.escape_debug().to_string())
        .collect::<Vec<_>>()
        .join(", ")
}

/// Find the one column whose lowercased header matches an accepted alias.
/// `Ok(None)` when none match (the caller decides if the column is required);
/// an error when two or more columns match aliases for the same field, since an
/// ambiguous header (e.g. both `id` and `tag`) would otherwise silently take
/// whichever came first.
fn find_column(columns: &[String], aliases: &[&str]) -> Result<Option<usize>> {
    let mut matches = columns
        .iter()
        .enumerate()
        .filter(|(_, c)| aliases.contains(&c.as_str()));
    let Some((index, first)) = matches.next() else {
        return Ok(None);
    };
    if let Some((_, second)) = matches.next() {
        bail!(
            "tag file header has more than one column for the same field ({first:?} and {second:?}); \
             use exactly one of: {}",
            aliases.join(", ")
        );
    }
    Ok(Some(index))
}

/// The trimmed value of a cell, or `None` if the row has no such column.
fn cell<'a>(cells: &[&'a str], index: usize) -> Option<&'a str> {
    cells.get(index).map(|c| c.trim())
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;

    use super::*;

    #[test]
    fn test_parse_tag_table_basic_id_seq() {
        let table = "id\tseq\ncbt01\tAACGT\ncbt02\tACAGG\n";
        let set = parse_tag_table(table, &[], None).unwrap().0;
        assert_eq!(set.entries.len(), 2);
        assert_eq!(set.entries[0].id, "cbt01");
        assert_eq!(set.entries[0].seq, "AACGT");
        assert_eq!(set.entries[0].sub_sample, None);
    }

    #[test]
    fn test_parse_tag_table_header_aliases() {
        // `name`/`barcode` are accepted aliases for id/seq.
        let table = "name\tbarcode\nt1\tACGT\n";
        let set = parse_tag_table(table, &[], None).unwrap().0;
        assert_eq!(set.entries[0].id, "t1");
        assert_eq!(set.entries[0].seq, "ACGT");
    }

    #[test]
    fn test_parse_tag_table_sample_id_alias() {
        // a `--sample-metadata`-style sheet uses `sample_id`/`barcode`; it
        // loads directly as a tag set.
        let table = "sample_id\tbarcode\ns1\tACAGTGGTACTTGATG\n";
        let set = parse_tag_table(table, &[], None).unwrap().0;
        assert_eq!(set.entries[0].id, "s1");
        assert_eq!(set.entries[0].seq, "ACAGTGGTACTTGATG");
    }

    #[test]
    fn test_parse_tag_table_skips_comments_and_blanks() {
        let table = "# a comment\n\nid\tseq\n# inner comment\ncbt01\tAACGT\n\n";
        let set = parse_tag_table(table, &[], None).unwrap().0;
        assert_eq!(set.entries.len(), 1);
        assert_eq!(set.entries[0].id, "cbt01");
    }

    #[test]
    fn test_parse_tag_table_sub_sample_column() {
        let table = "id\tseq\tsub_sample\ncbt01\tAACGT\tlib01\ncbt02\tACAGG\t\n";
        let set = parse_tag_table(table, &[], None).unwrap().0;
        assert_eq!(set.entries[0].sub_sample.as_deref(), Some("lib01"));
        // A blank cell leaves no sub_sample.
        assert_eq!(set.entries[1].sub_sample, None);
    }

    #[test]
    fn test_parse_tag_table_missing_seq_column_is_error() {
        let err = parse_tag_table("id\tnotes\ncbt01\thi\n", &[], None).unwrap_err();
        assert!(err.to_string().contains("no sequence column"), "{err}");
    }

    #[test]
    fn test_parse_tag_table_ambiguous_id_header_is_error() {
        // Two columns both alias the id field (`id` and `tag`): rather than
        // silently take the first, the header is rejected so a malformed sheet
        // is caught up front.
        let err = parse_tag_table("id\ttag\tseq\nc1\tc1b\tAACGT\n", &[], None).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("more than one column"), "{msg}");
        assert!(
            msg.contains("\"id\"") && msg.contains("\"tag\""),
            "names both: {msg}"
        );
    }

    #[test]
    fn test_parse_tag_table_ambiguous_seq_header_is_error() {
        // `seq` and `barcode` both alias the sequence field.
        let err = parse_tag_table("id\tseq\tbarcode\nc1\tAACGT\tAACGT\n", &[], None).unwrap_err();
        assert!(err.to_string().contains("more than one column"), "{err}");
    }

    #[test]
    fn test_parse_tag_table_empty_is_error() {
        let err = parse_tag_table("# only comments\n\n", &[], None).unwrap_err();
        assert!(err.to_string().contains("header row is required"), "{err}");
    }

    #[test]
    fn test_parse_tag_table_header_only_is_error() {
        let err = parse_tag_table("id\tseq\n", &[], None).unwrap_err();
        assert!(err.to_string().contains("no tag rows"), "{err}");
    }

    #[test]
    fn test_parse_tag_table_crlf_tolerated() {
        let table = "id\tseq\r\ncbt01\tAACGT\r\n";
        let set = parse_tag_table(table, &[], None).unwrap().0;
        assert_eq!(set.entries[0].seq, "AACGT");
    }

    #[test]
    fn test_tag_set_resolve_by_id_and_seq() {
        let set = parse_tag_table("id\tseq\ncbt01\tAACGT\ncbt02\tACAGG\n", &[], None)
            .unwrap()
            .0;
        assert_eq!(set.resolve("cbt01"), Some(0));
        assert_eq!(set.resolve("ACAGG"), Some(1));
        assert_eq!(set.resolve("nope"), None);
    }

    #[test]
    fn test_tag_set_from_inline() {
        let inline = vec![
            InlineTag {
                id: "AACGT".to_string(),
                seq: "AACGT".to_string(),
            },
            InlineTag {
                id: "sci_8".to_string(),
                seq: "ACAGGCG".to_string(),
            },
        ];
        let set = TagSet::from_inline(&inline);
        assert_eq!(set.seqs(), vec![b"AACGT".to_vec(), b"ACAGGCG".to_vec()]);
        assert_eq!(set.resolve("sci_8"), Some(1));
    }

    #[test]
    fn test_load_tag_file_round_trip() {
        use std::io::Write;
        let mut file = tempfile::NamedTempFile::new().unwrap();
        write!(file, "id\tseq\ncbt01\tAACGT\n").unwrap();
        file.flush().unwrap();
        let set = load_tag_file(file.path()).unwrap();
        assert_eq!(set.entries[0].id, "cbt01");
    }

    #[test]
    fn test_parse_tag_table_wanted_columns() {
        let table = "Note\tname\tbarcode\tCell\nx y\tt1\tACGT\tA+B\n\tt2\tTTTT\t \nz\tt3\tGGGG\n";
        let wanted = ["cell", "id", "NAME", "tag", "note"];
        let (set, columns) = parse_tag_table(table, &wanted, None).unwrap();
        assert_eq!(set.entries.len(), 3);
        assert_eq!(columns["cell"], vec!["A+B", "TTTT", "GGGG"]);
        assert_eq!(columns["id"], vec!["t1", "t2", "t3"]);
        assert_eq!(columns["NAME"], vec!["t1", "t2", "t3"]);
        assert_eq!(columns["tag"], vec!["t1", "t2", "t3"]);
        assert_eq!(columns["note"], vec!["x y", "TTTT", "z"]);
    }

    #[test]
    fn test_parse_tag_table_unknown_column_lists_the_columns() {
        let err = parse_tag_table("id\tseq\tCell\t\nt1\tACGT\tx\n", &["nope"], None).unwrap_err();
        assert_eq!(
            err.to_string(),
            "no column \"nope\"; the columns are: id, seq, Cell"
        );
    }

    #[test]
    fn test_parse_tag_table_escapes_column_names_in_errors() {
        let err = parse_tag_table("id\tseq\ta\u{1}b\nt1\tACGT\tx\n", &["\t\0"], None).unwrap_err();
        assert_eq!(
            err.to_string(),
            "no column \"\\t\\0\"; the columns are: id, seq, a\\u{1}b"
        );
    }

    #[test]
    fn test_parse_tag_table_trims_only_ascii_spaces_from_column_values() {
        for bad in ["\u{a0}ok\u{3000}", "\u{a0}", "ok\u{b}", "\u{c}", " \u{85} "] {
            let table = format!("id\tseq\tcell\tnote\nt1\tACGT\t{bad}\tx\n");
            assert!(parse_tag_table(&table, &[], None).is_ok());
            let err = parse_tag_table(&table, &["cell"], None)
                .unwrap_err()
                .to_string();
            assert!(err.starts_with("line 2: value"), "{bad:?}: {err}");
        }
        let table = "id\tseq\tcell\n\u{a0}t1\u{b}\t\u{3000}ACGT\t  a b  \nt2\tTTTT\t   \n";
        let (set, columns) = parse_tag_table(table, &["cell", "id"], None).unwrap();
        assert_eq!(set.entries[0].id, "t1");
        assert_eq!(set.entries[0].seq, "ACGT");
        assert_eq!(columns["id"], vec!["t1", "t2"]);
        assert_eq!(columns["cell"], vec!["a b", "TTTT"]);
    }

    #[test]
    fn test_parse_tag_table_repeated_column_is_an_error_only_when_wanted() {
        let table = "id\tseq\tcell\tCell\tx\tx\nt1\tACGT\ta\tb\tc\td\n";
        assert!(parse_tag_table(table, &[], None).is_ok());
        for repeated in ["CELL", "x", "X"] {
            let err = parse_tag_table(table, &[repeated], None).unwrap_err();
            assert!(err.to_string().contains("more than one column"), "{err}");
        }
        let (_, columns) = parse_tag_table(table, &["cell", "Cell"], None).unwrap();
        assert_eq!(columns["cell"], vec!["a"]);
        assert_eq!(columns["Cell"], vec!["b"]);
    }

    #[test]
    fn test_parse_tag_table_rejects_unprintable_wanted_values() {
        for bad in ["a\u{b}b", "a\u{a0}b", "a\u{1}", "a\u{7f}", "a\rb", "\u{e9}"] {
            let table = format!("# comment\n\nid\tseq\tcell\nt1\tACGT\tok\nt2\tTTTT\t{bad}\n");
            assert!(parse_tag_table(&table, &[], None).is_ok());
            let err = parse_tag_table(&table, &["cell"], None)
                .unwrap_err()
                .to_string();
            assert!(err.starts_with("line 5: value"), "{bad:?}: {err}");
        }
    }

    #[test]
    fn test_parse_tag_table_rejects_an_unprintable_id_only_when_wanted() {
        let table = "id\tseq\nt 1\tACGT\n\u{e9}\tTTTT\n";
        assert!(parse_tag_table(table, &[], None).is_ok());
        let err = parse_tag_table(table, &["id"], None)
            .unwrap_err()
            .to_string();
        assert!(err.starts_with("line 3: value \"\u{e9}\""), "{err}");
    }

    #[test]
    fn test_parse_tag_table_errors_give_the_file_line() {
        for (row, message) in [
            ("t2", "line 4 is missing its sequence column"),
            ("t2\t", "line 4 has an empty id or sequence"),
        ] {
            let table = format!("id\tseq\n# comment\nt1\tACGT\n{row}\n");
            let err = parse_tag_table(&table, &[], None).unwrap_err().to_string();
            assert_eq!(err, message);
        }
    }

    #[test]
    fn test_parse_tag_table_repeated_id_gives_both_file_lines() {
        let err =
            parse_tag_table("id\tseq\ns1\tAAAA\ns1\tCCCC\ns2\tGGGG\n", &[], None).unwrap_err();
        assert_eq!(
            err.to_string(),
            "line 3 repeats tag ID \"s1\" from line 2; each tag needs its own ID (pool tags \
             with `--sample NAME=GROUP::ID1,ID2`)"
        );
        let table = "# note\n\nid\tseq\tcell\n# inner\ns1\tAAAA\tx\n\ns2\tGGGG\ty\ns1\tCCCC\tz\n";
        for wanted in [&[][..], &["cell"], &["id"]] {
            let err = parse_tag_table(table, wanted, None)
                .unwrap_err()
                .to_string();
            assert!(
                err.starts_with("line 8 repeats tag ID \"s1\" from line 5"),
                "{err}"
            );
        }
        let err = parse_marked_tag_table("\u{feff}id\tseq\ns1\tAAAA\ns1\tCCCC\n", &[], None);
        assert!(err.unwrap_err().to_string().starts_with("line 3 repeats"));
        let table = "\u{feff}id\tname\tseq\nx\tt1\tAAAA\ny\tt1\tCCCC\n";
        let err = parse_marked_tag_table(table, &[], None)
            .unwrap_err()
            .to_string();
        assert!(
            err.starts_with("line 3 repeats tag ID \"t1\" from line 2"),
            "{err}"
        );
    }

    #[test]
    fn test_parse_tag_table_ids_differing_only_by_case_are_distinct() {
        let set = parse_tag_table("id\tseq\ns1\tAAAA\nS1\tCCCC\n", &[], None)
            .unwrap()
            .0;
        assert_eq!(set.resolve("s1"), Some(0));
        assert_eq!(set.resolve("S1"), Some(1));
    }

    #[test]
    fn test_load_tag_file_rejects_a_repeated_id() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("tags.tsv");
        std::fs::write(&path, "id\tseq\ns1\tAAAA\ns1\tCCCC\n").unwrap();
        let err = format!("{:#}", load_tag_file(&path).unwrap_err());
        assert!(
            err.ends_with("line 3 repeats tag ID \"s1\" from line 2; each tag needs its own ID (pool tags with `--sample NAME=GROUP::ID1,ID2`)"),
            "{err}"
        );
    }

    #[test]
    fn test_byte_order_mark_is_stripped() {
        for table in [
            "\u{feff}id\tseq\tcell\r\nt1\tACGT\tx\r\n",
            "\u{feff}# comment\nid\tseq\tcell\nt1\tACGT\tx\n",
            "\u{feff}cell\tid\tseq\nx\tt1\tACGT\n",
        ] {
            let (set, columns) = parse_marked_tag_table(table, &["cell"], None).unwrap();
            assert_eq!(set.entries[0].id, "t1");
            assert_eq!(set.entries[0].seq, "ACGT");
            assert_eq!(columns["cell"], vec!["x"]);
        }
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("tags.tsv");
        std::fs::write(&path, "\u{feff}id\tseq\nt1\tACGT\n").unwrap();
        assert_eq!(load_tag_file(&path).unwrap().entries[0].id, "t1");

        let err = parse_marked_tag_table("\u{feff}cell\tid\tseq\nx\tt1\tACGT\n", &["no"], None);
        assert_eq!(
            err.unwrap_err().to_string(),
            "no column \"no\"; the columns are: cell, id, seq"
        );
    }

    #[test]
    fn test_byte_order_mark_never_changes_a_table_that_parses_with_it() {
        for table in [
            "\u{feff}id\tname\tseq\nx\tt1\tACGT\n",
            "\u{feff}sub_sample\tid\tseq\nx\tt1\tACGT\n",
            "\u{feff}# note\tid\tseq\nx\tt1\tACGT\n",
        ] {
            let (set, _) = parse_marked_tag_table(table, &[], None).unwrap();
            assert_eq!(
                set.entries,
                vec![TagEntry {
                    id: "t1".to_string(),
                    seq: "ACGT".to_string(),
                    sub_sample: None,
                }]
            );
        }
    }

    /// The (id, seq, sub_sample) of each tag a table holds, or its error.
    fn rows_of(
        table: &str,
        wanted: &[&str],
    ) -> Result<Vec<(String, String, Option<String>)>, String> {
        let (set, _) =
            parse_marked_tag_table(table, wanted, None).map_err(|err| format!("{err:#}"))?;
        Ok(set
            .entries
            .into_iter()
            .map(|entry| (entry.id, entry.seq, entry.sub_sample))
            .collect())
    }

    fn tag(id: &str, seq: &str) -> (String, String, Option<String>) {
        (id.to_string(), seq.to_string(), None)
    }

    #[test]
    fn test_parse_tag_table_reads_line_endings_blanks_and_comments() {
        let cases = [
            (
                "id\tseq\r\nt1\tACGT\r\r\nt2\tCCGG\r",
                vec![tag("t1", "ACGT"), tag("t2", "CCGG")],
            ),
            ("id\tseq\n\r\nt1\tACGT\n\r", vec![tag("t1", "ACGT")]),
            ("id\tseq\nt1\tAC\rGT\n", vec![tag("t1", "AC\rGT")]),
            (
                "\u{a0}\nid\tseq\n\u{3000}# note\n\u{b}\u{c}\nt1\tACGT\n \t \n\t\t\n",
                vec![tag("t1", "ACGT")],
            ),
            (
                "id\tseq\n  #t0\tAAAA\n\t# t9\tCCCC\n\u{a0}#x\nt#1\tACGT\n#\n",
                vec![tag("t#1", "ACGT")],
            ),
            (
                "id\tseq\n \u{a0}t1\u{3000} \t ACGT\u{85}\nt\u{a0}1\tCC\nt 1\tGG\n",
                vec![tag("t1", "ACGT"), tag("t\u{a0}1", "CC"), tag("t 1", "GG")],
            ),
            (
                "id\tseq\tsub_sample\nt1\tACGT\nt2\tCCGG\t lib \textra\nt3\tGG\t\u{a0}\n",
                vec![
                    tag("t1", "ACGT"),
                    (
                        "t2".to_string(),
                        "CCGG".to_string(),
                        Some("lib".to_string()),
                    ),
                    tag("t3", "GG"),
                ],
            ),
            (
                "seq\tid\nACGT\tt1\n\u{a0}CC\t t2\n",
                vec![tag("t1", "ACGT"), tag("t2", "CC")],
            ),
        ];
        for (table, expected) in cases {
            assert_eq!(rows_of(table, &[]), Ok(expected), "{table:?}");
        }
    }

    #[test]
    fn test_parse_tag_table_reports_the_first_error_by_line() {
        let repeat = |line: usize, id: &str, first: usize| {
            format!(
                "line {line} repeats tag ID {id:?} from line {first}; each tag needs its own ID \
                 (pool tags with `--sample NAME=GROUP::ID1,ID2`)"
            )
        };
        let unprintable = "line 2: value \"\u{e9}\" in column \"cell\" may hold only printable \
                           ASCII and spaces";
        let cases: [(&str, &[&str], String); 14] = [
            (
                "",
                &[],
                "tag file is empty (a header row is required)".into(),
            ),
            (
                "# only\n\n \n",
                &[],
                "tag file is empty (a header row is required)".into(),
            ),
            (
                "id\tseq\n# none\n\n",
                &[],
                "tag file has a header but no tag rows".into(),
            ),
            (
                "id\tseq\n  #t1\tACGT\n",
                &[],
                "tag file has a header but no tag rows".into(),
            ),
            (
                "id\tseq\rt1\tACGT\r",
                &[],
                "tag file has no sequence column (expected one of: seq, sequence, barcode)".into(),
            ),
            (
                "# c\n\nid\tseq\n\nt1\tACGT\n# x\nt2\n",
                &[],
                "line 7 is missing its sequence column".into(),
            ),
            (
                "id\tseq\nt1\tAAAA\nt2\tCCCC\nt1\tGGGG\nt3\n",
                &[],
                repeat(4, "t1", 2),
            ),
            (
                "id\tseq\nt1\tAAAA\nt2\nt1\tGGGG\n",
                &[],
                "line 3 is missing its sequence column".into(),
            ),
            (
                "id\tseq\nt1\tAAAA\n\tCCCC\nt1\tGGGG\n",
                &[],
                "line 3 has an empty id or sequence".into(),
            ),
            (
                "seq\tid\n\tt1\n",
                &[],
                "line 2 has an empty id or sequence".into(),
            ),
            (
                "id\tseq\tcell\nt1\tAAAA\tok\nt1\tCCCC\t\u{e9}\n",
                &["cell"],
                repeat(3, "t1", 2),
            ),
            (
                "id\tseq\tcell\nt1\tAAAA\t\u{e9}\nt1\tCCCC\tok\n",
                &["cell"],
                unprintable.into(),
            ),
            ("id\tseq\n t1\tAAAA\nt1 \tCCCC\n", &[], repeat(3, "t1", 2)),
            (
                "id\tseq\na\tA\nb\tC\nb\tG\na\tT\na\tA\n",
                &[],
                repeat(4, "b", 3),
            ),
        ];
        for (table, wanted, expected) in cases {
            assert_eq!(rows_of(table, wanted), Err(expected), "{table:?}");
        }
        let err = rows_of("id\tseq\nx\tA\ny\tC\nx\tG\nx\tT\ny\tA\n", &[]).unwrap_err();
        assert_eq!(err, repeat(4, "x", 2));
    }

    /// A table read as `str::lines` reads it, with every row split and a map of the IDs seen.
    fn plain_reading(text: &str, wanted: &[&str]) -> Result<(TagSet, TagColumns), String> {
        fn rows(text: &str) -> impl Iterator<Item = (usize, &str)> {
            text.lines()
                .map(|line| line.trim_end_matches('\r'))
                .enumerate()
                .map(|(index, line)| (index + 1, line))
                .filter(|(_, line)| !line.trim().is_empty() && !line.trim_start().starts_with('#'))
        }
        fn read(text: &str, wanted: &[&str]) -> Result<(TagSet, TagColumns)> {
            let mut rows = rows(text);
            let (_, header) = rows
                .next()
                .context("tag file is empty (a header row is required)")?;
            let (id_col, seq_col, sub_sample_col) = header_columns(header)?;
            let mut values = wanted
                .iter()
                .map(|&name| {
                    Ok((
                        name,
                        find_wanted_column(header, name, id_col, seq_col)?,
                        vec![],
                    ))
                })
                .collect::<Result<Vec<(&str, usize, Vec<String>)>>>()?;
            let mut entries = Vec::new();
            let mut id_lines: HashMap<&str, usize> = HashMap::new();
            for (line, row) in rows {
                let cells: Vec<&str> = row.split('\t').collect();
                let id = cell(&cells, id_col)
                    .with_context(|| format!("line {line} is missing its id column"))?;
                let seq = cell(&cells, seq_col)
                    .with_context(|| format!("line {line} is missing its sequence column"))?;
                if id.is_empty() || seq.is_empty() {
                    bail!("line {line} has an empty id or sequence");
                }
                if let Some(first) = id_lines.insert(id, line) {
                    bail!(
                        "line {line} repeats tag ID {id:?} from line {first}; each tag needs its \
                         own ID (pool tags with `--sample NAME=GROUP::ID1,ID2`)"
                    );
                }
                let sub_sample = sub_sample_col
                    .and_then(|c| cell(&cells, c))
                    .filter(|s| !s.is_empty())
                    .map(str::to_string);
                for (name, index, column) in &mut values {
                    let value = match *index == id_col {
                        true => Some(id),
                        false => cells.get(*index).map(|cell| cell.trim_matches(' ')),
                    };
                    let value = match value.filter(|value| !value.is_empty()) {
                        Some(value) if !is_column_value(value) => bail!(
                            "line {line}: value {value:?} in column {name:?} may hold only \
                             printable ASCII and spaces"
                        ),
                        Some(value) => value,
                        None => seq,
                    };
                    column.push(value.to_string());
                }
                entries.push(TagEntry {
                    id: id.to_string(),
                    seq: seq.to_string(),
                    sub_sample,
                });
            }
            if entries.is_empty() {
                bail!("tag file has a header but no tag rows");
            }
            let values = values
                .into_iter()
                .map(|(name, _, column)| (name.to_string(), column))
                .collect();
            Ok((TagSet { entries }, values))
        }
        let resolves = rows(text)
            .next()
            .is_some_and(|(_, header)| header_columns(header).is_ok());
        let read = match text.strip_prefix(BYTE_ORDER_MARK) {
            Some(unmarked) if !resolves => read(unmarked, wanted),
            _ => read(text, wanted),
        };
        read.map_err(|err| format!("{err:#}"))
    }

    struct Rng(u64);

    impl Rng {
        fn below(&mut self, n: usize) -> usize {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) % n as u64) as usize
        }

        fn pick<'a>(&mut self, items: &[&'a str]) -> &'a str {
            items[self.below(items.len())]
        }
    }

    /// A random tag table and columns to keep, with about one row in `noise` drawn from cells that may be refused.
    fn random_table(rng: &mut Rng, rows: usize, noise: usize) -> (String, Vec<&'static str>) {
        const BLANKS: &[&str] = &[
            "",
            " ",
            "\t",
            "\u{a0}",
            "\u{3000}",
            "\u{b}\u{c}",
            "\r",
            "\t\r",
        ];
        const COMMENTS: &[&str] = &[
            "#",
            "# note",
            "  # note",
            "\t#x",
            "\u{a0}#x",
            "\u{3000}# x\ty",
        ];
        const HEADERS: &[&[&str]] = &[
            &["id", "seq"],
            &["seq", "id"],
            &["name", "barcode", "sub_sample"],
            &["Cell", "id", "seq", "note"],
            &["sample_id", "sequence", "Note"],
            &[" ID ", "Seq\u{a0}", "cell"],
            &["sub_sample", "id", "seq", "x", "x"],
            &["id", "tag", "seq"],
            &["id", "note"],
        ];
        const IDS: &[&str] = &[
            "t1",
            "t2",
            "T1",
            " t1",
            "t2 ",
            "\u{a0}t3",
            "t3\u{3000}",
            "t 1",
            "t\u{a0}1",
            "",
            " ",
            "#t",
            "\u{e9}",
        ];
        const SEQS: &[&str] = &["ACGT", "acgu", " GGTT ", "\u{a0}CC", "AC\rGT", ""];
        const VALUES: &[&str] = &[
            "x", "", " a b ", "ok", " lib2 ", "\u{a0}", "\u{e9}", "a\u{b}b",
        ];
        const ENDINGS: &[&str] = &["\n", "\n", "\n", "\r\n", "\r\r\n"];
        const WANTED: &[&str] = &["cell", "note", "id", "NAME", "tag", "seq", "nope", "x"];
        let mut text = String::new();
        if rng.below(8) == 0 {
            text.push(BYTE_ORDER_MARK);
        }
        let mut lines = Vec::new();
        let header = HEADERS[rng.below(HEADERS.len())];
        lines.push(header.join("\t"));
        for row in 0..rows {
            match rng.below(10) {
                0 => lines.push(rng.pick(BLANKS).to_string()),
                1 => lines.push(rng.pick(COMMENTS).to_string()),
                _ => {}
            }
            let noisy = rng.below(noise) == 0;
            let mut cells: Vec<String> = header
                .iter()
                .map(|column| match column.trim().to_lowercase().as_str() {
                    "id" | "name" | "sample_id" | "tag" if noisy => rng.pick(IDS).to_string(),
                    "id" | "name" | "sample_id" | "tag" => format!("r{row}"),
                    "seq" | "sequence" | "barcode" if noisy => rng.pick(SEQS).to_string(),
                    "seq" | "sequence" | "barcode" => rng.pick(&SEQS[..5]).to_string(),
                    _ if noisy => rng.pick(VALUES).to_string(),
                    _ => rng.pick(&VALUES[..6]).to_string(),
                })
                .collect();
            match rng.below(12 * noise) {
                0 => cells.truncate(rng.below(cells.len())),
                1 => cells.push(rng.pick(VALUES).to_string()),
                _ => {}
            }
            lines.push(cells.join("\t"));
        }
        for (at, line) in lines.iter().enumerate() {
            text.push_str(line);
            if at + 1 < lines.len() {
                text.push_str(rng.pick(ENDINGS));
            }
        }
        text.push_str(["", "\n", "\r", "\r\n"][rng.below(4)]);
        let wanted = (0..rng.below(3))
            .map(|_| rng.pick(WANTED))
            .collect::<BTreeSet<_>>();
        (text, wanted.into_iter().collect())
    }

    #[test]
    fn test_parse_tag_table_agrees_with_a_plain_reading_on_random_tables() {
        let mut rng = Rng(0x7ab1e5);
        let pools: Vec<ThreadPool> = [2, 3, 8]
            .map(|threads| {
                ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .unwrap()
            })
            .into();
        let (mut read, mut refused) = (0, 0);
        for trial in 0..3000 {
            let (rows, noise) = match trial % 100 {
                0 => (5_000 + rng.below(20_000), 2_000 + rng.below(20_000)),
                _ => (rng.below(30), 1 + rng.below(40)),
            };
            let (text, wanted) = random_table(&mut rng, rows, noise);
            let plain = plain_reading(&text, &wanted);
            let parsed = |pool| {
                parse_marked_tag_table(&text, &wanted, pool).map_err(|err| format!("{err:#}"))
            };
            assert_eq!(parsed(None), plain, "{text:?} {wanted:?}");
            for pool in &pools {
                let threads = pool.current_num_threads();
                assert_eq!(
                    parsed(Some(pool)),
                    plain,
                    "{threads} threads: {text:?} {wanted:?}"
                );
            }
            read += usize::from(plain.is_ok());
            refused += usize::from(plain.is_err());
        }
        assert!(
            read > 300 && refused > 300,
            "{read} read, {refused} refused"
        );
    }

    #[test]
    fn test_parse_tag_table_finds_the_first_repeated_id_among_many() {
        let mut table = String::from("id\tseq\n");
        for row in 0..30_000 {
            table.push_str(&format!(
                "r{}\tACGT\n",
                row % 29_000 + usize::from(row == 29_500)
            ));
        }
        let pool = ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        for pool in [None, Some(&pool)] {
            let err = parse_tag_table(&table, &[], pool).unwrap_err().to_string();
            assert!(
                err.starts_with("line 29002 repeats tag ID \"r0\" from line 2;"),
                "{err}"
            );
        }
        let mut table = String::from("id\tseq\n");
        for row in 0..30_000 {
            let id = match row {
                20_000 => "r7".to_string(),
                25_000 => "r3".to_string(),
                row => format!("r{row}"),
            };
            table.push_str(&format!("{id}\tACGT\n"));
        }
        for pool in [None, Some(&pool)] {
            let err = parse_tag_table(&table, &[], pool).unwrap_err().to_string();
            assert!(
                err.starts_with("line 20002 repeats tag ID \"r7\" from line 9;"),
                "{err}"
            );
        }
    }
}
