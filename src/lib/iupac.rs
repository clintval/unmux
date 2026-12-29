//! IUPAC degeneracy validation for tag groups: a combinatorial-explosion guard
//! (warn plus a hard cap) and a mode-aware check for two tags that one read can
//! match together. Matching itself uses sassy's native `Iupac` alphabet with no
//! expansion; this module reads the degenerate codes as base sets only to
//! validate the tag set up front, so a barcode that explodes combinatorially or
//! two barcodes that one read can match are caught before a run rather than
//! silently mis-assigning records. It also provides the base-level IUPAC
//! primitives ([`complement`], [`reverse_complement`]) shared by extraction,
//! input parsing, and tag correction.

use std::borrow::Cow;
use std::cell::Cell;
use std::cmp::{Ordering, Reverse};
use std::collections::HashMap;
use std::iter::once;
use std::ops::Range;
use std::sync::atomic::{self, AtomicUsize};

use anyhow::{Result, bail};
use rayon::prelude::*;
use rayon::{ThreadPool, ThreadPoolBuilder};
use smallvec::SmallVec;

use crate::grammar::{Anchor, Dist, MatchMode};

/// Warn when one tag expands to at least this many concrete sequences; a
/// barcode this degenerate (six fully-degenerate positions is already 4096) is
/// almost always a mistake.
const TAG_DEGEN_WARN: u64 = 4096;
/// Reject a single tag that expands beyond this: it is not a barcode.
const TAG_DEGEN_CAP: u64 = 1 << 20;
/// Warn / reject on the sequences a group's ambiguity codes add past one per
/// tag, so a keeplist of plain tags is never limited by its size.
const GROUP_DEGEN_WARN: u64 = 100_000;
const GROUP_DEGEN_CAP: u64 = 10_000_000;

/// The colliding pairs a group warns about one by one.
const LISTED_PAIRS: usize = 10;
/// The colliding pairs a group counts; past them, only the pairs that would
/// still be refused are looked for.
const COUNTED_PAIRS: usize = 1_000;
/// What `mode=nearest` does with a read that two tags match.
const UNASSIGNED: &str =
    "mode=nearest leaves ambiguous reads unassigned unless delta separates them";
/// What an explicit `mode=all` does with a read that two tags match.
const TIE_BREAK: &str = "with mode=all such a read goes to one of the tags by tie-break";
/// The advice for `mode=all` tags that one read can match only through an indel.
const NEAREST: &str = "remove mode=all to leave such reads unassigned (recommended)";
/// The most cells a table of one tag's alignments within another may hold; a
/// pair that needs a larger one is taken to collide through an indel.
const TABLE_CELLS: usize = 1 << 20;
/// The most cells the tables of one group may hold in all; past them, a pair
/// that needs a table is taken to collide through an indel.
const GROUP_CELLS: usize = 1 << 27;
/// Why a pair taken to collide gives no bases that match both tags.
const TOO_COSTLY: &str = "(too costly to compare exactly under this indel budget)";

thread_local! {
    /// The cells left for the tables of the group checked on this thread, kept
    /// here so that the comparison every pair goes through takes no budget.
    static CELLS_LEFT: Cell<usize> = const { Cell::new(GROUP_CELLS) };
}
/// The most pairs compared one by one for two tags that one read matches with
/// zero errors before a refusal; plain tags of one length are looked up instead.
const EXACT_PAIRS: usize = 1 << 20;
/// The fewest tags a group needs for its check to be spread across threads.
const PARALLEL_TAGS: usize = 1 << 12;
/// The rows compared together ahead of the count while it may still stop, doubling each batch.
const FIRST_BATCH: usize = 1 << 8;

/// The 4-bit ACGT membership mask for an IUPAC code (A=1, C=2, G=4, T=8). A
/// byte that is not a recognized code maps to 0, so it matches nothing and
/// never overlaps another tag.
pub(crate) const fn mask(base: u8) -> u8 {
    match base.to_ascii_uppercase() {
        b'A' => 0b0001,
        b'C' => 0b0010,
        b'G' => 0b0100,
        b'T' | b'U' => 0b1000,
        b'R' => 0b0101, // A G
        b'Y' => 0b1010, // C T
        b'S' => 0b0110, // C G
        b'W' => 0b1001, // A T
        b'K' => 0b1100, // G T
        b'M' => 0b0011, // A C
        b'B' => 0b1110, // C G T
        b'D' => 0b1101, // A G T
        b'H' => 0b1011, // A C T
        b'V' => 0b0111, // A C G
        b'N' => 0b1111,
        _ => 0,
    }
}

/// The number of concrete ACGT sequences a tag expands to: the product of its
/// per-position option counts, saturating so a long degenerate tag cannot
/// overflow.
pub fn degeneracy(seq: &[u8]) -> u64 {
    seq.iter().fold(1u64, |acc, &b| {
        acc.saturating_mul(mask(b).count_ones().max(1) as u64)
    })
}

/// The [`mask`] of every byte.
const SETS: [u8; 256] = {
    let mut sets = [0; 256];
    let mut byte = 0;
    while byte < 256 {
        sets[byte] = mask(byte as u8);
        byte += 1;
    }
    sets
};

/// Whether each base of `seq` stands for one base at most, so that it adds no sequences.
fn unambiguous(seq: &[u8]) -> bool {
    seq.iter()
        .all(|&base| SETS[usize::from(base)].count_ones() <= 1)
}

/// How a group searches records for its tags, which decides whether one read
/// can match two of them.
#[derive(Debug, Clone, Copy)]
pub struct Search {
    /// The error budget each tag is matched within.
    pub dist: Dist,
    /// How matches within the budget are accepted, or `None` when the group
    /// leaves it to the default, `mode=nearest`.
    pub mode: Option<MatchMode>,
    /// The window edge each tag is pinned to, or `None` to let tags slide.
    pub anchor: Option<Anchor>,
    /// Whether tags also match the reverse-complement strand.
    pub both_strands: bool,
    /// The widest the search window can be, or `None` when nothing bounds it.
    pub window: Option<usize>,
}

/// Validate one group's tags. Returns soft warnings (the caller logs them); an
/// explosion past the hard cap or a disqualifying collision is a fail-fast
/// error.
///
/// Two tags collide when one read can match both at one place: some bases, no
/// longer than the search window, that the first tag matches end to end within
/// `dist` and the second matches within (at their start under `anchor=5p`, at
/// their end under `anchor=3p`), either tag taken first, and the second also
/// reverse-complemented when `bothStrands` is set. Each tag keeps its own
/// substitution, indel, and total caps, and the message gives bases checked to
/// match both, without an indel when that is enough; a pair whose table of
/// alignments would hold more than `TABLE_CELLS` cells, or more than the
/// group has left of `GROUP_CELLS`, is taken to collide through an indel
/// instead.
/// A collision with zero errors always fails, before any other refusal, and
/// points at `bothStrands` when only opposite strands match.
/// One that needs no indel fails under `mode=all`, which would assign such
/// reads by tie-break. The rest are warnings, under `mode=nearest`, the
/// default, or `mode=all`: the first pairs are listed and the rest counted up
/// to a limit, past which only collisions that would fail are looked for, and
/// under `mode=all` a last warning recommends removing it. Truncated matches
/// (`partial5`/`partial3`) are not considered.
/// Pairs of plain tags of one length that fail the first bounds of [`collision`] are not compared.
/// A group of thousands of tags is checked across `threads`, with the verdict of one thread.
pub fn validate_group(
    name: &str,
    seqs: &[Vec<u8>],
    search: &Search,
    threads: usize,
) -> Result<Vec<String>> {
    let pool = (threads > 1 && seqs.len() >= PARALLEL_TAGS)
        .then(|| ThreadPoolBuilder::new().num_threads(threads).build().ok())
        .flatten();
    let pool = pool.as_ref();
    let (mut warnings, added) = match pool {
        Some(pool) => {
            let size = seqs.len().div_ceil(8 * pool.current_num_threads());
            let chunks: Vec<Result<(Vec<String>, u64)>> = pool.install(|| {
                seqs.par_chunks(size)
                    .map(|chunk| expansions(name, chunk))
                    .collect()
            });
            let mut merged = (Vec::new(), 0u64);
            for chunk in chunks {
                let (warnings, added) = chunk?;
                merged.0.extend(warnings);
                merged.1 = merged.1.saturating_add(added);
            }
            merged
        }
        None => expansions(name, seqs)?,
    };
    let tags = match seqs.len() {
        1 => "1 tag".to_string(),
        count => format!("{count} tags"),
    };
    if added > GROUP_DEGEN_CAP {
        bail!(
            "group `{name}`: ambiguity codes add {added} sequences to its {tags}, over the {GROUP_DEGEN_CAP} cap"
        );
    }
    if added > GROUP_DEGEN_WARN {
        warnings.push(format!(
            "group `{name}`: ambiguity codes add {added} sequences to its {tags} (consider tightening the degenerate positions)"
        ));
    }

    let likely = Likely::new(seqs, search, pool);
    compare(name, seqs, search, warnings, GROUP_CELLS, likely, pool).0
}

/// The warnings for highly degenerate tags and the sequences they add, failing on an all-N tag or one past the cap.
fn expansions(name: &str, seqs: &[Vec<u8>]) -> Result<(Vec<String>, u64)> {
    let mut warnings = Vec::new();
    let mut added: u64 = 0;
    for seq in seqs.iter().filter(|seq| !unambiguous(seq)) {
        let d = degeneracy(seq);
        added = added.saturating_add(d - 1);
        let shown = String::from_utf8_lossy(seq);
        // An all-`N` tag matches any sequence of its length: it is a
        // fixed-length positional span, not a barcode. Reject it (regardless of
        // length, so a short `NNNN` that slips under the degeneracy cap is
        // still caught) and point at location-based slicing.
        if !seq.is_empty() && seq.iter().all(|&b| mask(b) == 0b1111) {
            bail!(
                "group `{name}`: tag `{shown}` is all-N (it matches any {} bases), which is a \
                 fixed-length span, not a barcode; slice it with a location window \
                 (loc=file:start:stop) or an anchored extract (@group+offset:len) instead",
                seq.len()
            );
        }
        if d > TAG_DEGEN_CAP {
            bail!(
                "group `{name}`: tag `{shown}` expands to {d} sequences, over the {TAG_DEGEN_CAP} cap (too degenerate to be a barcode)"
            );
        }
        if d > TAG_DEGEN_WARN {
            warnings.push(format!(
                "group `{name}`: tag `{shown}` is highly degenerate ({d} expansions)"
            ));
        }
    }
    Ok((warnings, added))
}

/// Compare a group's pairs in order, all or those `likely` picks, with `cells` for its tables, across any `pool`.
fn compare(
    name: &str,
    seqs: &[Vec<u8>],
    search: &Search,
    warnings: Vec<String>,
    cells: usize,
    likely: Option<Likely>,
    pool: Option<&ThreadPool>,
) -> (Result<Vec<String>>, Vec<(usize, usize)>) {
    let mut tally = Tally::new(name, seqs, search, warnings);
    CELLS_LEFT.set(cells);
    let visited = match pool {
        Some(pool) => tally.across(likely, pool),
        None => {
            let mut tags = Tags::new(seqs, search.both_strands);
            if likely
                .as_ref()
                .is_none_or(|likely| !likely.loose.is_empty())
            {
                tags.fill(None);
            }
            tally.serially(0, likely, &mut tags, &mut 0)
        }
    };
    let found = std::mem::take(&mut tally.found);
    (visited.and_then(|()| tally.finish()), found)
}

/// The pairs of one group's tags found to collide so far, and what they give.
struct Tally<'a> {
    name: &'a str,
    seqs: &'a [Vec<u8>],
    search: &'a Search,
    shape: Shape,
    substitutions: Search,
    exact_only: Search,
    budget: String,
    colliding: usize,
    compared: usize,
    warnings: Vec<String>,
    found: Vec<(usize, usize)>,
}

impl<'a> Tally<'a> {
    fn new(name: &'a str, seqs: &'a [Vec<u8>], search: &'a Search, warnings: Vec<String>) -> Self {
        let subs = search.dist.mismatch.min(search.dist.total);
        let substitutions = Search {
            dist: Dist {
                mismatch: subs,
                indel: 0,
                total: subs,
            },
            ..*search
        };
        let exact_only = Search {
            dist: Dist::default(),
            ..*search
        };
        Tally {
            name,
            seqs,
            search,
            shape: Shape::of(search.anchor),
            substitutions,
            exact_only,
            budget: dist_spec(&search.dist),
            colliding: 0,
            compared: 0,
            warnings,
            found: Vec::new(),
        }
    }

    fn nearest(&self) -> bool {
        self.search.mode != Some(MatchMode::All)
    }

    /// The search a pair is compared under once `colliding` pairs collide: the group's own until [`COUNTED_PAIRS`] do.
    fn checked_at(&self, colliding: usize) -> &Search {
        match (colliding < COUNTED_PAIRS, self.nearest()) {
            (true, _) => self.search,
            (false, true) => &self.exact_only,
            (false, false) => &self.substitutions,
        }
    }

    fn checked(&self) -> &Search {
        self.checked_at(self.colliding)
    }

    /// Whether pairs are still compared under the group's own search.
    fn counting(&self) -> bool {
        self.colliding < COUNTED_PAIRS
    }

    /// Compare each row's pairs from `from` on in order, building every tag once pairs outnumber the tags.
    fn serially(
        &mut self,
        from: usize,
        mut likely: Option<Likely>,
        tags: &mut Tags,
        paired: &mut usize,
    ) -> Result<()> {
        let rows = self.seqs.len();
        let mut seen = Seen::default();
        for i in from..rows {
            let at = likely
                .as_mut()
                .map(|likely| likely.plan(Reach::of(self.checked()), None));
            let partners = Partners::of(i, likely.as_ref().zip(at), &mut seen, rows);
            if partners.is_empty() {
                continue;
            }
            *paired += partners.len();
            if *paired > rows {
                tags.fill(None);
            }
            let row = self.row(i, self.colliding, partners, tags);
            self.apply(i, row, tags)?;
        }
        Ok(())
    }

    /// Compare rows ahead across `pool`, then apply them in order, comparing again any row whose pairs could differ.
    fn across(&mut self, mut likely: Option<Likely>, pool: &ThreadPool) -> Result<()> {
        let rows = self.seqs.len();
        let mut tags = Tags::new(self.seqs, self.search.both_strands);
        if likely
            .as_ref()
            .is_none_or(|likely| !likely.loose.is_empty())
        {
            tags.fill(Some(pool));
        }
        let (mut next, mut batch, mut paired) = (0, FIRST_BATCH, 0);
        let mut left = CELLS_LEFT.get();
        let mut seen = Seen::default();
        while next < rows {
            let counting = self.counting();
            let colliding = self.colliding;
            let at = likely
                .as_mut()
                .map(|likely| likely.plan(Reach::of(self.checked()), Some(pool)));
            let pairs = likely.as_ref().zip(at);
            let end = match counting {
                true => rows.min(next.saturating_add(batch)),
                false => rows,
            };
            batch = batch.saturating_mul(2);
            let pieces = self.ahead(next..end, colliding, pairs, &tags, pool);
            next = end;
            for piece in pieces {
                let (i, row) = match piece {
                    Piece::Quiet {
                        partners, cells, ..
                    } if cells <= left => {
                        left -= cells;
                        paired += partners;
                        continue;
                    }
                    Piece::Quiet { from, .. } => {
                        CELLS_LEFT.set(left);
                        return self.serially(from, likely, &mut tags, &mut paired);
                    }
                    Piece::Loud(i, row) if row.cells > left => {
                        CELLS_LEFT.set(left);
                        return self.serially(i, likely, &mut tags, &mut paired);
                    }
                    Piece::Loud(i, row) => (i, row),
                    Piece::Skipped(from) => {
                        next = from;
                        break;
                    }
                };
                let settled = !counting
                    || colliding == self.colliding
                    || self.colliding + row.collided() < COUNTED_PAIRS;
                let row = match settled {
                    true => {
                        left -= row.cells;
                        row
                    }
                    false => {
                        CELLS_LEFT.set(left);
                        let partners = Partners::of(i, pairs, &mut seen, rows);
                        let row = self.row(i, self.colliding, partners, &tags);
                        left = CELLS_LEFT.get();
                        row
                    }
                };
                paired += row.partners;
                if let Err(refusal) = self.apply(i, row, &tags) {
                    CELLS_LEFT.set(left);
                    return Err(refusal);
                }
                if self.counting() != counting {
                    next = i + 1;
                    break;
                }
            }
            if paired > rows {
                tags.fill(Some(pool));
            }
        }
        CELLS_LEFT.set(left);
        Ok(())
    }

    /// The rows compared across `pool` as if `colliding` pairs collided before each, with cells to spare.
    fn ahead(
        &self,
        rows: Range<usize>,
        colliding: usize,
        pairs: Option<(&Likely, usize)>,
        tags: &Tags,
        pool: &ThreadPool,
    ) -> Vec<Piece> {
        let refused = AtomicUsize::new(usize::MAX);
        let size = rows.len().div_ceil(8 * pool.current_num_threads()).max(1);
        let chunks: Vec<Range<usize>> = rows
            .clone()
            .step_by(size)
            .map(|from| from..rows.end.min(from + size))
            .collect();
        let pieces: Vec<Vec<Piece>> = pool.install(|| {
            chunks
                .into_par_iter()
                .map(|chunk| self.chunk(chunk, colliding, pairs, tags, &refused))
                .collect()
        });
        pieces.into_iter().flatten().collect()
    }

    /// The rows of one chunk compared as [`Tally::ahead`] compares them.
    fn chunk(
        &self,
        rows: Range<usize>,
        colliding: usize,
        pairs: Option<(&Likely, usize)>,
        tags: &Tags,
        refused: &AtomicUsize,
    ) -> Vec<Piece> {
        let mut pieces = Vec::new();
        let mut seen = Seen::default();
        let (mut from, mut partners, mut cells) = (rows.start, 0, 0);
        for i in rows {
            if i > refused.load(atomic::Ordering::Relaxed) {
                pieces.push(Piece::Quiet {
                    from,
                    partners,
                    cells,
                });
                pieces.push(Piece::Skipped(i));
                return pieces;
            }
            CELLS_LEFT.set(usize::MAX);
            let listed = Partners::of(i, pairs, &mut seen, self.seqs.len());
            let mut row = self.row(i, colliding, listed, tags);
            row.cells = usize::MAX - CELLS_LEFT.get();
            if row.found.is_empty() {
                partners += row.partners;
                cells += row.cells;
                continue;
            }
            if row.collided() < row.found.len() {
                refused.fetch_min(i, atomic::Ordering::Relaxed);
            }
            pieces.push(Piece::Quiet {
                from,
                partners,
                cells,
            });
            pieces.push(Piece::Loud(i, row));
            (from, partners, cells) = (i + 1, 0, 0);
        }
        pieces.push(Piece::Quiet {
            from,
            partners,
            cells,
        });
        pieces
    }

    /// Compare row `i` with its partners as if `colliding` pairs collided before it, stopping at a refused pair.
    fn row(&self, i: usize, colliding: usize, partners: Partners, tags: &Tags) -> Row {
        let mut row = Row {
            partners: partners.len(),
            ..Row::default()
        };
        if row.partners == 0 {
            return row;
        }
        let strands = tags.get(i);
        let mut collided = 0;
        for j in partners.iter() {
            let checked = self.checked_at(colliding + collided);
            let Some(judged) = self.judge((i, j), &strands, &tags.get(j), checked) else {
                continue;
            };
            let refused = !matches!(judged, Judged::Collides { .. });
            collided += usize::from(!refused);
            row.found.push((j, judged));
            if refused {
                break;
            }
        }
        row
    }

    /// What one read matching both tags of a pair under `checked` gives, or `None` if none can.
    fn judge(
        &self,
        (i, j): (usize, usize),
        a: &Strands,
        b: &Strands,
        checked: &Search,
    ) -> Option<Judged> {
        let (name, seqs, shape) = (self.name, self.seqs, self.shape);
        let strands = a.1.as_deref().zip(b.1.as_deref());
        let (a, b) = (&*a.0, &*b.0);
        let found = collision(a, b, strands, checked, shape)?;
        let plain = match self.search.dist.indel {
            0 => None,
            _ => collision(a, b, strands, &self.substitutions, shape),
        };
        let needs_indel = self.search.dist.indel > 0 && plain.is_none();
        let found = plain.unwrap_or(found);
        let (a_s, b_s) = (
            String::from_utf8_lossy(&seqs[i]),
            String::from_utf8_lossy(&seqs[j]),
        );
        let bases = found.bases.as_deref().map(String::from_utf8_lossy);
        let strand = if found.flipped {
            ", one on each strand"
        } else {
            ""
        };
        if found.exact {
            let found = collision(a, b, None, &self.exact_only, shape).unwrap_or(found);
            return Some(Judged::Exact(indistinguishable(
                name, &seqs[i], &seqs[j], &found,
            )));
        }
        let (verb, witness) = match bases {
            Some(bases) => ("can", format!("(the bases `{bases}` match both{strand})")),
            None => ("may", TOO_COSTLY.to_string()),
        };
        let budget = &self.budget;
        let overlap = format!(
            "group `{name}`: tags `{a_s}` and `{b_s}` {verb} both match one read within dist={budget} {witness}"
        );
        if !self.nearest() && !needs_indel {
            return Some(Judged::Tie(overlap));
        }
        Some(Judged::Collides {
            overlap,
            compared: found.bases.is_some(),
        })
    }

    /// Count the pairs of row `i` that collide, in order, failing at one that is refused.
    fn apply(&mut self, i: usize, row: Row, tags: &Tags) -> Result<()> {
        for (j, judged) in row.found {
            self.found.push((i, j));
            match judged {
                Judged::Collides { overlap, compared } => {
                    self.colliding += 1;
                    self.compared += usize::from(compared);
                    if self.colliding <= LISTED_PAIRS {
                        let consequence = self.consequence();
                        self.warnings.push(format!("{overlap}; {consequence}"));
                    }
                }
                Judged::Exact(refusal) => bail!("{refusal}"),
                Judged::Tie(overlap) => {
                    let (name, seqs) = (self.name, self.seqs);
                    let exact = exact_pair(seqs, tags, &self.exact_only, self.shape, EXACT_PAIRS);
                    if let Some((i, j, found)) = exact {
                        bail!("{}", indistinguishable(name, &seqs[i], &seqs[j], &found));
                    }
                    bail!(
                        "{overlap}; with mode=all this silently mis-assigns reads: separate the tags, lower dist, or remove mode=all to leave such reads unassigned, with warnings that list the colliding pairs"
                    );
                }
            }
        }
        Ok(())
    }

    /// What the group's mode does with a read that two tags match.
    fn consequence(&self) -> &'static str {
        match self.nearest() {
            true => UNASSIGNED,
            false => TIE_BREAK,
        }
    }

    /// The warnings once every pair is compared.
    fn finish(self) -> Result<Vec<String>> {
        let (nearest, consequence) = (self.nearest(), self.consequence());
        let Tally {
            name,
            budget,
            colliding,
            compared,
            mut warnings,
            ..
        } = self;
        let complete = colliding < COUNTED_PAIRS;
        let pairs = |count: usize, kind: &str| {
            let at_least = if complete { "" } else { "at least " };
            let noun = if count == 1 { "pair" } else { "pairs" };
            format!("{at_least}{count} {kind}{noun}")
        };
        let verb = if compared == colliding { "can" } else { "may" };
        if colliding > LISTED_PAIRS {
            let stopped = match complete {
                true => String::new(),
                false => format!(" (counting stopped at {COUNTED_PAIRS})"),
            };
            warnings.push(format!(
                "group `{name}`: {}{stopped} of tags {verb} both match one read within dist={budget}; {consequence}",
                pairs(colliding - LISTED_PAIRS, "more ")
            ));
        }
        if !nearest && colliding > 0 {
            warnings.push(format!(
                "group `{name}`: {} of tags {verb} match one read only through an indel; {NEAREST}",
                pairs(colliding, "")
            ));
        }
        Ok(warnings)
    }
}

/// One tag and, under `bothStrands`, its reverse complement.
type Strands<'a> = (Cow<'a, Tag>, Option<Cow<'a, Tag>>);

/// A group's tags and their reverse complements, built up front or for each pair compared.
struct Tags<'a> {
    seqs: &'a [Vec<u8>],
    both_strands: bool,
    forward: Vec<Tag>,
    flipped: Vec<Tag>,
}

impl<'a> Tags<'a> {
    fn new(seqs: &'a [Vec<u8>], both_strands: bool) -> Self {
        Tags {
            seqs,
            both_strands,
            forward: Vec::new(),
            flipped: Vec::new(),
        }
    }

    /// Build every tag now, across `pool` when there is one.
    fn fill(&mut self, pool: Option<&ThreadPool>) {
        if !self.forward.is_empty() {
            return;
        }
        let seqs = self.seqs;
        let built = |build: fn(&[u8]) -> Tag| -> Vec<Tag> {
            match pool {
                Some(pool) => pool.install(|| seqs.par_iter().map(|seq| build(seq)).collect()),
                None => seqs.iter().map(|seq| build(seq)).collect(),
            }
        };
        self.forward = built(Tag::new);
        if self.both_strands {
            self.flipped = built(Tag::flipped);
        }
    }

    fn get(&self, i: usize) -> Strands<'_> {
        let seq = &self.seqs[i];
        let flipped = self
            .both_strands
            .then(|| held(&self.flipped, i, || Tag::flipped(seq)));
        (held(&self.forward, i, || Tag::new(seq)), flipped)
    }
}

/// The tag built up front at `i`, or else one built now.
fn held(built: &[Tag], i: usize, build: impl FnOnce() -> Tag) -> Cow<'_, Tag> {
    built
        .get(i)
        .map_or_else(|| Cow::Owned(build()), Cow::Borrowed)
}

/// The tags after a row that it is compared with, in order.
enum Partners {
    Later(Range<usize>),
    Listed(Vec<usize>),
}

impl Partners {
    /// The partners of row `i` of `rows`: those that `pairs` finds, or every later tag.
    fn of(i: usize, pairs: Option<(&Likely, usize)>, seen: &mut Seen, rows: usize) -> Self {
        match pairs {
            Some((likely, at)) => Partners::Listed(likely.partners(i, at, seen)),
            None => Partners::Later(i + 1..rows),
        }
    }

    fn len(&self) -> usize {
        match self {
            Partners::Later(later) => later.len(),
            Partners::Listed(listed) => listed.len(),
        }
    }

    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    fn iter(&self) -> impl Iterator<Item = usize> + '_ {
        let (later, listed) = match self {
            Partners::Later(later) => (later.clone(), &[][..]),
            Partners::Listed(listed) => (0..0, listed.as_slice()),
        };
        later.chain(listed.iter().copied())
    }
}

/// The pairs of one row that one read can match, up to one refused, with its partners and the table cells it drew.
#[derive(Default)]
struct Row {
    partners: usize,
    cells: usize,
    found: Vec<(usize, Judged)>,
}

impl Row {
    /// The pairs found that are counted rather than refused.
    fn collided(&self) -> usize {
        let counted = |(_, judged): &&(usize, Judged)| matches!(judged, Judged::Collides { .. });
        self.found.iter().filter(counted).count()
    }
}

/// What one pair that one read can match gives.
enum Judged {
    /// A pair warned about, with its warning and whether bases matching both were found.
    Collides { overlap: String, compared: bool },
    /// The refusal of a pair that one read matches with zero errors.
    Exact(String),
    /// A pair that one read matches without an indel under `mode=all`, which is refused.
    Tie(String),
}

/// What comparing a chunk of rows ahead gives, in order.
enum Piece {
    /// Rows from `from` on whose pairs no read can match, with the partners and cells they drew.
    Quiet {
        from: usize,
        partners: usize,
        cells: usize,
    },
    /// A row with pairs that one read can match.
    Loud(usize, Row),
    /// The rows from here on, skipped after a row with a refused pair.
    Skipped(usize),
}

/// The tags met while gathering one row's partners, as bits that are cleared after each row.
#[derive(Default)]
struct Seen(Vec<u64>);

impl Seen {
    /// Whether tag `j` of `count` is met for the first time, marking it met.
    fn meet(&mut self, j: u32, count: usize) -> bool {
        if self.0.is_empty() {
            self.0 = vec![0; count.div_ceil(64)];
        }
        let (word, bit) = (j as usize / 64, 1u64 << (j % 64));
        let first = self.0[word] & bit == 0;
        self.0[word] |= bit;
        first
    }

    fn forget(&mut self, j: u32) {
        self.0[j as usize / 64] &= !(1u64 << (j % 64));
    }
}

/// What two plain tags of one length share when [`collision`] finds them a read or fills a table.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Reach {
    Substitutions(usize),
    Edits(usize, usize),
}

impl Reach {
    /// The bounds that [`ungapped`] or [`gapped`] set for a search.
    fn of(search: &Search) -> Self {
        let twice = |edits: usize| edits.saturating_mul(2);
        match search.dist.indel {
            0 => Reach::Substitutions(twice(search.dist.mismatch)),
            indel => Reach::Edits(twice(search.dist.total), twice(indel)),
        }
    }

    fn most(self) -> usize {
        match self {
            Reach::Substitutions(most) | Reach::Edits(most, _) => most,
        }
    }

    /// Whether the plain tag of probe `other` is within reach of the row tag `row`.
    fn admits(self, row: &Sides, other: &Probe, len: usize, shape: Shape) -> bool {
        match self {
            Reach::Substitutions(most) => {
                let within = |code| differ(code, other.code) <= most;
                within(row.forward.code) || row.flipped.is_some_and(|flipped| within(flipped.code))
            }
            Reach::Edits(most, gaps) => {
                let forward = &row.forward;
                let mirrored = Shape {
                    free_start: shape.free_end,
                    free_end: shape.free_start,
                };
                let holds = |outer: &Probe, inner: &Probe, shape| {
                    outer.holds(inner, len, shape, most, gaps)
                };
                let opposite = |flipped: Probe| {
                    holds(&flipped, other, mirrored) || holds(other, &flipped, shape)
                };
                holds(forward, other, shape)
                    || holds(other, forward, shape)
                    || row.flipped.is_some_and(opposite)
            }
        }
    }
}

/// A plain ACGT tag of 1 to 32 bases as two bits per base, the first base lowest.
fn packed(seq: &[u8]) -> Option<u64> {
    if seq.is_empty() || seq.len() > 32 {
        return None;
    }
    seq.iter().rev().try_fold(0, |code, &base| {
        let set = SETS[usize::from(base)];
        (set.count_ones() == 1).then(|| code << 2 | u64::from(set.trailing_zeros()))
    })
}

/// The `count` bases from `from` of a packed tag.
fn bases(code: u64, from: usize, count: usize) -> u64 {
    let kept = u64::MAX.checked_shr(64 - 2 * count as u32).unwrap_or(0);
    code >> (2 * from) & kept
}

/// The reverse complement of a packed tag of `len` bases.
fn flipped_code(code: u64, len: usize) -> u64 {
    (0..len).fold(0, |flipped, at| flipped << 2 | (3 - bases(code, at, 1)))
}

/// How many bases two packed tags of one length differ at.
fn differ(a: u64, b: u64) -> usize {
    let apart = a ^ b;
    ((apart | apart >> 1) & 0x5555_5555_5555_5555).count_ones() as usize
}

/// A packed plain tag with the count of each base and its distinct 3-grams.
#[derive(Clone, Copy, Default)]
struct Probe {
    code: u64,
    grams: u64,
    counts: [u8; 4],
    loose: u8,
}

impl Probe {
    fn new(code: u64, len: usize) -> Self {
        let mut probe = Probe {
            code,
            ..Probe::default()
        };
        for at in 0..len {
            probe.counts[bases(code, at, 1) as usize] += 1;
        }
        let windows = len.saturating_sub(2);
        for at in 0..windows {
            probe.grams |= 1 << bases(code, at, 3);
        }
        probe.loose = (windows - probe.grams.count_ones() as usize) as u8;
        probe
    }

    /// Whether `inner` aligns within this tag in `budget` edits, as [`gapped`] finds.
    fn holds(&self, inner: &Probe, len: usize, shape: Shape, budget: usize, gaps: usize) -> bool {
        let short = |base: usize| usize::from(inner.counts[base].saturating_sub(self.counts[base]));
        let held = (inner.grams & self.grams).count_ones() as usize + usize::from(inner.loose);
        (0..4).map(short).sum::<usize>() <= budget
            && held.saturating_add(budget.saturating_mul(3)) >= len.saturating_sub(2)
            && self.bands(inner, len, gaps, budget)
            && self.aligns(inner, len, shape, budget)
    }

    /// Whether `inner` aligns within this tag in `budget` edits, by the same Myers loop as [`edits_within`].
    fn aligns(&self, inner: &Probe, len: usize, shape: Shape, budget: usize) -> bool {
        let mut sites = [0u64; 4];
        for at in 0..len {
            sites[bases(inner.code, at, 1) as usize] |= 1 << at;
        }
        let met = (0..len).map(|at| sites[bases(self.code, at, 1) as usize]);
        myers_within(met, len, shape, budget)
    }

    /// Whether `gaps + 1` diagonals pair all but `budget` bases of `inner`, as [`covered`] finds.
    fn bands(&self, inner: &Probe, len: usize, gaps: usize, budget: usize) -> bool {
        let gaps = gaps.min(2 * len);
        if gaps > 8 {
            return true;
        }
        let ones = |count: usize| bases(0x5555_5555_5555_5555, 0, count);
        let met: SmallVec<[u64; 17]> = (0..=2 * gaps)
            .map(|at| {
                let (shifted, kept) = match at.checked_sub(gaps) {
                    Some(ahead) => (self.code >> (2 * ahead), ones(len.saturating_sub(ahead))),
                    None => (self.code << (2 * (gaps - at)), ones(len) & !ones(gaps - at)),
                };
                let apart = inner.code ^ shifted;
                !(apart | apart >> 1) & kept
            })
            .collect();
        met.windows(gaps + 1).any(|band| {
            let paired = band
                .iter()
                .fold(0, |paired, &met| paired | met)
                .count_ones() as usize;
            len - paired <= budget
        })
    }
}

/// The probe of a row tag and, under `bothStrands`, of its reverse complement.
struct Sides {
    forward: Probe,
    flipped: Option<Probe>,
}

/// The pairs worth comparing in a group with plain ACGT tags of one length.
struct Likely {
    len: usize,
    both_strands: bool,
    shape: Shape,
    codes: Vec<u64>,
    members: Vec<u32>,
    loose: Vec<usize>,
    probes: Vec<Probe>,
    plans: Vec<(Reach, Option<Grams>)>,
}

impl Likely {
    /// The pairs worth comparing, or `None` when fewer than two tags are plain ACGT of one length.
    fn new(seqs: &[Vec<u8>], search: &Search, pool: Option<&ThreadPool>) -> Option<Self> {
        if u32::try_from(seqs.len()).is_err() {
            return None;
        }
        let codes: Vec<Option<u64>> = match pool {
            Some(pool) => pool.install(|| seqs.par_iter().map(|seq| packed(seq)).collect()),
            None => seqs.iter().map(|seq| packed(seq)).collect(),
        };
        let mut lengths = [0usize; 33];
        for (seq, code) in seqs.iter().zip(&codes) {
            lengths[seq.len().min(32)] += usize::from(code.is_some());
        }
        let len = (1..=32).max_by_key(|&len| (lengths[len], Reverse(len)))?;
        if lengths[len] < 2 {
            return None;
        }
        let plain = |&i: &usize| codes[i].is_some() && seqs[i].len() == len;
        let (members, loose, codes) = match pool {
            Some(pool) => pool.install(|| {
                let tags = 0..seqs.len();
                let members = tags.clone().into_par_iter().filter(plain);
                let loose = tags.into_par_iter().filter(|i| !plain(i)).collect();
                let codes = codes.par_iter().map(|code| code.unwrap_or_default());
                (members.map(|i| i as u32).collect(), loose, codes.collect())
            }),
            None => {
                let (members, loose): (Vec<usize>, Vec<usize>) = (0..seqs.len()).partition(plain);
                let codes = codes.iter().map(|code| code.unwrap_or_default()).collect();
                (
                    members.into_iter().map(|i| i as u32).collect(),
                    loose,
                    codes,
                )
            }
        };
        Some(Likely {
            len,
            both_strands: search.both_strands,
            shape: Shape::of(search.anchor),
            codes,
            members,
            loose,
            probes: Vec::new(),
            plans: Vec::new(),
        })
    }

    /// The tags after `i` that might collide with it under the reach of plan `at`, in order.
    fn partners(&self, i: usize, at: usize, seen: &mut Seen) -> Vec<usize> {
        if self.loose.binary_search(&i).is_ok() {
            return (i + 1..self.codes.len()).collect();
        }
        let mut partners = self.near(i, at, seen);
        let after = self.loose.partition_point(|&j| j <= i);
        partners.extend_from_slice(&self.loose[after..]);
        partners.sort();
        partners
    }

    /// Where the plan for `reach` is kept, made across any `pool` the first time it is needed.
    fn plan(&mut self, reach: Reach, pool: Option<&ThreadPool>) -> usize {
        if let Some(at) = self.plans.iter().position(|&(seen, _)| seen == reach) {
            return at;
        }
        if matches!(reach, Reach::Edits(..)) && self.probes.is_empty() {
            let len = self.len;
            let probe = |&code: &u64| Probe::new(code, len);
            self.probes = match pool {
                Some(pool) => pool.install(|| self.codes.par_iter().map(probe).collect()),
                None => self.codes.iter().map(probe).collect(),
            };
        }
        let grams = Grams::plan(
            reach,
            self.len,
            &self.codes,
            &self.members,
            self.both_strands,
            pool,
        );
        self.plans.push((reach, grams));
        self.plans.len() - 1
    }

    /// The plain tags after `i` within the reach of plan `at`, found by shared blocks when those narrow them enough.
    fn near(&self, i: usize, at: usize, seen: &mut Seen) -> Vec<usize> {
        let (reach, plan) = (self.plans[at].0, &self.plans[at].1);
        let (len, shape, codes, row) = (self.len, self.shape, &self.codes, i as u32);
        let side = |code| match reach {
            Reach::Edits(..) => Probe::new(code, len),
            Reach::Substitutions(_) => Probe {
                code,
                ..Probe::default()
            },
        };
        let sides = Sides {
            forward: side(codes[i]),
            flipped: self.both_strands.then(|| side(flipped_code(codes[i], len))),
        };
        let admits = |j: usize| {
            let other = match reach {
                Reach::Edits(..) => self.probes[j],
                Reach::Substitutions(_) => side(codes[j]),
            };
            reach.admits(&sides, &other, len, shape)
        };
        let later = &self.members[i - self.loose.partition_point(|&j| j < i) + 1..];
        if let Some(grams) = plan {
            let keys = once(sides.forward).chain(sides.flipped);
            let runs: SmallVec<[&[u32]; 8]> = keys
                .flat_map(|side| grams.lookups(side.code))
                .map(|(from, key)| grams.get(from, key, codes))
                .map(|tags| &tags[tags.partition_point(|&j| j <= row)..])
                .collect();
            if 2 * runs.iter().map(|run| run.len()).sum::<usize>() <= later.len() {
                if let [run] = runs.as_slice() {
                    return run
                        .iter()
                        .map(|&j| j as usize)
                        .filter(|&j| admits(j))
                        .collect();
                }
                let mut near = Vec::new();
                for &j in runs.iter().flat_map(|run| run.iter()) {
                    if seen.meet(j, codes.len()) && admits(j as usize) {
                        near.push(j as usize);
                    }
                }
                for &j in runs.iter().flat_map(|run| run.iter()) {
                    seen.forget(j);
                }
                near.sort_unstable();
                return near;
            }
        }
        later
            .iter()
            .map(|&j| j as usize)
            .filter(|&j| admits(j))
            .collect()
    }
}

/// How often each base is at each position among `members`, from at most 2^16 of them taken evenly.
fn base_shares(codes: &[u64], members: &[u32], len: usize) -> Vec<[f64; 4]> {
    let step = members.len().div_ceil(1 << 16).max(1);
    let mut counts = vec![[0u32; 4]; len];
    let mut taken = 0u32;
    for &tag in members.iter().step_by(step) {
        for (at, count) in counts.iter_mut().enumerate() {
            count[bases(codes[tag as usize], at, 1) as usize] += 1;
        }
        taken += 1;
    }
    let share = |count: u32| f64::from(count) / f64::from(taken.max(1));
    counts.iter().map(|count| count.map(share)).collect()
}

/// The least total cost of `blocks` disjoint blocks of `q` bases, and their leftmost starts.
fn cheapest(cost: &[f64], blocks: usize, q: usize) -> (f64, Vec<usize>) {
    let len = cost.len() + q - 1;
    let mut least = vec![vec![f64::INFINITY; len + 1]; blocks + 1];
    least[0].fill(0.0);
    for k in 1..=blocks {
        for end in 1..=len {
            let taken = match end >= q {
                true => least[k - 1][end - q] + cost[end - q],
                false => f64::INFINITY,
            };
            least[k][end] = least[k][end - 1].min(taken);
        }
    }
    let (mut k, mut end, mut starts) = (blocks, len, Vec::with_capacity(blocks));
    while k > 0 {
        if least[k][end] == least[k][end - 1] {
            end -= 1;
        } else {
            starts.push(end - q);
            (end, k) = (end - q, k - 1);
        }
    }
    starts.reverse();
    (least[blocks][len], starts)
}

/// Plain tags of one length by their bases at the positions a reach's blocks are looked up at.
struct Grams {
    reach: Reach,
    len: usize,
    q: usize,
    starts: Vec<usize>,
    columns: Vec<Option<Column>>,
}

impl Grams {
    /// The blocks placed where tags differ most, or `None` if each tag would still find a quarter.
    fn plan(
        reach: Reach,
        len: usize,
        codes: &[u64],
        members: &[u32],
        both_strands: bool,
        pool: Option<&ThreadPool>,
    ) -> Option<Self> {
        let blocks = reach.most().checked_add(1)?;
        let shares = base_shares(codes, members, len);
        let flipped: Vec<[f64; 4]> = shares
            .iter()
            .rev()
            .map(|&[a, c, g, t]| [t, g, c, a])
            .collect();
        let sides: Vec<&[[f64; 4]]> = once(&shares[..])
            .chain(both_strands.then_some(&flipped[..]))
            .collect();
        let count = members.len() as f64;
        let found = |side: &[[f64; 4]], at: usize, from: usize, q: usize| {
            let meet = |t: usize| {
                (0..4)
                    .map(|base| side[at + t][base] * shares[from + t][base])
                    .sum::<f64>()
            };
            count * (0..q).map(meet).product::<f64>()
        };
        let mut best: Option<(f64, usize, Vec<usize>)> = None;
        for q in (1..=len / blocks).rev() {
            let last = len - q;
            let lookups = |side: &[[f64; 4]], at: usize| match reach {
                Reach::Substitutions(_) => found(side, at, at, q),
                Reach::Edits(most, _) => (at.saturating_sub(most)..=last.min(at + most))
                    .map(|shifted| found(side, shifted, at, q) + found(side, at, shifted, q))
                    .sum(),
            };
            let cost: Vec<f64> = (0..=last)
                .map(|at| sides.iter().map(|side| lookups(side, at)).sum())
                .collect();
            let (total, starts) = cheapest(&cost, blocks, q);
            if best.as_ref().is_none_or(|&(least, ..)| total < least) {
                best = Some((total, q, starts));
            }
        }
        let (total, q, starts) = best?;
        let grams = Grams {
            reach,
            len,
            q,
            starts,
            columns: (0..=len - q).map(|_| None).collect(),
        };
        (4.0 * total <= count).then(|| grams.indexed(codes, members, pool))
    }

    /// These blocks with a column for each position they are looked up at, built across any `pool`.
    fn indexed(mut self, codes: &[u64], members: &[u32], pool: Option<&ThreadPool>) -> Self {
        let mut froms: Vec<usize> = self.lookups(0).iter().map(|&(from, _)| from).collect();
        froms.sort_unstable();
        froms.dedup();
        let q = self.q;
        let column = |&from: &usize| (from, Column::new(members, codes, from, q, pool));
        let columns: Vec<(usize, Column)> = match pool {
            Some(pool) => pool.install(|| froms.par_iter().map(column).collect()),
            None => froms.iter().map(column).collect(),
        };
        for (from, column) in columns {
            self.columns[from] = Some(column);
        }
        self
    }

    /// The positions and bases looked up for the tags within reach of the tag of bases `code`.
    fn lookups(&self, code: u64) -> SmallVec<[(usize, u64); 4]> {
        let (q, last) = (self.q, self.len - self.q);
        let blocks = self.starts.iter().copied();
        match self.reach {
            Reach::Substitutions(_) => blocks.map(|at| (at, bases(code, at, q))).collect(),
            Reach::Edits(most, _) => blocks
                .flat_map(|at| {
                    (at.saturating_sub(most)..=last.min(at + most)).flat_map(move |shifted| {
                        [(at, bases(code, shifted, q)), (shifted, bases(code, at, q))]
                    })
                })
                .collect(),
        }
    }

    /// The tags whose `q` bases from `from` are `key`, in order.
    fn get(&self, from: usize, key: u64, codes: &[u64]) -> &[u32] {
        self.columns[from]
            .as_ref()
            .map_or(&[], |column| column.get(key, codes))
    }
}

/// Plain tags sorted by the `q` bases they hold from one position, indexed by their leading bits.
struct Column {
    from: usize,
    q: usize,
    shift: u32,
    starts: Vec<u32>,
    tags: Vec<u32>,
}

impl Column {
    /// The members, which are in order, sorted across any `pool` by their bases here and then by position.
    fn new(
        members: &[u32],
        codes: &[u64],
        from: usize,
        q: usize,
        pool: Option<&ThreadPool>,
    ) -> Self {
        let bits = 2 * q as u32;
        let shift = bits - bits.min(members.len().max(2).ilog2());
        let key = |tag: u32| bases(codes[tag as usize], from, q);
        let lead = |tag: u32| (key(tag) >> shift) as usize;
        let mut starts = vec![0u32; (1 << (bits - shift)) + 1];
        // Sorting across threads pays where the serial scatter would fall across many leads.
        let sorted = members.len() >= PARALLEL_TAGS && bits - shift > 16;
        let summed = |starts: &mut [u32]| {
            for at in 1..starts.len() {
                starts[at] += starts[at - 1];
            }
        };
        let tags = match pool {
            Some(pool) if sorted && bits <= 32 => {
                let keyed = pool.install(|| {
                    let mut keyed: Vec<u64> = members
                        .par_iter()
                        .map(|&tag| key(tag) << 32 | u64::from(tag))
                        .collect();
                    keyed.par_sort_unstable();
                    keyed
                });
                for &keyed in &keyed {
                    starts[(keyed >> 32 >> shift) as usize + 1] += 1;
                }
                summed(&mut starts);
                pool.install(|| keyed.into_par_iter().map(|keyed| keyed as u32).collect())
            }
            Some(pool) if sorted => {
                let keyed = pool.install(|| {
                    let mut keyed: Vec<(u64, u32)> =
                        members.par_iter().map(|&tag| (key(tag), tag)).collect();
                    keyed.par_sort_unstable();
                    keyed
                });
                for &(key, _) in &keyed {
                    starts[(key >> shift) as usize + 1] += 1;
                }
                summed(&mut starts);
                pool.install(|| keyed.into_par_iter().map(|(_, tag)| tag).collect())
            }
            _ => {
                for &tag in members {
                    starts[lead(tag) + 1] += 1;
                }
                summed(&mut starts);
                let mut next = starts.clone();
                let mut tags = vec![0u32; members.len()];
                for &tag in members {
                    let slot = &mut next[lead(tag)];
                    tags[*slot as usize] = tag;
                    *slot += 1;
                }
                if shift > 0 {
                    for run in starts.windows(2) {
                        let run = &mut tags[run[0] as usize..run[1] as usize];
                        run.sort_unstable_by_key(|&tag| (key(tag), tag));
                    }
                }
                tags
            }
        };
        Column {
            from,
            q,
            shift,
            starts,
            tags,
        }
    }

    /// The tags whose bases here are `key`, in order.
    fn get(&self, key: u64, codes: &[u64]) -> &[u32] {
        let lead = (key >> self.shift) as usize;
        let run = &self.tags[self.starts[lead] as usize..self.starts[lead + 1] as usize];
        if self.shift == 0 {
            return run;
        }
        let bases_of = |tag: &u32| bases(codes[*tag as usize], self.from, self.q);
        let from = run.partition_point(|tag| bases_of(tag) < key);
        let to = run.partition_point(|tag| bases_of(tag) <= key);
        &run[from..to]
    }
}

/// Two tags, by index, that one read matches with zero errors, with their
/// overlap on one strand when they have one. Plain ACGT tags of one length that
/// fit the window match that way only when equal or, under `bothStrands`,
/// reverse complements, so they are looked up by sequence; other sets are
/// compared pair by pair, up to `limit` pairs.
fn exact_pair(
    seqs: &[Vec<u8>],
    tags: &Tags,
    exact_only: &Search,
    shape: Shape,
    limit: usize,
) -> Option<(usize, usize, Overlap)> {
    let compare = |(i, j): (usize, usize)| {
        let ((a, flipped_a), (b, flipped_b)) = (tags.get(i), tags.get(j));
        let strands = flipped_a.as_deref().zip(flipped_b.as_deref());
        let found = collision(&a, &b, None, exact_only, shape)
            .or_else(|| collision(&a, &b, strands, exact_only, shape))?;
        Some((i, j, found))
    };
    if looked_up(seqs, exact_only.window) {
        return equal_pair(seqs, exact_only.both_strands).and_then(compare);
    }
    (0..seqs.len())
        .flat_map(|i| (i + 1..seqs.len()).map(move |j| (i, j)))
        .take(limit)
        .find_map(compare)
}

/// Whether `seqs` are all plain ACGT of one length that fits `window`.
fn looked_up(seqs: &[Vec<u8>], window: Option<usize>) -> bool {
    let Some(len) = seqs.first().map(Vec::len) else {
        return false;
    };
    let plain =
        |seq: &Vec<u8>| seq.len() == len && seq.iter().all(|&base| mask(base).count_ones() == 1);
    window.is_none_or(|width| width >= len) && seqs.iter().all(plain)
}

/// The first of `seqs` equal to an earlier one or, with `both_strands`, to its
/// reverse complement, by index after that earlier one.
fn equal_pair(seqs: &[Vec<u8>], both_strands: bool) -> Option<(usize, usize)> {
    fn canonical(seq: &[u8]) -> Cow<'_, [u8]> {
        match seq.iter().all(|base| b"ACGT".contains(base)) {
            true => Cow::Borrowed(seq),
            false => seq
                .iter()
                .map(|&base| match base.to_ascii_uppercase() {
                    b'U' => b'T',
                    base => base,
                })
                .collect(),
        }
    }
    let mut seen: HashMap<Cow<'_, [u8]>, usize> = HashMap::with_capacity(seqs.len());
    for (j, seq) in seqs.iter().enumerate() {
        let forward = canonical(seq);
        let mut back = Vec::new();
        if both_strands {
            back.extend_from_slice(&forward);
            reverse_complement(&mut back);
        }
        let earlier = seen.get(&*forward).or_else(|| match both_strands {
            true => seen.get(back.as_slice()),
            false => None,
        });
        if let Some(&i) = earlier {
            return Some((i, j));
        }
        seen.insert(forward, j);
    }
    None
}

/// The refusal for two tags that one read matches with zero errors, which
/// points at `bothStrands` when only opposite strands match.
fn indistinguishable(name: &str, a: &[u8], b: &[u8], found: &Overlap) -> String {
    let (a_s, b_s) = (String::from_utf8_lossy(a), String::from_utf8_lossy(b));
    let bases = String::from_utf8_lossy(found.bases.as_deref().unwrap_or_default());
    if !found.flipped {
        return format!(
            "group `{name}`: tags `{a_s}` and `{b_s}` are indistinguishable (the bases `{bases}` match both with zero errors); remove one or make them distinct"
        );
    }
    let plain = a.iter().chain(b).all(|&base| mask(base).count_ones() == 1);
    let relation = match (a.len().cmp(&b.len()), plain) {
        (Ordering::Equal, true) => {
            format!("tags `{a_s}` and `{b_s}` are reverse complements of each other")
        }
        (Ordering::Equal, false) => {
            format!("tags `{a_s}` and `{b_s}` each match the other's reverse complement")
        }
        (order, _) => {
            let (short, long) = match order {
                Ordering::Less => (&a_s, &b_s),
                _ => (&b_s, &a_s),
            };
            let within = if plain { "lies" } else { "matches" };
            format!("tag `{short}` {within} within the reverse complement of `{long}`")
        }
    };
    format!(
        "group `{name}`: {relation} (the bases `{bases}` match both with zero errors, one on each strand), so bothStrands=true cannot tell them apart; drop bothStrands to match each tag on the forward strand only, or remove one of them"
    )
}

/// The `dist` attribute as written, leaving out the fields at their defaults.
fn dist_spec(dist: &Dist) -> String {
    let Dist {
        mismatch,
        indel,
        total,
    } = *dist;
    match (indel, total) {
        (0, total) if total == mismatch => mismatch.to_string(),
        (indel, total) if total == mismatch + indel => format!("{mismatch}:{indel}"),
        _ => format!("{mismatch}:{indel}:{total}"),
    }
}

/// A tag's IUPAC base sets, with the positions meeting each set as bits in
/// words of 64 positions, and its 3-grams: the concrete ones as bits, the
/// windows that may match more than those, and the 3-grams it can hold.
#[derive(Clone)]
struct Tag {
    masks: Vec<u8>,
    sites: Vec<[u64; 16]>,
    concrete: [u32; 4],
    admitting: [u32; 4],
    empty: u32,
    windows: usize,
    grams: u64,
    loose: usize,
    holds: u64,
}

impl Tag {
    fn new(seq: &[u8]) -> Self {
        let masks: Vec<u8> = seq.iter().map(|&base| mask(base)).collect();
        let mut sites = vec![[0u64; 16]; masks.len().div_ceil(64)];
        let (mut concrete, mut admitting) = ([0; 4], [0; 4]);
        for (at, &set) in masks.iter().enumerate() {
            for (meets, bits) in sites[at / 64].iter_mut().enumerate() {
                if usize::from(set) & meets != 0 {
                    *bits |= 1 << (at % 64);
                }
            }
            for (base, count) in admitting.iter_mut().enumerate() {
                *count += u32::from(set >> base & 1);
            }
            if set.count_ones() == 1 {
                concrete[set.trailing_zeros() as usize] += 1;
            }
        }
        let (mut grams, mut kept, mut wild) = (0u64, 0, 0);
        for window in masks.windows(3).filter(|window| !window.contains(&0)) {
            if window.iter().any(|set| set.count_ones() > 1) {
                wild += 1;
            } else {
                let code = window
                    .iter()
                    .fold(0, |code, set| code << 2 | set.trailing_zeros());
                grams |= 1 << code;
                kept += 1;
            }
        }
        let degenerate = masks.iter().any(|set| set.count_ones() > 1);
        Self {
            empty: masks.iter().map(|&set| u32::from(set == 0)).sum(),
            sites,
            windows: masks.len().saturating_sub(2),
            loose: wild + kept - grams.count_ones() as usize,
            holds: if degenerate { u64::MAX } else { grams },
            grams,
            masks,
            concrete,
            admitting,
        }
    }

    /// The reverse complement of `seq` as a tag.
    fn flipped(seq: &[u8]) -> Self {
        let mut seq = seq.to_vec();
        reverse_complement(&mut seq);
        Tag::new(&seq)
    }

    fn len(&self) -> usize {
        self.masks.len()
    }

    /// The positions meeting each set, when the tag fits one word.
    fn word(&self) -> Option<&[u64; 16]> {
        match self.sites.as_slice() {
            [sites] => Some(sites),
            _ => None,
        }
    }

    /// The 64 positions from `from` on that meet `set`, as bits, with none
    /// outside the tag.
    fn bits(&self, set: usize, from: isize) -> u64 {
        let word = |at: isize| {
            let sites = usize::try_from(at).ok().and_then(|at| self.sites.get(at));
            sites.map_or(0, |sites| sites[set])
        };
        let (at, shift) = (from.div_euclid(64), from.rem_euclid(64) as u32);
        word(at) >> shift | word(at + 1).checked_shl(64 - shift).unwrap_or(0)
    }
}

/// Where one tag may sit within the bases another tag spans: anywhere, or
/// pinned at their start or their end.
#[derive(Clone, Copy)]
struct Shape {
    free_start: bool,
    free_end: bool,
}

impl Shape {
    const PINNED: Shape = Shape {
        free_start: false,
        free_end: false,
    };

    fn of(anchor: Option<Anchor>) -> Self {
        Shape {
            free_start: anchor != Some(Anchor::FivePrime),
            free_end: anchor != Some(Anchor::ThreePrime),
        }
    }
}

/// How uneven and how large two tags' error counts are, then how long the
/// bases are; smaller is a clearer example of a read that matches both.
type Spread = (usize, usize, usize);

/// Bases one read can carry that two tags both match.
struct Overlap {
    /// The bases, or `None` when the tags were too costly to compare exactly
    /// and are taken to collide through an indel.
    bases: Option<Vec<u8>>,
    exact: bool,
    flipped: bool,
    spread: Spread,
}

impl Overlap {
    /// Two tags taken to collide, ranked behind any overlap with bases.
    fn unchecked() -> Self {
        Overlap {
            bases: None,
            exact: false,
            flipped: false,
            spread: (usize::MAX, usize::MAX, usize::MAX),
        }
    }
}

/// The overlap of two tags over the orders and strands the search allows,
/// preferring one with zero errors, then the most even one.
fn collision(
    a: &Tag,
    b: &Tag,
    flipped: Option<(&Tag, &Tag)>,
    search: &Search,
    shape: Shape,
) -> Option<Overlap> {
    let symmetric = search.dist.indel == 0 && a.len() == b.len();
    let (flipped_a, flipped_b) = flipped.unzip();
    let orders = [
        Some((a, b, false)),
        (!symmetric).then_some((b, a, false)),
        flipped_b.map(|flipped_b| (a, flipped_b, true)),
        flipped_a
            .filter(|_| !symmetric)
            .map(|flipped_a| (b, flipped_a, true)),
    ];
    orders
        .into_iter()
        .flatten()
        .filter_map(|(outer, inner, flipped)| {
            overlap(outer, inner, search, shape).map(|found| Overlap { flipped, ..found })
        })
        .min_by_key(|found| (!found.exact, found.spread))
}

/// Bases that `outer` matches end to end and `inner` matches within, checked
/// against the budget.
fn overlap(outer: &Tag, inner: &Tag, search: &Search, shape: Shape) -> Option<Overlap> {
    let dist = &search.dist;
    let reach = outer.len() + dist.indel;
    let longest = search.window.map_or(reach, |width| width.min(reach));
    if inner.len() == 0 || inner.len().max(outer.len()) > longest + dist.indel {
        return None;
    }
    let found = match dist.indel {
        0 => ungapped(outer, inner, dist, shape, longest)?,
        _ => match gapped(outer, inner, dist, shape, longest)? {
            Gapped::Found(found) => found,
            Gapped::TooLarge => return Some(Overlap::unchecked()),
        },
    };
    let bases = found.bases(outer, inner);
    let fits = aligns(&outer.masks, &bases, dist, Shape::PINNED)
        && aligns(&inner.masks, &bases, dist, shape);
    fits.then_some(Overlap {
        bases: Some(bases),
        exact: found.exact,
        flipped: false,
        spread: found.spread,
    })
}

/// One column of an alignment of an inner tag within an outer one, by outer
/// and inner position: an outer base outside the inner tag, a pair, an outer
/// base the inner tag lacks, and an inner base the outer tag lacks.
#[derive(Clone, Copy)]
enum Step {
    Flank(usize),
    Pair(usize, usize),
    Skip(usize),
    Extra(usize),
}

/// The disjoint pairs, skipped outer bases, and extra inner bases charged to
/// the outer tag; the rest are charged to the inner one.
#[derive(Clone, Copy)]
struct Split {
    subs: usize,
    skipped: usize,
    extra: usize,
}

/// An alignment of an inner tag within an outer one and how its edits split.
struct Candidate {
    steps: Vec<Step>,
    split: Split,
    spread: Spread,
    exact: bool,
}

impl Candidate {
    /// The bases where each edit counts against only the tag it is charged to.
    fn bases(&self, outer: &Tag, inner: &Tag) -> Vec<u8> {
        let Split {
            mut subs,
            mut skipped,
            mut extra,
        } = self.split;
        let mut bases = Vec::with_capacity(outer.len() + extra);
        for &step in &self.steps {
            match step {
                Step::Flank(p) => bases.push(base(outer.masks[p])),
                Step::Pair(p, j) => {
                    let (x, y) = (outer.masks[p], inner.masks[j]);
                    let set = if x & y != 0 {
                        x & y
                    } else if subs > 0 {
                        subs -= 1;
                        y
                    } else {
                        x
                    };
                    bases.push(base(set));
                }
                Step::Skip(_) if skipped > 0 => skipped -= 1,
                Step::Skip(p) => bases.push(base(outer.masks[p])),
                Step::Extra(j) if extra > 0 => {
                    extra -= 1;
                    bases.push(base(inner.masks[j]));
                }
                Step::Extra(_) => {}
            }
        }
        bases
    }
}

/// A concrete base in the IUPAC set `set`, or `A` for the empty set.
fn base(set: u8) -> u8 {
    match set.trailing_zeros() {
        1 => b'C',
        2 => b'G',
        3 => b'T',
        _ => b'A',
    }
}

/// The placement of `inner` within `outer` with the fewest disjoint pairs and
/// no indels.
fn ungapped(
    outer: &Tag,
    inner: &Tag,
    dist: &Dist,
    shape: Shape,
    longest: usize,
) -> Option<Candidate> {
    let (n, k) = (outer.len(), inner.len());
    if n > longest || k > n {
        return None;
    }
    let last = n - k;
    let offsets = match (shape.free_start, shape.free_end) {
        (false, _) => 0..=0,
        (true, false) => last..=last,
        (true, true) => 0..=last,
    };
    let (offset, subs) = offsets
        .map(|offset| (offset, disjoint(outer, inner, offset)))
        .min_by_key(|&(_, subs)| subs)?;
    if subs > 2 * dist.mismatch {
        return None;
    }
    let (spread, split) = split_edits(subs, 0, 0, dist, n, longest)?;
    let steps = (0..offset)
        .map(Step::Flank)
        .chain((0..k).map(|j| Step::Pair(offset + j, j)))
        .chain((offset + k..n).map(Step::Flank))
        .collect();
    Some(Candidate {
        steps,
        split,
        spread,
        exact: subs == 0,
    })
}

/// How many bases of `inner` share no base with those of `outer` from `offset`.
fn disjoint(outer: &Tag, inner: &Tag, offset: usize) -> usize {
    match (outer.word(), inner.word()) {
        (Some(x), Some(y)) => {
            let met = [1, 2, 4, 8]
                .into_iter()
                .fold(0, |met, set| met | (x[set] >> offset) & y[set]);
            inner.len() - met.count_ones() as usize
        }
        _ => inner
            .masks
            .iter()
            .zip(&outer.masks[offset..])
            .filter(|&(y, x)| x & y == 0)
            .count(),
    }
}

/// What the table over two tags' alignments found, when there is one.
enum Gapped {
    /// An alignment whose edits split within the budget.
    Found(Candidate),
    /// No table was filled, as it would hold more than [`TABLE_CELLS`] cells or
    /// more than the group has left of [`GROUP_CELLS`].
    TooLarge,
}

/// The alignment of `inner` within `outer`, indels allowed, whose edits split
/// most evenly within `dist`.
fn gapped(outer: &Tag, inner: &Tag, dist: &Dist, shape: Shape, longest: usize) -> Option<Gapped> {
    let budget = 2 * dist.total;
    if unmatched(outer, inner) > budget
        || !shares_grams(outer, inner, budget)
        || !covered(outer, inner, shape, 2 * dist.indel, budget)
        || !edits_within(outer, inner, shape, budget)
    {
        return None;
    }
    tabled(outer, inner, dist, shape, longest)
}

/// The alignment that a table finds for a pair the filters let through, kept
/// out of line so that the path every pair takes stays small.
#[inline(never)]
fn tabled(outer: &Tag, inner: &Tag, dist: &Dist, shape: Shape, longest: usize) -> Option<Gapped> {
    let (size, left) = (Grid::size(outer, inner, dist, shape), CELLS_LEFT.get());
    if size > TABLE_CELLS || size > left {
        return Some(Gapped::TooLarge);
    }
    CELLS_LEFT.set(left - size);
    let grid = Grid::fill(outer, inner, dist, shape);
    let (gaps, skips, extras) = (grid.gaps, grid.skips, grid.extras);
    let ends = match shape.free_end {
        true => 0..=outer.len(),
        false => outer.len()..=outer.len(),
    };
    let (spread, split, end, exact) = ends
        .flat_map(|end| {
            (0..=skips).flat_map(move |skipped| {
                (0..=extras.min(gaps - skipped)).map(move |extra| (end, skipped, extra))
            })
        })
        .filter_map(|(end, skipped, extra)| {
            let subs = grid.get(inner.len(), end, skipped, extra)?;
            let (spread, split) = split_edits(subs, skipped, extra, dist, outer.len(), longest)?;
            Some((
                spread,
                split,
                (end, skipped, extra),
                subs + skipped + extra == 0,
            ))
        })
        .min_by_key(|&(spread, ..)| spread)?;
    Some(Gapped::Found(Candidate {
        steps: grid.trace(outer, inner, shape, end),
        split,
        spread,
        exact,
    }))
}

/// How many bases of `inner` no base of `outer` can pair with, a lower bound on
/// the edits of any alignment of the two.
fn unmatched(outer: &Tag, inner: &Tag) -> usize {
    let short = (0..4).map(|base| inner.concrete[base].saturating_sub(outer.admitting[base]));
    (inner.empty + short.sum::<u32>()) as usize
}

/// Whether `inner` can have enough 3-grams that `outer` holds for an alignment
/// with at most `budget` edits, as each edit breaks at most three of them.
fn shares_grams(outer: &Tag, inner: &Tag, budget: usize) -> bool {
    let held = (inner.grams & outer.holds).count_ones() as usize + inner.loose;
    held + 3 * budget >= inner.windows
}

/// Whether `gaps + 1` neighboring diagonals, where an alignment with at most
/// `gaps` unpaired bases stays, pair all but at most `budget` bases of `inner`
/// with outer bases they meet; assumed when that takes many diagonals.
fn covered(outer: &Tag, inner: &Tag, shape: Shape, gaps: usize, budget: usize) -> bool {
    let gaps = gaps.min(outer.len() + inner.len()) as isize;
    let last = match shape.free_start {
        true => outer.len() as isize - inner.len() as isize,
        false => 0,
    };
    let words = inner.sites.len();
    let diagonals = usize::try_from(last + 2 * gaps + 1).unwrap_or(0);
    if gaps > 8 || diagonals * words > 1024 {
        return true;
    }
    let met: SmallVec<[u64; 32]> = (-gaps..=last + gaps)
        .flat_map(|diagonal| (0..words).map(move |word| (diagonal, word)))
        .map(|(diagonal, word)| {
            let from = 64 * word as isize + diagonal;
            [1, 2, 4, 8].into_iter().fold(0, |met, set| {
                met | outer.bits(set, from) & inner.sites[word][set]
            })
        })
        .collect();
    (-gaps..=last).any(|first| {
        let start = (first + gaps) as usize * words;
        let paired = (0..words).map(|word| {
            let window = (0..=gaps as usize).map(|offset| met[start + offset * words + word]);
            window.fold(0u64, |paired, met| paired | met).count_ones() as usize
        });
        inner.len() - paired.sum::<usize>() <= budget
    })
}

/// Whether an alignment of `inner` within `outer` has at most `budget`
/// disjoint pairs and unpaired bases, by Myers' bit-vector algorithm when
/// `inner` fits one word.
fn edits_within(outer: &Tag, inner: &Tag, shape: Shape, budget: usize) -> bool {
    let Some(sites) = inner.word() else {
        return banded_within(outer, inner, shape, budget);
    };
    let met = outer.masks.iter().map(|&set| sites[usize::from(set & 15)]);
    myers_within(met, inner.len(), shape, budget)
}

/// Whether an inner tag of up to 64 bases aligns in an outer one in `budget` edits, by Myers' method.
fn myers_within(met: impl Iterator<Item = u64>, len: usize, shape: Shape, budget: usize) -> bool {
    let last = 1u64 << (len - 1);
    let (mut pv, mut mv, mut score) = (u64::MAX, 0u64, len);
    let mut fewest = score;
    for eq in met {
        let xv = eq | mv;
        let xh = ((eq & pv).wrapping_add(pv) ^ pv) | eq;
        let ph = mv | !(xh | pv);
        let mh = pv & xh;
        score = score + usize::from(ph & last != 0) - usize::from(mh & last != 0);
        let ph = ph << 1 | u64::from(!shape.free_start);
        pv = mh << 1 | !(xv | ph);
        mv = ph & xv;
        fewest = fewest.min(score);
    }
    match shape.free_end {
        true => fewest <= budget,
        false => score <= budget,
    }
}

/// Whether an alignment of `inner` within `outer` has at most `budget`
/// disjoint pairs and unpaired bases, by a table over the diagonals that such
/// an alignment can reach.
fn banded_within(outer: &Tag, inner: &Tag, shape: Shape, budget: usize) -> bool {
    let (n, reach) = (outer.len() as isize, budget as isize);
    let lo = -reach;
    let hi = reach
        + match shape.free_start {
            true => n - inner.len() as isize,
            false => 0,
        };
    let Ok(width) = usize::try_from(hi - lo + 1) else {
        return false;
    };
    let mut row: Vec<usize> = (lo..=hi)
        .map(|p| match (0..=n).contains(&p) {
            true if shape.free_start => 0,
            true => p as usize,
            false => usize::MAX,
        })
        .collect();
    let mut next = vec![usize::MAX; width];
    for (j, &base) in inner.masks.iter().enumerate() {
        for (slot, diagonal) in (lo..=hi).enumerate() {
            let p = j as isize + 1 + diagonal;
            next[slot] = usize::MAX;
            if !(0..=n).contains(&p) {
                continue;
            }
            if p > 0 {
                let missed = usize::from(outer.masks[p as usize - 1] & base == 0);
                next[slot] = row[slot].saturating_add(missed);
            }
            if slot + 1 < width {
                next[slot] = next[slot].min(row[slot + 1].saturating_add(1));
            }
            if slot > 0 && p > 0 {
                next[slot] = next[slot].min(next[slot - 1].saturating_add(1));
            }
        }
        if next.iter().all(|&edits| edits > budget) {
            return false;
        }
        std::mem::swap(&mut row, &mut next);
    }
    let end = n - inner.len() as isize - lo;
    match shape.free_end {
        true => row.iter().any(|&edits| edits <= budget),
        false => usize::try_from(end)
            .ok()
            .and_then(|slot| row.get(slot))
            .is_some_and(|&edits| edits <= budget),
    }
}

/// The fewest disjoint pairs over the alignments of an inner tag within an
/// outer one, by inner bases placed, outer bases passed, and the outer and
/// inner bases left unpaired, on the diagonals that such alignments can reach.
struct Grid {
    lo: isize,
    width: usize,
    span: usize,
    skips: usize,
    extras: usize,
    gaps: usize,
    cells: Vec<usize>,
}

impl Grid {
    fn index(&self, j: usize, p: usize, skipped: usize, extra: usize) -> Option<usize> {
        let offset = usize::try_from(p as isize - j as isize - self.lo).ok();
        let offset = offset.filter(|&offset| offset < self.width && p <= self.span)?;
        Some(((j * self.width + offset) * (self.skips + 1) + skipped) * (self.extras + 1) + extra)
    }

    fn get(&self, j: usize, p: usize, skipped: usize, extra: usize) -> Option<usize> {
        let subs = self.cells[self.index(j, p, skipped, extra)?];
        (subs != usize::MAX).then_some(subs)
    }

    fn paired(
        &self,
        outer: &Tag,
        inner: &Tag,
        j: usize,
        p: usize,
        skipped: usize,
        extra: usize,
    ) -> Option<usize> {
        let subs = self.get(j - 1, p - 1, skipped, extra)?;
        Some(subs + usize::from(outer.masks[p - 1] & inner.masks[j - 1] == 0))
    }

    /// The lowest and highest diagonals, and the most skipped and extra bases,
    /// that the alignments of `inner` within `outer` can reach.
    fn bounds(outer: &Tag, inner: &Tag, dist: &Dist, shape: Shape) -> (isize, isize, usize, usize) {
        let gaps = 2 * dist.indel;
        let (skips, extras) = (gaps.min(outer.len()), gaps.min(inner.len()));
        let hi = match shape.free_start {
            true => outer.len() as isize - inner.len() as isize + extras as isize,
            false => skips as isize,
        };
        (-(extras as isize), hi, skips, extras)
    }

    /// How many cells the table of `inner` within `outer` holds.
    fn size(outer: &Tag, inner: &Tag, dist: &Dist, shape: Shape) -> usize {
        let (lo, hi, skips, extras) = Grid::bounds(outer, inner, dist, shape);
        let width = usize::try_from(hi - lo + 1).unwrap_or(0);
        [inner.len() + 1, width, skips + 1, extras + 1]
            .into_iter()
            .fold(1, usize::saturating_mul)
    }

    fn fill(outer: &Tag, inner: &Tag, dist: &Dist, shape: Shape) -> Self {
        let gaps = 2 * dist.indel;
        let (lo, hi, skips, extras) = Grid::bounds(outer, inner, dist, shape);
        let width = usize::try_from(hi - lo + 1).unwrap_or(0);
        let size = (inner.len() + 1) * width * (skips + 1) * (extras + 1);
        let mut grid = Grid {
            lo,
            width,
            span: outer.len(),
            skips,
            extras,
            gaps,
            cells: vec![usize::MAX; size],
        };
        for j in 0..=inner.len() {
            let first = (j as isize + lo).max(0);
            let last = (j as isize + hi).min(outer.len() as isize);
            for p in (first..=last).map(|p| p as usize) {
                for skipped in 0..=skips {
                    for extra in 0..=extras.min(gaps - skipped) {
                        let start = j == 0 && skipped + extra == 0 && (p == 0 || shape.free_start);
                        let mut subs = if start { 0 } else { usize::MAX };
                        if j > 0 && p > 0 {
                            let paired = grid.paired(outer, inner, j, p, skipped, extra);
                            subs = subs.min(paired.unwrap_or(usize::MAX));
                        }
                        if p > 0 && skipped > 0 {
                            let from = grid.get(j, p - 1, skipped - 1, extra);
                            subs = subs.min(from.unwrap_or(usize::MAX));
                        }
                        if j > 0 && extra > 0 {
                            let from = grid.get(j - 1, p, skipped, extra - 1);
                            subs = subs.min(from.unwrap_or(usize::MAX));
                        }
                        if subs > 2 * dist.mismatch || subs + skipped + extra > 2 * dist.total {
                            subs = usize::MAX;
                        }
                        if let Some(at) = grid.index(j, p, skipped, extra) {
                            grid.cells[at] = subs;
                        }
                    }
                }
            }
        }
        grid
    }

    /// The steps of an alignment that ends at `end`, an outer position and its
    /// skipped and extra bases, with the fewest disjoint pairs.
    fn trace(
        &self,
        outer: &Tag,
        inner: &Tag,
        shape: Shape,
        end: (usize, usize, usize),
    ) -> Vec<Step> {
        let (mut p, mut skipped, mut extra) = end;
        let mut j = inner.len();
        let mut steps: Vec<Step> = (p..outer.len()).rev().map(Step::Flank).collect();
        while j > 0 || skipped + extra > 0 || !(p == 0 || shape.free_start) {
            let subs = self.get(j, p, skipped, extra);
            if j > 0 && p > 0 && self.paired(outer, inner, j, p, skipped, extra) == subs {
                steps.push(Step::Pair(p - 1, j - 1));
                (j, p) = (j - 1, p - 1);
            } else if p > 0 && skipped > 0 && self.get(j, p - 1, skipped - 1, extra) == subs {
                steps.push(Step::Skip(p - 1));
                (p, skipped) = (p - 1, skipped - 1);
            } else {
                steps.push(Step::Extra(j - 1));
                (j, extra) = (j - 1, extra - 1);
            }
        }
        steps.extend((0..p).rev().map(Step::Flank));
        steps.reverse();
        steps
    }
}

/// The most even way to charge an alignment's disjoint pairs, skipped outer
/// bases, and extra inner bases to the two tags within `dist`, with the bases
/// it leaves between one and `longest` long.
fn split_edits(
    subs: usize,
    skipped: usize,
    extra: usize,
    dist: &Dist,
    outer_len: usize,
    longest: usize,
) -> Option<(Spread, Split)> {
    let mut best: Option<(Spread, Split)> = None;
    for outer_skipped in 0..=skipped {
        for outer_extra in 0..=extra {
            let len = (outer_len + outer_extra).saturating_sub(outer_skipped);
            if len == 0 || len > longest {
                continue;
            }
            let outer_gaps = outer_skipped + outer_extra;
            let inner_gaps = skipped + extra - outer_gaps;
            if outer_gaps.max(inner_gaps) > dist.indel.min(dist.total) {
                continue;
            }
            let fewest = subs
                .saturating_sub(dist.mismatch)
                .max(subs.saturating_sub(dist.total - inner_gaps));
            let most = subs.min(dist.mismatch).min(dist.total - outer_gaps);
            for outer_subs in fewest..=most {
                let charged = outer_subs + outer_gaps;
                let rest = subs - outer_subs + inner_gaps;
                let spread = (charged.abs_diff(rest), charged.max(rest), len);
                if best.is_none_or(|(seen, _)| spread < seen) {
                    let split = Split {
                        subs: outer_subs,
                        skipped: outer_skipped,
                        extra: outer_extra,
                    };
                    best = Some((spread, split));
                }
            }
        }
    }
    best
}

/// Whether `tag`, as IUPAC sets, aligns to `bases` within `dist`, with the
/// bases before and after it free as `shape` allows.
fn aligns(tag: &[u8], bases: &[u8], dist: &Dist, shape: Shape) -> bool {
    let gaps = dist.indel.min(tag.len() + bases.len()) + 1;
    let (rows, cols) = (tag.len() + 1, bases.len() + 1);
    let index = |j: usize, i: usize, q: usize| (j * cols + i) * gaps + q;
    let mut fewest = vec![usize::MAX; rows * cols * gaps];
    for j in 0..rows {
        for i in 0..cols {
            for q in 0..gaps {
                let start = j == 0 && q == 0 && (i == 0 || shape.free_start);
                let mut subs = if start { 0 } else { usize::MAX };
                if j > 0 && i > 0 {
                    let missed = usize::from(tag[j - 1] & mask(bases[i - 1]) == 0);
                    subs = subs.min(fewest[index(j - 1, i - 1, q)].saturating_add(missed));
                }
                if q > 0 && j > 0 {
                    subs = subs.min(fewest[index(j - 1, i, q - 1)]);
                }
                if q > 0 && i > 0 {
                    subs = subs.min(fewest[index(j, i - 1, q - 1)]);
                }
                fewest[index(j, i, q)] = subs;
            }
        }
    }
    let ends = match shape.free_end {
        true => 0..cols,
        false => cols - 1..cols,
    };
    ends.flat_map(|i| (0..gaps).map(move |q| (i, q)))
        .any(|(i, q)| {
            let subs = fewest[index(rows - 1, i, q)];
            subs <= dist.mismatch && subs + q <= dist.total
        })
}

/// IUPAC-aware complement of a single base (case-preserving). Unrecognized
/// bytes pass through.
pub(crate) fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'U' => b'A',
        b'R' => b'Y',
        b'Y' => b'R',
        b'S' => b'S',
        b'W' => b'W',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        b'N' => b'N',
        b'a' => b't',
        b'c' => b'g',
        b'g' => b'c',
        b't' => b'a',
        b'u' => b'a',
        b'r' => b'y',
        b'y' => b'r',
        b's' => b's',
        b'w' => b'w',
        b'k' => b'm',
        b'm' => b'k',
        b'b' => b'v',
        b'v' => b'b',
        b'd' => b'h',
        b'h' => b'd',
        b'n' => b'n',
        other => other,
    }
}

/// Reverse-complement a sequence in place: reverse the bytes and
/// IUPAC-[`complement`] each.
pub(crate) fn reverse_complement(seq: &mut [u8]) {
    seq.reverse();
    for base in seq.iter_mut() {
        *base = complement(*base);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dist(mismatch: usize) -> Dist {
        Dist {
            mismatch,
            indel: 0,
            total: mismatch,
        }
    }

    fn seqs(items: &[&str]) -> Vec<Vec<u8>> {
        items.iter().map(|s| s.as_bytes().to_vec()).collect()
    }

    fn search(dist: Dist, mode: MatchMode) -> Search {
        Search {
            mode: Some(mode),
            ..unset(dist)
        }
    }

    fn unset(dist: Dist) -> Search {
        Search {
            dist,
            mode: None,
            anchor: None,
            both_strands: false,
            window: None,
        }
    }

    fn check(tags: &[&str], dist: Dist, mode: MatchMode) -> Result<Vec<String>> {
        validate_group("g", &seqs(tags), &search(dist, mode), 1)
    }

    fn budget(mismatch: usize, indel: usize) -> Dist {
        Dist {
            mismatch,
            indel,
            total: mismatch + indel,
        }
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

        fn sample(&mut self, len: usize, letters: &[u8]) -> Vec<u8> {
            (0..len)
                .map(|_| letters[self.below(letters.len())])
                .collect()
        }
    }

    /// Random barcodes, each at least `apart` substitutions from every other.
    fn spread_barcodes(count: usize, len: usize, apart: usize) -> Vec<Vec<u8>> {
        spread_from(&mut Rng(0x2545_f491), count, len, apart)
    }

    /// Barcodes drawn from `rng`, each at least `apart` substitutions from every other.
    fn spread_from(rng: &mut Rng, count: usize, len: usize, apart: usize) -> Vec<Vec<u8>> {
        let mut tags: Vec<Vec<u8>> = Vec::new();
        while tags.len() < count {
            let tag = rng.sample(len, b"ACGT");
            let far = |other: &Vec<u8>| other.iter().zip(&tag).filter(|(a, b)| a != b).count();
            if tags.iter().all(|other| far(other) >= apart) {
                tags.push(tag);
            }
        }
        tags
    }

    #[test]
    fn test_indel_budget_overlap_is_a_warning_under_either_mode_written_out() {
        // Deleting the last base of either tag leaves ACGTA, one indel from both.
        let tags = ["ACGTAC", "ACGTAG"];
        let pair = "within dist=0:1 (the bases `ACGTA` match both)";
        let w = check(&tags, budget(0, 1), MatchMode::All).unwrap();
        assert_eq!(w.len(), 2, "a pair and a count: {w:?}");
        let tie_break = "with mode=all such a read goes to one of the tags by tie-break";
        assert!(w[0].contains(pair) && w[0].ends_with(tie_break), "{w:?}");
        let count = "group `g`: 1 pair of tags can match one read only through an indel; remove mode=all to leave such reads unassigned (recommended)";
        assert_eq!(w[1], count);
        let w = check(&tags, budget(0, 1), MatchMode::Nearest).unwrap();
        assert_eq!(w.len(), 1, "a pair: {w:?}");
        let unassigned = "mode=nearest leaves ambiguous reads unassigned";
        assert!(w[0].contains(pair) && w[0].contains(unassigned), "{w:?}");
    }

    /// The warnings of `tags` under `dist` with no mode written, checked to equal those under `mode=nearest`.
    fn as_under_nearest(tags: &[Vec<u8>], dist: Dist) -> Vec<String> {
        let by_default = validate_group("g", tags, &unset(dist), 1).unwrap();
        let nearest = validate_group("g", tags, &search(dist, MatchMode::Nearest), 1).unwrap();
        assert_eq!(by_default, nearest);
        by_default
    }

    #[test]
    fn test_indel_budget_overlap_without_a_mode_is_warned_as_under_mode_nearest() {
        let w = as_under_nearest(&seqs(&["ACGTAC", "ACGTAG"]), budget(0, 1));
        let pair = "group `g`: tags `ACGTAC` and `ACGTAG` can both match one read within dist=0:1 (the bases `ACGTA` match both)";
        assert!(w.len() == 1 && w[0].starts_with(pair), "{w:?}");
    }

    #[test]
    fn test_without_a_mode_pairs_that_need_an_indel_are_warned_as_under_mode_nearest() {
        let w = as_under_nearest(&spread_barcodes(96, 8, 3), budget(1, 1));
        let more = "at least 990 more pairs (counting stopped at 1000)";
        assert!(w.len() == 11 && w[10].contains(more), "{w:?}");
    }

    #[test]
    fn test_without_a_mode_substitutions_alone_warn_as_under_mode_nearest() {
        let w = as_under_nearest(&seqs(&["AAAACCCC", "AAAAGGCC"]), budget(1, 1));
        let pair =
            "(the bases `AAAAGCCC` match both); mode=nearest leaves ambiguous reads unassigned";
        assert!(w.len() == 1 && w[0].contains(pair), "{w:?}");
    }

    #[test]
    fn test_substitutions_alone_still_refuse_a_pair_under_mode_all_with_an_indel_budget() {
        // AAAAGCCC is one substitution from each tag, so the read needs no indel.
        let tags = ["AAAACCCC", "AAAAGGCC"];
        let err = check(&tags, budget(1, 1), MatchMode::All)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("within dist=1:1 (the bases `AAAAGCCC` match both)"),
            "{err}"
        );
        assert!(
            err.contains("with mode=all this silently mis-assigns reads"),
            "{err}"
        );
        let w = check(&tags, budget(1, 1), MatchMode::Nearest).unwrap();
        assert_eq!(w.len(), 1, "no count of pairs that need an indel: {w:?}");
    }

    #[test]
    fn test_pair_matched_without_an_indel_is_shown_with_bases_that_need_none() {
        // ACGTA is one deletion from both tags, and ACGTAC is one substitution from ACGTAG.
        let err = check(&["ACGTAC", "ACGTAG"], budget(1, 1), MatchMode::All)
            .unwrap_err()
            .to_string();
        let bases = "within dist=1:1 (the bases `ACGTAC` match both)";
        assert!(err.contains(bases), "{err}");
    }

    #[test]
    fn test_mode_all_lists_the_pairs_that_need_an_indel_and_counts_them() {
        // With no substitutions every pair needs an indel: AAAA is one deletion from each tag.
        let tags = ["AAAAA", "AAAAC", "AAAAG", "AAAAT", "AAACA", "AAAGA"];
        let w = check(&tags, budget(0, 1), MatchMode::All).unwrap();
        assert_eq!(w.len(), 12, "ten pairs and two counts: {w:?}");
        let tie_break = "with mode=all such a read goes to one of the tags by tie-break";
        assert!(w[..10].iter().all(|w| w.ends_with(tie_break)), "{w:?}");
        let more = "group `g`: 5 more pairs of tags can both match one read within dist=0:1;";
        assert!(w[10].starts_with(more), "{w:?}");
        let count = "group `g`: 15 pairs of tags can match one read only through an indel; remove mode=all to leave such reads unassigned (recommended)";
        assert_eq!(w[11], count);
    }

    #[test]
    fn test_mode_all_stops_counting_but_still_refuses_pairs_without_an_indel() {
        // Barcodes three substitutions apart collide only through an indel.
        let mut tags = spread_barcodes(96, 8, 3);
        let w = validate_group("g", &tags, &search(budget(1, 1), MatchMode::All), 1).unwrap();
        assert_eq!(w.len(), 12, "ten pairs and two counts: {w:?}");
        let more = "at least 990 more pairs (counting stopped at 1000)";
        assert!(w[10].contains(more), "{w:?}");
        let count = "at least 1000 pairs of tags can match one read only through an indel";
        assert!(w[11].contains(count), "{w:?}");
        let other = |base: u8| if base == b'C' { b'A' } else { b'C' };
        let last = tags[95].clone();
        let mut near = last.clone();
        near[0] = other(near[0]);
        near[7] = other(near[7]);
        tags.push(near.clone());
        let err = validate_group("g", &tags, &search(budget(1, 1), MatchMode::All), 1)
            .unwrap_err()
            .to_string();
        let pair = format!(
            "tags `{}` and `{}` can both match one read within dist=1:1",
            String::from_utf8_lossy(&last),
            String::from_utf8_lossy(&near)
        );
        assert!(err.contains(&pair), "{err}");
        assert!(
            err.contains("with mode=all this silently mis-assigns reads"),
            "{err}"
        );
    }

    #[test]
    fn test_substitution_only_budget_tells_apart_tags_differing_at_one_base() {
        assert!(
            check(&["ACGTAC", "ACGTAG"], dist(0), MatchMode::All)
                .unwrap()
                .is_empty()
        );
    }

    #[test]
    fn test_tag_inside_a_longer_tag_is_indistinguishable() {
        // Every read that starts with ACGTAC starts with ACGT too.
        for tags in [["ACGT", "ACGTAC"], ["ACGTAC", "ACGT"]] {
            for mode in [MatchMode::All, MatchMode::Nearest] {
                let err = check(&tags, dist(0), mode).unwrap_err().to_string();
                assert!(
                    err.contains(
                        "are indistinguishable (the bases `ACGTAC` match both with zero errors)"
                    ),
                    "{err}"
                );
            }
        }
    }

    #[test]
    fn test_tag_near_part_of_a_longer_tag_is_mode_aware() {
        // ACGA is one substitution from the ACGT inside TTACGTTT.
        let tags = ["ACGA", "TTACGTTT"];
        let err = check(&tags, dist(1), MatchMode::All)
            .unwrap_err()
            .to_string();
        assert!(err.contains("within dist=1"), "{err}");
        assert!(err.contains("mode=all"), "{err}");
        let w = check(&tags, dist(1), MatchMode::Nearest).unwrap();
        assert_eq!(w.len(), 1, "one collision warning: {w:?}");
        assert!(check(&tags, dist(0), MatchMode::All).unwrap().is_empty());
    }

    #[test]
    fn test_well_separated_barcodes_pass() {
        // No read is within one substitution of two barcodes three substitutions apart.
        let tags = spread_barcodes(96, 8, 3);
        let w = validate_group("g", &tags, &search(dist(1), MatchMode::All), 1).unwrap();
        assert!(w.is_empty(), "well-separated barcodes are clean: {w:?}");
    }

    fn shaped(anchor: Option<Anchor>, both_strands: bool, window: Option<usize>) -> Search {
        Search {
            anchor,
            both_strands,
            window,
            ..search(dist(0), MatchMode::All)
        }
    }

    #[test]
    fn test_anchored_tags_are_compared_at_the_pinned_edge_only() {
        // CGTA sits one base into ACGTAC, ACGT starts it, and GTAC ends it.
        let (five, three) = (Some(Anchor::FivePrime), Some(Anchor::ThreePrime));
        for (tags, at_five, at_three) in [
            (["CGTA", "ACGTAC"], false, false),
            (["ACGT", "ACGTAC"], true, false),
            (["GTAC", "ACGTAC"], false, true),
        ] {
            let tags = seqs(&tags);
            let refused = |search: Search| validate_group("g", &tags, &search, 1).is_err();
            assert!(refused(shaped(None, false, None)), "{tags:?} slide");
            assert_eq!(refused(shaped(five, false, None)), at_five, "{tags:?} 5p");
            assert_eq!(
                refused(shaped(three, false, Some(8))),
                at_three,
                "{tags:?} 3p"
            );
        }
    }

    #[test]
    fn test_both_strands_compares_each_tag_with_the_other_reverse_complemented() {
        let tags = seqs(&["ACGTACGG", "CCGTACGT"]);
        assert!(
            validate_group("g", &tags, &shaped(None, false, None), 1)
                .unwrap()
                .is_empty()
        );
        let err = validate_group("g", &tags, &shaped(None, true, None), 1)
            .unwrap_err()
            .to_string();
        assert!(err.contains("one on each strand"), "{err}");
    }

    #[test]
    fn test_window_narrower_than_a_tag_holds_no_read_matching_it() {
        // Without indels an 8 bp tag never fits a 6 bp window.
        let tags = seqs(&["ACGTACGT", "ACGTACGA"]);
        let narrow = Search {
            dist: dist(1),
            ..shaped(None, false, Some(6))
        };
        assert!(validate_group("g", &tags, &narrow, 1).unwrap().is_empty());
        let wide = Search {
            window: Some(8),
            ..narrow
        };
        assert!(validate_group("g", &tags, &wide, 1).is_err());
    }

    #[test]
    fn test_bases_may_run_an_indel_past_the_longer_tag() {
        // ACTGTACGT is ACGTACGT with a base inserted and ACTGTACA with its last base deleted.
        let tags = seqs(&["ACGTACGT", "ACTGTACA"]);
        let five = Search {
            dist: budget(0, 1),
            ..shaped(Some(Anchor::FivePrime), false, None)
        };
        let w = validate_group("g", &tags, &five, 1).unwrap();
        assert!(
            w[0].contains("within dist=0:1 (the bases `ACTGTACGT` match both)"),
            "{w:?}"
        );
    }

    /// Two 150 bp tags two substitutions apart, which one read matches through indels.
    fn long_pair() -> Vec<Vec<u8>> {
        let tag = Rng(0x1093).sample(150, b"ACGT");
        let mut other = tag.clone();
        for at in [40, 110] {
            other[at] = if other[at] == b'A' { b'C' } else { b'A' };
        }
        vec![tag, other]
    }

    #[test]
    fn test_long_tags_too_costly_to_compare_are_taken_to_collide() {
        let tags = long_pair();
        let w = validate_group("g", &tags, &search(budget(0, 8), MatchMode::Nearest), 1).unwrap();
        let unchecked = "may both match one read within dist=0:8 (too costly to compare exactly under this indel budget)";
        assert!(w.len() == 1 && w[0].contains(unchecked), "{w:?}");
        assert_eq!(as_under_nearest(&tags, budget(0, 8)), w);
        let w = validate_group("g", &tags, &search(budget(0, 8), MatchMode::All), 1).unwrap();
        let count = "group `g`: 1 pair of tags may match one read only through an indel; remove mode=all to leave such reads unassigned (recommended)";
        assert!(
            w.len() == 2 && w[0].contains(unchecked) && w[1] == count,
            "{w:?}"
        );
    }

    #[test]
    fn test_long_tags_under_a_smaller_indel_budget_are_compared_exactly() {
        let w = validate_group(
            "g",
            &long_pair(),
            &search(budget(0, 7), MatchMode::Nearest),
            1,
        );
        let w = w.unwrap();
        let checked = "can both match one read within dist=0:7 (the bases `";
        assert!(w.len() == 1 && w[0].contains(checked), "{w:?}");
    }

    #[test]
    fn test_reverse_complement_tags_point_at_both_strands() {
        // ATACCAACGC and GCGTTGGTAT, two Illumina UD i7 indexes, are reverse complements.
        let tags = seqs(&["ATACCAACGC", "GCGTTGGTAT"]);
        for mode in [MatchMode::All, MatchMode::Nearest] {
            let both = Search {
                both_strands: true,
                ..search(dist(0), mode)
            };
            let err = validate_group("g", &tags, &both, 1)
                .unwrap_err()
                .to_string();
            let reason = "tags `ATACCAACGC` and `GCGTTGGTAT` are reverse complements of each other (the bases `ATACCAACGC` match both with zero errors, one on each strand), so bothStrands=true cannot tell them apart; drop bothStrands to match each tag on the forward strand only, or remove one of them";
            assert!(err.ends_with(reason), "{err}");
        }
        // ACGT is its own reverse complement, but it also lies within ACGTAC on one strand.
        let both = Search {
            both_strands: true,
            ..unset(dist(0))
        };
        let err = validate_group("g", &seqs(&["ACGT", "ACGTAC"]), &both, 1)
            .unwrap_err()
            .to_string();
        let same = err.contains("are indistinguishable") && !err.contains("bothStrands");
        assert!(same, "{err}");
    }

    #[test]
    fn test_a_zero_error_pair_is_reported_before_a_pair_that_needs_substitutions() {
        // AAAA and AATT differ by two substitutions, and every read holding GGGGCC holds GGGG.
        let tags = seqs(&["AAAA", "AATT", "GGGGCC", "GGGG"]);
        for checked in [unset(dist(1)), search(dist(1), MatchMode::All)] {
            let err = validate_group("g", &tags, &checked, 1)
                .unwrap_err()
                .to_string();
            let reason = "tags `GGGGCC` and `GGGG` are indistinguishable";
            assert!(err.contains(reason), "{err}");
        }
        let tags = seqs(&["AAACCCGG", "CCGGGTTA", "ATACCAACGC", "GCGTTGGTAT"]);
        let both = Search {
            both_strands: true,
            ..unset(dist(1))
        };
        let err = validate_group("g", &tags, &both, 1)
            .unwrap_err()
            .to_string();
        let reason = "tags `ATACCAACGC` and `GCGTTGGTAT` are reverse complements of each other";
        assert!(err.contains(reason), "{err}");
    }

    #[test]
    fn test_iupac_tags_that_meet_on_opposite_strands_are_not_called_reverse_complements() {
        // The reverse complement of CCTY is RAGG, and R holds the A of AAGG.
        let both = Search {
            both_strands: true,
            ..unset(dist(0))
        };
        let err = validate_group("g", &seqs(&["AAGG", "CCTY"]), &both, 1)
            .unwrap_err()
            .to_string();
        let reason = "tags `AAGG` and `CCTY` each match the other's reverse complement (the bases `AAGG` match both with zero errors, one on each strand)";
        assert!(err.contains(reason), "{err}");
    }

    /// Plain 16 bp tags at least three substitutions apart, after two that one
    /// substitution each turns into the same read.
    fn after_a_close_pair(count: usize) -> Vec<Vec<u8>> {
        let mut tags = seqs(&["ACGTACGTACGTACGT", "ACGTACGTACGTACCA"]);
        tags.extend(spread_barcodes(count, 16, 3));
        tags
    }

    #[test]
    fn test_a_zero_error_pair_among_thousands_of_plain_tags_is_found() {
        let mut tags = after_a_close_pair(3_000);
        tags.push(tags[1_500].clone());
        let shown = String::from_utf8_lossy(&tags[1_500]).into_owned();
        let err = validate_group("g", &tags, &unset(dist(1)), 1)
            .unwrap_err()
            .to_string();
        let reason = format!("tags `{shown}` and `{shown}` are indistinguishable");
        assert!(err.contains(&reason), "{err}");
        tags.pop();
        let mut flipped = tags[1_500].clone();
        reverse_complement(&mut flipped);
        let flipped_shown = String::from_utf8_lossy(&flipped).into_owned();
        tags.push(flipped);
        let both = Search {
            both_strands: true,
            ..unset(dist(1))
        };
        let err = validate_group("g", &tags, &both, 1)
            .unwrap_err()
            .to_string();
        let reason = format!("tags `{shown}` and `{flipped_shown}` are reverse complements");
        assert!(err.contains(&reason), "{err}");
    }

    #[test]
    fn test_a_zero_error_pair_past_the_pair_limit_gives_the_plain_refusal() {
        // A 12 bp tag at the start of a 16 bp one is the last pair, past the first 2^20.
        let mut tags = after_a_close_pair(1_496);
        let long = Rng(0x7a11).sample(16, b"ACGT");
        tags.extend([long.clone(), long[..12].to_vec()]);
        assert!(tags.len() * (tags.len() - 1) / 2 > 1 << 20);
        let err = validate_group("g", &tags, &search(dist(1), MatchMode::All), 1)
            .unwrap_err()
            .to_string();
        let plain =
            "tags `ACGTACGTACGTACGT` and `ACGTACGTACGTACCA` can both match one read within dist=1";
        assert!(err.contains(plain), "{err}");
    }

    #[test]
    fn test_plain_tags_of_one_length_are_looked_up_without_comparing_pairs() {
        let mut seqs = after_a_close_pair(3_000);
        seqs.push(seqs[1_500].to_ascii_lowercase());
        let pair = |seqs: &[Vec<u8>], search: &Search| {
            let mut tags = Tags::new(seqs, search.both_strands);
            tags.fill(None);
            exact_pair(seqs, &tags, search, Shape::of(None), 0).map(|(i, j, _)| (i, j))
        };
        assert_eq!(
            pair(&seqs, &unset(dist(0))),
            Some((1_500, 3_002)),
            "found with no pair compared"
        );
        let mut flipped = seqs[1_500].clone();
        reverse_complement(&mut flipped);
        let both = Search {
            both_strands: true,
            ..unset(dist(0))
        };
        let mut seqs = seqs[..3_002].to_vec();
        seqs.push(flipped);
        assert_eq!(pair(&seqs, &both), Some((1_500, 3_002)));
    }

    #[test]
    fn test_other_sets_are_compared_pair_by_pair_up_to_the_limit() {
        // ACGN and ACGT, the first and last tags, form the second pair compared.
        let seqs = seqs(&["ACGN", "TTTT", "ACGT"]);
        let mut tags = Tags::new(&seqs, false);
        tags.fill(None);
        let pair = |limit| {
            exact_pair(&seqs, &tags, &unset(dist(0)), Shape::of(None), limit)
                .map(|(i, j, _)| (i, j))
        };
        assert_eq!(pair(1), None);
        assert_eq!(pair(2), Some((0, 2)));
    }

    #[test]
    fn test_a_pair_that_cannot_fit_the_window_is_never_taken_to_collide() {
        // A 150 bp tag needs at least 142 bases under eight indels, more than the window holds.
        let mut tags = long_pair();
        tags[1].truncate(120);
        let narrow = Search {
            window: Some(141),
            ..search(budget(0, 8), MatchMode::Nearest)
        };
        assert!(validate_group("g", &tags, &narrow, 1).unwrap().is_empty());
        let narrow = Search {
            window: Some(141),
            ..unset(budget(0, 8))
        };
        assert!(validate_group("g", &tags, &narrow, 1).is_ok());
    }

    #[test]
    fn test_totals_say_may_when_any_counted_pair_was_not_compared_exactly() {
        let mut tags = long_pair();
        tags.push(b"ACGTTGCAACGT".to_vec());
        let w = validate_group("g", &tags, &search(budget(0, 8), MatchMode::All), 1).unwrap();
        let total = "group `g`: 3 pairs of tags may match one read only through an indel";
        assert!(w.last().is_some_and(|w| w.starts_with(total)), "{w:?}");
    }

    /// Every 4-mer; two of them collide at dist=1 when they differ at two or fewer positions.
    fn every_4mer() -> Vec<Vec<u8>> {
        let base = |code: usize, at: usize| b"ACGT"[code >> (2 * at) & 3];
        (0..256)
            .map(|code| (0..4).map(|at| base(code, at)).collect())
            .collect()
    }

    #[test]
    fn test_nearest_lists_the_first_colliding_pairs_and_counts_the_rest() {
        let tags = seqs(&["AAAAA", "AAAAC", "AAAAG", "AAAAT", "AAACA", "AAAGA"]);
        let w = validate_group("g", &tags, &search(dist(1), MatchMode::Nearest), 1).unwrap();
        assert_eq!(w.len(), 11, "ten pairs and a count: {w:?}");
        assert!(
            w[..10]
                .iter()
                .all(|w| w.contains("can both match one read"))
        );
        assert!(
            w[10]
                .contains("group `g`: 5 more pairs of tags can both match one read within dist=1;"),
            "{}",
            w[10]
        );
    }

    #[test]
    fn test_nearest_stops_counting_but_still_refuses_zero_error_pairs() {
        let mut tags = every_4mer();
        let w = validate_group("g", &tags, &search(dist(1), MatchMode::Nearest), 1).unwrap();
        assert_eq!(w.len(), 11, "ten pairs and a count: {w:?}");
        assert!(w[10].contains("at least 990 more pairs"), "{}", w[10]);
        tags.push(tags[255].clone());
        let err = validate_group("g", &tags, &search(dist(1), MatchMode::Nearest), 1)
            .unwrap_err()
            .to_string();
        assert!(err.contains("indistinguishable"), "{err}");
    }

    #[test]
    fn test_mode_all_points_at_removing_it_to_list_the_pairs() {
        let err = check(&["AAAA", "AATT"], dist(1), MatchMode::All)
            .unwrap_err()
            .to_string();
        let advice = "or remove mode=all to leave such reads unassigned, with warnings that list the colliding pairs";
        assert!(err.ends_with(advice), "{err}");
    }

    #[test]
    fn test_base_matching_nothing_is_charged_to_its_own_tag() {
        // X matches no read base, so both tags pay for it and no read is within one of both.
        let tags = seqs(&["AXA", "CXA"]);
        let w = validate_group("g", &tags, &search(dist(1), MatchMode::All), 1).unwrap();
        assert!(w.is_empty(), "{w:?}");
        assert!(validate_group("g", &tags, &search(dist(2), MatchMode::All), 1).is_err());
    }

    #[test]
    fn test_dist_spec_leaves_out_default_fields() {
        assert_eq!(dist_spec(&dist(2)), "2");
        assert_eq!(dist_spec(&budget(1, 1)), "1:1");
        let capped = Dist {
            total: 1,
            ..budget(1, 1)
        };
        assert_eq!(dist_spec(&capped), "1:1:1");
    }

    /// A random search over short tags, within what the grammar accepts.
    fn random_search(rng: &mut Rng) -> Search {
        let (mismatch, indel, total) = [
            (0, 0, 0),
            (1, 0, 1),
            (2, 0, 2),
            (0, 1, 1),
            (1, 1, 1),
            (1, 1, 2),
            (0, 2, 2),
            (2, 1, 3),
            (1, 2, 3),
        ][rng.below(9)];
        let anchor = [None, Some(Anchor::FivePrime), Some(Anchor::ThreePrime)][rng.below(3)]
            .filter(|&anchor| anchor != Anchor::ThreePrime || indel == 0);
        let bounded = anchor != Some(Anchor::FivePrime) && rng.below(3) == 0;
        Search {
            dist: Dist {
                mismatch,
                indel,
                total,
            },
            mode: Some(MatchMode::All),
            anchor,
            both_strands: anchor.is_none() && rng.below(2) == 0,
            window: bounded.then(|| 1 + rng.below(8)),
        }
    }

    fn flip(seq: &[u8]) -> Vec<u8> {
        let mut seq = seq.to_vec();
        reverse_complement(&mut seq);
        seq
    }

    fn found(a: &[u8], b: &[u8], search: &Search) -> Option<Overlap> {
        let flipped = (Tag::new(&flip(a)), Tag::new(&flip(b)));
        let strands = search.both_strands.then_some((&flipped.0, &flipped.1));
        let shape = Shape::of(search.anchor);
        collision(&Tag::new(a), &Tag::new(b), strands, search, shape)
    }

    #[test]
    fn test_reported_bases_match_both_tags_in_the_matcher() {
        let mut rng = Rng(0x5eed);
        let mut reported = 0;
        for _ in 0..4000 {
            let search = random_search(&mut rng);
            let letters: &[u8] = [&b"ACGT"[..], b"AC", b"ACGTNRY"][rng.below(3)];
            let (len_a, len_b) = (1 + rng.below(8), 1 + rng.below(8));
            let (a, b) = (rng.sample(len_a, letters), rng.sample(len_b, letters));
            let Some(overlap) = found(&a, &b, &search) else {
                continue;
            };
            reported += 1;
            let bases = overlap.bases.expect("short tags are compared exactly");
            let mut group = crate::matcher::CompiledGroup::new("g", vec![a.clone(), b.clone()]);
            group.dist = search.dist;
            group.revcomp = search.both_strands;
            group.anchor = search.anchor;
            let read = [bases.as_slice()];
            let mut scratch = crate::matcher::Scratch::new();
            let outcome = crate::matcher::match_group(&group, &mut scratch, &read);
            for tag_idx in 0..2 {
                assert!(
                    outcome.accepted.iter().any(|m| m.tag_idx == tag_idx),
                    "tag {tag_idx} of {:?} misses {:?} under {search:?}: {outcome:?}",
                    seqs_shown(&[&a, &b]),
                    String::from_utf8_lossy(&bases),
                );
            }
        }
        assert!(reported > 500, "the trials exercise the check: {reported}");
    }

    fn seqs_shown(tags: &[&[u8]]) -> Vec<String> {
        tags.iter()
            .map(|tag| String::from_utf8_lossy(tag).into_owned())
            .collect()
    }

    /// `seq` with up to `edits` random substitutions, insertions, and deletions.
    fn mutate(rng: &mut Rng, seq: &[u8], edits: usize, letters: &[u8]) -> Vec<u8> {
        let mut seq = seq.to_vec();
        for _ in 0..rng.below(edits + 1) {
            let (at, base) = (rng.below(seq.len() + 1), letters[rng.below(letters.len())]);
            match rng.below(3) {
                0 if at < seq.len() => seq[at] = base,
                1 => seq.insert(at, base),
                _ if at < seq.len() && seq.len() > 1 => drop(seq.remove(at)),
                _ => {}
            }
        }
        seq
    }

    /// The fewest disjoint pairs plus unpaired bases over the alignments of
    /// `inner` within `outer`, by a plain table.
    fn plain_edits(outer: &[u8], inner: &[u8], shape: Shape) -> usize {
        let mut row: Vec<usize> = (0..=outer.len())
            .map(|i| if shape.free_start { 0 } else { i })
            .collect();
        for (j, &base) in inner.iter().enumerate() {
            let mut next = vec![j + 1; outer.len() + 1];
            for (i, &other) in outer.iter().enumerate() {
                let missed = usize::from(mask(base) & mask(other) == 0);
                next[i + 1] = (row[i] + missed).min(row[i + 1] + 1).min(next[i] + 1);
            }
            row = next;
        }
        match shape.free_end {
            true => *row.iter().min().unwrap(),
            false => row[outer.len()],
        }
    }

    /// The fewest disjoint pairs plus unpaired bases over the alignments of
    /// `inner` within `outer` with at most `gaps` unpaired bases, by a plain table.
    fn plain_fewest(outer: &[u8], inner: &[u8], shape: Shape, gaps: usize) -> usize {
        let mut fewest: Vec<Vec<usize>> = (0..=outer.len())
            .map(|i| {
                let mut cell = vec![usize::MAX; gaps + 1];
                match shape.free_start {
                    true => cell[0] = 0,
                    false if i <= gaps => cell[i] = i,
                    false => {}
                }
                cell
            })
            .collect();
        for &base in inner {
            let mut next = vec![vec![usize::MAX; gaps + 1]; outer.len() + 1];
            for i in 0..=outer.len() {
                for g in 0..=gaps {
                    let mut best = usize::MAX;
                    if g > 0 {
                        best = best.min(fewest[i][g - 1].saturating_add(1));
                    }
                    if i > 0 {
                        let missed = usize::from(mask(base) & mask(outer[i - 1]) == 0);
                        best = best.min(fewest[i - 1][g].saturating_add(missed));
                        if g > 0 {
                            best = best.min(next[i - 1][g - 1].saturating_add(1));
                        }
                    }
                    next[i][g] = best;
                }
            }
            fewest = next;
        }
        let ends = match shape.free_end {
            true => 0..=outer.len(),
            false => outer.len()..=outer.len(),
        };
        ends.flat_map(|i| fewest[i].clone()).min().unwrap()
    }

    #[test]
    fn test_edit_bounds_agree_with_a_plain_table() {
        let mut rng = Rng(0xed17);
        for trial in 0..1600 {
            let letters: &[u8] = [&b"ACGT"[..], b"AC", b"ACGTNRX"][rng.below(3)];
            let len_x = match trial % 8 {
                0 => 65 + rng.below(70),
                _ => 1 + rng.below(20),
            };
            let x = rng.sample(len_x, letters);
            let len_y = [len_x, 1 + rng.below(len_x + 2)][rng.below(2)];
            let y = match rng.below(2) {
                0 => mutate(&mut rng, &x, 6, letters),
                _ => rng.sample(len_y, letters),
            };
            let shape = Shape {
                free_start: rng.below(2) == 0,
                free_end: rng.below(2) == 0,
            };
            let (outer, inner) = (Tag::new(&x), Tag::new(&y));
            let fewest = plain_edits(&x, &y, shape);
            let by_gaps: Vec<usize> = (0..5).map(|g| plain_fewest(&x, &y, shape, g)).collect();
            for budget in 0..8 {
                let shown = seqs_shown(&[&y, &x]);
                let within = edits_within(&outer, &inner, shape, budget);
                assert_eq!(within, fewest <= budget, "{shown:?} within {budget}");
                if within {
                    assert!(unmatched(&outer, &inner) <= budget, "{shown:?} counts");
                    assert!(shares_grams(&outer, &inner, budget), "{shown:?} 3-grams");
                }
                for (gaps, &capped) in by_gaps.iter().enumerate() {
                    if capped <= budget {
                        let banded = covered(&outer, &inner, shape, gaps, budget);
                        assert!(banded, "{shown:?} with {gaps} gaps within {budget}");
                    }
                }
            }
        }
    }

    #[test]
    fn test_long_tags_far_apart_are_ruled_out_before_the_table() {
        let mut rng = Rng(0x10ad);
        let sliding = Shape::of(None);
        let mut banded = 0;
        for _ in 0..50 {
            let (x, y) = (rng.sample(70, b"ACGT"), rng.sample(70, b"ACGT"));
            let (outer, inner) = (Tag::new(&x), Tag::new(&y));
            let shown = seqs_shown(&[&y, &x]);
            assert!(!edits_within(&outer, &inner, sliding, 8), "{shown:?}");
            banded += usize::from(!covered(&outer, &inner, sliding, 4, 8));
        }
        assert!(banded >= 40, "the diagonal band rules out {banded} of 50");
    }

    #[test]
    fn test_table_for_an_indel_budget_past_the_tags_stays_small() {
        let (outer, inner) = (Tag::new(b"ACGTACGT"), Tag::new(b"TGCATGCA"));
        let huge = Dist {
            mismatch: 0,
            indel: 40,
            total: 40,
        };
        let shape = Shape::of(None);
        let grid = Grid::fill(&outer, &inner, &huge, shape);
        assert!(grid.cells.len() <= 9 * 17 * 9 * 9, "{}", grid.cells.len());
    }

    #[test]
    fn test_a_table_past_the_cell_cap_is_never_filled() {
        // One base in fifty differs, so the filters pass and only the table could tell.
        let tag = Rng(0x500).sample(500, b"ACGT");
        let other: Vec<u8> = (tag.iter().enumerate())
            .map(|(at, &base)| match at % 50 {
                25 if base == b'A' => b'C',
                25 => b'A',
                _ => base,
            })
            .collect();
        let huge = budget(0, 50);
        let (outer, inner) = (Tag::new(&tag), Tag::new(&other));
        let shape = Shape::of(None);
        let size = Grid::size(&outer, &inner, &huge, shape);
        assert!(size > 500 * TABLE_CELLS, "{size}");
        let checked = search(huge, MatchMode::Nearest);
        CELLS_LEFT.set(GROUP_CELLS);
        let found = collision(&outer, &inner, None, &checked, shape).unwrap();
        assert!(found.bases.is_none());
        assert_eq!(CELLS_LEFT.get(), GROUP_CELLS, "no table was filled");
        let tags = vec![tag, other];
        let w = validate_group("g", &tags, &checked, 1).unwrap();
        assert!(w.len() == 1 && w[0].contains(TOO_COSTLY), "{w:?}");
    }

    #[test]
    fn test_pairs_past_the_group_cell_budget_are_taken_to_collide() {
        // Deleting the last base of either tag leaves ACGTA, one indel from both.
        let (a, b) = (Tag::new(b"ACGTAC"), Tag::new(b"ACGTAG"));
        let (checked, shape) = (search(budget(0, 1), MatchMode::Nearest), Shape::of(None));
        let size = Grid::size(&a, &b, &checked.dist, shape);
        CELLS_LEFT.set(size - 1);
        let found = collision(&a, &b, None, &checked, shape).unwrap();
        assert!(
            found.bases.is_none(),
            "taken to collide once the budget runs short"
        );
        assert_eq!(CELLS_LEFT.get(), size - 1, "no table was filled");
        CELLS_LEFT.set(4 * size);
        let found = collision(&a, &b, None, &checked, shape).unwrap();
        assert_eq!(found.bases.as_deref(), Some(&b"ACGTA"[..]));
        assert_eq!(CELLS_LEFT.get(), 2 * size, "both orders drew a table");
        let tags = seqs(&["ACGTAC", "ACGTAG"]);
        assert!(validate_group("g", &tags, &checked, 1).unwrap()[0].contains("can both match"));
        assert_eq!(
            CELLS_LEFT.get(),
            GROUP_CELLS - 2 * size,
            "each group starts afresh"
        );
    }

    /// Whether bases exist, no longer than the search window, that `outer`
    /// matches end to end and `inner` matches within as the search places it.
    fn bases_exist(outer: &[u8], inner: &[u8], search: &Search) -> bool {
        let (outer, inner) = (Tag::new(outer), Tag::new(inner));
        let reach = outer.len() + search.dist.indel;
        let longest = search.window.map_or(reach, |w| w.min(reach));
        let shape = Shape::of(search.anchor);
        (1..=longest).any(|len| {
            (0..1usize << (2 * len)).any(|code| {
                let bases: Vec<u8> = (0..len).map(|at| b"ACGT"[code >> (2 * at) & 3]).collect();
                aligns(&outer.masks, &bases, &search.dist, Shape::PINNED)
                    && aligns(&inner.masks, &bases, &search.dist, shape)
            })
        })
    }

    #[test]
    fn test_bases_matching_both_tags_are_found_whenever_they_exist() {
        let mut rng = Rng(0xb0a7);
        let mut collided = 0;
        for _ in 0..600 {
            let search = random_search(&mut rng);
            let letters: &[u8] = [&b"ACGT"[..], b"AC", b"ACGTNR"][rng.below(3)];
            let (len_a, len_b) = (1 + rng.below(4), 1 + rng.below(4));
            let (a, b) = (rng.sample(len_a, letters), rng.sample(len_b, letters));
            let mut orders = vec![(a.clone(), b.clone()), (b.clone(), a.clone())];
            if search.both_strands {
                orders.extend([(a.clone(), flip(&b)), (b.clone(), flip(&a))]);
            }
            let exists = orders
                .iter()
                .any(|(outer, inner)| bases_exist(outer, inner, &search));
            collided += usize::from(exists);
            assert_eq!(
                found(&a, &b, &search).is_some(),
                exists,
                "{:?} under {search:?}",
                seqs_shown(&[&a, &b])
            );
        }
        assert!(collided > 100, "the trials exercise collisions: {collided}");
    }

    /// A random search over every attribute the check reads, some the grammar refuses together.
    fn any_search(rng: &mut Rng, len: usize) -> Search {
        let (mismatch, indel, total) = [
            (0, 0, 0),
            (1, 0, 1),
            (2, 0, 2),
            (0, 1, 1),
            (1, 1, 1),
            (1, 1, 2),
            (0, 2, 2),
            (2, 1, 3),
        ][rng.below(8)];
        Search {
            dist: Dist {
                mismatch,
                indel,
                total,
            },
            mode: [None, Some(MatchMode::All), Some(MatchMode::Nearest)][rng.below(3)],
            anchor: [None, Some(Anchor::FivePrime), Some(Anchor::ThreePrime)][rng.below(3)],
            both_strands: rng.below(2) == 0,
            window: [
                None,
                None,
                Some(len),
                Some(len - 1),
                Some(1 + rng.below(2 * len)),
            ][rng.below(5)],
        }
    }

    /// Random plain tags of one length made from a few seeds by substitution, shift or flip.
    fn near_tags(rng: &mut Rng, len: usize, count: usize) -> Vec<Vec<u8>> {
        let seeds: Vec<Vec<u8>> = (0..1 + rng.below(3))
            .map(|_| rng.sample(len, b"ACGT"))
            .collect();
        (0..count)
            .map(|_| {
                let mut tag = seeds[rng.below(seeds.len())].clone();
                match rng.below(6) {
                    0 => tag = rng.sample(len, b"ACGT"),
                    1 => {
                        tag.remove(0);
                        tag.push(b"ACGT"[rng.below(4)]);
                    }
                    2 => tag = flip(&tag),
                    _ => {}
                }
                for _ in 0..rng.below(4) {
                    let at = rng.below(len);
                    tag[at] = b"ACGT"[rng.below(4)];
                }
                tag
            })
            .collect()
    }

    /// The tags with a few others put among them: nested, ambiguous, lowercase or with U.
    fn with_others(rng: &mut Rng, mut tags: Vec<Vec<u8>>) -> Vec<Vec<u8>> {
        for _ in 0..1 + rng.below(4) {
            let tag = tags[rng.below(tags.len())].clone();
            let other = match rng.below(5) {
                0 => tag[..1 + rng.below(tag.len())].to_vec(),
                1 => {
                    let flank = 1 + rng.below(2);
                    [rng.sample(flank, b"ACGT"), tag].concat()
                }
                2 => {
                    let mut coded = tag;
                    let at = rng.below(coded.len());
                    coded[at] = b"NRYKMSWBDHV"[rng.below(11)];
                    coded
                }
                3 => tag.to_ascii_lowercase(),
                _ => tag
                    .iter()
                    .map(|&base| if base == b'T' { b'U' } else { base })
                    .collect(),
            };
            let at = rng.below(tags.len() + 1);
            tags.insert(at, other);
        }
        tags
    }

    /// A group's warnings or refusal, the pairs found to collide, and the cells left.
    type Verdict = (Result<Vec<String>, String>, Vec<(usize, usize)>, usize);

    /// The verdict on every pair of `seqs`, or those the index picks, on this thread or across `threads`.
    fn verdict(
        seqs: &[Vec<u8>],
        search: &Search,
        cells: usize,
        indexed: bool,
        threads: usize,
    ) -> Verdict {
        let pool = (threads > 1).then(|| {
            let pool = ThreadPoolBuilder::new().num_threads(threads).build();
            pool.expect("a pool of threads")
        });
        let pool = pool.as_ref();
        let likely = indexed.then(|| Likely::new(seqs, search, pool)).flatten();
        let (result, found) = compare("g", seqs, search, Vec::new(), cells, likely, pool);
        (
            result.map_err(|err| err.to_string()),
            found,
            CELLS_LEFT.get(),
        )
    }

    #[test]
    fn test_comparing_only_likely_pairs_gives_the_verdict_of_every_pair() {
        let mut rng = Rng(0x11ce);
        let (mut indexed, mut mixed, mut refused, mut warned, mut past, mut costly) =
            (0, 0, 0, 0, 0, 0);
        for trial in 0..500 {
            // Every tenth set is large and every twentieth spread, so some count past the limit.
            let (spread, large) = (trial % 20 == 5, trial % 10 == 0);
            let len = match rng.below(8) {
                _ if large => 4 + rng.below(4),
                0 => 32 + rng.below(2),
                1 | 2 => 17 + rng.below(15),
                _ => 3 + rng.below(14),
            };
            let count = match large {
                true => 50 + rng.below(50),
                false => 2 + rng.below(40),
            };
            let mut search = any_search(&mut rng, len);
            let mut seqs = match spread {
                true => spread_from(&mut rng, 90 + count % 20, 8, 3),
                false => near_tags(&mut rng, len, count),
            };
            if !spread && rng.below(4) == 0 {
                seqs = with_stretch(&mut rng, seqs);
            }
            if spread {
                search.dist = budget(1, 1);
                search.window = None;
            }
            if rng.below(3) == 0 {
                seqs = with_others(&mut rng, seqs);
                mixed += 1;
            }
            let costly_tables = large && search.dist.indel > 1;
            let cells = match (spread || large, rng.below(4)) {
                _ if costly_tables => rng.below(4_000),
                (true, 0 | 1) | (false, 1..) => GROUP_CELLS,
                _ => rng.below(4_000),
            };
            let every = verdict(&seqs, &search, cells, false, 1);
            let likely = verdict(&seqs, &search, cells, true, 1);
            let shown: Vec<String> = seqs
                .iter()
                .map(|seq| String::from_utf8_lossy(seq).into_owned())
                .collect();
            assert_eq!(
                every, likely,
                "{shown:?} under {search:?} with {cells} cells"
            );
            indexed += usize::from(
                Likely::new(&seqs, &search, None)
                    .is_some_and(|likely| planned(likely, Reach::of(&search))),
            );
            refused += usize::from(every.0.is_err());
            warned += usize::from(every.0.as_ref().is_ok_and(|w| !w.is_empty()));
            past += usize::from(every.1.len() >= COUNTED_PAIRS);
            let message = |w: &[String]| w.iter().any(|w| w.contains(TOO_COSTLY));
            costly += usize::from(
                every
                    .0
                    .as_ref()
                    .map_or_else(|e| e.contains(" may "), |w| message(w)),
            );
        }
        let tallies = [indexed, mixed, refused, warned, past, costly];
        assert!(tallies.iter().all(|&n| n > 10), "{tallies:?}");
    }

    /// The tags with one stretch of bases, the same in every tag, written over them.
    fn with_stretch(rng: &mut Rng, mut tags: Vec<Vec<u8>>) -> Vec<Vec<u8>> {
        let len = tags[0].len();
        let span = 1 + rng.below(len);
        let at = rng.below(len - span + 1);
        let stretch = match rng.below(2) {
            0 => vec![b"ACGT"[rng.below(4)]; span],
            _ => rng.sample(span, b"ACGT"),
        };
        for tag in &mut tags {
            tag[at..at + span].copy_from_slice(&stretch);
        }
        tags
    }

    /// Whether `likely` looks up blocks for `reach` rather than checking every tag.
    fn planned(mut likely: Likely, reach: Reach) -> bool {
        let at = likely.plan(reach, None);
        likely.plans[at].1.is_some()
    }

    /// The probe of row tag `code` and, with `both_strands`, of its reverse complement.
    fn row_of(code: u64, len: usize, both_strands: bool) -> Sides {
        Sides {
            forward: Probe::new(code, len),
            flipped: both_strands.then(|| Probe::new(flipped_code(code, len), len)),
        }
    }

    #[test]
    fn test_likely_partners_are_the_plain_tags_within_reach() {
        let mut rng = Rng(0xb10c);
        let mut blocked = 0;
        for _ in 0..300 {
            let (len, count) = (4 + rng.below(29), 2 + rng.below(120));
            let mut seqs = near_tags(&mut rng, len, count);
            if rng.below(3) == 0 {
                seqs = with_stretch(&mut rng, seqs);
            }
            let search = any_search(&mut rng, len);
            let reach = match rng.below(2) {
                0 => Reach::Substitutions(rng.below(6)),
                _ => Reach::Edits(rng.below(6), 1 + rng.below(4)),
            };
            let codes: Vec<u64> = seqs.iter().map(|seq| packed(seq).unwrap()).collect();
            let probes: Vec<Probe> = codes.iter().map(|&code| Probe::new(code, len)).collect();
            let shape = Shape::of(search.anchor);
            blocked += usize::from(planned(Likely::new(&seqs, &search, None).unwrap(), reach));
            let mut likely = Likely::new(&seqs, &search, None).unwrap();
            let at = likely.plan(reach, None);
            let mut seen = Seen::default();
            for i in 0..seqs.len() {
                let row = row_of(codes[i], len, search.both_strands);
                let within = |&j: &usize| reach.admits(&row, &probes[j], len, shape);
                let expected: Vec<usize> = (i + 1..seqs.len()).filter(within).collect();
                let shown = seqs_shown(&[&seqs[i]]);
                assert_eq!(
                    likely.partners(i, at, &mut seen),
                    expected,
                    "{shown:?} under {reach:?}"
                );
            }
        }
        assert!(blocked > 50, "the trials look up blocks: {blocked}");
    }

    #[test]
    fn test_probes_bound_alignments_as_gapped_does() {
        let mut rng = Rng(0x9a9e);
        let mut aligned = 0;
        for _ in 0..4000 {
            let len = 1 + rng.below(32);
            let a = rng.sample(len, b"ACGT");
            let mut b = mutate(&mut rng, &a, 4, b"ACGT");
            b.resize(len, b'C');
            let shape = Shape {
                free_start: rng.below(2) == 0,
                free_end: rng.below(2) == 0,
            };
            let (budget, gaps) = (rng.below(7), rng.below(10));
            let (outer, inner) = (Tag::new(&a), Tag::new(&b));
            let bounded = unmatched(&outer, &inner) <= budget
                && shares_grams(&outer, &inner, budget)
                && covered(&outer, &inner, shape, gaps, budget)
                && edits_within(&outer, &inner, shape, budget);
            let probe = |seq: &[u8]| Probe::new(packed(seq).unwrap(), len);
            let held = probe(&a).holds(&probe(&b), len, shape, budget, gaps);
            let ends = (shape.free_start, shape.free_end);
            assert_eq!(
                held,
                bounded,
                "{:?} {ends:?} {budget} {gaps}",
                seqs_shown(&[&a, &b])
            );
            aligned += usize::from(held);
        }
        assert!(aligned > 500, "the trials hold alignments: {aligned}");
    }

    #[test]
    fn test_pairs_that_collide_or_fill_a_table_are_within_reach() {
        let mut rng = Rng(0x7ab1e);
        let mut admitted = 0;
        for _ in 0..4000 {
            let len = 1 + rng.below(12);
            let a = rng.sample(len, b"ACGT");
            let b = match rng.below(3) {
                0 => rng.sample(len, b"ACGT"),
                _ => {
                    let mut b = mutate(&mut rng, &a, 3, b"ACGT");
                    b.resize(len, b'A');
                    b
                }
            };
            let search = any_search(&mut rng, len);
            let codes = [packed(&a).unwrap(), packed(&b).unwrap()];
            let probes = codes.map(|code| Probe::new(code, len));
            let row = row_of(codes[0], len, search.both_strands);
            let shape = Shape::of(search.anchor);
            let within = Reach::of(&search).admits(&row, &probes[1], len, shape);
            let tally = Tally::new("g", &[], &search, Vec::new());
            for checked in [&search, &tally.substitutions, &tally.exact_only] {
                CELLS_LEFT.set(GROUP_CELLS);
                let collides = found(&a, &b, checked).is_some();
                let filled = CELLS_LEFT.get() < GROUP_CELLS;
                let shown = seqs_shown(&[&a, &b]);
                assert!(
                    within || !(collides || filled),
                    "{shown:?} under {checked:?}"
                );
            }
            admitted += usize::from(within);
        }
        assert!(
            admitted > 1000,
            "the trials hold pairs within reach: {admitted}"
        );
    }

    #[test]
    fn test_packed_tags_hold_their_bases_in_order() {
        let code = packed(b"ACGTu").unwrap();
        assert_eq!(
            (0..5).map(|at| bases(code, at, 1)).collect::<Vec<_>>(),
            [0, 1, 2, 3, 3]
        );
        assert_eq!(bases(code, 1, 3), 0b11_10_01);
        assert_eq!(flipped_code(code, 5), packed(b"AACGT").unwrap());
        assert_eq!(differ(code, packed(b"ACCTA").unwrap()), 2);
        assert_eq!(packed(b"ACGN"), None);
        assert_eq!(packed(&[b'A'; 33]), None);
        let full = packed(&[b'T'; 32]).unwrap();
        assert_eq!((full, bases(full, 0, 32)), (u64::MAX, u64::MAX));
    }

    #[test]
    fn test_columns_built_across_threads_are_those_built_alone() {
        let mut rng = Rng(0xc01);
        let pool = ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let mut wide = 0;
        for _ in 0..10 {
            let len = 9 + rng.below(24);
            let count = (1 << 17) + rng.below(1 << 17);
            let seqs: Vec<Vec<u8>> = match rng.below(3) {
                0 => near_tags(&mut rng, len, count),
                _ => (0..count).map(|_| rng.sample(len, b"ACGT")).collect(),
            };
            let codes: Vec<u64> = seqs.iter().map(|seq| packed(seq).unwrap()).collect();
            let members: Vec<u32> = (0..count as u32).filter(|_| rng.below(8) != 0).collect();
            let q = 9 + rng.below(len - 8);
            let from = rng.below(len - q + 1);
            wide += usize::from(q > 16);
            let alone = Column::new(&members, &codes, from, q, None);
            let across = Column::new(&members, &codes, from, q, Some(&pool));
            assert_eq!(
                (alone.shift, &alone.starts, &alone.tags),
                (across.shift, &across.starts, &across.tags),
                "{len} bp, {q} from {from}"
            );
        }
        assert!(wide > 2, "columns of more than 16 bases: {wide}");
    }

    #[test]
    fn test_degeneracy_products() {
        assert_eq!(degeneracy(b"ACGT"), 1);
        assert_eq!(degeneracy(b"NNNNNNNN"), 65536); // 4^8
        assert_eq!(degeneracy(b"ACGTR"), 2); // one two-way code
        assert_eq!(degeneracy(b"ACGTB"), 3); // one three-way code
    }

    #[test]
    fn test_distinct_barcodes_pass() {
        let w = validate_group(
            "g",
            &seqs(&["AAAA", "CCCC", "GGGG"]),
            &search(dist(1), MatchMode::All),
            1,
        )
        .unwrap();
        assert!(w.is_empty(), "well-separated barcodes are clean: {w:?}");
    }

    #[test]
    fn test_indistinguishable_pair_fails_regardless_of_mode() {
        // AAAW (W = A|T) covers AAAA at every position -> a read AAAA matches
        // both at dist 0.
        for mode in [MatchMode::All, MatchMode::Nearest] {
            let err = validate_group("g", &seqs(&["AAAA", "AAAW"]), &search(dist(0), mode), 1)
                .unwrap_err()
                .to_string();
            assert!(err.contains("indistinguishable"), "{err}");
        }
    }

    #[test]
    fn test_within_dist_overlap_is_mode_aware() {
        // AAAA vs AATT differ at 2 positions; at dist=1 (k=1) D=2 <= 2*k ->
        // overlap.
        let tags = seqs(&["AAAA", "AATT"]);
        // mode=all: hard error.
        let err = validate_group("g", &tags, &search(dist(1), MatchMode::All), 1)
            .unwrap_err()
            .to_string();
        assert!(err.contains("mode=all"), "{err}");
        // mode=nearest: warning, not error.
        let w = validate_group("g", &tags, &search(dist(1), MatchMode::Nearest), 1).unwrap();
        assert_eq!(w.len(), 1, "one collision warning: {w:?}");
        assert!(w[0].contains("within dist=1"));
    }

    #[test]
    fn test_well_separated_pair_ok_at_dist() {
        // AAAA vs TTTT differ at all 4 positions; at dist=1, D=4 > 2 -> no
        // collision.
        assert!(
            validate_group(
                "g",
                &seqs(&["AAAA", "TTTT"]),
                &search(dist(1), MatchMode::All),
                1
            )
            .unwrap()
            .is_empty()
        );
    }

    #[test]
    fn test_explosion_hard_cap_errors() {
        // 10 fully-degenerate positions plus a 3-way `B` = 4^10 * 3 ~= 3.1M,
        // over the 1<<20 cap. The `B` keeps it from being all-N (which has its
        // own, earlier error), so this exercises the cap.
        let err = validate_group(
            "g",
            &seqs(&["NNNNNNNNNNB"]),
            &search(dist(0), MatchMode::All),
            1,
        )
        .unwrap_err()
        .to_string();
        assert!(err.contains("cap"), "{err}");
    }

    #[test]
    fn test_all_n_tag_is_rejected_with_slicing_hint() {
        // A short all-N tag (NNNN = 256, under the degeneracy cap) is still
        // rejected: it matches any 4 bases, so it is a positional span, not a
        // barcode. This is the gap the cap alone misses.
        let err = validate_group("bc", &seqs(&["NNNN"]), &search(dist(0), MatchMode::All), 1)
            .unwrap_err()
            .to_string();
        assert!(err.contains("all-N"), "{err}");
        assert!(
            err.contains("loc=") || err.contains("@group"),
            "suggests slicing: {err}"
        );
    }

    #[test]
    fn test_lowercase_all_n_tag_is_rejected() {
        // The mask is case-insensitive, so lowercase nnnn is caught too.
        assert!(
            validate_group("bc", &seqs(&["nnnn"]), &search(dist(0), MatchMode::All), 1).is_err()
        );
    }

    #[test]
    fn test_partially_degenerate_tag_is_not_all_n() {
        // A tag with any non-N base is not all-N; NNNANNN (4^6 = 4096, at the
        // warn threshold, not over it) is accepted, so the all-N guard does not
        // fire on it.
        assert!(
            validate_group(
                "bc",
                &seqs(&["NNNANNN"]),
                &search(dist(0), MatchMode::All),
                1
            )
            .is_ok()
        );
    }

    #[test]
    fn test_mask_covers_every_iupac_code() {
        // Concrete bases occupy one bit, U aliases T, each ambiguity code is the
        // union of its member bits, and N is all four. The mask upper-cases first,
        // so case is irrelevant; any byte that is not a code is the empty set.
        let expected: &[(u8, u8)] = &[
            (b'A', 0b0001),
            (b'C', 0b0010),
            (b'G', 0b0100),
            (b'T', 0b1000),
            (b'U', 0b1000),
            (b'R', 0b0101), // A G
            (b'Y', 0b1010), // C T
            (b'S', 0b0110), // C G
            (b'W', 0b1001), // A T
            (b'K', 0b1100), // G T
            (b'M', 0b0011), // A C
            (b'B', 0b1110), // C G T
            (b'D', 0b1101), // A G T
            (b'H', 0b1011), // A C T
            (b'V', 0b0111), // A C G
            (b'N', 0b1111),
        ];
        for &(code, bits) in expected {
            assert_eq!(mask(code), bits, "mask({})", code as char);
            assert_eq!(
                mask(code.to_ascii_lowercase()),
                bits,
                "mask is case-insensitive for {}",
                code as char
            );
        }
        for &junk in b"X-. 0" {
            assert_eq!(
                mask(junk),
                0,
                "non-code {:?} maps to the empty set",
                junk as char
            );
        }
    }

    #[test]
    fn test_complement_covers_every_iupac_code() {
        // Watson-Crick on ACGT, U complements like T, and each ambiguity code maps
        // to the code of its complemented member set (e.g. R={A,G} -> {T,C}=Y).
        // Case is preserved; unrecognized bytes pass through unchanged.
        let pairs: &[(u8, u8)] = &[
            (b'A', b'T'),
            (b'C', b'G'),
            (b'G', b'C'),
            (b'T', b'A'),
            (b'U', b'A'),
            (b'R', b'Y'),
            (b'Y', b'R'),
            (b'S', b'S'),
            (b'W', b'W'),
            (b'K', b'M'),
            (b'M', b'K'),
            (b'B', b'V'),
            (b'V', b'B'),
            (b'D', b'H'),
            (b'H', b'D'),
            (b'N', b'N'),
        ];
        for &(base, comp) in pairs {
            assert_eq!(complement(base), comp, "complement({})", base as char);
            assert_eq!(
                complement(base.to_ascii_lowercase()),
                comp.to_ascii_lowercase(),
                "complement preserves case for {}",
                base as char
            );
        }
        for &junk in b"X-* " {
            assert_eq!(
                complement(junk),
                junk,
                "unknown byte {:?} passes through",
                junk as char
            );
        }
    }

    #[test]
    fn test_reverse_complement_mixed_case_and_ambiguity() {
        // Reverse the bytes, then complement each, preserving case. AACG ->
        // (reverse) GCAA -> (complement) CGTT.
        let mut seq = b"AACG".to_vec();
        reverse_complement(&mut seq);
        assert_eq!(&seq, b"CGTT");
        // Lowercase plus ambiguity codes: rySw -> (reverse) wSyr -> (complement)
        // wSry (w<->w, S<->S self-complement; y->r, r->y).
        let mut mixed = b"rySw".to_vec();
        reverse_complement(&mut mixed);
        assert_eq!(&mixed, b"wSry");
    }

    #[test]
    fn test_single_tag_degeneracy_warns_under_cap() {
        // 4^7 = 16384 expansions: past the per-tag warn threshold (4096) but well
        // under the hard cap, and not all-N (the trailing A), so it is accepted
        // with a soft warning rather than rejected.
        let w = validate_group(
            "g",
            &seqs(&["NNNNNNNA"]),
            &search(dist(0), MatchMode::All),
            1,
        )
        .unwrap();
        assert_eq!(w.len(), 1, "one per-tag degeneracy warning: {w:?}");
        assert!(w[0].contains("highly degenerate"), "{}", w[0]);
    }

    #[test]
    fn test_group_total_degeneracy_warns_under_cap() {
        // Two tags of 4^8 = 65536 add 131070 sequences past one per tag: each is
        // under the per-tag cap, but together they clear the group warn threshold
        // (100_000) while staying under the group cap. They differ only at the last
        // position, so at dist=0 they do not collide.
        let w = validate_group(
            "g",
            &seqs(&["NNNNNNNNA", "NNNNNNNNC"]),
            &search(dist(0), MatchMode::All),
            1,
        )
        .unwrap();
        let added = "group `g`: ambiguity codes add 131070 sequences to its 2 tags (consider tightening the degenerate positions)";
        assert_eq!(w.last().map(String::as_str), Some(added), "{w:?}");
    }

    #[test]
    fn test_group_total_hard_cap_errors() {
        // Ten tags of 4^10 = 1_048_576 each (exactly the per-tag cap, so none trips
        // it individually) add 10_485_750 past one per tag, over the 10_000_000 cap.
        let big = vec![b"NNNNNNNNNNA".to_vec(); 10];
        let err = validate_group("g", &big, &search(dist(0), MatchMode::All), 1)
            .unwrap_err()
            .to_string();
        let over = "group `g`: ambiguity codes add 10485750 sequences to its 10 tags, over the 10000000 cap";
        assert_eq!(err, over);
    }

    #[test]
    fn test_plain_tags_past_the_group_warn_threshold_draw_no_degeneracy_warning() {
        let mut rng = Rng(0xce11);
        let (mut seen, mut tags) = (std::collections::HashSet::new(), Vec::new());
        while tags.len() <= GROUP_DEGEN_WARN as usize {
            let tag = rng.sample(16, b"ACGT");
            if seen.insert(tag.clone()) {
                tags.push(tag);
            }
        }
        let w = validate_group("g", &tags, &search(dist(0), MatchMode::Nearest), 1).unwrap();
        assert_eq!(w, Vec::<String>::new());
    }

    #[test]
    fn test_group_cap_counts_only_the_sequences_ambiguity_codes_add() {
        // These sixteen tags expand to 10_000_016 sequences, 10_000_000 more than
        // one per tag: exactly the cap.
        let blocks = [
            "NNNNNNNNNR",
            "NNNNNNNR",
            "NNNNNN",
            "NNNNN",
            "NNNNR",
            "NNNR",
            "NN",
        ];
        let tags: Vec<Vec<u8>> = std::iter::repeat_n("NNNNNNNNNN", 9)
            .chain(blocks)
            .enumerate()
            .map(|(i, block)| {
                let prefix = (0..3).map(|at| b"ACGT"[i >> (2 * at) & 3]);
                let mut tag: Vec<u8> = prefix.chain(block.bytes()).collect();
                tag.resize(16, b'A');
                tag
            })
            .collect();
        let w = validate_group("g", &tags, &search(dist(0), MatchMode::All), 1).unwrap();
        let added = "group `g`: ambiguity codes add 10000000 sequences to its 16 tags (consider tightening the degenerate positions)";
        assert_eq!(w.last().map(String::as_str), Some(added), "{w:?}");
        let per_tag = w.iter().filter(|w| w.contains("highly degenerate"));
        assert_eq!(per_tag.count(), 11, "{w:?}");
    }

    /// `count` random plain tags of `len` bases, each drawn once when `distinct`.
    fn drawn(rng: &mut Rng, count: usize, len: usize, distinct: bool) -> Vec<Vec<u8>> {
        let mut seen = std::collections::HashSet::new();
        let mut tags = Vec::with_capacity(count);
        while tags.len() < count {
            let tag = rng.sample(len, b"ACGT");
            if !distinct || seen.insert(tag.clone()) {
                tags.push(tag);
            }
        }
        tags
    }

    /// Large groups, each with its search and cell budget, whose verdicts are pinned.
    fn large_groups() -> Vec<(&'static str, Vec<Vec<u8>>, Search, usize)> {
        let mut rng = Rng(0x1a29e);
        let nearest = |dist: Dist| search(dist, MatchMode::Nearest);
        let mut groups = vec![
            (
                "dense",
                drawn(&mut rng, 20_000, 10, true),
                nearest(dist(1)),
                GROUP_CELLS,
            ),
            (
                "repeats",
                drawn(&mut rng, 20_000, 10, false),
                nearest(dist(1)),
                GROUP_CELLS,
            ),
            (
                "spread",
                spread_from(&mut rng, 2_000, 12, 4),
                nearest(dist(1)),
                GROUP_CELLS,
            ),
            (
                "indels",
                drawn(&mut rng, 6_000, 9, true),
                nearest(budget(0, 1)),
                GROUP_CELLS,
            ),
            (
                "ties",
                drawn(&mut rng, 6_000, 9, true),
                search(budget(1, 1), MatchMode::All),
                GROUP_CELLS,
            ),
            (
                "cells",
                drawn(&mut rng, 3_000, 12, true),
                nearest(budget(0, 2)),
                300_000,
            ),
            (
                "unset",
                drawn(&mut rng, 8_000, 11, true),
                unset(dist(2)),
                GROUP_CELLS,
            ),
        ];
        let mut flipped = drawn(&mut rng, 10_000, 14, true);
        flipped.push(flip(&flipped[1234]));
        let both = Search {
            both_strands: true,
            ..nearest(dist(1))
        };
        groups.push(("flipped", flipped, both, GROUP_CELLS));
        let mut mixed = drawn(&mut rng, 8_000, 12, true);
        for (at, tag) in [
            (100, "ACGTNACGTACG"),
            (4_000, "ACGTACGTACGTA"),
            (7_000, "GATTACA"),
        ] {
            mixed.insert(at, tag.as_bytes().to_vec());
        }
        groups.push(("mixed", mixed, nearest(dist(1)), GROUP_CELLS));
        let mut loose = drawn(&mut rng, 8_000, 12, true);
        for (at, tag) in [
            (10, "ACGTNACGTACG"),
            (3_000, "ACGTACGTACGTA"),
            (6_000, "GATTACAGATTACA"),
        ] {
            loose.insert(at, tag.as_bytes().to_vec());
        }
        groups.push(("loose", loose, nearest(dist(1)), GROUP_CELLS));
        let mut late = drawn(&mut rng, 20_000, 10, true);
        late.push(late[17_000].clone());
        groups.push(("late", late, nearest(dist(1)), GROUP_CELLS));
        let mut anchored = drawn(&mut rng, 5_000, 10, true);
        anchored.push(anchored[17][..8].to_vec());
        let five = Search {
            anchor: Some(Anchor::FivePrime),
            ..nearest(budget(1, 1))
        };
        groups.push(("anchored", anchored, five, GROUP_CELLS));
        let every: Vec<Vec<u8>> = drawn(&mut rng, 300, 6, true)
            .into_iter()
            .map(|tag| [&b"N"[..], &tag].concat())
            .collect();
        groups.push(("every", every.clone(), nearest(dist(1)), GROUP_CELLS));
        let all = search(dist(1), MatchMode::All);
        groups.push(("every-all", every, all, GROUP_CELLS));
        groups
    }

    /// An FNV-1a digest of a verdict's every message, pair and cell count.
    fn digest(verdict: &Verdict) -> u64 {
        format!("{verdict:?}")
            .bytes()
            .fold(0xcbf2_9ce4_8422_2325, |hash, byte| {
                (hash ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3)
            })
    }

    /// A verdict in one line: its kind, pairs found, cells left, digest and first message.
    fn summary(label: &str, verdict: &Verdict) -> String {
        let (kind, first) = match &verdict.0 {
            Ok(w) if w.is_empty() => ("passed", ""),
            Ok(w) => ("warned", w[0].as_str()),
            Err(e) => ("refused", e.as_str()),
        };
        let opening = first.trim_start_matches("group `g`: ").split(" (").next();
        let (found, left, digest) = (verdict.1.len(), verdict.2, digest(verdict));
        format!(
            "{label}: {kind}, {found} pairs, {left} cells left, {digest:016x}, {}",
            opening.unwrap_or("")
        )
    }

    #[test]
    fn test_large_groups_keep_their_verdicts() {
        let pinned = [
            "dense: warned, 1000 pairs, 134217728 cells left, 9f42251af8b3c80f, tags `TGGTGATAGG` and `TGCTGTTAGG` can both match one read within dist=1",
            "repeats: refused, 667 pairs, 134217728 cells left, 5115ce2cccb6c6c1, tags `TCTCTCTTTA` and `TCTCTCTTTA` are indistinguishable",
            "spread: passed, 0 pairs, 134217728 cells left, 8598f60b3216f04a, ",
            "indels: warned, 1000 pairs, 133311428 cells left, 71035787efc2f98b, tags `CCCTAGGTC` and `CCCCTCAGG` can both match one read within dist=0:1",
            "ties: refused, 1001 pairs, 133300628 cells left, 07ab57306de1cab7, tags `CAGACGCCT` and `GAGACGCCA` can both match one read within dist=1:1",
            "cells: warned, 1000 pairs, 1650 cells left, 28ccbc4a026fb32a, tags `CCCCGGGGCAGT` and `TCGGGCGGGCAG` can both match one read within dist=0:2",
            "unset: warned, 1000 pairs, 134217728 cells left, b4ae532c20016796, tags `CGAATACGGAA` and `AGGATTGGGAA` can both match one read within dist=2",
            "flipped: refused, 64 pairs, 134217728 cells left, be8dcf89a3b7f25b, tags `CAATATCTCCCCGG` and `CCGGGGAGATATTG` are reverse complements of each other",
            "mixed: refused, 865 pairs, 134217728 cells left, 840c47d85ffcbc76, tags `GATTACAAGTAT` and `GATTACA` are indistinguishable",
            "loose: warned, 1000 pairs, 134217728 cells left, c54f222fe67b817d, tags `TTTTCCCATCCG` and `GTTTTCCATCCG` can both match one read within dist=1",
            "late: refused, 1001 pairs, 134217728 cells left, 61e34dd79370b92f, tags `CCGCATGCAC` and `CCGCATGCAC` are indistinguishable",
            "anchored: refused, 1001 pairs, 133119908 cells left, 04f0cdbec1126625, tags `AGCGTCCGGC` and `AGCGTCCG` are indistinguishable",
            "every: warned, 1000 pairs, 134217728 cells left, 91a417bba0c4bfe5, tags `NCTTAGA` and `NTTGAGA` can both match one read within dist=1",
            "every-all: refused, 1 pairs, 134217728 cells left, 4e213492ef9f2d7f, tags `NCTTAGA` and `NTTGAGA` can both match one read within dist=1",
        ];
        let groups = large_groups();
        for threads in [1, 2, 3, 8] {
            let verdicts: Vec<String> = groups
                .iter()
                .map(|(label, seqs, search, cells)| {
                    summary(label, &verdict(seqs, search, *cells, true, threads))
                })
                .collect();
            assert_eq!(verdicts, pinned, "at {threads} threads");
        }
    }

    /// A random group of up to a few thousand tags, with its search and cell budget, of many shapes.
    fn random_group(rng: &mut Rng) -> (Vec<Vec<u8>>, Search, usize) {
        let len = 4 + rng.below(9);
        let mut search = any_search(rng, len);
        let mut cells = match rng.below(3) {
            0 => rng.below(4_000),
            1 => rng.below(40_000),
            _ => GROUP_CELLS,
        };
        let (count, width, distinct) = (rng.below(3_000), 6 + rng.below(5), rng.below(3) != 0);
        let mut seqs = match rng.below(6) {
            0 => spread_from(rng, 100 + count / 10, 10, 3),
            1 | 2 => drawn(rng, 200 + count, width, distinct),
            _ => near_tags(rng, len, 2 + count / 20),
        };
        if rng.below(4) == 0 {
            seqs = with_stretch(rng, seqs);
        }
        if rng.below(3) == 0 {
            seqs = with_others(rng, seqs);
        }
        for _ in 0..[0, 0, 1, 2][rng.below(4)] {
            let (from, to) = (rng.below(seqs.len()), rng.below(seqs.len() + 1));
            let copy = match rng.below(3) {
                0 => flip(&seqs[from]),
                _ => seqs[from].clone(),
            };
            seqs.insert(to, copy);
        }
        if seqs.len() > 160 {
            search.dist = dist(rng.below(3));
            cells = GROUP_CELLS;
        }
        (seqs, search, cells)
    }

    #[test]
    fn test_checking_across_threads_gives_the_verdict_of_one_thread() {
        let mut rng = Rng(0x7e4d);
        let (mut refused, mut warned, mut past, mut costly, mut starved) = (0, 0, 0, 0, 0);
        for trial in 0..240 {
            let (seqs, search, cells) = random_group(&mut rng);
            let indexed = trial % 5 != 4 || seqs.len() > 200;
            let alone = verdict(&seqs, &search, cells, indexed, 1);
            for threads in [2, 3, 8] {
                let across = verdict(&seqs, &search, cells, indexed, threads);
                let shown = seqs_shown(&seqs.iter().map(Vec::as_slice).collect::<Vec<_>>());
                assert_eq!(
                    across, alone,
                    "{threads} threads, {shown:?} under {search:?} with {cells} cells"
                );
            }
            refused += usize::from(alone.0.is_err());
            warned += usize::from(alone.0.as_ref().is_ok_and(|w| !w.is_empty()));
            past += usize::from(alone.1.len() >= COUNTED_PAIRS);
            let message = |w: &[String]| w.iter().any(|w| w.contains(TOO_COSTLY));
            costly += usize::from(
                alone
                    .0
                    .as_ref()
                    .map_or_else(|e| e.contains(" may "), |w| message(w)),
            );
            starved += usize::from(cells < GROUP_CELLS && alone.2 < 1_000);
        }
        let tallies = [refused, warned, past, costly, starved];
        assert!(tallies.iter().all(|&n| n > 5), "{tallies:?}");
    }
}
