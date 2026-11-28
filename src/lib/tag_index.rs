//! An index of a group's plain ACGT tags of one length that finds the tags
//! within a substitution budget of some read bases without visiting the rest.
//!
//! Each tag is split into blocks of bases. Bases within the budget of a tag
//! differ from it, in at least one block, at no more than the budget divided
//! by the number of blocks. So the tags near some bases are among those whose
//! bases in one block equal that block of the read bases, or a variant of it
//! with that few substitutions. Each block holds the tags in the order of their
//! bases there, and a tag looked up is kept only when it is within the budget
//! over all of its bases. A read base other than A, C, G, T or U, such as an
//! `N`, differs from every tag base.

use std::fmt;

/// The two bits of a plain base, or this for a base that no tag holds.
const MISSING: u64 = 4;

/// The low bit of each base of a packed sequence of 32 bases.
const LOW_BITS: u64 = 0x5555_5555_5555_5555;

/// How much more a block lookup costs than checking one tag it finds.
const LOOKUP_COST: f64 = 8.0;

/// The two bits of a plain base, with U read as T, or [`MISSING`] for any other byte.
fn code(base: u8) -> u64 {
    match base {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' | b'U' | b'u' => 3,
        _ => MISSING,
    }
}

/// The `bases` bases from base `from` of a packed sequence.
fn span(packed: u64, from: usize, bases: usize) -> u64 {
    let kept = u64::MAX.checked_shr(64 - 2 * bases as u32).unwrap_or(0);
    packed >> (2 * from) & kept
}

/// A tag as two bits per base, the first base lowest, when every base is plain.
fn packed(tag: &[u8]) -> Option<u64> {
    tag.iter().rev().try_fold(0, |packed, &base| {
        let code = code(base);
        (code != MISSING).then_some(packed << 2 | code)
    })
}

/// How many sequences are within `radius` substitutions of `bases` bases.
fn variants(bases: usize, radius: usize) -> f64 {
    let mut choose = 1.0;
    let mut total = 0.0;
    for subs in 0..=radius.min(bases) {
        total += choose * 3f64.powi(subs as i32);
        choose = choose * (bases - subs) as f64 / (subs + 1) as f64;
    }
    total
}

/// The first base and the length of block `at` of `count` blocks over `len` bases.
fn block_span(len: usize, count: usize, at: usize) -> (usize, usize) {
    let from = at * len / count;
    (from, (at + 1) * len / count - from)
}

/// Some read bases as a tag would be packed, with the bases no tag holds.
#[derive(Clone, Copy, Default)]
struct Bases {
    packed: u64,
    missing: u64,
}

impl Bases {
    /// These bases with `base` added past the last of `len`, the first dropped.
    fn then(self, base: u8, len: usize) -> Self {
        let (code, gap, top) = (code(base), gap(base), 2 * (len - 1));
        Bases {
            packed: self.packed >> 2 | (code & 3) << top,
            missing: self.missing >> 2 | gap << top,
        }
    }

    /// The reverse complement of these bases with the complement of `base`
    /// added before the first of `len`, the last dropped.
    fn after(self, base: u8, len: usize) -> Self {
        let kept = u64::MAX >> (64 - 2 * len);
        Bases {
            packed: (self.packed << 2 | (3 - (code(base) & 3))) & kept,
            missing: (self.missing << 2 | gap(base)) & kept,
        }
    }
}

/// Both bits set for a base that no tag holds, else none.
fn gap(base: u8) -> u64 {
    match code(base) {
        MISSING => 3,
        _ => 0,
    }
}

/// The tags of one block, sorted by their bases there, with where each value of
/// the leading bits of those bases starts.
#[derive(Clone)]
struct Block {
    from: usize,
    bases: usize,
    shift: u32,
    starts: Vec<u32>,
    packed: Vec<u64>,
    tags: Vec<u32>,
}

impl Block {
    fn new(tags: &[u64], from: usize, bases: usize) -> Self {
        let bits = 2 * bases as u32;
        let shift = bits - bits.min(tags.len().max(2).ilog2());
        let lead = |tag: u64| (span(tag, from, bases) >> shift) as usize;
        let mut starts = vec![0u32; (1 << (bits - shift)) + 1];
        for &tag in tags {
            starts[lead(tag) + 1] += 1;
        }
        for at in 1..starts.len() {
            starts[at] += starts[at - 1];
        }
        let mut next = starts.clone();
        let mut order = vec![0u32; tags.len()];
        for (index, &tag) in tags.iter().enumerate() {
            let slot = &mut next[lead(tag)];
            order[*slot as usize] = index as u32;
            *slot += 1;
        }
        if shift > 0 {
            let key = |index: u32| span(tags[index as usize], from, bases);
            for run in starts.windows(2) {
                order[run[0] as usize..run[1] as usize].sort_unstable_by_key(|&i| (key(i), i));
            }
        }
        Block {
            from,
            bases,
            shift,
            starts,
            packed: order.iter().map(|&index| tags[index as usize]).collect(),
            tags: order,
        }
    }

    /// The tags whose bases in this block are `key`, with their packed bases.
    fn get(&self, key: u64) -> (&[u64], &[u32]) {
        let lead = (key >> self.shift) as usize;
        let (mut from, mut to) = (self.starts[lead] as usize, self.starts[lead + 1] as usize);
        if self.shift > 0 {
            let run = &self.packed[from..to];
            let key_of = |packed: &u64| span(*packed, self.from, self.bases);
            to = from + run.partition_point(|packed| key_of(packed) <= key);
            from += run.partition_point(|packed| key_of(packed) < key);
        }
        (&self.packed[from..to], &self.tags[from..to])
    }
}

/// Plain ACGT tags of one length, indexed by blocks of their bases, that finds
/// those within `budget` substitutions of some read bases.
#[derive(Clone)]
pub(crate) struct TagIndex {
    len: usize,
    budget: usize,
    radius: usize,
    blocks: Vec<Block>,
}

impl fmt::Debug for TagIndex {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("TagIndex")
            .field("len", &self.len)
            .field("budget", &self.budget)
            .field("blocks", &self.blocks.len())
            .field("tags", &self.blocks[0].tags.len())
            .finish()
    }
}

/// The number of blocks of `len` bases whose lookups for the tags within
/// `budget` substitutions are expected to cost least over `count` tags, when
/// that is less than checking a quarter of them.
fn cheapest_split(len: usize, budget: usize, count: usize) -> Option<usize> {
    if len == 0 || len > 32 {
        return None;
    }
    let count = count as f64;
    let cost = |blocks: usize| {
        let radius = budget / blocks;
        let block = |at| {
            let bases = block_span(len, blocks, at).1;
            variants(bases, radius) * (LOOKUP_COST + count / 4f64.powi(bases as i32))
        };
        (0..blocks).map(block).sum::<f64>()
    };
    let blocks = (1..=len.min(budget + 1)).min_by(|&a, &b| cost(a).total_cmp(&cost(b)))?;
    (cost(blocks) <= count / 4.0).then_some(blocks)
}

impl TagIndex {
    /// The index of `tags` within `budget` substitutions, or `None` unless they
    /// are all plain ACGT of one length up to 32 bases and a lookup is
    /// expected to cost less than checking a quarter of them.
    pub(crate) fn new(tags: &[Vec<u8>], budget: usize) -> Option<Self> {
        let blocks = cheapest_split(tags.first()?.len(), budget, tags.len())?;
        Self::split(tags, budget, blocks)
    }

    /// The index of `tags` within `budget` substitutions in `blocks` blocks,
    /// or `None` unless they are all plain ACGT of one length up to 32 bases.
    pub(crate) fn split(tags: &[Vec<u8>], budget: usize, blocks: usize) -> Option<Self> {
        let len = tags.first()?.len();
        if !(1..=32).contains(&len) || !(1..=len).contains(&blocks) {
            return None;
        }
        u32::try_from(tags.len()).ok()?;
        let packed: Vec<u64> = tags
            .iter()
            .map(|tag| packed(tag).filter(|_| tag.len() == len))
            .collect::<Option<_>>()?;
        Some(TagIndex {
            len,
            budget,
            radius: budget / blocks,
            blocks: (0..blocks)
                .map(|at| {
                    let (from, bases) = block_span(len, blocks, at);
                    Block::new(&packed, from, bases)
                })
                .collect(),
        })
    }

    /// The length of the tags.
    pub(crate) fn len(&self) -> usize {
        self.len
    }

    /// The tags within the budget of some `len` bases of `text`, on its forward
    /// strand or, with `both_strands`, on either, each once and in order.
    pub(crate) fn sliding(&self, text: &[u8], both_strands: bool, found: &mut Vec<usize>) {
        found.clear();
        let (mut forward, mut reverse) = (Bases::default(), Bases::default());
        for (at, &base) in text.iter().enumerate() {
            forward = forward.then(base, self.len);
            reverse = reverse.after(base, self.len);
            if at + 1 < self.len {
                continue;
            }
            self.near(forward, &mut |tag, _| found.push(tag));
            if both_strands {
                self.near(reverse, &mut |tag, _| found.push(tag));
            }
        }
        found.sort_unstable();
        found.dedup();
    }

    /// The tags within the budget of the first `len` bases of `bases`, each
    /// once and in order, with their substitutions.
    pub(crate) fn anchored(&self, bases: &[u8], found: &mut Vec<(usize, usize)>) {
        found.clear();
        let at = bases[..self.len]
            .iter()
            .fold(Bases::default(), |at, &base| at.then(base, self.len));
        self.near(at, &mut |tag, subs| found.push((tag, subs)));
        found.sort_unstable();
        found.dedup();
    }

    /// Visit each tag within the budget of `at`, with its substitutions, once
    /// for each block that finds it.
    fn near(&self, at: Bases, visit: &mut impl FnMut(usize, usize)) {
        let lanes = LOW_BITS >> (64 - 2 * self.len);
        let missing = (at.missing & lanes).count_ones() as usize;
        if missing > self.budget {
            return;
        }
        for block in &self.blocks {
            let gaps = span(at.missing, block.from, block.bases);
            let Some(subs) = self
                .radius
                .checked_sub((gaps & LOW_BITS).count_ones() as usize)
            else {
                continue;
            };
            let key = span(at.packed, block.from, block.bases) & !gaps;
            let known = !gaps & LOW_BITS >> (64 - 2 * block.bases);
            each_variant(key, gaps, known, subs, &mut |key| {
                let (packed, tags) = block.get(key);
                for (&tag_bases, &tag) in packed.iter().zip(tags) {
                    let apart = tag_bases ^ at.packed;
                    let differ = (apart | apart >> 1) & lanes & !at.missing;
                    let subs = differ.count_ones() as usize + missing;
                    if subs <= self.budget {
                        visit(tag as usize, subs);
                    }
                }
            });
        }
    }
}

/// Visit `key` with each base set at the positions `gaps` holds and then up to
/// `subs` substitutions at the positions whose low bits `known` holds.
fn each_variant(key: u64, gaps: u64, known: u64, subs: usize, visit: &mut impl FnMut(u64)) {
    if gaps == 0 {
        return substituted(key, known, subs, visit);
    }
    let at = gaps.trailing_zeros() & !1;
    for base in 0..4 {
        each_variant(key | base << at, gaps & !(3 << at), known, subs, visit);
    }
}

/// Visit `key` and each variant of it with up to `subs` substitutions at the
/// positions whose low bits `known` holds.
fn substituted(key: u64, known: u64, subs: usize, visit: &mut impl FnMut(u64)) {
    visit(key);
    if subs == 0 {
        return;
    }
    let mut left = known;
    while left != 0 {
        let at = left.trailing_zeros();
        left &= left - 1;
        for flip in 1..4 {
            substituted(key ^ flip << at, left, subs - 1, visit);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A deterministic SplitMix64 generator.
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

    /// The substitutions between a tag and read bases of its length, where a
    /// read base that no tag holds counts as one.
    fn substitutions(tag: &[u8], bases: &[u8]) -> usize {
        let differ = |(&t, &b): (&u8, &u8)| code(b) == MISSING || code(t) != code(b);
        tag.iter().zip(bases).filter(|&pair| differ(pair)).count()
    }

    fn reverse_complement(bases: &[u8]) -> Vec<u8> {
        let mut flipped = bases.to_vec();
        crate::iupac::reverse_complement(&mut flipped);
        flipped
    }

    #[test]
    fn test_lookups_in_every_split_find_exactly_the_tags_a_scan_finds() {
        let mut rng = Rng(0x1dec5);
        let mut matched = 0;
        for trial in 0..1000 {
            let len = [1, 2, 3, 5, 8, 12, 16, 20, 31, 32][trial % 10];
            let budget = rng.below(4.min(len) + 1);
            let count = 1 + rng.below(60);
            let tags: Vec<Vec<u8>> = (0..count).map(|_| rng.sample(len, b"ACGTacgtU")).collect();
            let small = |&blocks: &usize| variants(len / blocks + 1, budget / blocks) < 2000.0;
            let splits: Vec<usize> = (1..=len.min(budget + 1)).filter(small).collect();
            let blocks = splits[rng.below(splits.len())];
            let index = TagIndex::split(&tags, budget, blocks).expect("plain tags of one length");
            for _ in 0..4 {
                let mut read = match rng.below(3) {
                    0 => {
                        let random = rng.below(len + 8);
                        rng.sample(random, b"ACGTNacgtnURY")
                    }
                    _ => {
                        let mut planted = tags[rng.below(tags.len())].clone();
                        for _ in 0..rng.below(budget + 2) {
                            planted[rng.below(len)] = b"ACGTNacgu"[rng.below(9)];
                        }
                        if rng.below(2) == 0 {
                            planted = reverse_complement(&planted);
                        }
                        let (left, right) = (rng.below(5), rng.below(5));
                        let left = rng.sample(left, b"ACGTN");
                        [left, planted, rng.sample(right, b"ACGT")].concat()
                    }
                };
                if rng.below(4) == 0 {
                    read.make_ascii_lowercase();
                }
                let shown = String::from_utf8_lossy(&read);
                for both_strands in [false, true] {
                    let mut strands = vec![read.clone()];
                    if both_strands {
                        strands.push(reverse_complement(&read));
                    }
                    let within = |tag: &usize| {
                        strands.iter().any(|text| {
                            let near = |bases: &[u8]| substitutions(&tags[*tag], bases) <= budget;
                            text.windows(len).any(near)
                        })
                    };
                    let scanned: Vec<usize> = (0..tags.len()).filter(within).collect();
                    let mut looked_up = Vec::new();
                    index.sliding(&read, both_strands, &mut looked_up);
                    let context = format!("{shown} within {budget} in {blocks} blocks");
                    assert_eq!(looked_up, scanned, "{context} {both_strands}");
                    matched += usize::from(!scanned.is_empty());
                }
                if read.len() >= len {
                    let subs = |tag: usize| (tag, substitutions(&tags[tag], &read[..len]));
                    let scanned: Vec<(usize, usize)> = (0..tags.len())
                        .map(subs)
                        .filter(|&(_, subs)| subs <= budget)
                        .collect();
                    let mut looked_up = Vec::new();
                    index.anchored(&read, &mut looked_up);
                    assert_eq!(
                        looked_up, scanned,
                        "{shown} within {budget} in {blocks} blocks"
                    );
                }
            }
        }
        assert!(matched > 2000, "{matched} reads matched");
    }

    #[test]
    fn test_only_plain_tags_of_one_length_up_to_32_bases_are_indexed() {
        let index = |tags: &[&[u8]]| {
            let tags: Vec<Vec<u8>> = tags.iter().map(|tag| tag.to_vec()).collect();
            TagIndex::split(&tags, 1, 1)
        };
        assert!(index(&[b"ACGT", b"acgu"]).is_some());
        assert!(index(&[b"ACGT", b"ACGTA"]).is_none());
        assert!(index(&[b"ACGT", b"ACGN"]).is_none());
        assert!(index(&[b"ACGT", b"ACRT"]).is_none());
        assert!(index(&[b""]).is_none());
        assert!(index(&[&[b'A'; 32]]).is_some());
        assert!(index(&[&[b'A'; 33]]).is_none());
    }

    #[test]
    fn test_the_cheapest_split_of_a_keeplist_checks_few_tags() {
        assert_eq!(cheapest_split(16, 1, 737_280), Some(2));
        assert_eq!(cheapest_split(16, 2, 737_280), Some(2));
        assert_eq!(cheapest_split(16, 0, 737_280), Some(1));
        assert_eq!(cheapest_split(8, 1, 4), None);
        assert_eq!(cheapest_split(33, 1, 737_280), None);
    }
}
