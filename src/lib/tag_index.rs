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
//!
//! With an indel budget, an alignment holds at most as many indels as the
//! budget allows, and an indel falls in at most one block. With more blocks
//! than that, at least one block holds no indel, and so lies in the read bases
//! with no more substitutions than the caps leave it, at an offset from the
//! block's place in the tag of no more than the indels. The tags found there
//! are the only ones that can align within the caps; the matcher checks them.

use std::fmt;

use crate::grammar::Dist;

/// The two bits of a plain base, or this for a base that no tag holds.
const MISSING: u64 = 4;

/// The low bit of each base of a packed sequence of 32 bases.
const LOW_BITS: u64 = 0x5555_5555_5555_5555;

/// How much more a block lookup costs than checking one tag it finds.
const LOOKUP_COST: f64 = 8.0;

/// How much more checking a tag that a block finds under an indel budget costs
/// than checking its substitutions: its shifted bases, and for the few that
/// meet enough of them an alignment within the caps.
const ALIGN_COST: f64 = 16.0;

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

/// The low bit of each base of packed tag bases that equals a read base there.
fn meets(tag: u64, read: Bases) -> u64 {
    let apart = tag ^ read.packed;
    !(apart | apart >> 1) & !read.missing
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
/// those within `budget` substitutions of some read bases, or, when an
/// alignment may hold up to `indels` indels, those with a block near them.
#[derive(Clone)]
pub(crate) struct TagIndex {
    len: usize,
    budget: usize,
    radius: usize,
    indels: usize,
    edits: usize,
    blocks: Vec<Block>,
}

impl fmt::Debug for TagIndex {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("TagIndex")
            .field("len", &self.len)
            .field("budget", &self.budget)
            .field("indels", &self.indels)
            .field("blocks", &self.blocks.len())
            .field("tags", &self.blocks[0].tags.len())
            .finish()
    }
}

/// The most substitutions in the block of `blocks` that holds no indel and the
/// fewest substitutions, over every count of substitutions and indels within
/// the caps of `dist`, or `None` when the indels can fall in every block.
fn indel_free_radius(dist: &Dist, blocks: usize) -> Option<usize> {
    let indels = dist.indel.min(dist.total);
    let radius = |indels: usize| dist.mismatch.min(dist.total - indels) / (blocks - indels);
    (blocks > indels).then(|| (0..=indels).map(radius).max().unwrap_or(0))
}

/// The number of blocks of `len` bases, more than the indels within `dist`,
/// whose lookups and alignment checks are expected to cost least over `count`
/// tags, when that is less than checking a quarter of them at each offset an
/// indel can shift a block to.
fn cheapest_split_with_indels(len: usize, dist: &Dist, count: usize) -> Option<usize> {
    if len == 0 || len > 32 {
        return None;
    }
    let indels = dist.indel.min(dist.total);
    let count = count as f64;
    let cost = |blocks: usize| {
        let radius = indel_free_radius(dist, blocks)?;
        let block = |at| {
            let bases = block_span(len, blocks, at).1;
            let found = count / 4f64.powi(bases as i32) * ALIGN_COST;
            variants(bases, radius) * (LOOKUP_COST + found)
        };
        Some((0..blocks).map(block).sum::<f64>())
    };
    let (blocks, least) = (indels + 1..=len)
        .filter_map(|blocks| Some((blocks, cost(blocks)?)))
        .min_by(|a, b| a.1.total_cmp(&b.1))?;
    (least * (2 * indels + 1) as f64 <= count / 4.0).then_some(blocks)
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
        Self::build(tags, (budget, budget / blocks.max(1)), (0, budget), blocks)
    }

    /// The index of `tags` for alignments within the caps of `dist`, an indel
    /// budget among them, or `None` unless they are all plain ACGT of one
    /// length up to 32 bases and the lookups are expected to cost less than
    /// checking a quarter of them.
    pub(crate) fn with_indels(tags: &[Vec<u8>], dist: &Dist) -> Option<Self> {
        let blocks = cheapest_split_with_indels(tags.first()?.len(), dist, tags.len())?;
        Self::split_with_indels(tags, dist, blocks)
    }

    /// The index of `tags` for alignments within the caps of `dist` in
    /// `blocks` blocks, or `None` unless they are all plain ACGT of one length
    /// up to 32 bases and there are more blocks than the indels.
    pub(crate) fn split_with_indels(tags: &[Vec<u8>], dist: &Dist, blocks: usize) -> Option<Self> {
        let radius = indel_free_radius(dist, blocks)?;
        let edits = dist.total.min(dist.mismatch + dist.indel);
        let caps = (dist.indel.min(dist.total), edits);
        Self::build(tags, (dist.mismatch.min(dist.total), radius), caps, blocks)
    }

    /// The index of `tags` in `blocks` blocks, for a substitution budget and a
    /// block radius, and the most indels and edits an alignment holds.
    fn build(
        tags: &[Vec<u8>],
        (budget, radius): (usize, usize),
        (indels, edits): (usize, usize),
        blocks: usize,
    ) -> Option<Self> {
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
            radius,
            indels,
            edits,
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

    /// The most indels an alignment that the index serves holds.
    #[cfg(test)]
    pub(crate) fn indels(&self) -> usize {
        self.indels
    }

    /// Visit each tag with a block within the radius of the bases of `text` at
    /// an offset where an alignment of the whole tag within `text`, holding no
    /// more than the indels, can place it, an alignment that starts at the
    /// first base when `anchored`; once for each block and offset that finds it.
    /// A tag is visited only when enough of its bases meet the read bases, as
    /// every base that no edit falls on does at its place shifted by no more
    /// than the indels.
    pub(crate) fn seeded(&self, text: &[u8], anchored: bool, visit: &mut impl FnMut(usize)) {
        let pad = 2 * self.indels;
        let placed = self.placements(text, pad);
        let lanes = LOW_BITS >> (64 - 2 * self.len);
        let needed = self.len.saturating_sub(self.edits);
        for block in &self.blocks {
            let Some(last) = text.len().checked_sub(block.bases) else {
                continue;
            };
            let latest = match anchored {
                true => Some(block.from + self.indels),
                false => (text.len() + block.from + self.indels).checked_sub(self.len),
            };
            let Some(latest) = latest else {
                continue;
            };
            for at in block.from.saturating_sub(self.indels)..=last.min(latest) {
                let bases = text[at..at + block.bases]
                    .iter()
                    .fold(Bases::default(), |bases, &base| {
                        bases.then(base, block.bases)
                    });
                let shifts =
                    at + pad - block.from - self.indels..=at + pad - block.from + self.indels;
                self.lookup(block, bases, &mut |tag_bases, tag| {
                    let met = placed[shifts.clone()]
                        .iter()
                        .fold(0, |met, &read| met | meets(tag_bases, read));
                    if (met & lanes).count_ones() as usize >= needed {
                        visit(tag as usize);
                    }
                });
            }
        }
    }

    /// The `len` bases of `text` from each offset, starting `pad` bases before
    /// its first, with the bases past either end of it missing.
    fn placements(&self, text: &[u8], pad: usize) -> Vec<Bases> {
        let after = std::iter::repeat_n(b'N', self.len + pad);
        let padded = std::iter::repeat_n(b'N', pad)
            .chain(text.iter().copied())
            .chain(after);
        let mut placed = Vec::with_capacity(text.len() + 2 * pad + 1);
        let mut bases = Bases::default();
        for (at, base) in padded.enumerate() {
            bases = bases.then(base, self.len);
            if at + 1 >= self.len {
                placed.push(bases);
            }
        }
        placed
    }

    /// Visit each tag, with its packed bases, whose bases in `block` are within
    /// the radius of `bases`, the read bases there.
    fn lookup(&self, block: &Block, bases: Bases, visit: &mut impl FnMut(u64, u32)) {
        let gaps = bases.missing;
        let Some(subs) = self
            .radius
            .checked_sub((gaps & LOW_BITS).count_ones() as usize)
        else {
            return;
        };
        let known = !gaps & LOW_BITS >> (64 - 2 * block.bases);
        each_variant(bases.packed & !gaps, gaps, known, subs, &mut |key| {
            let (packed, tags) = block.get(key);
            for (&tag_bases, &tag) in packed.iter().zip(tags) {
                visit(tag_bases, tag);
            }
        });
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
            let bases = Bases {
                packed: span(at.packed, block.from, block.bases),
                missing: span(at.missing, block.from, block.bases),
            };
            self.lookup(block, bases, &mut |tag_bases, tag| {
                let apart = tag_bases ^ at.packed;
                let differ = (apart | apart >> 1) & lanes & !at.missing;
                let subs = differ.count_ones() as usize + missing;
                if subs <= self.budget {
                    visit(tag as usize, subs);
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

    /// Whether `tag` aligns within the caps of `dist`, of at most two of each
    /// edit, to bases of `text`, bases that start at its first when `anchored`.
    fn aligns(tag: &[u8], text: &[u8], dist: &Dist, anchored: bool) -> bool {
        let within = |at: u16| {
            let (subs, indels) = (usize::from(at / 3), usize::from(at % 3));
            subs <= dist.mismatch && indels <= dist.indel && subs + indels <= dist.total
        };
        let allowed = (0..9u16)
            .filter(|&at| within(at))
            .fold(0, |set, at| set | 1 << at);
        let most_indels = 0b100_100_100;
        let indel = |set: u16| (set & !most_indels) << 1 & allowed;
        let insert = |row: &mut Vec<u16>| {
            for at in 1..row.len() {
                row[at] |= indel(row[at - 1]);
            }
        };
        let mut row: Vec<u16> = (0..=text.len())
            .map(|at| u16::from(!anchored || at == 0))
            .collect();
        insert(&mut row);
        for &base in tag {
            let mut next = vec![0u16; text.len() + 1];
            for at in 0..=text.len() {
                next[at] |= indel(row[at]);
                if at < text.len() {
                    let differ = code(text[at]) == MISSING || code(text[at]) != code(base);
                    next[at + 1] |= if differ {
                        row[at] << 3 & allowed
                    } else {
                        row[at]
                    };
                }
            }
            insert(&mut next);
            row = next;
        }
        row.iter().any(|&set| set != 0)
    }

    #[test]
    fn test_seeded_lookups_find_every_tag_that_aligns_within_the_caps() {
        let mut rng = Rng(0x5eed1);
        let mut aligned = 0;
        for trial in 0..800 {
            let len: usize = [2, 3, 5, 8, 12, 16, 20, 31, 32][trial % 9];
            let (mismatch, indel) = (rng.below(3), 1 + rng.below(2));
            let total = mismatch.max(indel) + rng.below(mismatch.min(indel) + 1);
            let dist = Dist {
                mismatch,
                indel,
                total,
            };
            let small = |&blocks: &usize| {
                let radius = indel_free_radius(&dist, blocks);
                radius.is_some_and(|radius| variants(len.div_ceil(blocks), radius) < 2000.0)
            };
            let splits: Vec<usize> = (1..=len).filter(small).collect();
            let Some(&blocks) = splits.get(rng.below(splits.len().max(1))) else {
                continue;
            };
            let count = 1 + rng.below(40);
            let tags: Vec<Vec<u8>> = (0..count).map(|_| rng.sample(len, b"ACGTacgtU")).collect();
            let index = TagIndex::split_with_indels(&tags, &dist, blocks).expect("enough blocks");
            for _ in 0..4 {
                let mut read = tags[rng.below(count)].clone();
                for _ in 0..rng.below(mismatch + indel + 2) {
                    let at = rng.below(read.len() + 1);
                    match rng.below(3) {
                        0 if at < read.len() => read[at] = b"ACGTNacgu"[rng.below(9)],
                        1 => read.insert(at, b"ACGTN"[rng.below(5)]),
                        _ if at < read.len() && read.len() > 1 => drop(read.remove(at)),
                        _ => {}
                    }
                }
                let (left, right) = (rng.below(4), rng.below(4));
                let left = rng.sample(left, b"ACGTN");
                let read = [left, read, rng.sample(right, b"ACGTN")].concat();
                for anchored in [false, true] {
                    let mut seeded = Vec::new();
                    index.seeded(&read, anchored, &mut |tag| seeded.push(tag));
                    seeded.sort_unstable();
                    for (at, tag) in tags.iter().enumerate() {
                        if aligns(tag, &read, &dist, anchored) {
                            let shown = String::from_utf8_lossy(tag);
                            let context =
                                format!("{shown} in {:?}", String::from_utf8_lossy(&read));
                            assert!(
                                seeded.binary_search(&at).is_ok(),
                                "{context} {dist:?} in {blocks} blocks anchored={anchored}"
                            );
                            aligned += 1;
                        }
                    }
                }
            }
        }
        assert!(aligned > 2000, "{aligned} tags aligned");
    }

    #[test]
    fn test_the_cheapest_split_with_indels_has_more_blocks_than_indels() {
        let dist = |mismatch, indel, total| Dist {
            mismatch,
            indel,
            total,
        };
        assert_eq!(indel_free_radius(&dist(1, 1, 2), 2), Some(1));
        assert_eq!(indel_free_radius(&dist(1, 1, 2), 3), Some(0));
        assert_eq!(indel_free_radius(&dist(1, 1, 1), 2), Some(0));
        assert_eq!(indel_free_radius(&dist(0, 2, 2), 2), None);
        assert_eq!(
            cheapest_split_with_indels(16, &dist(0, 1, 1), 737_280),
            Some(2)
        );
        assert_eq!(
            cheapest_split_with_indels(16, &dist(1, 1, 2), 737_280),
            Some(2)
        );
        assert_eq!(
            cheapest_split_with_indels(16, &dist(1, 1, 2), 4096),
            Some(3)
        );
        assert_eq!(
            cheapest_split_with_indels(16, &dist(0, 2, 2), 16_384),
            Some(3)
        );
        assert_eq!(cheapest_split_with_indels(1, &dist(0, 1, 1), 737_280), None);
        assert_eq!(cheapest_split_with_indels(16, &dist(1, 1, 2), 96), None);
        assert_eq!(cheapest_split_with_indels(16, &dist(1, 2, 3), 16_384), None);
        assert_eq!(cheapest_split_with_indels(16, &dist(2, 2, 4), 16_384), None);
        assert_eq!(cheapest_split_with_indels(16, &dist(2, 1, 3), 16_384), None);
        assert_eq!(
            cheapest_split_with_indels(16, &dist(2, 1, 3), 737_280),
            None
        );
        assert_eq!(cheapest_split_with_indels(16, &dist(0, 2, 2), 1024), None);
        assert_eq!(
            cheapest_split_with_indels(16, &dist(0, 1, 1), 1024),
            Some(2)
        );
    }
}
