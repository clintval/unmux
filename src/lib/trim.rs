//! 3' adapter trimming for `--trim-adapters`. chelae finds where the insert ends in each read.

use std::cell::RefCell;

use anyhow::{ensure, Context, Result};
use chelae_lib::adapter_db::{expand_kit_name, KitAdapter, ALL_KITS};
use chelae_lib::overlap::{
    build_adapter_set, Adapter, AdapterSet, InsertEnds, InsertSearch, KitVotes, LearningTally,
    OverlapEvidence, OverlapScratch, OverlapSettings,
};
use smallvec::SmallVec;
use thousands::Separable;

use crate::extract::Segment;
use crate::grammar::{TrimAdapters, TrimKits};
use crate::iupac::complement;

/// How many records to buffer to learn the insert size and adapter kits.
pub const LEARNING_FRAGMENTS: usize = 65_536;

/// Most bases to compare when testing an overlap.
const OVERLAP_DIAGNOSTIC_LENGTH: usize = 64;

/// Shortest match and highest mismatch rate when searching for an adapter by sequence.
const ADAPTER_MIN_LENGTH: usize = 6;
const ADAPTER_MISMATCH_RATE: f64 = 0.125;

/// Shortest adapter to accept, as shorter ones often match by chance.
const ADAPTER_MIN_BASES: usize = 12;

/// How many bases at the start of an adapter are compared as they are, without IUPAC codes.
const ADAPTER_PREFIX_LENGTH: usize = 16;

/// Fewest records with a kit's adapters to report that they aren't looked for.
const LEFT_OUT_MIN_RECORDS: u64 = 10;

/// The kit name that stands for every kit.
const EVERY_KIT: &str = "all";

/// How many bases to compare to tell whether a template ends with the start of another read.
const READ_START_LENGTH: usize = 12;

thread_local! {
    static SCRATCH: RefCell<OverlapScratch> = RefCell::default();
}

/// How one record was trimmed.
#[derive(Debug, Clone, Default)]
pub struct Trim {
    /// Whether the adapters were found from the overlap between the reads.
    pub by_overlap: bool,
    /// How the read of each template was trimmed.
    pub reads: SmallVec<[ReadTrim; 2]>,
    /// Bases removed from the templates.
    pub bases: u64,
    /// Whether a lone template ends with the start of another read.
    pub ends_in_other_read: bool,
}

/// Where one read was trimmed, in positions of the raw read.
#[derive(Debug, Clone, Copy, Default)]
pub struct ReadTrim {
    /// The read's index in the record.
    pub file: usize,
    /// Where the adapter starts, if it was found. This can be past the end of the read.
    pub adapter: Option<usize>,
    /// Where the template is cut, if at all.
    pub cut: Option<usize>,
}

/// The read a template comes from.
#[derive(Debug, Clone, Copy)]
pub(crate) struct TemplateRead<'a> {
    /// The read's index in the record.
    pub file: usize,
    /// The full read.
    pub segment: Segment<'a>,
    /// Where the template starts in the read.
    pub start: usize,
}

/// Finds where to cut each template.
pub(crate) struct Trimmer<'a> {
    spec: &'a TrimAdapters,
    /// The adapters given by sequence, for each template.
    given: AdapterSet,
    /// The search to use. Until [`Self::learn`], a second one has the reads in the other order.
    searches: Vec<Search>,
    /// Shortest template to output.
    pub min_length: usize,
}

/// A search with the reads in one order.
struct Search {
    /// The template from read 1 of the kits, then the one from read 2.
    order: [usize; 2],
    inserts: InsertSearch,
    /// The search for a pair with a read too short to line up.
    by_sequence: InsertSearch,
    settings: OverlapSettings,
}

impl Search {
    /// Look for `adapters` from here on, and use the `tally` of `observed` records.
    fn learn(&mut self, adapters: AdapterSet, tally: &LearningTally, observed: u64) {
        self.by_sequence.adapters.clone_from(&adapters);
        self.inserts.adapters = adapters;
        self.settings = self.inserts.starting_settings(None);
        self.inserts.learn(&mut self.settings, tally, observed);
    }

    /// Where the adapter starts in each of `reads`.
    fn find(&self, reads: &[TemplateRead], mut tally: Option<&mut LearningTally>) -> InsertEnds {
        let mut mates: [&[u8]; 2] = [&[]; 2];
        let mut q20_of_total = [(0, 0); 2];
        let mut starts = [0; 2];
        for (mate, &template) in self.order.iter().enumerate().take(reads.len()) {
            let read = &reads[template];
            mates[mate] = read.segment.bases;
            starts[mate] = read.start;
            if let Some(quals) = read.segment.quals {
                let q20 = quals.iter().filter(|&&qual| qual >= 20).count();
                q20_of_total[mate] = (q20 as u64, quals.len() as u64);
            }
        }
        let mates = &mates[..reads.len()];
        let shortest = self.inserts.overlap_min_length;
        let inserts = match mates.iter().all(|mate| mate.len() >= shortest) {
            true => &self.inserts,
            false => &self.by_sequence,
        };
        let mut found = SCRATCH.with_borrow_mut(|scratch| {
            let tally = tally.as_deref_mut();
            inserts.find(mates, q20_of_total, starts, &self.settings, tally, scratch)
        });
        if found.overlap.inferred_insert.is_none() {
            if let (Some(tally), Some(insert)) = (tally, found.ends[0].max(found.ends[1])) {
                tally.kit_votes.record(mates, insert);
            }
        }
        found.ends = self.order.map(|template| found.ends[template]);
        found
    }
}

impl<'a> Trimmer<'a> {
    /// A trimmer for two templates if `paired`, whose reads come in the other order if `reversed`.
    pub fn new(spec: &'a TrimAdapters, paired: bool, reversed: bool) -> Result<Self> {
        let given = given_adapters(spec)?;
        let every = [EVERY_KIT.to_string()];
        let kits = match &spec.kits {
            TrimKits::Listed(kits) if !paired => kits.as_slice(),
            _ => &every,
        };
        let orders: &[[usize; 2]] = match (paired, reversed) {
            (false, _) => &[[0, 1]],
            (true, false) => &[[0, 1], [1, 0]],
            (true, true) => &[[1, 0], [0, 1]],
        };
        let searches = orders.iter().map(|&order| {
            let inserts = InsertSearch {
                adapters: adapters(&given, kits, order, !paired)?,
                use_pe_overlap: paired,
                overlap_min_length: spec.min_overlap,
                overlap_max_mismatch_rate: spec.max_mismatch,
                overlap_diagnostic_length: OVERLAP_DIAGNOSTIC_LENGTH,
                overlap_evidence: OverlapEvidence::new(spec.fpr),
                insert_size_stats: false,
                adapter_min_length: ADAPTER_MIN_LENGTH,
                adapter_mismatch_rate: ADAPTER_MISMATCH_RATE,
            };
            let settings = inserts.starting_settings(None);
            Ok(Search {
                order,
                by_sequence: InsertSearch {
                    use_pe_overlap: false,
                    ..inserts.clone()
                },
                inserts,
                settings,
            })
        });
        Ok(Self {
            spec,
            searches: searches.collect::<Result<_>>()?,
            given,
            min_length: spec.min_length,
        })
    }

    /// Whether to call [`Self::learn`] before trimming.
    pub fn learns(&self) -> bool {
        self.searches[0].settings.learning
    }

    /// Add one record to the tally of each search.
    pub fn observe(&self, reads: &[TemplateRead], tallies: &mut [LearningTally; 2]) {
        for (search, tally) in self.searches.iter().zip(tallies) {
            search.find(reads, Some(tally));
        }
    }

    /// Set the read order, insert size, and kits from the `tallies` of `observed` records.
    pub fn learn(&mut self, tallies: &[LearningTally; 2], observed: u64) -> Result<()> {
        let [first, second] = tallies.map(|tally| tally.kit_votes.total());
        let best = usize::from(second > first);
        let tally = &tallies[best];
        self.searches.swap(0, best);
        self.searches.truncate(1);
        let search = &mut self.searches[0];
        let kits = match &self.spec.kits {
            TrimKits::Auto => found_kits(&tally.kit_votes, observed, self.given.is_empty()),
            TrimKits::Listed(kits) => {
                warn_of_other_kits(&tally.kit_votes, observed, kits, &self.given);
                kits.clone()
            }
        };
        let is_either_order = first == second;
        let adapters = adapters(&self.given, &kits, search.order, is_either_order)?;
        search.learn(adapters, tally, observed);
        Ok(())
    }

    /// Where to cut each of `reads`, given all of the record's `segments`.
    pub fn find(&self, reads: &[TemplateRead], segments: &[Segment]) -> Trim {
        let found = self.searches[0].find(reads, None);
        let cuts = reads.iter().enumerate().map(|(index, read)| {
            let mate_start = reads.get(1 - index).map_or(0, |mate| mate.start);
            let adapter = found.ends[index];
            ReadTrim {
                file: read.file,
                adapter,
                cut: adapter.map(|adapter| adapter.saturating_sub(mate_start)),
            }
        });
        let ends_in_other_read = match (reads, found.ends[0]) {
            ([read], Some(adapter)) => segments.iter().enumerate().any(|(file, other)| {
                file != read.file && ends_in_start(read.segment.bases, adapter, other.bases)
            }),
            _ => false,
        };
        Trim {
            by_overlap: found.overlap.inferred_insert.is_some(),
            reads: cuts.collect(),
            bases: 0,
            ends_in_other_read,
        }
    }
}

/// Whether the bases of `read` before `end` are the reverse complement of the start of `other`.
fn ends_in_start(read: &[u8], end: usize, other: &[u8]) -> bool {
    let (Some(before), Some(start)) = (read.get(..end), other.get(..READ_START_LENGTH)) else {
        return false;
    };
    let start = start.iter().rev().map(|&base| complement(base));
    before.len() >= READ_START_LENGTH && start.eq(before[end - READ_START_LENGTH..].iter().copied())
}

/// The kits `kit=auto` found, or all of them if it can't tell.
fn found_kits(votes: &KitVotes, observed: u64, has_no_other_adapters: bool) -> Vec<String> {
    let names = |kits: &mut dyn Iterator<Item = &str>| kits.collect::<Vec<_>>().join(", ");
    let records = observed.separate_with_commas();
    let Some(kept) = votes.kept_kits() else {
        if votes.total() == 0 && has_no_other_adapters {
            log::warn!(
                "--trim-adapters kit=auto: found no known adapters in the first {records} \
                 records; if the reads may run into another adapter, set it"
            );
        } else {
            log::info!(
                "--trim-adapters kit=auto: too few adapters in the first {records} records to \
                 tell the kit; looking for every kit"
            );
        }
        return vec![EVERY_KIT.to_string()];
    };
    let counts = || {
        ALL_KITS
            .iter()
            .map(|kit| kit.name)
            .zip(votes.by_kit())
            .zip(kept)
    };
    let found = counts().filter(|&(_, kept)| kept).map(|((kit, _), _)| kit);
    log::info!(
        "--trim-adapters kit=auto: found {} adapters in the first {records} records",
        names(&mut found.clone())
    );
    let left_out: Vec<_> = counts()
        .filter(|&((_, votes), kept)| !kept && votes >= LEFT_OUT_MIN_RECORDS)
        .map(|((kit, votes), _)| (kit, with_records(kit, votes)))
        .collect();
    if !left_out.is_empty() {
        let every: Vec<_> = found
            .clone()
            .chain(left_out.iter().map(|&(kit, _)| kit))
            .collect();
        log::warn!(
            "--trim-adapters kit=auto: left out {}, under 1% of the adapters found; to look for \
             every kit found, set kit={}",
            names(&mut left_out.iter().map(|(_, count)| count.as_str())),
            every.join("+")
        );
    }
    found.map(str::to_string).collect()
}

/// Warn of kits found in the first records that are neither in `kits` nor `given` by sequence.
fn warn_of_other_kits(votes: &KitVotes, observed: u64, kits: &[String], given: &AdapterSet) {
    let start = |adapter: &[u8]| adapter[..ADAPTER_MIN_BASES].to_ascii_uppercase();
    let is_looked_for = |kit: &KitAdapter| {
        let listed = kits.iter().filter_map(|kit| expand_kit_name(kit)).flatten();
        listed.into_iter().any(|listed| listed == kit)
            || given.r1.iter().chain(&given.r2).any(|adapter| {
                let adapter = start(&adapter.bytes);
                adapter == start(kit.seq_r1) || kit.seq_r2.is_some_and(|seq| adapter == start(seq))
            })
    };
    let others: Vec<_> = ALL_KITS
        .iter()
        .zip(votes.by_kit())
        .filter(|&(_, count)| count >= LEFT_OUT_MIN_RECORDS && count * 100 >= votes.total())
        .filter(|(kit, _)| !is_looked_for(kit))
        .map(|(kit, count)| (kit.name, with_records(kit.name, count)))
        .collect();
    if others.is_empty() {
        return;
    }
    let (names, counts): (Vec<_>, Vec<_>) = others.into_iter().unzip();
    let every: Vec<_> = kits.iter().map(String::as_str).chain(names).collect();
    log::warn!(
        "--trim-adapters: the first {} records have adapters from other kits: {}; to cut those \
         too, set kit={}",
        observed.separate_with_commas(),
        counts.join(", "),
        every.join("+")
    );
}

/// The name of a kit and how many records have its adapters.
fn with_records(kit: &str, records: u64) -> String {
    format!("{kit} ({} records)", records.separate_with_commas())
}

/// The adapters given by sequence: those for the first template, then those for the second.
fn given_adapters(spec: &TrimAdapters) -> Result<AdapterSet> {
    let mut adapters = AdapterSet::default();
    if let Some(path) = &spec.fasta {
        let option = || format!("--trim-adapters fasta={}", path.display());
        adapters = build_adapter_set(&[], &spec.fasta, &[], 2).with_context(option)?;
        ensure!(
            !adapters.is_empty(),
            "{}: no adapters in the file",
            option()
        );
        for adapter in &adapters.r1 {
            let bases = String::from_utf8_lossy(&adapter.bytes);
            check_adapter(&bases).with_context(option)?;
        }
    }
    for (adapters, given) in [&mut adapters.r1, &mut adapters.r2]
        .into_iter()
        .zip(&spec.adapters)
    {
        let given = given
            .iter()
            .map(|seq| seq.to_ascii_uppercase().into_bytes());
        adapters.extend(given.map(Adapter::new));
    }
    Ok(adapters)
}

/// Refuse an adapter that would match by chance, or never.
pub(crate) fn check_adapter(bases: &str) -> Result<()> {
    let is_code = |base: &u8| !b"ACGT".contains(&base.to_ascii_uppercase());
    ensure!(
        bases.len() >= ADAPTER_MIN_BASES,
        "{bases}: an adapter needs at least {ADAPTER_MIN_BASES} bases"
    );
    ensure!(
        !bases
            .bytes()
            .take(ADAPTER_PREFIX_LENGTH)
            .any(|base| is_code(&base)),
        "{bases}: the first {ADAPTER_PREFIX_LENGTH} bases of an adapter can only be A, C, G, or T"
    );
    ensure!(
        bases.bytes().filter(is_code).count() * 4 <= bases.len(),
        "{bases}: at most a quarter of an adapter can be N or another IUPAC code"
    );
    Ok(())
}

/// The adapters to look for in the kits' read 1 and read 2. If `is_either_order`, those of
/// both reads of a kit are looked for in each.
fn adapters(
    given: &AdapterSet,
    kits: &[String],
    order: [usize; 2],
    is_either_order: bool,
) -> Result<AdapterSet> {
    let mut adapters = build_adapter_set(&[], &None, kits, 2)?;
    if is_either_order {
        adapters.r1.append(&mut adapters.r2);
        adapters.r1.sort_by(|a, b| a.bytes.cmp(&b.bytes));
        adapters.r1.dedup_by(|a, b| a.bytes == b.bytes);
        adapters.r2.clone_from(&adapters.r1);
    }
    let given = order.map(|template| [&given.r1, &given.r2][template]);
    adapters.r1.extend_from_slice(given[0]);
    adapters.r2.extend_from_slice(given[1]);
    Ok(adapters)
}

#[cfg(test)]
mod tests {
    use chelae_lib::adapter_db::{MGI, TRUSEQ};

    use super::*;

    /// Where the adapter is found in each read of a 20 bp and a 60 bp insert, given in the
    /// order `files`, after learning from records without adapters.
    fn found_after_learning_nothing(kit: &str, files: [usize; 2]) -> Vec<Vec<Option<usize>>> {
        let spec = TrimAdapters {
            kits: match kit {
                "auto" => TrimKits::Auto,
                kit => TrimKits::Listed(vec![kit.to_string()]),
            },
            adapters: [None, None],
            fasta: None,
            min_overlap: 30,
            max_mismatch: 0.1,
            fpr: 1e-4,
            min_length: 0,
        };
        let mut trimmer = Trimmer::new(&spec, true, false).unwrap();
        trimmer.learn(&[LearningTally::default(); 2], 1000).unwrap();
        let insert = b"GATTCAGGCATTACGGTCCATGATTGCAACGTACCGGTTTAGCATCAGGACTTGCATACG";
        let inserts = [&insert[..20], &insert[..]].into_iter();
        let found = inserts.flat_map(|insert| {
            [TRUSEQ, MGI].map(|kit| {
                let reverse: Vec<u8> = insert.iter().rev().map(|&base| complement(base)).collect();
                let pair = [
                    [insert, kit.seq_r1].concat(),
                    [&reverse, kit.seq_r2.unwrap()].concat(),
                ];
                let segments = files.map(|read| Segment {
                    bases: &pair[read],
                    quals: None,
                });
                let read = |file: usize| TemplateRead {
                    file,
                    segment: segments[file],
                    start: 0,
                };
                let trim = trimmer.find(&[read(0), read(1)], &segments);
                trim.reads.iter().map(|read| read.adapter).collect()
            })
        });
        found.collect()
    }

    #[test]
    fn test_adapters_are_found_in_any_read_order_when_none_were_seen_while_learning() {
        for kit in ["auto", "all"] {
            for files in [[0, 1], [1, 0]] {
                let found = found_after_learning_nothing(kit, files);
                let expected = [20, 20, 60, 60].map(|end| vec![Some(end); 2]);
                assert_eq!(found, expected, "{kit}: {files:?}");
            }
        }
    }
}
