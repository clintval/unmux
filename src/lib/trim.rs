//! 3' adapter trimming for `--trim-adapters`. chelae finds where the insert ends in each read.

use std::cell::RefCell;

use anyhow::Result;
use chelae_lib::adapter_db::ALL_KITS;
use chelae_lib::overlap::{
    build_adapter_set, Adapter, AdapterSet, InsertEnds, InsertSearch, LearningTally,
    OverlapEvidence, OverlapScratch, OverlapSettings,
};
use smallvec::SmallVec;
use thousands::Separable;

use crate::extract::Segment;
use crate::grammar::{TrimAdapters, TrimKits};

/// How many records to buffer to learn the insert size and adapter kits.
pub(crate) const LEARNING_FRAGMENTS: usize = 65_536;

/// Most bases to compare when testing an overlap.
const OVERLAP_DIAGNOSTIC_LENGTH: usize = 64;

/// Shortest match and highest mismatch rate when searching for an adapter by sequence.
const ADAPTER_MIN_LENGTH: usize = 6;
const ADAPTER_MISMATCH_RATE: f64 = 0.125;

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
    search: InsertSearch,
    settings: OverlapSettings,
    /// Shortest template to output.
    pub min_length: usize,
}

impl<'a> Trimmer<'a> {
    /// `paired` means each record has two templates, whose reads may overlap.
    pub fn new(spec: &'a TrimAdapters, paired: bool) -> Result<Self> {
        let kits = match &spec.kits {
            TrimKits::Auto => &[],
            TrimKits::Listed(kits) => kits.as_slice(),
        };
        let search = InsertSearch {
            adapters: adapters(spec, kits, paired)?,
            use_pe_overlap: paired,
            overlap_min_length: spec.min_overlap,
            overlap_max_mismatch_rate: spec.max_mismatch,
            overlap_diagnostic_length: OVERLAP_DIAGNOSTIC_LENGTH,
            overlap_evidence: OverlapEvidence::new(spec.fpr),
            insert_size_stats: false,
            adapter_min_length: ADAPTER_MIN_LENGTH,
            adapter_mismatch_rate: ADAPTER_MISMATCH_RATE,
        };
        let settings = search.starting_settings(None);
        Ok(Self {
            spec,
            search,
            settings,
            min_length: spec.min_length,
        })
    }

    /// Whether to call [`Self::learn`] before trimming.
    pub fn learns(&self) -> bool {
        self.settings.learning
    }

    /// Add one record to `tally`.
    pub fn observe(&self, reads: &[TemplateRead], tally: &mut LearningTally) {
        self.find_adapters(reads, Some(tally));
    }

    /// Set the insert size and adapter kits from `tally`, which covers `observed` records.
    pub fn learn(&mut self, tally: &LearningTally, observed: u64) -> Result<()> {
        if self.spec.kits == TrimKits::Auto {
            let kept = tally.kit_votes.kept_kits();
            let kits: Vec<String> = ALL_KITS
                .iter()
                .enumerate()
                .filter(|&(index, _)| kept.is_none_or(|kept| kept[index]))
                .map(|(_, kit)| kit.name.to_string())
                .collect();
            let records = observed.separate_with_commas();
            match kept {
                Some(_) => log::info!(
                    "--trim-adapters kit=auto: found {} adapters in the first {records} records",
                    kits.join(", ")
                ),
                None => log::info!(
                    "--trim-adapters kit=auto: too few adapters in the first {records} records to \
                     tell the kit; looking for every kit"
                ),
            }
            self.search.adapters = adapters(self.spec, &kits, true)?;
        }
        self.search.learn(&mut self.settings, tally, observed);
        Ok(())
    }

    /// Where to cut each read, if anywhere. A UMI or spacer ahead of the mate's template is cut too.
    pub fn find(&self, reads: &[TemplateRead]) -> Trim {
        let found = self.find_adapters(reads, None);
        let cuts = reads.iter().enumerate().map(|(index, read)| {
            let mate_start = reads.get(1 - index).map_or(0, |mate| mate.start);
            let adapter = found.ends[index];
            ReadTrim {
                file: read.file,
                adapter,
                cut: adapter.map(|adapter| adapter.saturating_sub(mate_start)),
            }
        });
        Trim {
            by_overlap: found.overlap.inferred_insert.is_some(),
            reads: cuts.collect(),
            bases: 0,
        }
    }

    /// Where the adapter starts in each read.
    fn find_adapters(
        &self,
        reads: &[TemplateRead],
        tally: Option<&mut LearningTally>,
    ) -> InsertEnds {
        let mut mates: [&[u8]; 2] = [&[]; 2];
        let mut q20_of_total = [(0, 0); 2];
        let mut starts = [0; 2];
        for (index, read) in reads.iter().enumerate() {
            mates[index] = read.segment.bases;
            starts[index] = read.start;
            if let Some(quals) = read.segment.quals {
                let q20 = quals.iter().filter(|&&qual| qual >= 20).count();
                q20_of_total[index] = (q20 as u64, quals.len() as u64);
            }
        }
        SCRATCH.with_borrow_mut(|scratch| {
            let mates = &mates[..reads.len()];
            self.search
                .find(mates, q20_of_total, starts, &self.settings, tally, scratch)
        })
    }
}

/// The adapters to look for in each mate. A read without a mate is searched for both.
fn adapters(spec: &TrimAdapters, kits: &[String], paired: bool) -> Result<AdapterSet> {
    let mut adapters = build_adapter_set(&[], &spec.fasta, kits, 2)?;
    let given = |seq: &Option<String>| {
        seq.iter()
            .map(|seq| Adapter::new(seq.to_ascii_uppercase().into_bytes()))
            .collect::<Vec<_>>()
    };
    adapters.r1.extend(given(&spec.adapters[0]));
    adapters.r2.extend(given(&spec.adapters[1]));
    if !paired {
        adapters.r1.append(&mut adapters.r2);
    }
    Ok(adapters)
}
