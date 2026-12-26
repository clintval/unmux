//! Adapter trimming for `--trim-adapters`: chelae finds where the sequenced molecule ends in
//! each read, and a template ends there less the bases its mate has ahead of its own template,
//! such as a UMI, whose reverse complement the read runs into first.

use std::cell::RefCell;

use anyhow::Result;
use chelae_lib::adapter_db::ALL_KITS;
use chelae_lib::overlap::{
    build_adapter_set, Adapter, AdapterSet, InsertSearch, LearningTally, OverlapEvidence,
    OverlapScratch, OverlapSettings,
};
use thousands::Separable;

use crate::extract::Segment;
use crate::grammar::{TrimAdapters, TrimKits};

/// The most fragments read ahead to learn the insert size and the kits in use from.
pub(crate) const LEARNING_FRAGMENTS: usize = 65_536;

/// The most overlapping bases compared to find where a pair's mates overlap.
const OVERLAP_DIAGNOSTIC_LENGTH: usize = 64;

/// The fewest bases, and the largest mismatch rate, of an adapter found by sequence alone.
const ADAPTER_MIN_LENGTH: usize = 6;
const ADAPTER_MISMATCH_RATE: f64 = 0.125;

thread_local! {
    static SCRATCH: RefCell<OverlapScratch> = RefCell::default();
}

/// The read a template is cut from.
#[derive(Debug, Clone, Copy)]
pub(crate) struct TemplateRead<'a> {
    /// The whole read.
    pub segment: Segment<'a>,
    /// Where the template starts in it.
    pub start: usize,
}

/// Finds where the templates of a record end.
pub(crate) struct Trimmer<'a> {
    spec: &'a TrimAdapters,
    search: InsertSearch,
    settings: OverlapSettings,
    /// The fewest bases a template may keep.
    pub min_length: usize,
}

impl<'a> Trimmer<'a> {
    /// A trimmer that has learned nothing yet, for records with one template or, when `paired`, two.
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

    /// Whether the trimmer is still to [`Self::learn`] from the run's first records.
    pub fn learns(&self) -> bool {
        self.settings.learning
    }

    /// Count the templates' reads of one record towards what the trimmer learns.
    pub fn observe(&self, reads: &[TemplateRead], tally: &mut LearningTally) {
        self.insert_ends(reads, Some(tally));
    }

    /// Adopt what `tally` holds of the run's first `observed` records.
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
                    "--trim-adapters kit=auto: the first {records} records read into {}",
                    kits.join(", ")
                ),
                None => log::info!(
                    "--trim-adapters kit=auto: too few of the first {records} records read into \
                     adapter to tell the kit; trimming adapters of every kit"
                ),
            }
            self.search.adapters = adapters(self.spec, &kits, true)?;
        }
        self.search.learn(&mut self.settings, tally, observed);
        Ok(())
    }

    /// Where each template must end in its read, or `None` where its read does not run past the
    /// molecule. The end may be before the template's start or past the read's end.
    pub fn template_ends(&self, reads: &[TemplateRead]) -> [Option<usize>; 2] {
        let [first, second] = self.insert_ends(reads, None);
        let start = |index: usize| reads.get(index).map_or(0, |read| read.start);
        [
            first.map(|end| end.saturating_sub(start(1))),
            second.map(|end| end.saturating_sub(start(0))),
        ]
    }

    /// Where the molecule ends in each read.
    fn insert_ends(
        &self,
        reads: &[TemplateRead],
        tally: Option<&mut LearningTally>,
    ) -> [Option<usize>; 2] {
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
                .ends
        })
    }
}

/// The adapters of `spec` and of `kits`, by the mate that reads into them. A read with no mate
/// may be either one, so it is searched for the adapters of both.
fn adapters(spec: &TrimAdapters, kits: &[String], paired: bool) -> Result<AdapterSet> {
    let mut adapters = build_adapter_set(&[], &spec.fasta, kits, 2)?;
    let given = |seq: &Option<String>| {
        seq.iter()
            .map(|seq| Adapter::new(seq.to_ascii_uppercase().into_bytes()))
            .collect::<Vec<_>>()
    };
    adapters.r1.extend(given(&spec.r1));
    adapters.r2.extend(given(&spec.r2));
    if !paired {
        adapters.r1.append(&mut adapters.r2);
    }
    Ok(adapters)
}
