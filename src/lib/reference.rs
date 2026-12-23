//! CRAM decoding against a `--reference` FASTA, holding only the reference sequences slices need.

use std::collections::HashMap;
use std::ffi::OsString;
use std::fs::File;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, MutexGuard};

use anyhow::{anyhow, bail, Context, Result};
use noodles::core::region::Interval;
use noodles::fasta::fai;
use noodles::fasta::repository::{adapters, Adapter, Sequence};
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record::MappingQuality;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::{Record as _, RecordBuf};
use noodles::{bgzf, cram, fasta, sam};

use crate::cram_raw::{self, EmbeddedReference, Recorder};
use crate::reference_check::HeaderCheck;

/// An indexed FASTA (with a `.fai`) that CRAM inputs decode against; clones share one reader.
#[derive(Clone)]
pub struct Reference {
    reader: Arc<adapters::IndexedReader<fasta::io::BufReader<File>>>,
    lengths: Arc<HashMap<Vec<u8>, usize>>,
    check: Option<Arc<HeaderCheck>>,
}

impl Reference {
    /// Open an indexed FASTA (`PATH.fai` alongside); `check` enables [`Self::check_header`].
    pub fn open(path: &Path, check: bool, threads: usize) -> Result<Self> {
        let context = || format!("failed to open the --reference FASTA {}", path.display());
        File::open(path).with_context(context)?;
        let (index_path, gzi_path) = index_paths(path);
        let index = fai::fs::read(&index_path).with_context(|| {
            format!(
                "failed to read the .fai index {} of the --reference FASTA {}; create it with samtools faidx",
                index_path.display(),
                path.display()
            )
        })?;
        let lengths = sequence_lengths(&index, &index_path)?;
        if let Some(gzi_path) = gzi_path {
            bgzf::gzi::fs::read(&gzi_path).with_context(|| {
                format!(
                    "failed to read the .gzi index {} of the bgzipped --reference FASTA {}; create it with bgzip -r",
                    gzi_path.display(),
                    path.display()
                )
            })?;
        }
        let reader = fasta::io::indexed_reader::Builder::default()
            .set_index(index.clone())
            .build_from_path(path)
            .with_context(context)?;
        Ok(Self {
            reader: Arc::new(adapters::IndexedReader::new(reader)),
            lengths: Arc::new(lengths),
            check: check.then(|| Arc::new(HeaderCheck::new(path, index, threads))),
        })
    }

    /// Fail unless every `@SQ` contig is in this FASTA with the same `LN` and any `M5`.
    pub fn check_header(&self, header: &sam::Header, input: &Path) -> Result<()> {
        match &self.check {
            Some(check) => check.check(header, input),
            None => Ok(()),
        }
    }

    /// Read the bases one sequence has in `interval`.
    fn bases(&self, name: &[u8], interval: Interval) -> io::Result<Sequence> {
        self.reader.get_interval(name, interval)?.ok_or_else(|| {
            let name = String::from_utf8_lossy(name);
            let message = format!("invalid reference sequence name: {name}");
            io::Error::new(io::ErrorKind::InvalidInput, message)
        })
    }
}

/// The `.fai` index of the FASTA at `path`, and its `.gzi` index when the FASTA is bgzipped.
pub(crate) fn index_paths(path: &Path) -> (PathBuf, Option<PathBuf>) {
    let beside = |suffix: &str| {
        let mut index = OsString::from(path);
        index.push(suffix);
        PathBuf::from(index)
    };
    let bgzipped = matches!(
        path.extension().and_then(|ext| ext.to_str()),
        Some("gz" | "bgz")
    );
    (beside(".fai"), bgzipped.then(|| beside(".gzi")))
}

/// The length of each sequence in the `.fai`, which fails when it lists a name twice, since a lookup
/// by name could pick either record.
fn sequence_lengths(index: &fai::Index, path: &Path) -> Result<HashMap<Vec<u8>, usize>> {
    let mut lengths = HashMap::new();
    for record in index.as_ref() {
        let name: &[u8] = record.name().as_ref();
        let length = usize::try_from(record.length()).context("a .fai length is too large")?;
        if lengths.insert(name.to_vec(), length).is_some() {
            bail!(
                "contig `{}` is listed more than once in the .fai index {}; give each sequence of the --reference FASTA a unique name",
                String::from_utf8_lossy(name),
                path.display()
            );
        }
    }
    Ok(lengths)
}

/// The reference sequences the slices of one CRAM input decode against.
struct References {
    reference: Option<Reference>,
    path: PathBuf,
    lengths: HashMap<Vec<u8>, usize>,
    sorted: bool,
    held: Mutex<Held>,
}

/// Whole sequences kept for later slices, each with the last container that began before its use.
#[derive(Default)]
struct Held {
    sequences: HashMap<Vec<u8>, (Sequence, usize)>,
    containers: usize,
}

impl References {
    fn held(&self) -> io::Result<MutexGuard<'_, Held>> {
        self.held
            .lock()
            .map_err(|_| io::Error::other("a CRAM decode thread panicked"))
    }

    /// Read the bases of `interval` from the FASTA, whose sequence must reach the header length.
    fn read(&self, name: &[u8], interval: Interval) -> io::Result<Sequence> {
        let Some(reference) = &self.reference else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "CRAM input {} needs reference sequence `{}` to decode; pass the FASTA it was \
                     written against with --reference",
                    self.path.display(),
                    String::from_utf8_lossy(name)
                ),
            ));
        };
        if let (Some(actual), Some(length)) = (reference.lengths.get(name), self.lengths.get(name))
        {
            if actual < length {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "reference sequence `{}` is {actual} bases in the --reference FASTA but \
                         {length} in the @SQ header of CRAM input {}; pass the FASTA it was \
                         written against",
                        String::from_utf8_lossy(name),
                        self.path.display()
                    ),
                ));
            }
        }
        reference.bases(name, interval)
    }

    /// A whole sequence, kept for other slices.
    fn whole(&self, name: &[u8]) -> io::Result<Sequence> {
        let mut held = self.held()?;
        let now = held.containers;
        if let Some((sequence, used)) = held.sequences.get_mut(name) {
            *used = now;
            return Ok(sequence.clone());
        }
        let sequence = self.read(name, Interval::from(..))?;
        held.sequences
            .insert(name.to_vec(), (sequence.clone(), now));
        Ok(sequence)
    }

    /// Count a container about to decode, returning its number for [`Self::drop_unused`].
    fn begin(&self) -> io::Result<usize> {
        let mut held = self.held()?;
        held.containers += 1;
        Ok(held.containers)
    }

    /// Drop the sequences no slice used since container `began`, unless keeping them costs less
    /// than the rest.
    fn drop_unused(&self, began: usize) -> io::Result<()> {
        let mut held = self.held()?;
        let bases = |unused: bool| -> usize {
            let sequences = held.sequences.values();
            sequences
                .filter(|&&(_, used)| (used < began) == unused)
                .map(|(sequence, _)| sequence.len())
                .sum()
        };
        if bases(true) >= bases(false) {
            held.sequences.retain(|_, &mut (_, used)| used >= began);
        }
        Ok(())
    }
}

/// The bases a slice decoded against, by sequence name, each with the position of the first.
type Served = HashMap<Vec<u8>, (Sequence, usize)>;

/// Serves the reference sequences of one slice, keeping what it served.
struct SliceAdapter {
    references: Arc<References>,
    served: Arc<Mutex<Served>>,
}

impl SliceAdapter {
    fn serve(&self, name: &[u8], sequence: Sequence, start: usize) -> io::Result<Option<Sequence>> {
        self.served
            .lock()
            .map_err(|_| io::Error::other("a CRAM decode thread panicked"))?
            .insert(name.to_vec(), (sequence.clone(), start));
        Ok(Some(sequence))
    }
}

impl Adapter for SliceAdapter {
    fn get(&self, name: &[u8]) -> io::Result<Option<Sequence>> {
        self.serve(name, self.references.whole(name)?, 1)
    }

    /// Slices of sorted input rarely overlap, so each reads only its own bases.
    fn get_interval(&self, name: &[u8], interval: Interval) -> io::Result<Option<Sequence>> {
        let sequence = if self.references.sorted {
            self.references.read(name, interval)?
        } else {
            let whole = self.references.whole(name)?;
            whole.slice(interval).unwrap_or_default()
        };
        let start = interval.start().map_or(1, usize::from);
        self.serve(name, sequence, start)
    }
}

/// Decodes one CRAM input's containers into owned records. Clones share one set of held sequences,
/// so decode workers never copy a sequence another worker already holds.
#[derive(Clone)]
pub(crate) struct CramDecoder {
    references: Arc<References>,
}

impl CramDecoder {
    /// A decoder for the CRAM at `path` with `header`, reading `reference` sequences when given.
    pub(crate) fn new(reference: Option<Reference>, path: &Path, header: &sam::Header) -> Self {
        let lengths = header
            .reference_sequences()
            .iter()
            .map(|(name, sequence)| (name.to_vec(), sequence.length().get()))
            .collect();
        Self {
            references: Arc::new(References {
                reference,
                path: path.to_path_buf(),
                lengths,
                sorted: is_coordinate_sorted(header),
                held: Mutex::default(),
            }),
        }
    }

    /// Decode every slice of `container` into owned records, in file order.
    ///
    /// A slice that embeds its reference regenerates MD and NM from it, as htslib does, and one
    /// written without the reference regenerates neither.
    pub(crate) fn decode(
        &self,
        container: &cram::io::reader::Container,
        header: &sam::Header,
        raw: &[u8],
    ) -> Result<Vec<RecordBuf>> {
        quietly(|| self.decode_container(container, header, raw)).unwrap_or_else(|| {
            Err(anyhow!(
                "failed to decode a CRAM container of {}: it is malformed or uses a CRAM feature \
                 unmux cannot decode",
                self.references.path.display()
            ))
        })
    }

    fn decode_container(
        &self,
        container: &cram::io::reader::Container,
        header: &sam::Header,
        raw: &[u8],
    ) -> Result<Vec<RecordBuf>> {
        let declared = declare_absent_series(container, raw)?;
        let (container, raw) = match &declared {
            Some((container, raw)) => (container, raw.as_slice()),
            None => (container, raw),
        };
        let compression_header = container
            .compression_header()
            .context("failed to read CRAM compression header")?;
        let regenerate = uses_external_reference(&compression_header)?;
        let began = self.references.begin()?;
        let mut out = Vec::new();
        let landmarks = container.header().landmarks();
        let referenced =
            cram_raw::external_ids(raw).context("failed to read CRAM compression header")?;
        let name_block =
            cram_raw::name_block(raw).context("failed to read CRAM compression header")?;
        for (index, slice) in container.slices().enumerate() {
            let slice = slice.context("failed to read CRAM slice")?;
            let (core, external) = slice
                .decode_blocks()
                .context("failed to decode CRAM slice blocks")?;
            let mut external = with_absent_blocks(external, &referenced);
            mark_missing_names(&mut external, name_block);
            let embedded = embedded_bases(raw, landmarks, index, &external)?;
            let served = Arc::<Mutex<Served>>::default();
            let repository = fasta::Repository::new(SliceAdapter {
                references: Arc::clone(&self.references),
                served: Arc::clone(&served),
            });
            let records = slice
                .records(&repository, header, &compression_header, &core, &external)
                .context("failed to read CRAM slice records")?;
            let served = served
                .lock()
                .map_err(|_| anyhow!("a CRAM decode thread panicked"))?;
            for record in &records {
                let reference = match embedded {
                    Some((embedded, bases)) => Some((bases, embedded.start)),
                    None => sequence_name(header, &record)?
                        .and_then(|name| served.get(name))
                        .map(|(sequence, start)| (sequence.as_ref(), *start)),
                };
                out.push(if regenerate {
                    owned(header, &record, reference)
                } else {
                    quietly(|| owned(header, &record, reference))
                        .unwrap_or_else(|| Err(self.unreferenced(&record)))
                }?);
            }
        }
        self.references.drop_unused(began)?;
        Ok(out)
    }

    /// The error for a record that needs reference bases its slice does not carry.
    fn unreferenced(&self, record: &cram::Record<'_>) -> anyhow::Error {
        anyhow!(
            "CRAM record `{}` in {} needs reference bases its slice does not carry",
            record_name(record),
            self.references.path.display()
        )
    }
}

/// Read the next container of `reader` into `container`, keeping its raw bytes in the reader's
/// [`Recorder`]; `false` at the end of the input.
pub(crate) fn read_container<R: io::Read>(
    reader: &mut cram::io::Reader<Recorder<R>>,
    container: &mut cram::io::reader::Container,
) -> io::Result<bool> {
    reader.get_mut().clear();
    Ok(reader.read_container(container)? != 0)
}

/// Container `raw` reread, if it holds no bases, with the base and quality series it lacks declared.
fn declare_absent_series(
    container: &cram::io::reader::Container,
    raw: &[u8],
) -> Result<Option<(cram::io::reader::Container, Vec<u8>)>> {
    let header = container.header();
    if header.base_count() > 0 || header.landmarks().is_empty() {
        return Ok(None);
    }
    // noodles reads bases and qualities even for records without any, which writers then omit.
    let Some(rebuilt) = cram_raw::declaring(raw, header.landmarks(), &[*b"BA", *b"QS"])
        .context("failed to read CRAM compression header")?
    else {
        return Ok(None);
    };
    let mut container = cram::io::reader::Container::default();
    cram::io::Reader::new(&rebuilt[..])
        .read_container(&mut container)
        .context("failed to read CRAM container")?;
    Ok(Some((container, rebuilt)))
}

/// The external blocks of a slice, with an empty block for each one of `ids` it lacks.
fn with_absent_blocks<'c>(
    mut external: Vec<(i32, std::borrow::Cow<'c, [u8]>)>,
    ids: &[i32],
) -> Vec<(i32, std::borrow::Cow<'c, [u8]>)> {
    // noodles reads even zero bytes only from a block a slice holds; writers drop empty blocks.
    for &id in ids {
        if external.iter().all(|&(held, _)| held != id) {
            external.push((id, std::borrow::Cow::Borrowed(&[])));
        }
    }
    external
}

/// Stands for a missing read name between noodles and [`owned`].
const MISSING_NAME: u8 = 1;

/// Mark each missing read name, stored as `*`, in the block and before the stop byte of `names`.
fn mark_missing_names(
    external: &mut [(i32, std::borrow::Cow<'_, [u8]>)],
    names: Option<(i32, u8)>,
) {
    let Some((id, stop)) = names else { return };
    // noodles gives a record without a name its number in the file, which passes for a name.
    for (_, block) in external.iter_mut().filter(|(held, _)| *held == id) {
        let missing: Vec<usize> = memchr::memmem::find_iter(block, &[b'*', stop])
            .filter(|&at| at == 0 || block[at - 1] == stop)
            .collect();
        for at in missing {
            block.to_mut()[at] = MISSING_NAME;
        }
    }
}

/// The reference the slice at `index` of container `raw` embeds, with its bases from `external`.
fn embedded_bases<'a>(
    raw: &[u8],
    landmarks: &[usize],
    index: usize,
    external: &'a [(i32, std::borrow::Cow<'a, [u8]>)],
) -> Result<Option<(EmbeddedReference, &'a [u8])>> {
    let slice = cram_raw::slice(raw, landmarks, index).context("failed to read a CRAM slice")?;
    let Some(embedded) =
        cram_raw::embedded_reference(slice).context("failed to read a CRAM slice header")?
    else {
        return Ok(None);
    };
    Ok(external
        .iter()
        .find(|(id, _)| *id == embedded.content_id)
        .map(|(_, bases)| (embedded, bases.as_ref())))
}

/// Whether a container's slices decode against the external reference: the compression header's
/// `RR` flag, which noodles parses but keeps private, so it is read from the header's debug form.
fn uses_external_reference(
    compression_header: &cram::container::CompressionHeader,
) -> Result<bool> {
    const FLAG: &str = "external_reference_sequence_is_required: ";
    let debug = format!("{compression_header:?}");
    let at = debug
        .find(FLAG)
        .ok_or_else(|| anyhow!("failed to read the reference flag of a CRAM compression header"))?;
    Ok(debug[at + FLAG.len()..].starts_with("true"))
}

/// Whether the header declares the records sorted by coordinate.
fn is_coordinate_sorted(header: &sam::Header) -> bool {
    use noodles::sam::header::record::value::map::header::{sort_order, tag};
    header
        .header()
        .and_then(|map| map.other_fields().get(&tag::SORT_ORDER))
        .is_some_and(|order| order.as_slice() == sort_order::COORDINATE)
}

/// The reference sequence name a mapped record is aligned to.
fn sequence_name<'h>(
    header: &'h sam::Header,
    record: &cram::Record<'_>,
) -> Result<Option<&'h [u8]>> {
    if record.flags()?.is_unmapped() {
        return Ok(None);
    }
    let Some(id) = record.reference_sequence_id(header).transpose()? else {
        return Ok(None);
    };
    Ok(header
        .reference_sequences()
        .get_index(id)
        .map(|(name, _)| name.as_ref()))
}

/// A record's name, for messages.
fn record_name(record: &cram::Record<'_>) -> String {
    record.name().map(ToString::to_string).unwrap_or_default()
}

thread_local! {
    static QUIET: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Run `f`, returning `None` without printing the panic if noodles panics on input it cannot decode.
pub(crate) fn quietly<T>(f: impl FnOnce() -> T) -> Option<T> {
    static HOOK: std::sync::Once = std::sync::Once::new();
    HOOK.call_once(|| {
        let previous = std::panic::take_hook();
        std::panic::set_hook(Box::new(move |info| {
            if !QUIET.with(std::cell::Cell::get) {
                previous(info);
            }
        }));
    });
    let quiet = QUIET.with(|quiet| quiet.replace(true));
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f));
    QUIET.with(|cell| cell.set(quiet));
    result.ok()
}

/// The reference bases a record decoded against and the position of the first.
type Bases<'a> = Option<(&'a [u8], usize)>;

/// Convert a decoded CRAM record into an owned record, as htslib would decode it.
fn owned(
    header: &sam::Header,
    record: &cram::Record<'_>,
    reference: Bases<'_>,
) -> Result<RecordBuf> {
    let mut record = RecordBuf::try_from_alignment_record(header, record)
        .context("failed to convert CRAM record")?;
    // CRAM stores no MAPQ for an unmapped record; noodles reports 255, htslib 0.
    if record.flags().is_unmapped() && record.mapping_quality().is_none() {
        *record.mapping_quality_mut() = MappingQuality::new(0);
    }
    if record.name().is_some_and(|name| **name == [MISSING_NAME]) {
        *record.name_mut() = None;
    }
    record.sequence_mut().as_mut().make_ascii_uppercase();
    regenerate_md_nm(header, &mut record, reference);
    Ok(record)
}

/// Add the MD and NM tags htslib regenerates when it decodes a mapped record against `reference`.
fn regenerate_md_nm(header: &sam::Header, record: &mut RecordBuf, reference: Bases<'_>) {
    let skip = take_cram_flags(record);
    let want_md = skip & 1 == 0 && record.data().get(&Tag::MISMATCHED_POSITIONS).is_none();
    let want_nm = skip & 2 == 0 && record.data().get(&Tag::EDIT_DISTANCE).is_none();
    if !(want_md || want_nm) || record.flags().is_unmapped() || record.sequence().is_empty() {
        return;
    }
    let (Some((bases, start)), Some(length)) = (
        reference,
        record
            .reference_sequence_id()
            .and_then(|id| header.reference_sequences().get_index(id))
            .map(|(_, map)| map.length().get()),
    ) else {
        return;
    };
    let within = length.saturating_sub(start - 1).min(bases.len());
    if let Some((md, nm)) = md_nm(record, &bases[..within], start - 1) {
        add_md_nm(header, record, want_md.then_some(md), want_nm.then_some(nm));
    }
}

/// Remove htslib's private `cF` tag, returning its bits: 1 keeps MD absent, 2 keeps NM absent.
fn take_cram_flags(record: &mut RecordBuf) -> i64 {
    record
        .data_mut()
        .remove(&Tag::new(b'c', b'F'))
        .and_then(|(_, value)| value.as_int())
        .unwrap_or(0)
}

/// The MD string and edit distance htslib derives from a record's CIGAR, SEQ and the reference
/// bases after `offset`; like htslib, the MD string stops at the first base past their end.
fn md_nm(record: &RecordBuf, reference: &[u8], offset: usize) -> Option<(Vec<u8>, u32)> {
    let read = record.sequence().as_ref();
    let mut ref_pos = usize::from(record.alignment_start()?) - 1;
    let mut read_pos = 0;
    let mut md = Vec::new();
    let mut nm = 0u32;
    let mut run = 0u32;
    let mut past_end = false;
    let end_run = |md: &mut Vec<u8>, run: &mut u32| {
        md.extend_from_slice(run.to_string().as_bytes());
        *run = 0;
    };
    for op in record.cigar().as_ref() {
        let len = op.len();
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                for _ in 0..len {
                    let read_base = read.get(read_pos)?.to_ascii_uppercase();
                    let base = ref_pos.checked_sub(offset).and_then(|i| reference.get(i));
                    match base.map(u8::to_ascii_uppercase) {
                        _ if past_end => {}
                        None => {
                            end_run(&mut md, &mut run);
                            past_end = true;
                        }
                        Some(base) if read_base != base || base == b'N' => {
                            end_run(&mut md, &mut run);
                            md.push(base);
                            nm += 1;
                        }
                        Some(_) => run += 1,
                    }
                    ref_pos += 1;
                    read_pos += 1;
                }
            }
            Kind::Deletion => {
                if !past_end {
                    end_run(&mut md, &mut run);
                    let at = ref_pos.checked_sub(offset);
                    if let Some(bases) =
                        at.and_then(|at| reference.get(at..reference.len().min(at + len)))
                    {
                        md.push(b'^');
                        md.extend(bases.iter().map(u8::to_ascii_uppercase));
                        nm += u32::try_from(bases.len()).ok()?;
                        past_end = bases.len() < len;
                        if past_end {
                            md.push(b'0');
                        }
                    } else {
                        past_end = true;
                    }
                }
                ref_pos += len;
            }
            Kind::Insertion => {
                nm += u32::try_from(len).ok()?;
                read_pos += len;
            }
            Kind::SoftClip => read_pos += len,
            Kind::Skip => ref_pos += len,
            Kind::HardClip | Kind::Pad => {}
        }
    }
    if !past_end {
        end_run(&mut md, &mut run);
    }
    Some((md, nm))
}

/// Add MD and NM where htslib does: after the stored tags, ahead of a declared `RG:Z`.
fn add_md_nm(header: &sam::Header, record: &mut RecordBuf, md: Option<Vec<u8>>, nm: Option<u32>) {
    let mut fields: Vec<(Tag, Value)> = record
        .data()
        .iter()
        .map(|(tag, value)| (tag, value.clone()))
        .collect();
    let at = match fields.last() {
        Some((tag, Value::String(id)))
            if *tag == Tag::READ_GROUP && header.read_groups().contains_key(id.as_slice()) =>
        {
            fields.len() - 1
        }
        _ => fields.len(),
    };
    let md = md.map(|md| (Tag::MISMATCHED_POSITIONS, Value::String(md.into())));
    let nm = nm.map(|nm| {
        let value = match (u8::try_from(nm), u16::try_from(nm)) {
            (Ok(nm), _) => Value::UInt8(nm),
            (_, Ok(nm)) => Value::UInt16(nm),
            _ => Value::UInt32(nm),
        };
        (Tag::EDIT_DISTANCE, value)
    });
    fields.splice(at..at, md.into_iter().chain(nm));
    *record.data_mut() = fields.into_iter().collect();
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn test_data(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data")
            .join(name)
    }

    #[test]
    fn test_index_paths_add_a_gzi_only_for_a_bgzipped_fasta() {
        let fai = PathBuf::from("ref.fa.fai");
        assert_eq!(index_paths(Path::new("ref.fa")), (fai, None));
        for fasta in ["ref.fa.gz", "ref.fa.bgz"] {
            let (fai, gzi) = (format!("{fasta}.fai"), format!("{fasta}.gzi"));
            let expected = (PathBuf::from(fai), Some(PathBuf::from(gzi)));
            assert_eq!(index_paths(Path::new(fasta)), expected);
        }
    }

    /// Decode a test CRAM, returning its records and the most sequences held after any container.
    fn decode_all(name: &str) -> (Vec<RecordBuf>, usize) {
        decode_with(
            name,
            Some(Reference::open(&test_data("contigs.fa"), false, 1).unwrap()),
        )
    }

    /// Decode a test CRAM against `reference`, as [`decode_all`] does.
    fn decode_with(name: &str, reference: Option<Reference>) -> (Vec<RecordBuf>, usize) {
        decode_file(&test_data(name), reference)
    }

    /// Decode the CRAM at `path` against `reference`, as [`decode_all`] does.
    fn decode_file(path: &Path, reference: Option<Reference>) -> (Vec<RecordBuf>, usize) {
        let mut reader = cram::io::Reader::new(Recorder::new(File::open(path).unwrap()));
        let header = reader.read_header().unwrap();
        let decoder = CramDecoder::new(reference, path, &header);
        let mut container = cram::io::reader::Container::default();
        let mut records = Vec::new();
        let mut most = 0;
        while read_container(&mut reader, &mut container).unwrap() {
            records.extend(
                decoder
                    .decode(&container, &header, reader.get_ref().bytes())
                    .unwrap(),
            );
            most = most.max(decoder.references.held().unwrap().sequences.len());
        }
        (records, most)
    }

    #[test]
    fn test_the_name_star_decodes_as_a_missing_name() {
        use noodles::sam::alignment::io::Write as _;
        use noodles::sam::alignment::record::Flags;
        use noodles::sam::alignment::record_buf::{QualityScores, Sequence};

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("star.cram");
        let header = sam::Header::default();
        let mut writer = cram::io::Writer::new(File::create(&path).unwrap());
        writer.write_header(&header).unwrap();
        for name in ["n1", "*", "n3"] {
            let record = RecordBuf::builder()
                .set_name(name)
                .set_flags(Flags::UNMAPPED)
                .set_sequence(Sequence::from(b"ACGT".to_vec()))
                .set_quality_scores(QualityScores::from(vec![30; 4]))
                .build();
            writer.write_alignment_record(&header, &record).unwrap();
        }
        writer.try_finish(&header).unwrap();

        let (records, _) = decode_file(&path, None);
        let names: Vec<Option<String>> = records
            .iter()
            .map(|record| record.name().map(ToString::to_string))
            .collect();
        assert_eq!(
            names,
            [Some("n1".to_string()), None, Some("n3".to_string())]
        );
    }

    /// Assert that the CRAM at `path` decodes to the records `e1` and `e2`, both without bases.
    fn assert_decodes_without_bases(path: &Path) {
        let (records, _) = decode_file(path, None);
        let names: Vec<String> = records
            .iter()
            .map(|record| record.name().unwrap().to_string())
            .collect();
        assert_eq!(names, ["e1", "e2"], "{path:?}");
        assert!(records
            .iter()
            .all(|record| record.sequence().is_empty() && record.quality_scores().is_empty()));
    }

    #[test]
    fn test_records_without_bases_decode_from_a_noodles_cram() {
        use noodles::sam::alignment::io::Write as _;
        use noodles::sam::alignment::record::Flags;

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("empty.cram");
        let header = sam::Header::default();
        let mut writer = cram::io::Writer::new(File::create(&path).unwrap());
        writer.write_header(&header).unwrap();
        for name in ["e1", "e2"] {
            let record = RecordBuf::builder()
                .set_name(name)
                .set_flags(Flags::UNMAPPED)
                .build();
            writer.write_alignment_record(&header, &record).unwrap();
        }
        writer.try_finish(&header).unwrap();
        assert_decodes_without_bases(&path);
    }

    #[test]
    fn test_records_without_bases_decode_from_htslib_crams() {
        for name in ["empty.htslib-3.0.cram", "empty.htslib-3.1.cram"] {
            assert_decodes_without_bases(&test_data(name));
        }
    }

    #[test]
    fn test_the_reference_flag_is_read_from_the_compression_header() {
        for (name, external) in [
            ("contigs.cram", true),
            ("contigs.multi-ref.cram", true),
            ("contigs.no-ref.cram", false),
            ("contigs.embedded-ref.cram", false),
        ] {
            let mut reader =
                cram::io::Reader::new(Recorder::new(File::open(test_data(name)).unwrap()));
            reader.read_header().unwrap();
            let mut container = cram::io::reader::Container::default();
            read_container(&mut reader, &mut container).unwrap();
            let compression_header = container.compression_header().unwrap();
            assert_eq!(
                uses_external_reference(&compression_header).unwrap(),
                external,
                "{name}"
            );
        }
    }

    #[test]
    fn test_slices_without_the_external_reference_get_no_md_or_nm() {
        let (records, _) = decode_all("contigs.mixed-ref.cram");
        let with_md = |records: &[RecordBuf]| {
            records
                .iter()
                .filter(|record| record.data().get(&Tag::MISMATCHED_POSITIONS).is_some())
                .count()
        };
        let parts: Vec<&[RecordBuf]> = records.chunks(29).collect();
        let md: Vec<usize> = parts.iter().map(|part| with_md(part)).collect();
        assert_eq!(md, [26, 1, 26, 1]);
    }

    #[test]
    fn test_multi_reference_slice_written_without_a_reference_never_loads_one() {
        let path = test_data("contigs.no-ref.multi-ref.cram");
        for reference in [
            None,
            Some(Reference::open(&test_data("contigs.fa"), false, 1).unwrap()),
        ] {
            let mut reader = cram::io::Reader::new(Recorder::new(File::open(&path).unwrap()));
            let header = reader.read_header().unwrap();
            let decoder = CramDecoder::new(reference, &path, &header);
            let mut container = cram::io::reader::Container::default();
            let mut records = Vec::new();
            while read_container(&mut reader, &mut container).unwrap() {
                records.extend(
                    decoder
                        .decode(&container, &header, reader.get_ref().bytes())
                        .unwrap(),
                );
            }
            assert_eq!(records.len(), 29);
            assert!(decoder.references.held().unwrap().sequences.is_empty());
            assert!(records
                .iter()
                .all(|record| !record.sequence().as_ref().contains(&0)));
        }
    }

    fn tagged(records: &[RecordBuf], tag: Tag) -> usize {
        records
            .iter()
            .filter(|record| record.data().get(&tag).is_some())
            .count()
    }

    #[test]
    fn test_embedded_reference_slices_get_md_and_nm_like_htslib() {
        let (embedded, _) = decode_with("contigs.embedded-ref.cram", None);
        let (external, _) = decode_all("contigs.cram");
        assert_eq!(tagged(&embedded, Tag::MISMATCHED_POSITIONS), 26);
        assert_eq!(embedded, external);
    }

    #[test]
    fn test_embedded_consensus_reference_slices_keep_md_and_nm_absent() {
        let (records, _) = decode_with("contigs.embedded-ref-2.cram", None);
        assert_eq!(records.len(), 29);
        assert_eq!(tagged(&records, Tag::MISMATCHED_POSITIONS), 1);
        assert_eq!(tagged(&records, Tag::new(b'c', b'F')), 0);
    }

    #[test]
    fn test_records_past_the_end_of_an_embedded_reference_decode_like_htslib() {
        let (embedded, _) = decode_with("past-end.embedded-ref.cram", None);
        let (external, _) = decode_all("past-end.cram");
        assert_eq!(embedded.len(), 5);
        assert_eq!(embedded, external);
    }

    #[test]
    fn test_embedded_reference_is_read_from_the_slice_header() {
        let path = test_data("contigs.embedded-ref.slices.cram");
        let mut reader = cram::io::Reader::new(Recorder::new(File::open(path).unwrap()));
        reader.read_header().unwrap();
        let mut container = cram::io::reader::Container::default();
        read_container(&mut reader, &mut container).unwrap();
        let raw = reader.get_ref().bytes();
        let landmarks = container.header().landmarks();
        let starts: Vec<usize> = (0..landmarks.len())
            .map(|i| {
                let slice = cram_raw::slice(raw, landmarks, i).unwrap();
                cram_raw::embedded_reference(slice).unwrap().unwrap().start
            })
            .collect();
        assert_eq!(starts, [11, 51, 91, 121]);
    }

    #[test]
    fn test_single_reference_slices_hold_a_sequence_only_when_unsorted() {
        let path = test_data("contigs.cram");
        let mut reader = cram::io::Reader::new(Recorder::new(File::open(&path).unwrap()));
        let mut header = reader.read_header().unwrap();
        let mut container = cram::io::reader::Container::default();
        read_container(&mut reader, &mut container).unwrap();
        let raw = reader.get_ref().bytes();
        let decode = |header: &sam::Header| {
            let reference = Reference::open(&test_data("contigs.fa"), false, 1).unwrap();
            let decoder = CramDecoder::new(Some(reference), &path, header);
            let records = decoder.decode(&container, header, raw).unwrap();
            (records, held(&decoder))
        };
        let (sorted, none) = decode(&header);
        assert_eq!(sorted.len(), 24);
        assert!(none.is_empty());
        *header.header_mut() = None;
        let (unsorted, one) = decode(&header);
        assert_eq!(unsorted, sorted);
        assert_eq!(one, ["ctgA"]);
    }

    #[test]
    fn test_multi_reference_slice_decodes_like_single_reference_slices() {
        let (single, _) = decode_all("contigs.cram");
        let (multi, most) = decode_all("contigs.multi-ref.cram");
        assert_eq!(multi, single);
        assert_eq!(most, 3);
    }

    /// A decoder for the test CRAM `name` against the test FASTA.
    fn test_decoder(name: &str) -> CramDecoder {
        let path = test_data(name);
        let header = cram::io::Reader::new(Recorder::new(File::open(&path).unwrap()))
            .read_header()
            .unwrap();
        let reference = Reference::open(&test_data("contigs.fa"), false, 1).unwrap();
        CramDecoder::new(Some(reference), &path, &header)
    }

    /// The names of the sequences `decoder` holds, sorted.
    fn held(decoder: &CramDecoder) -> Vec<String> {
        let held = decoder.references.held().unwrap();
        let names = held.sequences.keys();
        let mut names: Vec<String> = names
            .map(|name| String::from_utf8(name.clone()).unwrap())
            .collect();
        names.sort();
        names
    }

    #[test]
    fn test_unused_sequences_are_dropped_unless_keeping_the_rest_costs_more() {
        let decoder = test_decoder("contigs.multi-ref.cram");
        let references = &decoder.references;
        let began = references.begin().unwrap();
        references.whole(b"ctgA").unwrap();
        assert_eq!(references.whole(b"ctgB").unwrap().len(), 200);
        references.drop_unused(began).unwrap();
        assert_eq!(held(&decoder), ["ctgA", "ctgB"]);
        let began = references.begin().unwrap();
        references.whole(b"ctgA").unwrap();
        references.drop_unused(began).unwrap();
        assert_eq!(held(&decoder), ["ctgA", "ctgB"]);
        let began = references.begin().unwrap();
        references.whole(b"ctgB").unwrap();
        references.drop_unused(began).unwrap();
        assert_eq!(held(&decoder), ["ctgB"]);
    }

    #[test]
    fn test_a_container_keeps_the_sequences_used_since_it_began() {
        let decoder = test_decoder("contigs.multi-ref.cram");
        let references = &decoder.references;
        let first = references.begin().unwrap();
        references.whole(b"ctgA").unwrap();
        let second = references.begin().unwrap();
        references.whole(b"ctgB").unwrap();
        references.drop_unused(first).unwrap();
        assert_eq!(held(&decoder), ["ctgA", "ctgB"]);
        references.whole(b"ctgA").unwrap();
        references.drop_unused(second).unwrap();
        assert_eq!(held(&decoder), ["ctgA", "ctgB"]);
    }

    #[test]
    fn test_decoder_clones_decode_concurrently_like_one_decoder() {
        for name in [
            "contigs.cram",
            "contigs.multi-ref.cram",
            "contigs.mixed-ref.cram",
            "past-end.cram",
            "past-end.embedded-ref.cram",
            "contigs.embedded-ref.slices.cram",
            "contigs.no-ref.multi-ref.cram",
        ] {
            let (single, _) = decode_all(name);
            let mut reader =
                cram::io::Reader::new(Recorder::new(File::open(test_data(name)).unwrap()));
            let header = reader.read_header().unwrap();
            let mut containers = Vec::new();
            let mut container = cram::io::reader::Container::default();
            while read_container(&mut reader, &mut container).unwrap() {
                containers.push((std::mem::take(&mut container), reader.get_mut().take()));
            }
            let decoder = test_decoder(name);
            let decoded: Vec<Vec<RecordBuf>> = std::thread::scope(|scope| {
                let handles: Vec<_> = containers
                    .iter()
                    .map(|(container, raw)| {
                        let decoder = decoder.clone();
                        let header = &header;
                        scope.spawn(move || decoder.decode(container, header, raw).unwrap())
                    })
                    .collect();
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });
            assert_eq!(decoded.concat(), single, "{name}");
            assert!(
                decoder.references.held().unwrap().sequences.len() <= 3,
                "{name}"
            );
        }
    }

    /// The reference behind the MD/NM tests: an N run at 5-6 and lowercase bases at 11-14.
    const CONTIG: &[u8] = b"ACGTNNACGTacgtACGTACGTACGTACGT";

    /// Parse one SAM record against a header declaring contig `c` and read group `rg1`.
    fn parse(line: &str) -> (sam::Header, RecordBuf) {
        let text = format!("@SQ\tSN:c\tLN:30\n@RG\tID:rg1\n{line}\n");
        let mut reader = sam::io::Reader::new(text.as_bytes());
        let header = reader.read_header().unwrap();
        let mut record = RecordBuf::default();
        reader.read_record_buf(&header, &mut record).unwrap();
        (header, record)
    }

    /// Regenerate MD/NM on a SAM record and render its tags as SAM text.
    fn regenerated(line: &str) -> String {
        use noodles::sam::alignment::io::Write as _;
        let (header, mut record) = parse(line);
        regenerate_md_nm(&header, &mut record, Some((CONTIG, 1)));
        let mut out = Vec::new();
        sam::io::Writer::new(&mut out)
            .write_alignment_record(&header, &record)
            .unwrap();
        let text = String::from_utf8(out).unwrap();
        text.trim_end()
            .split('\t')
            .skip(11)
            .collect::<Vec<_>>()
            .join(" ")
    }

    #[test]
    fn test_md_nm_read_reference_bases_that_start_past_position_one() {
        let (header, mut record) = parse("r\t0\tc\t9\t60\t6M\t*\t0\t0\tGTACTA\t*");
        regenerate_md_nm(&header, &mut record, Some((&CONTIG[6..], 7)));
        assert_eq!(
            record.data().get(&Tag::MISMATCHED_POSITIONS),
            Some(&Value::String(b"4G0T0".into()))
        );
    }

    #[test]
    fn test_md_nm_count_reference_n_as_a_mismatch() {
        assert_eq!(
            regenerated("r\t0\tc\t3\t60\t6M\t*\t0\t0\tGTNNAC\t*\tRG:Z:rg1"),
            "MD:Z:2N0N2 NM:i:2 RG:Z:rg1"
        );
        assert_eq!(
            regenerated("r\t0\tc\t1\t60\t6M\t*\t0\t0\tANGTAA\t*"),
            "MD:Z:1C2N0N0 NM:i:3"
        );
    }

    #[test]
    fn test_md_nm_follow_indels_clips_and_skips() {
        assert_eq!(
            regenerated("r\t0\tc\t1\t60\t2S3M2I2M2D2M3N2M\t*\t0\t0\tTTACGGGTNCGGT\t*"),
            "MD:Z:4N0^NA4 NM:i:5"
        );
        assert_eq!(
            regenerated("r\t0\tc\t7\t60\t3H4M\t*\t0\t0\tACGT\t*"),
            "MD:Z:4 NM:i:0"
        );
    }

    #[test]
    fn test_md_nm_compare_against_an_uppercased_reference() {
        assert_eq!(
            regenerated("r\t0\tc\t9\t60\t6M\t*\t0\t0\tGTACTA\t*"),
            "MD:Z:4G0T0 NM:i:2"
        );
        assert_eq!(
            regenerated("r\t0\tc\t10\t60\t3D2M\t*\t0\t0\tGT\t*"),
            "MD:Z:0^TAC2 NM:i:3"
        );
    }

    #[test]
    fn test_md_nm_stop_at_the_end_of_the_reference_like_htslib() {
        assert_eq!(
            regenerated("r\t0\tc\t27\t60\t6M\t*\t0\t0\tACGTAA\t*"),
            "MD:Z:4 NM:i:0"
        );
        assert_eq!(
            regenerated("r\t0\tc\t27\t60\t6M\t*\t0\t0\tAGGTAA\t*"),
            "MD:Z:1C2 NM:i:1"
        );
        assert_eq!(
            regenerated("r\t0\tc\t29\t60\t2M2I3M\t*\t0\t0\tGTAAACG\t*"),
            "MD:Z:2 NM:i:2"
        );
        assert_eq!(
            regenerated("r\t0\tc\t28\t60\t2M3D1M\t*\t0\t0\tCGA\t*"),
            "MD:Z:2^T0 NM:i:1"
        );
    }

    #[test]
    fn test_md_nm_skip_unmapped_and_sequenceless_records() {
        assert_eq!(regenerated("r\t4\tc\t1\t0\t*\t*\t0\t0\tACGT\t*"), "");
        assert_eq!(regenerated("r\t256\tc\t1\t0\t4M\t*\t0\t0\t*\t*"), "");
    }

    #[test]
    fn test_md_nm_keep_stored_tags_and_add_the_missing_one() {
        assert_eq!(
            regenerated("r\t0\tc\t1\t60\t4M\t*\t0\t0\tACGA\t*\tMD:Z:9\tRG:Z:rg1"),
            "MD:Z:9 NM:i:1 RG:Z:rg1"
        );
        assert_eq!(
            regenerated("r\t0\tc\t1\t60\t4M\t*\t0\t0\tACGA\t*\tNM:i:7"),
            "NM:i:7 MD:Z:3T0"
        );
    }

    #[test]
    fn test_md_nm_follow_an_undeclared_read_group() {
        assert_eq!(
            regenerated("r\t0\tc\t1\t60\t4M\t*\t0\t0\tACGT\t*\tXA:Z:x\tRG:Z:ghost"),
            "XA:Z:x RG:Z:ghost MD:Z:4 NM:i:0"
        );
    }

    #[test]
    fn test_cram_flags_tag_suppresses_md_or_nm_and_is_removed() {
        let line = "r\t0\tc\t1\t60\t4M\t*\t0\t0\tACGT\t*\tcF:i:1\tRG:Z:rg1";
        assert_eq!(regenerated(line), "NM:i:0 RG:Z:rg1");
        let line = "r\t0\tc\t1\t60\t4M\t*\t0\t0\tACGT\t*\tcF:i:3";
        assert_eq!(regenerated(line), "");
    }

    #[test]
    fn test_nm_takes_the_narrowest_unsigned_type() {
        let (header, mut record) = parse("r\t0\tc\t1\t60\t4M\t*\t0\t0\tACGT\t*");
        for (nm, want) in [
            (255, Value::UInt8(255)),
            (256, Value::UInt16(256)),
            (70_000, Value::UInt32(70_000)),
        ] {
            record.data_mut().clear();
            add_md_nm(&header, &mut record, None, Some(nm));
            assert_eq!(record.data().get(&Tag::EDIT_DISTANCE), Some(&want));
        }
    }

    #[test]
    fn test_a_reference_shorter_than_the_header_length_fails_cleanly() {
        let path = test_data("contigs.cram");
        let mut reader = cram::io::Reader::new(Recorder::new(File::open(&path).unwrap()));
        let header = reader.read_header().unwrap();
        let reference = Reference::open(&test_data("contigs.short.fa"), false, 1).unwrap();
        let decoder = CramDecoder::new(Some(reference), &path, &header);
        let mut container = cram::io::reader::Container::default();
        read_container(&mut reader, &mut container).unwrap();
        let error = decoder
            .decode(&container, &header, reader.get_ref().bytes())
            .unwrap_err();
        assert!(format!("{error:#}").contains(
            "reference sequence `ctgA` is 300 bases in the --reference FASTA but 400 in the @SQ \
             header"
        ));
    }

    #[test]
    fn test_a_panic_inside_noodles_becomes_an_error() {
        let path = test_data("contigs.cram");
        let mut reader = cram::io::Reader::new(Recorder::new(File::open(&path).unwrap()));
        reader.read_header().unwrap();
        let header = sam::Header::default();
        let decoder = CramDecoder::new(None, &path, &header);
        let mut container = cram::io::reader::Container::default();
        read_container(&mut reader, &mut container).unwrap();
        let error = decoder
            .decode(&container, &header, reader.get_ref().bytes())
            .unwrap_err();
        assert!(error
            .to_string()
            .starts_with("failed to decode a CRAM container of"));
    }

    #[test]
    fn test_quietly_returns_the_value_or_none_on_a_panic() {
        assert_eq!(quietly(|| 7), Some(7));
        assert_eq!(quietly(|| -> u8 { panic!("noodles") }), None);
        assert!(!QUIET.with(std::cell::Cell::get));
    }

    #[test]
    fn test_unchecked_reference_accepts_any_header() {
        let text = "@SQ\tSN:chrM\tLN:1\tM5:x\n";
        let header = sam::io::Reader::new(text.as_bytes()).read_header().unwrap();
        Reference::open(&test_data("ref.fa"), false, 1)
            .unwrap()
            .check_header(&header, Path::new("in.cram"))
            .unwrap();
    }

    #[test]
    fn test_a_missing_fasta_or_fai_is_named() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("ref.fa");
        let err = format!("{:#}", Reference::open(&path, true, 1).err().unwrap());
        assert!(
            err.starts_with("failed to open the --reference FASTA"),
            "{err}"
        );
        assert!(!err.contains(".fai"), "{err}");
        std::fs::write(&path, ">a\nACGT\n").unwrap();
        let err = format!("{:#}", Reference::open(&path, true, 1).err().unwrap());
        assert!(err.starts_with("failed to read the .fai index"), "{err}");
        assert!(err.contains("ref.fa.fai of the --reference FASTA"), "{err}");
        assert!(err.contains("samtools faidx"), "{err}");
    }

    #[test]
    fn test_a_missing_gzi_is_named() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("ref.fa.gz");
        let mut writer = bgzf::io::Writer::new(File::create(&path).unwrap());
        io::Write::write_all(&mut writer, b">a\nACGT\n").unwrap();
        writer.finish().unwrap();
        std::fs::write(dir.path().join("ref.fa.gz.fai"), "a\t4\t3\t4\t5\n").unwrap();
        let err = format!("{:#}", Reference::open(&path, true, 1).err().unwrap());
        assert!(err.starts_with("failed to read the .gzi index"), "{err}");
        assert!(
            err.contains("ref.fa.gz.gzi of the bgzipped --reference FASTA"),
            "{err}"
        );
        assert!(err.contains("bgzip -r"), "{err}");
        bgzf::gzi::fs::write(
            dir.path().join("ref.fa.gz.gzi"),
            &bgzf::gzi::Index::default(),
        )
        .unwrap();
        let reference = Reference::open(&path, true, 1).unwrap();
        assert_eq!(
            reference.bases(b"a", Interval::from(..)).unwrap().as_ref(),
            b"ACGT"
        );
    }

    #[test]
    fn test_duplicate_contig_names_are_rejected() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("dup.fa");
        std::fs::write(&path, ">a\nACGT\n>a\nTTTT\n").unwrap();
        std::fs::write(
            dir.path().join("dup.fa.fai"),
            "a\t4\t3\t4\t5\na\t4\t11\t4\t5\n",
        )
        .unwrap();
        for check in [true, false] {
            let err = Reference::open(&path, check, 1).err().unwrap().to_string();
            assert!(
                err.contains("contig `a` is listed more than once in the .fai index"),
                "{err}"
            );
            assert!(err.contains("dup.fa.fai"), "{err}");
        }
    }

    #[test]
    fn test_reference_reads_a_whole_sequence() {
        let reference = Reference::open(&test_data("contigs.fa"), false, 1).unwrap();
        assert_eq!(
            reference.bases(b"ctgB", Interval::from(..)).unwrap().len(),
            200
        );
        assert!(reference.bases(b"missing", Interval::from(..)).is_err());
    }
}
