//! The raw bytes of CRAM 3 containers, for header fields noodles keeps private.

use std::borrow::Cow;
use std::io::{self, Read};

/// A reader that keeps a copy of every byte read since the last [`Recorder::clear`].
pub(crate) struct Recorder<R> {
    inner: R,
    bytes: Vec<u8>,
}

impl<R> Recorder<R> {
    pub(crate) fn new(inner: R) -> Self {
        Self {
            inner,
            bytes: Vec::new(),
        }
    }

    pub(crate) fn clear(&mut self) {
        self.bytes.clear();
    }

    pub(crate) fn bytes(&self) -> &[u8] {
        &self.bytes
    }

    pub(crate) fn take(&mut self) -> Vec<u8> {
        std::mem::take(&mut self.bytes)
    }
}

impl<R: Read> Read for Recorder<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.bytes.extend_from_slice(&buf[..n]);
        Ok(n)
    }
}

const RAW: u8 = 0;
const COMPRESSION_HEADER: u8 = 1;
const EXTERNAL_DATA: u8 = 4;

const EXTERNAL_ENCODING: i32 = 1;
const BYTE_ARRAY_LEN_ENCODING: i32 = 4;
const BYTE_ARRAY_STOP_ENCODING: i32 = 5;

/// The reference bases a slice embeds: the external block that holds them and the first position.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct EmbeddedReference {
    pub(crate) content_id: i32,
    pub(crate) start: usize,
}

/// One block of a container body, borrowed.
struct Block<'a> {
    method: u8,
    content_type: u8,
    content_id: i32,
    data: &'a [u8],
}

fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.to_string())
}

fn byte(src: &mut &[u8]) -> io::Result<u8> {
    let (&first, rest) = src
        .split_first()
        .ok_or_else(|| invalid("a CRAM block ends early"))?;
    *src = rest;
    Ok(first)
}

fn bytes<'a>(src: &mut &'a [u8], n: usize) -> io::Result<&'a [u8]> {
    if src.len() < n {
        return Err(invalid("a CRAM block ends early"));
    }
    let (head, rest) = src.split_at(n);
    *src = rest;
    Ok(head)
}

fn read_itf8(src: &mut &[u8]) -> io::Result<i32> {
    let first = byte(src)?;
    let extra = first.leading_ones().min(4) as usize;
    let mut n = u32::from(first) & (0x7f >> extra.min(3));
    for i in 0..extra {
        let b = u32::from(byte(src)?);
        n = if extra == 4 && i == 3 {
            (n << 4) | (b & 0x0f)
        } else {
            (n << 8) | b
        };
    }
    Ok(n as i32)
}

fn skip_ltf8(src: &mut &[u8]) -> io::Result<()> {
    let extra = byte(src)?.leading_ones() as usize;
    bytes(src, extra).map(|_| ())
}

pub(crate) fn write_itf8(dst: &mut Vec<u8>, n: i32) {
    let u = n as u32;
    match u {
        0..0x80 => dst.push(u as u8),
        0x80..0x4000 => dst.extend([0x80 | (u >> 8) as u8, u as u8]),
        0x4000..0x20_0000 => dst.extend([0xc0 | (u >> 16) as u8, (u >> 8) as u8, u as u8]),
        0x20_0000..0x1000_0000 => dst.extend([
            0xe0 | (u >> 24) as u8,
            (u >> 16) as u8,
            (u >> 8) as u8,
            u as u8,
        ]),
        _ => dst.extend([
            0xf0 | (u >> 28) as u8,
            (u >> 20) as u8,
            (u >> 12) as u8,
            (u >> 4) as u8,
            (u & 0x0f) as u8,
        ]),
    }
}

fn read_block<'a>(src: &mut &'a [u8]) -> io::Result<Block<'a>> {
    let method = byte(src)?;
    let content_type = byte(src)?;
    let content_id = read_itf8(src)?;
    let size = usize::try_from(read_itf8(src)?).map_err(|_| invalid("a negative block size"))?;
    read_itf8(src)?;
    let data = bytes(src, size)?;
    bytes(src, 4)?;
    Ok(Block {
        method,
        content_type,
        content_id,
        data,
    })
}

fn crc32(bytes: &[u8]) -> u32 {
    let mut crc = flate2::Crc::new();
    crc.update(bytes);
    crc.sum()
}

fn count(n: usize) -> io::Result<i32> {
    i32::try_from(n).map_err(|_| invalid("a CRAM count is too large"))
}

/// The bytes an ITF8 size counts, read past the size.
fn sized<'a>(src: &mut &'a [u8]) -> io::Result<&'a [u8]> {
    let size = usize::try_from(read_itf8(src)?).map_err(|_| invalid("a negative CRAM size"))?;
    bytes(src, size)
}

/// Write `data` after its ITF8 size, as [`sized`] reads it.
fn write_sized(dst: &mut Vec<u8>, data: &[u8]) -> io::Result<()> {
    write_itf8(dst, count(data.len())?);
    dst.extend_from_slice(data);
    Ok(())
}

/// The bytes of one encoding: its codec id and its parameters.
fn encoding<'a>(src: &mut &'a [u8]) -> io::Result<&'a [u8]> {
    let start = *src;
    read_itf8(src)?;
    sized(src)?;
    Ok(&start[..start.len() - src.len()])
}

/// Add the external blocks that encoding `src` reads to `ids`.
fn add_external_ids(mut src: &[u8], ids: &mut Vec<i32>) -> io::Result<()> {
    let codec = read_itf8(&mut src)?;
    let mut parameters = sized(&mut src)?;
    match codec {
        EXTERNAL_ENCODING => ids.push(read_itf8(&mut parameters)?),
        BYTE_ARRAY_LEN_ENCODING => {
            for _ in 0..2 {
                add_external_ids(encoding(&mut parameters)?, ids)?;
            }
        }
        BYTE_ARRAY_STOP_ENCODING => {
            byte(&mut parameters)?;
            ids.push(read_itf8(&mut parameters)?);
        }
        _ => {}
    }
    Ok(())
}

/// An uncompressed block of `content_type` holding `data`.
fn block(content_type: u8, content_id: i32, data: &[u8]) -> io::Result<Vec<u8>> {
    let size = count(data.len())?;
    let mut block = vec![RAW, content_type];
    write_itf8(&mut block, content_id);
    write_itf8(&mut block, size);
    write_itf8(&mut block, size);
    block.extend_from_slice(data);
    block.extend(crc32(&block).to_le_bytes());
    Ok(block)
}

/// The container of header `header` rebuilt around `body`, whose slices start at `landmarks`.
fn rebuilt(header: &[u8], landmarks: &[usize], body: &[u8]) -> io::Result<Vec<u8>> {
    let mut fields = header
        .get(4..)
        .ok_or_else(|| invalid("a CRAM container header ends early"))?;
    let total = fields.len();
    for _ in 0..4 {
        read_itf8(&mut fields)?;
    }
    skip_ltf8(&mut fields)?;
    skip_ltf8(&mut fields)?;
    let kept = &header[4..4 + total - fields.len()];
    let mut blocks = 0;
    let mut src = body;
    while !src.is_empty() {
        read_block(&mut src)?;
        blocks += 1;
    }

    let mut out = count(body.len())?.to_le_bytes().to_vec();
    out.extend_from_slice(kept);
    write_itf8(&mut out, blocks);
    write_itf8(&mut out, count(landmarks.len())?);
    for &offset in landmarks {
        write_itf8(&mut out, count(offset)?);
    }
    out.extend(crc32(&out).to_le_bytes());
    out.extend_from_slice(body);
    Ok(out)
}

/// An uncompressed compression header, its data series and tag encodings by key.
struct CompressionHeader<'a> {
    content_id: i32,
    preservation_map: &'a [u8],
    data_series: Vec<([u8; 2], Cow<'a, [u8]>)>,
    tags: Vec<(i32, &'a [u8])>,
}

impl<'a> CompressionHeader<'a> {
    /// The compression header that opens container body `body` and its length, unless compressed.
    fn read(body: &'a [u8]) -> io::Result<Option<(Self, usize)>> {
        let mut src = body;
        let block = read_block(&mut src)?;
        if block.method != RAW || block.content_type != COMPRESSION_HEADER {
            return Ok(None);
        }
        let mut data = block.data;
        let preservation_map = sized(&mut data)?;
        let mut map = sized(&mut data)?;
        let mut data_series = Vec::new();
        for _ in 0..read_itf8(&mut map)? {
            let key = bytes(&mut map, 2)?;
            data_series.push(([key[0], key[1]], Cow::Borrowed(encoding(&mut map)?)));
        }
        let mut map = sized(&mut data)?;
        let mut tags = Vec::new();
        for _ in 0..read_itf8(&mut map)? {
            let key = read_itf8(&mut map)?;
            tags.push((key, encoding(&mut map)?));
        }
        let header = Self {
            content_id: block.content_id,
            preservation_map,
            data_series,
            tags,
        };
        Ok(Some((header, body.len() - src.len())))
    }

    /// The external blocks this header reads its data series and tags from.
    fn external_ids(&self) -> io::Result<Vec<i32>> {
        let mut ids = Vec::new();
        let series = self.data_series.iter().map(|(_, encoding)| &encoding[..]);
        for encoding in series.chain(self.tags.iter().map(|&(_, encoding)| encoding)) {
            add_external_ids(encoding, &mut ids)?;
        }
        Ok(ids)
    }

    /// This compression header as an uncompressed block.
    fn to_block(&self) -> io::Result<Vec<u8>> {
        let mut data = Vec::new();
        write_sized(&mut data, self.preservation_map)?;
        let mut map = Vec::new();
        write_itf8(&mut map, count(self.data_series.len())?);
        for (key, encoding) in &self.data_series {
            map.extend_from_slice(key);
            map.extend_from_slice(encoding);
        }
        write_sized(&mut data, &map)?;
        map.clear();
        write_itf8(&mut map, count(self.tags.len())?);
        for &(key, encoding) in &self.tags {
            write_itf8(&mut map, key);
            map.extend_from_slice(encoding);
        }
        write_sized(&mut data, &map)?;
        block(COMPRESSION_HEADER, self.content_id, &data)
    }
}

/// The external blocks the compression header of container `raw` reads, none if it is compressed.
pub(crate) fn external_ids(raw: &[u8]) -> io::Result<Vec<i32>> {
    let (_, body) = split(raw)?;
    match CompressionHeader::read(body)? {
        Some((header, _)) => header.external_ids(),
        None => Ok(Vec::new()),
    }
}

/// The external block that holds the read names of container `raw` and the byte that ends each.
pub(crate) fn name_block(raw: &[u8]) -> io::Result<Option<(i32, u8)>> {
    let (_, body) = split(raw)?;
    let header = CompressionHeader::read(body)?.map(|(header, _)| header);
    let series = header.iter().flat_map(|header| &header.data_series);
    let Some((_, mut names)) = series
        .map(|(key, encoding)| (key, &encoding[..]))
        .find(|(key, _)| *key == b"RN")
    else {
        return Ok(None);
    };
    if read_itf8(&mut names)? != BYTE_ARRAY_STOP_ENCODING {
        return Ok(None);
    }
    let mut parameters = sized(&mut names)?;
    let stop = byte(&mut parameters)?;
    Ok(Some((read_itf8(&mut parameters)?, stop)))
}

/// Container `raw` rebuilt to read the data series of `keys` it lacks from a new external block.
pub(crate) fn declaring(
    raw: &[u8],
    landmarks: &[usize],
    keys: &[[u8; 2]],
) -> io::Result<Option<Vec<u8>>> {
    let (header, body) = split(raw)?;
    let Some((mut compression_header, len)) = CompressionHeader::read(body)? else {
        return Ok(None);
    };
    let declared = |key: &[u8; 2]| {
        let series = &compression_header.data_series;
        series.iter().any(|(held, _)| held == key)
    };
    let missing: Vec<[u8; 2]> = keys.iter().filter(|key| !declared(key)).copied().collect();
    if missing.is_empty() {
        return Ok(None);
    }
    let id = compression_header.external_ids()?.into_iter().max();
    let mut parameters = Vec::new();
    write_itf8(&mut parameters, id.unwrap_or(0).saturating_add(1));
    let mut external = Vec::new();
    write_itf8(&mut external, EXTERNAL_ENCODING);
    write_sized(&mut external, &parameters)?;
    for key in missing {
        let encoding = Cow::Owned(external.clone());
        compression_header.data_series.push((key, encoding));
    }
    let block = compression_header.to_block()?;
    let landmarks = landmarks
        .iter()
        .map(|&offset| offset.checked_sub(len).map(|offset| offset + block.len()))
        .collect::<Option<Vec<usize>>>()
        .ok_or_else(|| invalid("a CRAM slice starts inside the compression header"))?;
    rebuilt(header, &landmarks, &[&block[..], &body[len..]].concat()).map(Some)
}

/// The reference a slice embeds, read from its raw bytes, if it embeds one in a raw slice header.
pub(crate) fn embedded_reference(slice: &[u8]) -> io::Result<Option<EmbeddedReference>> {
    let mut src = slice;
    let block = read_block(&mut src)?;
    if block.method != RAW {
        return Ok(None);
    }
    let mut header = block.data;
    let reference_sequence_id = read_itf8(&mut header)?;
    let start = read_itf8(&mut header)?;
    for _ in 0..2 {
        read_itf8(&mut header)?;
    }
    skip_ltf8(&mut header)?;
    read_itf8(&mut header)?;
    for _ in 0..read_itf8(&mut header)? {
        read_itf8(&mut header)?;
    }
    let content_id = read_itf8(&mut header)?;
    Ok(match (reference_sequence_id, usize::try_from(start)) {
        (0.., Ok(start)) if content_id >= 0 => Some(EmbeddedReference { content_id, start }),
        _ => None,
    })
}

/// Split container `raw` into its header and its body, whose length the header opens with.
pub(crate) fn split(raw: &[u8]) -> io::Result<(&[u8], &[u8])> {
    let length = raw
        .first_chunk::<4>()
        .and_then(|length| usize::try_from(i32::from_le_bytes(*length)).ok())
        .ok_or_else(|| invalid("a CRAM container header ends early"))?;
    let at = raw
        .len()
        .checked_sub(length)
        .ok_or_else(|| invalid("a CRAM container is shorter than its body"))?;
    Ok(raw.split_at(at))
}

/// The raw bytes of the slice at `landmark` in container `raw`.
pub(crate) fn slice<'a>(
    raw: &'a [u8],
    landmarks: &[usize],
    landmark: usize,
) -> io::Result<&'a [u8]> {
    let (_, body) = split(raw)?;
    let start = *landmarks
        .get(landmark)
        .ok_or_else(|| invalid("a CRAM slice has no landmark"))?;
    let end = landmarks.get(landmark + 1).copied().unwrap_or(body.len());
    body.get(start..end)
        .ok_or_else(|| invalid("a CRAM landmark is out of range"))
}

/// Container `raw` rebuilt so the slice at `landmark` embeds `bases` as its reference.
pub(crate) fn with_embedded_bases(
    raw: &[u8],
    landmarks: &[usize],
    landmark: usize,
    embedded: EmbeddedReference,
    bases: &[u8],
) -> io::Result<Vec<u8>> {
    let (header, body) = split(raw)?;
    let start = *landmarks
        .get(landmark)
        .ok_or_else(|| invalid("a CRAM slice has no landmark"))?;
    let end = landmarks.get(landmark + 1).copied().unwrap_or(body.len());
    let mut src = body
        .get(start..end)
        .ok_or_else(|| invalid("a CRAM landmark is out of range"))?;
    let (at, len) = loop {
        let before = src.len();
        let block = read_block(&mut src)?;
        if block.content_type == EXTERNAL_DATA && block.content_id == embedded.content_id {
            break (end - before, before - src.len());
        }
        if src.is_empty() {
            return Err(invalid("a CRAM slice lacks its embedded reference block"));
        }
    };

    let block = block(EXTERNAL_DATA, embedded.content_id, bases)?;
    let mut new_body = Vec::with_capacity(body.len() + block.len());
    new_body.extend_from_slice(&body[..at]);
    new_body.extend_from_slice(&block);
    new_body.extend_from_slice(&body[at + len..]);
    let grown = |&offset: &usize| {
        if offset > start {
            offset + block.len() - len
        } else {
            offset
        }
    };
    let landmarks: Vec<usize> = landmarks.iter().map(grown).collect();
    rebuilt(header, &landmarks, &new_body)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_itf8_round_trips() {
        for n in [
            0,
            1,
            127,
            128,
            16_383,
            16_384,
            2_097_151,
            2_097_152,
            268_435_455,
            268_435_456,
            i32::MAX,
            -1,
            -2,
        ] {
            let mut buf = Vec::new();
            write_itf8(&mut buf, n);
            let mut src = &buf[..];
            assert_eq!(read_itf8(&mut src).unwrap(), n);
            assert!(src.is_empty());
        }
    }

    #[test]
    fn test_skip_ltf8_skips_by_the_leading_ones() {
        for (bytes, len) in [(&[0x05][..], 1), (&[0x80, 0][..], 2), (&[0xff; 9][..], 9)] {
            let mut src = bytes;
            skip_ltf8(&mut src).unwrap();
            assert_eq!(bytes.len() - src.len(), len);
        }
    }

    /// The first data container of test CRAM `name`: its raw bytes and the container noodles reads.
    fn first_container(name: &str) -> (Vec<u8>, noodles::cram::io::reader::Container) {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data")
            .join(name);
        let file = std::fs::File::open(path).unwrap();
        let mut reader = noodles::cram::io::Reader::new(Recorder::new(file));
        reader.read_header().unwrap();
        reader.get_mut().clear();
        let mut container = noodles::cram::io::reader::Container::default();
        reader.read_container(&mut container).unwrap();
        (reader.get_mut().take(), container)
    }

    /// The core and external blocks of every slice of `container`.
    fn slice_blocks(container: &noodles::cram::io::reader::Container) -> Vec<Vec<(i32, Vec<u8>)>> {
        let mut slices = Vec::new();
        for slice in container.slices() {
            let (core, external) = slice.unwrap().decode_blocks().unwrap();
            let external = external.into_iter().map(|(id, data)| (id, data.to_vec()));
            slices.push([(0, core.to_vec())].into_iter().chain(external).collect());
        }
        slices
    }

    #[test]
    fn test_a_compression_header_rewrites_to_its_own_bytes() {
        for name in [
            "aligned.htslib-3.1.cram",
            "contigs.no-ref.cram",
            "empty.htslib-3.0.cram",
        ] {
            let (raw, _) = first_container(name);
            let (_, body) = split(&raw).unwrap();
            let (header, len) = CompressionHeader::read(body).unwrap().unwrap();
            assert_eq!(header.to_block().unwrap(), body[..len], "{name}");
        }
    }

    #[test]
    fn test_external_ids_follow_every_encoding_of_the_compression_header() {
        let (raw, _) = first_container("aligned.htslib-3.1.cram");
        let mut ids = external_ids(&raw).unwrap();
        ids.sort();
        let mc = i32::from_be_bytes([0, b'M', b'C', b'Z']);
        assert_eq!(ids, [11, 12, 13, 14, 17, 18, 22, 23, 28, 31, 37, 42, mc]);
    }

    #[test]
    fn test_declaring_adds_only_the_missing_data_series_and_keeps_every_slice() {
        let (raw, container) = first_container("empty.htslib-3.1.cram");
        let landmarks = container.header().landmarks();
        assert!(declaring(&raw, landmarks, &[*b"QS"]).unwrap().is_none());
        let rebuilt = declaring(&raw, landmarks, &[*b"BA", *b"QS"])
            .unwrap()
            .unwrap();
        let (_, body) = split(&rebuilt).unwrap();
        let (header, _) = CompressionHeader::read(body).unwrap().unwrap();
        let keys: Vec<[u8; 2]> = header.data_series.iter().map(|(key, _)| *key).collect();
        assert_eq!(keys.iter().filter(|key| *key == b"BA").count(), 1);
        assert_eq!(keys.iter().filter(|key| *key == b"QS").count(), 1);
        assert!(external_ids(&rebuilt).unwrap().contains(&43));
        let mut reread = noodles::cram::io::reader::Container::default();
        noodles::cram::io::Reader::new(&rebuilt[..])
            .read_container(&mut reread)
            .unwrap();
        assert_eq!(slice_blocks(&reread), slice_blocks(&container));
    }
}
