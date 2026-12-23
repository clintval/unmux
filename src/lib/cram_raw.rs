//! The raw bytes of CRAM 3 containers, for header fields noodles keeps private or writes amiss.

use std::borrow::Cow;
use std::io::{self, Read, Write};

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

/// The length of the file definition that opens a CRAM file, ahead of its containers.
const FILE_DEFINITION_LEN: usize = 26;

/// The tag dictionary key of a string RG tag.
const READ_GROUP_TAG: [u8; 3] = *b"RGZ";

/// The content id of the external block that holds the values of string RG tags.
const READ_GROUP_BLOCK: i32 = i32::from_be_bytes([0, b'R', b'G', b'Z']);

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
    preservation_map: Cow<'a, [u8]>,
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
        let preservation_map = Cow::Borrowed(sized(&mut data)?);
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
        write_sized(&mut data, &self.preservation_map)?;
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

/// A writer that passes the CRAM noodles writes through without RG tags, in content id order.
pub(crate) struct Rewriter<W> {
    inner: W,
    pending: Vec<u8>,
    written: usize,
}

impl<W> Rewriter<W> {
    pub(crate) fn new(inner: W) -> Self {
        Self {
            inner,
            pending: Vec::new(),
            written: 0,
        }
    }

    /// The inner writer, once every container written to this one has passed through.
    pub(crate) fn into_inner(self) -> io::Result<W> {
        match self.pending.is_empty() {
            true => Ok(self.inner),
            false => Err(invalid("a CRAM container was left unfinished")),
        }
    }

    /// The length of the file definition or container that opens the pending bytes, once whole.
    fn whole(&self) -> Option<usize> {
        let len = match self.written {
            0 => FILE_DEFINITION_LEN,
            _ => {
                let (header, body, _) = container_header(&self.pending).ok()?;
                header + body
            }
        };
        (self.pending.len() >= len).then_some(len)
    }
}

impl<W: Write> Write for Rewriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.pending.extend_from_slice(buf);
        while let Some(len) = self.whole() {
            let unit = &self.pending[..len];
            // The file definition and the container of the SAM header pass through as they are.
            match self.written {
                0 | 1 => self.inner.write_all(unit)?,
                _ => self.inner.write_all(&canonical(unit)?)?,
            }
            self.pending.drain(..len);
            self.written += 1;
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// The header length, body length and landmarks of the container header that opens `src`.
fn container_header(src: &[u8]) -> io::Result<(usize, usize, Vec<usize>)> {
    let body = src
        .first_chunk::<4>()
        .and_then(|length| usize::try_from(i32::from_le_bytes(*length)).ok())
        .ok_or_else(|| invalid("a CRAM container header ends early"))?;
    let mut fields = &src[4..];
    for _ in 0..4 {
        read_itf8(&mut fields)?;
    }
    skip_ltf8(&mut fields)?;
    skip_ltf8(&mut fields)?;
    read_itf8(&mut fields)?;
    let landmarks = (0..read_itf8(&mut fields)?)
        .map(|_| {
            usize::try_from(read_itf8(&mut fields)?).map_err(|_| invalid("a negative landmark"))
        })
        .collect::<io::Result<Vec<usize>>>()?;
    bytes(&mut fields, 4)?;
    Ok((src.len() - fields.len(), body, landmarks))
}

/// Data container `raw` without RG tags, which its RG data series repeats, in content id order.
fn canonical(raw: &[u8]) -> io::Result<Cow<'_, [u8]>> {
    let (header, body) = split(raw)?;
    let (_, _, landmarks) = container_header(header)?;
    if landmarks.is_empty() {
        return Ok(Cow::Borrowed(raw));
    }
    let mut compression_header = CompressionHeader::read(body)?
        .map(|(header, _)| header)
        .ok_or_else(|| invalid("a CRAM compression header is compressed"))?;
    if compression_header
        .tags
        .iter()
        .any(|&(key, _)| key == READ_GROUP_BLOCK)
    {
        compression_header
            .tags
            .retain(|&(key, _)| key != READ_GROUP_BLOCK);
        let map = without_tag(&compression_header.preservation_map, READ_GROUP_TAG)?;
        compression_header.preservation_map = Cow::Owned(map);
    }
    // noodles orders the tag encodings, like the blocks of a slice, by a randomly seeded hash.
    compression_header.tags.sort_by_key(|&(key, _)| key);
    let mut new_body = compression_header.to_block()?;
    let mut new_landmarks = Vec::with_capacity(landmarks.len());
    for (i, &start) in landmarks.iter().enumerate() {
        let end = landmarks.get(i + 1).copied().unwrap_or(body.len());
        let slice = body
            .get(start..end)
            .ok_or_else(|| invalid("a CRAM landmark is out of range"))?;
        new_landmarks.push(new_body.len());
        new_body.extend(canonical_slice(slice)?);
    }
    rebuilt(header, &new_landmarks, &new_body).map(Cow::Owned)
}

/// Preservation map `map` with tag `key` dropped from every line of its tag dictionary.
fn without_tag(mut map: &[u8], key: [u8; 3]) -> io::Result<Vec<u8>> {
    let entries = read_itf8(&mut map)?;
    let mut out = Vec::with_capacity(map.len());
    write_itf8(&mut out, entries);
    for _ in 0..entries {
        let name = bytes(&mut map, 2)?;
        out.extend_from_slice(name);
        match name {
            b"RN" | b"AP" | b"RR" => out.push(byte(&mut map)?),
            b"SM" => out.extend_from_slice(bytes(&mut map, 5)?),
            b"TD" => {
                let mut dictionary = Vec::new();
                for line in sized(&mut map)?.split_inclusive(|&b| b == 0) {
                    let malformed = || invalid("a CRAM tag line is malformed");
                    let tags = line.strip_suffix(&[0]).ok_or_else(malformed)?;
                    let (tags, []) = tags.as_chunks::<3>() else {
                        return Err(malformed());
                    };
                    dictionary.extend(tags.iter().filter(|&&tag| tag != key).flatten());
                    dictionary.push(0);
                }
                write_sized(&mut out, &dictionary)?;
            }
            _ => return Err(invalid("a CRAM preservation map holds an unknown key")),
        }
    }
    Ok(out)
}

/// Slice `raw` without a block of RG tag values, its core block first and the rest by content id.
fn canonical_slice(raw: &[u8]) -> io::Result<Vec<u8>> {
    let mut src = raw;
    let header = read_block(&mut src)?;
    if header.method != RAW {
        return Err(invalid("a CRAM slice header is compressed"));
    }
    let mut fields = header.data;
    for _ in 0..4 {
        read_itf8(&mut fields)?;
    }
    skip_ltf8(&mut fields)?;
    let kept = &header.data[..header.data.len() - fields.len()];
    read_itf8(&mut fields)?;
    for _ in 0..read_itf8(&mut fields)? {
        read_itf8(&mut fields)?;
    }
    let mut blocks = Vec::new();
    while !src.is_empty() {
        let start = src;
        let block = read_block(&mut src)?;
        let external = block.content_type == EXTERNAL_DATA;
        if !external || block.content_id != READ_GROUP_BLOCK {
            let bytes = &start[..start.len() - src.len()];
            blocks.push((external, block.content_id, bytes));
        }
    }
    blocks.sort_by_key(|&(external, id, _)| (external, id));
    let mut data = kept.to_vec();
    write_itf8(&mut data, count(blocks.len())?);
    write_itf8(&mut data, count(blocks.len())?);
    for &(_, id, _) in &blocks {
        write_itf8(&mut data, id);
    }
    data.extend_from_slice(fields);
    let mut out = block(header.content_type, header.content_id, &data)?;
    for (_, _, bytes) in blocks {
        out.extend_from_slice(bytes);
    }
    Ok(out)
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

    /// A CRAM that noodles writes of `n` unmapped records with string `tags`, RG of read group rg1.
    fn noodles_cram(n: usize, tags: &[[u8; 2]]) -> Vec<u8> {
        use noodles::sam::alignment::io::Write as _;
        use noodles::sam::alignment::record::data::field::Tag;
        use noodles::sam::alignment::record::Flags;
        use noodles::sam::alignment::record_buf::{QualityScores, Sequence};
        use noodles::sam::alignment::RecordBuf;
        use noodles::sam::header::record::value::Map;

        let header = noodles::sam::Header::builder()
            .add_read_group("rg1", Map::default())
            .build();
        let mut writer = noodles::cram::io::Writer::new(Vec::new());
        writer.write_header(&header).unwrap();
        for i in 0..n {
            let data = tags.iter().map(|&[a, b]| match Tag::new(a, b) {
                Tag::READ_GROUP => (Tag::READ_GROUP, "rg1".into()),
                tag => (tag, format!("x{i}").into()),
            });
            let record = RecordBuf::builder()
                .set_name(format!("r{i}"))
                .set_flags(Flags::UNMAPPED)
                .set_sequence(Sequence::from(b"ACGT".to_vec()))
                .set_quality_scores(QualityScores::from(vec![30; 4]))
                .set_data(data.collect())
                .build();
            writer.write_alignment_record(&header, &record).unwrap();
        }
        writer.try_finish(&header).unwrap();
        writer.into_inner()
    }

    /// The bytes a [`Rewriter`] writes for `cram`, taken in writes of `chunk` bytes.
    fn rewritten(cram: &[u8], chunk: usize) -> Vec<u8> {
        let mut rewriter = Rewriter::new(Vec::new());
        for part in cram.chunks(chunk) {
            rewriter.write_all(part).unwrap();
        }
        rewriter.into_inner().unwrap()
    }

    /// The records of `cram` as noodles reads them whole, and how many fields it decodes for each.
    fn records(cram: &[u8]) -> (Vec<noodles::sam::alignment::RecordBuf>, Vec<usize>) {
        use noodles::sam::alignment::Record as _;
        let mut reader = noodles::cram::io::Reader::new(cram);
        let header = reader.read_header().unwrap();
        let mut fields = Vec::new();
        let mut container = noodles::cram::io::reader::Container::default();
        while reader.read_container(&mut container).unwrap() != 0 {
            let compression_header = container.compression_header().unwrap();
            for slice in container.slices() {
                let slice = slice.unwrap();
                let (core, external) = slice.decode_blocks().unwrap();
                let repository = noodles::fasta::Repository::default();
                let records = slice
                    .records(&repository, &header, &compression_header, &core, &external)
                    .unwrap();
                fields.extend(records.iter().map(|record| record.data().iter().count()));
            }
        }
        let mut reader = noodles::cram::io::Reader::new(cram);
        let header = reader.read_header().unwrap();
        let whole = reader.records(&header).map(Result::unwrap).collect();
        (whole, fields)
    }

    /// The containers of `cram` after its file definition, the SAM header container first.
    fn containers(cram: &[u8]) -> Vec<&[u8]> {
        let mut src = &cram[FILE_DEFINITION_LEN..];
        let mut containers = Vec::new();
        while !src.is_empty() {
            let (header, body, _) = container_header(src).unwrap();
            let (container, rest) = src.split_at(header + body);
            containers.push(container);
            src = rest;
        }
        containers
    }

    #[test]
    fn test_the_rewriter_drops_read_group_tags_and_keeps_every_other_field() {
        let cram = noodles_cram(10_250, &[*b"XY", *b"RG"]);
        let (whole, fields) = records(&cram);
        assert!(fields.iter().all(|&n| n == 2));
        for chunk in [1, 7, cram.len()] {
            let (rewritten, fields) = records(&rewritten(&cram, chunk));
            assert_eq!(rewritten, whole, "{chunk}");
            assert!(fields.iter().all(|&n| n == 2), "{chunk}");
        }
    }

    #[test]
    fn test_the_rewriter_keeps_a_cram_without_read_group_tags_and_its_own_output() {
        let cram = noodles_cram(3, &[*b"XY"]);
        let once = rewritten(&cram, 5);
        assert_eq!(records(&once), records(&cram));
        assert_eq!(rewritten(&once, 5), once);
    }

    #[test]
    fn test_the_rewriter_orders_tag_encodings_and_slice_blocks_by_content_id() {
        let once = rewritten(&noodles_cram(3, &[*b"XC", *b"XA", *b"RG", *b"XB"]), 5);
        let (_, body) = split(containers(&once)[1]).unwrap();
        let (compression_header, len) = CompressionHeader::read(body).unwrap().unwrap();
        let keys: Vec<i32> = compression_header
            .tags
            .iter()
            .map(|&(key, _)| key)
            .collect();
        let tag = |name: &[u8; 2]| i32::from_be_bytes([0, name[0], name[1], b'Z']);
        assert_eq!(keys, [tag(b"XA"), tag(b"XB"), tag(b"XC")]);
        let mut src = &body[len..];
        read_block(&mut src).unwrap();
        let mut ids = Vec::new();
        while !src.is_empty() {
            ids.push(read_block(&mut src).unwrap().content_id);
        }
        assert_eq!(ids[0], 0);
        assert!(ids.is_sorted(), "{ids:?}");
    }

    #[test]
    fn test_the_rewriter_refuses_to_finish_inside_a_container() {
        let cram = noodles_cram(3, &[*b"XY", *b"RG"]);
        let mut rewriter = Rewriter::new(Vec::new());
        rewriter.write_all(&cram[..cram.len() - 1]).unwrap();
        assert!(rewriter.into_inner().is_err());
    }
}
