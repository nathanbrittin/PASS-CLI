use crate::error::{Error, Result};
use crate::reader::BinaryReader;
use crate::types::GenericType;
use std::io::{Cursor, Read, Seek};
use std::sync::Arc;

/// A field descriptor within a GenericDataHeader.
#[derive(Debug, Clone)]
pub struct GenericDataDescriptor {
    pub field_type: GenericType,
    pub length: u32,
    pub label: String,
}

/// Self-describing header for GenericRecord streams.
#[derive(Debug, Clone)]
pub struct GenericDataHeader {
    pub fields: Vec<GenericDataDescriptor>,
}

/// A typed value from a generic record.
#[derive(Debug, Clone)]
pub enum GenericValue {
    Gap,
    Int8(i8),
    Bool(bool),
    UInt8(u8),
    Int16(i16),
    UInt16(u16),
    Int32(i32),
    UInt32(u32),
    Float32(f32),
    Float64(f64),
    String(String),
}

/// A single record decoded using a GenericDataHeader.
#[derive(Debug, Clone, Default)]
pub struct GenericRecord {
    pub values: Vec<(Arc<str>, GenericValue)>,
    /// Where the first field of each label is in `values`, shared by every record of a stream: a scan asks for a dozen labels of a trailer of a
    /// few hundred fields, and a scan of the labels for each was most of the cost of opening a file. `None`: `get` scans `values`.
    pub index: Option<Arc<Etichette>>,
}

/// Label -> position of its first field (FNV-1a over the bytes: no new dependency, and the labels are short).
#[derive(Debug, Default)]
pub struct Etichette {
    map: std::collections::HashMap<Arc<str>, usize, std::hash::BuildHasherDefault<Fnv>>,
    /// The number of labels: a record of another length is looked up by a scan.
    n: usize,
}

/// FNV-1a, 64 bits.
#[derive(Default)]
pub struct Fnv(u64);

impl std::hash::Hasher for Fnv {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        let mut h = if self.0 == 0 { 0xcbf2_9ce4_8422_2325 } else { self.0 };
        for &b in bytes {
            h ^= u64::from(b);
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
        self.0 = h;
    }
}

impl Etichette {
    /// The index of `labels`; the first of equal labels wins, as in a scan of the fields.
    pub fn new(labels: &[Arc<str>]) -> Arc<Self> {
        let mut map = std::collections::HashMap::with_capacity_and_hasher(labels.len(), Default::default());
        for (i, l) in labels.iter().enumerate() {
            map.entry(Arc::clone(l)).or_insert(i);
        }
        Arc::new(Etichette { map, n: labels.len() })
    }
}

impl GenericDataHeader {
    /// Try to read a GenericDataHeader. Returns `None` if the data at the
    /// current position does not look like a valid header (e.g. unreasonable
    /// field count or invalid type codes). The reader position is restored
    /// on failure.
    pub(crate) fn try_read<R: Read + Seek>(r: &mut BinaryReader<R>) -> Result<Option<Self>> {
        Self::try_read_up_to(r, 500)
    }

    /// [`Self::try_read`] with another limit on the fields: the tune data of a Tribrid have thousands.
    pub(crate) fn try_read_up_to<R: Read + Seek>(r: &mut BinaryReader<R>, max_fields: u32) -> Result<Option<Self>> {
        let saved_pos = r.position();
        let n = r.read_u32()?;
        // A genuine schema has at least a couple of fields and fewer than ~500.
        // The error-log "gap" region that precedes the schema in v64+ can
        // otherwise mislead us by looking like a 0- or 1-field header.
        if !(2..=max_fields).contains(&n) {
            r.seek_to(saved_pos)?;
            return Ok(None);
        }
        let mut fields = Vec::with_capacity(n as usize);
        for _ in 0..n {
            let type_code = r.read_u32()?;
            match GenericType::from_u32(type_code) {
                Some(field_type) => {
                    let length = r.read_u32()?;
                    // Character count of the label. Real Thermo labels are
                    // short and printable; require it to look sane or the
                    // whole header is bogus.
                    let label_start = r.position();
                    let char_count = r.read_u32()?;
                    if char_count > 200 {
                        r.seek_to(saved_pos)?;
                        return Ok(None);
                    }
                    r.seek_to(label_start)?;
                    let label = match r.read_pascal_string() {
                        Ok(s) => s,
                        Err(crate::error::Error::InvalidUtf16(_)) => {
                            r.seek_to(saved_pos)?;
                            return Ok(None);
                        }
                        Err(e) => return Err(e),
                    };
                    if !label_is_plausible(&label) {
                        r.seek_to(saved_pos)?;
                        return Ok(None);
                    }
                    fields.push(GenericDataDescriptor {
                        field_type,
                        length,
                        label,
                    });
                }
                None => {
                    r.seek_to(saved_pos)?;
                    return Ok(None);
                }
            }
        }
        let hdr = Self { fields };
        if !hdr.looks_meaningful() {
            r.seek_to(saved_pos)?;
            return Ok(None);
        }
        Ok(Some(hdr))
    }

    /// A schema is "meaningful" if it contains at least a few fields with
    /// real labels and has a non-trivial fixed record size. Used to reject
    /// false positives picked up by the forward scan.
    fn looks_meaningful(&self) -> bool {
        let named = self.fields.iter().filter(|f| !f.label.is_empty()).count();
        named >= 2 && self.fixed_record_size() > 0
    }

    /// Sum of fixed byte sizes contributed by each descriptor. For variable
    /// types (String/WideString) the descriptor's `length` field is used as
    /// the storage allocation - which is the fixed on-disk size per record.
    pub(crate) fn fixed_record_size(&self) -> usize {
        self.fields.iter().map(Self::field_size).sum()
    }

    /// Bytes one field takes in a record.
    pub(crate) fn field_size(f: &GenericDataDescriptor) -> usize {
        match f.field_type {
            GenericType::Gap => 0,
            GenericType::Int8
            | GenericType::Bool
            | GenericType::BoolYesNo
            | GenericType::BoolOnOff
            | GenericType::UInt8 => 1,
            GenericType::Int16 | GenericType::UInt16 => 2,
            GenericType::Int32 | GenericType::UInt32 | GenericType::Float32 => 4,
            GenericType::Float64 => 8,
            GenericType::AsciiString => f.length as usize,
            GenericType::WideString => f.length as usize * 2,
        }
    }

    /// The schema of a trailer with one short field per scan (a GC TSQ writes only `Scan Has Saturated Peaks:`), looked for in the next `window`
    /// bytes. A count of 1 is common in the bytes before a schema, so the field must have a printable label and `count` records of its size must
    /// fill the `tail` bytes of the trailer, but for the 4 bytes that may follow. The reader is left after the schema, or where it was.
    pub(crate) fn find_one_field<R: Read + Seek>(
        r: &mut BinaryReader<R>,
        window: u64,
        tail: u64,
        count: u32,
    ) -> Result<Option<Self>> {
        let start = r.position();
        let buf = r.read_bytes(window.min(64 * 1024) as usize)?;
        r.seek_to(start)?;
        for offset in (0..buf.len().saturating_sub(16)).step_by(2) {
            if crate::bytes::read_u32_le(&buf, offset)? != 1 {
                continue;
            }
            let code = crate::bytes::read_u32_le(&buf, offset + 4)?;
            let length = crate::bytes::read_u32_le(&buf, offset + 8)?;
            let mut at = BinaryReader::new(Cursor::new(&buf[offset + 12..]));
            let (Some(field_type), Ok(label)) = (GenericType::from_u32(code), at.read_pascal_string()) else {
                continue;
            };
            let printable = label.chars().all(|c| c.is_ascii_graphic() || c == ' ');
            let field = GenericDataDescriptor {
                field_type,
                length,
                label,
            };
            let size = Self::field_size(&field) as u64;
            let records = u64::from(count) * size;
            let fills = (1..4).contains(&size) && (records..=records + 4).contains(&tail);
            if fills && printable && (4..=200).contains(&field.label.len()) {
                r.seek_to(start + offset as u64 + 12 + at.position())?;
                return Ok(Some(Self { fields: vec![field] }));
            }
        }
        Ok(None)
    }

    /// Scan forward from the current position for a plausible GenericDataHeader
    /// in a bounded window. The v64+ error-log region contains padding bytes
    /// before the scan-parameters schema whose size isn't easily computed, so
    /// we locate the schema by scanning for a valid signature. The reader is left at the start of the schema found.
    pub(crate) fn find_forward<R: Read + Seek>(
        r: &mut BinaryReader<R>,
        max_scan: u64,
        expected_record_size: Option<usize>,
    ) -> Result<Option<Self>> {
        let start = r.position();
        let cap = max_scan.min(4 * 1024 * 1024) as usize;
        r.seek_to(start)?;
        let buf = r.read_bytes(cap)?;
        // Two passes: first require the schema's fixed record size to match
        // the tail; second accept any meaningful schema.
        //
        // Parse candidates entirely from the in-memory buffer using a Cursor so
        // that we never seek the underlying file reader for each false positive.
        // This avoids O(n) file seeks when the error-log gap is large (>1 MB).
        for pass in 0..2 {
            let mut offset = 0usize;
            while offset + 4 <= buf.len() {
                let n = crate::bytes::read_u32_le(&buf, offset)?;
                if (2..=500).contains(&n) {
                    let mut cursor = BinaryReader::new(Cursor::new(&buf[offset..]));
                    // A candidate that runs past the end of the window is not
                    // a header: skip it rather than fail the whole search.
                    let candidate = match Self::try_read(&mut cursor) {
                        Err(Error::UnexpectedEof { .. } | Error::AllocationTooLarge { .. }) => None,
                        other => other?,
                    };
                    if let Some(hdr) = candidate {
                        let size_ok = match (pass, expected_record_size) {
                            (0, Some(want)) => hdr.fixed_record_size() == want,
                            _ => true,
                        };
                        if size_ok {
                            r.seek_to(start + offset as u64)?;
                            return Ok(Some(hdr));
                        }
                    }
                }
                offset += 2;
            }
            if expected_record_size.is_none() {
                break;
            }
        }
        r.seek_to(start)?;
        Ok(None)
    }
}

/// Heuristic: a GDH field label must either be empty or have reasonable
/// length. Labels are sometimes short single-character sentinels so we
/// don't require printability.
fn label_is_plausible(s: &str) -> bool {
    s.len() <= 200
}

impl GenericRecord {
    pub(crate) fn read<R: Read + Seek>(r: &mut BinaryReader<R>, header: &GenericDataHeader) -> Result<Self> {
        // the bytes of the record first and then the values from them: `read_value` exists for one kind of reader only (it is not repeated for each source)
        let bytes = r.read_bytes(header.fixed_record_size())?;
        let labels: Vec<Arc<str>> = header.fields.iter().map(|d| d.label.as_str().into()).collect();
        Self::from_bytes(&bytes, header, &labels, None)
    }

    /// The record in `bytes`; `labels` are the labels of `header` and `index` their positions, shared by every record of a stream instead of copied into each.
    fn from_bytes(
        bytes: &[u8],
        header: &GenericDataHeader,
        labels: &[Arc<str>],
        index: Option<&Arc<Etichette>>,
    ) -> Result<Self> {
        let mut r = BinaryReader::new(Cursor::new(bytes));
        let mut at = 0usize;
        let mut values = Vec::with_capacity(header.fields.len());
        for (desc, label) in header.fields.iter().zip(labels) {
            // a number is taken from the slice; a string, or a field past the end, goes through the reader (its errors and its decoding)
            let v = match number_at(bytes, at, desc.field_type) {
                Some((v, n)) => {
                    at += n;
                    v
                }
                None => {
                    r.seek_to(at as u64)?;
                    let v = read_value(&mut r, desc)?;
                    at = r.position() as usize;
                    v
                }
            };
            values.push((Arc::clone(label), v));
        }
        Ok(Self {
            values,
            index: index.cloned(),
        })
    }

    /// Look up a field by label and return a reference to its value.
    pub fn get(&self, label: &str) -> Option<&GenericValue> {
        if let Some(ix) = self.index.as_ref().filter(|ix| ix.n == self.values.len()) {
            // the index was made from these labels: a label it lacks is in no field
            return ix
                .map
                .get(label)
                .and_then(|&i| self.values.get(i))
                .filter(|(l, _)| &**l == label)
                .map(|(_, v)| v);
        }
        self.values.iter().find(|(l, _)| &**l == label).map(|(_, v)| v)
    }

    /// Get a float64 field by label.
    pub fn get_f64(&self, label: &str) -> Option<f64> {
        match self.get(label)? {
            GenericValue::Float64(v) => Some(*v),
            GenericValue::Float32(v) => Some(*v as f64),
            _ => None,
        }
    }

    /// Get a float32 field by label.
    pub fn get_f32(&self, label: &str) -> Option<f32> {
        match self.get(label)? {
            GenericValue::Float32(v) => Some(*v),
            GenericValue::Float64(v) => Some(*v as f32),
            _ => None,
        }
    }

    /// Get an i32 field by label.
    pub fn get_i32(&self, label: &str) -> Option<i32> {
        match self.get(label)? {
            GenericValue::Int32(v) => Some(*v),
            GenericValue::Int16(v) => Some(*v as i32),
            GenericValue::Int8(v) => Some(*v as i32),
            _ => None,
        }
    }

    /// Get an integer field of any width by label: a count the file stores unsigned (`FT Resolution:` is a `UInt32`) is read as `get_i32` reads a signed one.
    pub fn get_int(&self, label: &str) -> Option<i32> {
        match self.get(label)? {
            GenericValue::UInt8(v) => Some(i32::from(*v)),
            GenericValue::UInt16(v) => Some(i32::from(*v)),
            GenericValue::UInt32(v) => i32::try_from(*v).ok(),
            _ => self.get_i32(label),
        }
    }

    /// Get a string field by label.
    pub fn get_string(&self, label: &str) -> Option<&str> {
        match self.get(label)? {
            GenericValue::String(v) => Some(v.as_str()),
            _ => None,
        }
    }
}

/// One value of the field `desc`, read at the current position.
/// A numeric field at `at` of `bytes` and its width, as `read_value` reads it; `None` for a string or a field that does not fit.
fn number_at(bytes: &[u8], at: usize, t: GenericType) -> Option<(GenericValue, usize)> {
    let w = match t {
        GenericType::Gap => return Some((GenericValue::Gap, 0)),
        GenericType::Int8
        | GenericType::UInt8
        | GenericType::Bool
        | GenericType::BoolYesNo
        | GenericType::BoolOnOff => 1,
        GenericType::Int16 | GenericType::UInt16 => 2,
        GenericType::Int32 | GenericType::UInt32 | GenericType::Float32 => 4,
        GenericType::Float64 => 8,
        GenericType::AsciiString | GenericType::WideString => return None,
    };
    let b = bytes.get(at..at.checked_add(w)?)?;
    let mut x = [0u8; 8];
    x[..w].copy_from_slice(b);
    let v = match t {
        GenericType::Int8 => GenericValue::Int8(x[0] as i8),
        GenericType::UInt8 => GenericValue::UInt8(x[0]),
        GenericType::Int16 => GenericValue::Int16(i16::from_le_bytes([x[0], x[1]])),
        GenericType::UInt16 => GenericValue::UInt16(u16::from_le_bytes([x[0], x[1]])),
        GenericType::Int32 => GenericValue::Int32(i32::from_le_bytes([x[0], x[1], x[2], x[3]])),
        GenericType::UInt32 => GenericValue::UInt32(u32::from_le_bytes([x[0], x[1], x[2], x[3]])),
        GenericType::Float32 => GenericValue::Float32(f32::from_le_bytes([x[0], x[1], x[2], x[3]])),
        GenericType::Float64 => GenericValue::Float64(f64::from_le_bytes(x)),
        _ => GenericValue::Bool(x[0] != 0),
    };
    Some((v, w))
}

fn read_value<R: Read + Seek>(r: &mut BinaryReader<R>, desc: &GenericDataDescriptor) -> Result<GenericValue> {
    Ok(match desc.field_type {
        GenericType::Gap => GenericValue::Gap,
        GenericType::Int8 => GenericValue::Int8(r.read_i8()?),
        GenericType::Bool | GenericType::BoolYesNo | GenericType::BoolOnOff => GenericValue::Bool(r.read_u8()? != 0),
        GenericType::UInt8 => GenericValue::UInt8(r.read_u8()?),
        GenericType::Int16 => GenericValue::Int16(r.read_i16()?),
        GenericType::UInt16 => GenericValue::UInt16(r.read_u16()?),
        GenericType::Int32 => GenericValue::Int32(r.read_i32()?),
        GenericType::UInt32 => GenericValue::UInt32(r.read_u32()?),
        GenericType::Float32 => GenericValue::Float32(r.read_f32()?),
        GenericType::Float64 => GenericValue::Float64(r.read_f64()?),
        GenericType::AsciiString => {
            let s = if desc.length > 0 {
                let bytes = r.read_bytes(desc.length as usize)?;
                let end = bytes.iter().position(|&b| b == 0).unwrap_or(bytes.len());
                String::from_utf8_lossy(&bytes[..end]).into_owned()
            } else {
                String::new()
            };
            GenericValue::String(s)
        }
        GenericType::WideString => {
            let s = if desc.length > 0 {
                r.read_utf16_fixed(desc.length as usize * 2)?
            } else {
                String::new()
            };
            GenericValue::String(s)
        }
    })
}

/// The records of a stream left in the file: the header, the address and the number of the records (all of the fixed size of the header). A record or a column is
/// read when asked, from the source that opened the file, so neither the names of the fields nor the values are kept once per scan.
#[derive(Debug)]
pub struct GenericRecordStream {
    header: GenericDataHeader,
    /// The labels of the fields of `header`, shared by the records `get` gives.
    labels: Vec<Arc<str>>,
    /// Their positions, shared by the same records.
    index: Arc<Etichette>,
    /// Byte offset of each field inside a record.
    offsets: Vec<usize>,
    record_size: usize,
    n: usize,
    addr: u64,
    /// The last group of `GROUP` records read by `get` (index of its first record, bytes): a scan asks for its record between two reads of its peaks, far from it in the file,
    /// so reading a group makes the neighbours (the next scans) cost no read.
    group: std::sync::Mutex<(usize, Vec<u8>)>,
    /// All the records, when they are not one block of the file ([`GenericRecordStream::in_memory`]).
    memory: Option<Arc<[u8]>>,
}

impl Clone for GenericRecordStream {
    fn clone(&self) -> Self {
        Self {
            header: self.header.clone(),
            labels: self.labels.clone(),
            index: Arc::clone(&self.index),
            offsets: self.offsets.clone(),
            record_size: self.record_size,
            n: self.n,
            addr: self.addr,
            group: Default::default(),
            memory: self.memory.clone(),
        }
    }
}

/// Records read at a time by [`GenericRecordStream::get`].
const GROUP: usize = 64;

/// Records read at a time by [`GenericRecordStream::for_each`].
const CHUNK: usize = 256;

/// One record of a chunk read by [`GenericRecordStream::for_each`].
pub struct RecordView<'a> {
    stream: &'a GenericRecordStream,
    bytes: &'a [u8],
}

impl RecordView<'_> {
    /// Field `field` of the record, decoded.
    pub fn value(&self, field: usize) -> Option<GenericValue> {
        self.stream.decode(self.bytes, field)
    }
}

impl GenericRecordStream {
    /// A stream without records.
    pub fn empty() -> Self {
        Self {
            header: GenericDataHeader { fields: Vec::new() },
            labels: Vec::new(),
            index: Arc::default(),
            offsets: Vec::new(),
            record_size: 0,
            n: 0,
            addr: 0,
            group: Default::default(),
            memory: None,
        }
    }

    /// `n` records of `header` that start at `addr`; the file must hold them all.
    pub(crate) fn new<R: Read + Seek>(
        r: &mut BinaryReader<R>,
        header: &GenericDataHeader,
        addr: u64,
        n: usize,
    ) -> Result<Self> {
        r.seek_to(addr)?;
        r.check_count(n as u64, header.fixed_record_size().max(1) as u64)?;
        Ok(Self::laid_out(header, addr, n))
    }

    /// The records of `header` in `bytes`: none of them is read from the file.
    pub(crate) fn in_memory(header: &GenericDataHeader, bytes: Vec<u8>) -> Self {
        let n = bytes.len() / header.fixed_record_size().max(1);
        let mut stream = Self::laid_out(header, 0, n);
        stream.memory = Some(bytes.into());
        stream
    }

    fn laid_out(header: &GenericDataHeader, addr: u64, n: usize) -> Self {
        let mut offsets = Vec::with_capacity(header.fields.len());
        let mut at = 0;
        for f in &header.fields {
            offsets.push(at);
            at += GenericDataHeader::field_size(f);
        }
        let labels: Vec<Arc<str>> = header.fields.iter().map(|d| d.label.as_str().into()).collect();
        Self {
            header: header.clone(),
            index: Etichette::new(&labels),
            labels,
            offsets,
            record_size: header.fixed_record_size(),
            n,
            addr,
            group: Default::default(),
            memory: None,
        }
    }

    pub fn header(&self) -> &GenericDataHeader {
        &self.header
    }

    pub fn len(&self) -> usize {
        self.n
    }

    /// Maximum bytes of grouped records held by a reader. On a group change
    /// the next buffer is filled before the previous buffer is released.
    pub fn cache_bytes(&self) -> usize {
        self.record_size.saturating_mul(self.n.min(2 * GROUP))
    }

    pub fn is_empty(&self) -> bool {
        self.n == 0
    }

    fn decode(&self, rec: &[u8], field: usize) -> Option<GenericValue> {
        let desc = self.header.fields.get(field)?;
        let at = *self.offsets.get(field)?;
        // a number straight from the slice, as `from_bytes` takes it; a string (or a field past the end) through the reader
        if let Some((v, _)) = number_at(rec, at, desc.field_type) {
            return Some(v);
        }
        let mut r = BinaryReader::new(Cursor::new(rec.get(at..)?));
        read_value(&mut r, desc).ok()
    }

    /// Record `i`, read from `source` and decoded; `None` when out of range or not readable.
    pub fn get<R: Read + Seek>(&self, source: &mut R, i: usize) -> Option<GenericRecord> {
        self.with_record(source, i, |rec| {
            GenericRecord::from_bytes(rec, &self.header, &self.labels, Some(&self.index)).ok()
        })?
    }

    /// Record `i` with only the fields at `fields` (positions in the header, ascending): the same values `get` gives for their labels, for a caller that
    /// reads a known few of a trailer of a few hundred fields (decoding them all was most of the cost of opening a file).
    pub fn get_fields<R: Read + Seek>(&self, source: &mut R, i: usize, fields: &[usize]) -> Option<GenericRecord> {
        self.with_record(source, i, |rec| GenericRecord {
            values: fields
                .iter()
                .filter_map(|&f| Some((Arc::clone(self.labels.get(f)?), self.decode(rec, f)?)))
                .collect(),
            index: None,
        })
    }

    /// The number of fields a whole record has (`get`).
    pub fn width(&self) -> usize {
        self.header.fields.len().min(self.labels.len())
    }

    /// The positions of the fields whose label `keep` takes, in order.
    pub fn positions(&self, keep: impl Fn(&str) -> bool) -> Vec<usize> {
        (0..self.labels.len()).filter(|&f| keep(&self.labels[f])).collect()
    }

    /// `f` over the bytes of record `i`, read with its group (`GROUP`).
    fn with_record<R: Read + Seek, T>(&self, source: &mut R, i: usize, f: impl FnOnce(&[u8]) -> T) -> Option<T> {
        if i >= self.n {
            return None;
        }
        if let Some(all) = &self.memory {
            return all.chunks_exact(self.record_size).nth(i).map(f);
        }
        let first = i / GROUP * GROUP;
        let mut g = self.group.lock().ok()?;
        if g.1.is_empty() || g.0 != first {
            let k = GROUP.min(self.n - first);
            let mut buf = vec![0u8; k * self.record_size];
            source
                .seek(std::io::SeekFrom::Start(self.addr + (first * self.record_size) as u64))
                .ok()?;
            source.read_exact(&mut buf).ok()?;
            *g = (first, buf);
        }
        let at = (i - first) * self.record_size;
        Some(f(&g.1[at..at + self.record_size]))
    }

    /// Calls `f(i, record)` for every record in order, reading the file `CHUNK` records at a time. Stops (and says `false`) when the file cannot be read.
    pub fn for_each<R: Read + Seek>(&self, source: &mut R, f: &mut dyn FnMut(usize, &RecordView<'_>)) -> bool {
        if let Some(all) = &self.memory {
            for (i, bytes) in all.chunks_exact(self.record_size).enumerate() {
                let stream = self;
                f(i, &RecordView { stream, bytes });
            }
            return true;
        }
        let mut buf = vec![0u8; CHUNK * self.record_size];
        let mut i = 0;
        while i < self.n {
            let k = CHUNK.min(self.n - i);
            let bytes = &mut buf[..k * self.record_size];
            let at = self.addr + (i * self.record_size) as u64;
            if source.seek(std::io::SeekFrom::Start(at)).is_err() || source.read_exact(bytes).is_err() {
                return false;
            }
            for j in 0..k {
                let rec = &bytes[j * self.record_size..(j + 1) * self.record_size];
                f(
                    i + j,
                    &RecordView {
                        stream: self,
                        bytes: rec,
                    },
                );
            }
            i += k;
        }
        true
    }
}

impl GenericValue {
    /// Get as f64, converting numeric types.
    pub fn as_f64(&self) -> Option<f64> {
        match self {
            Self::Float64(v) => Some(*v),
            Self::Float32(v) => Some(*v as f64),
            Self::Int32(v) => Some(*v as f64),
            Self::UInt32(v) => Some(*v as f64),
            Self::Int16(v) => Some(*v as f64),
            Self::UInt16(v) => Some(*v as f64),
            Self::Int8(v) => Some(*v as f64),
            Self::UInt8(v) => Some(*v as f64),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_util::pascal_string;
    use std::io::Cursor;

    /// One field descriptor: type_code(u32) + length(u32) + label (pascal string).
    fn field_bytes(type_code: u32, length: u32, label: &str) -> Vec<u8> {
        let mut out = type_code.to_le_bytes().to_vec();
        out.extend_from_slice(&length.to_le_bytes());
        out.extend_from_slice(&pascal_string(label));
        out
    }

    /// A full GDH blob: field count(u32) + that many field descriptors.
    fn gdh_bytes(fields: &[(u32, u32, &str)]) -> Vec<u8> {
        let mut out = (fields.len() as u32).to_le_bytes().to_vec();
        for &(t, l, label) in fields {
            out.extend_from_slice(&field_bytes(t, l, label));
        }
        out
    }

    fn try_read(bytes: Vec<u8>) -> Result<Option<GenericDataHeader>> {
        let mut r = BinaryReader::new(Cursor::new(bytes));
        GenericDataHeader::try_read(&mut r)
    }

    #[test]
    fn cache_includes_the_group_being_loaded() {
        let mut stream = GenericRecordStream::empty();
        assert_eq!(stream.cache_bytes(), 0);
        stream.record_size = 8 << 20;
        stream.n = 64;
        assert_eq!(stream.cache_bytes(), 512 << 20);
        stream.n = 65;
        assert_eq!(stream.cache_bytes(), 520 << 20);
        stream.n = 256;
        assert_eq!(stream.cache_bytes(), 1024 << 20);
    }

    #[test]
    fn valid_two_field_header_parses() {
        let bytes = gdh_bytes(&[
            (GenericType::Float64 as u32, 0, "RT:"),
            (GenericType::Int32 as u32, 0, "Scan:"),
        ]);
        let hdr = try_read(bytes).unwrap().expect("should parse");
        assert_eq!(hdr.fields.len(), 2);
        assert_eq!(hdr.fields[0].label, "RT:");
        assert_eq!(hdr.fields[1].label, "Scan:");
        assert_eq!(hdr.fixed_record_size(), 8 + 4);
    }

    #[test]
    fn field_count_zero_is_rejected() {
        let bytes = gdh_bytes(&[]);
        assert!(try_read(bytes).unwrap().is_none());
    }

    #[test]
    fn field_count_one_is_rejected() {
        let bytes = gdh_bytes(&[(GenericType::Int32 as u32, 0, "Only:")]);
        assert!(try_read(bytes).unwrap().is_none());
    }

    #[test]
    fn field_count_above_500_is_rejected() {
        let mut bytes = 501u32.to_le_bytes().to_vec();
        bytes.extend_from_slice(&field_bytes(GenericType::Int32 as u32, 0, "A:"));
        assert!(try_read(bytes).unwrap().is_none());
    }

    #[test]
    fn invalid_type_code_is_rejected() {
        let bytes = gdh_bytes(&[(0xDEAD_BEEF, 0, "A:"), (GenericType::Int32 as u32, 0, "B:")]);
        assert!(try_read(bytes).unwrap().is_none());
    }

    #[test]
    fn label_char_count_above_200_is_rejected() {
        let mut out = 2u32.to_le_bytes().to_vec();
        out.extend_from_slice(&(GenericType::Int32 as u32).to_le_bytes());
        out.extend_from_slice(&0u32.to_le_bytes()); // length
        out.extend_from_slice(&300u32.to_le_bytes()); // implausible char count
        out.extend_from_slice(&[0u8; 20]); // some filler bytes (not enough for 300 chars)
        assert!(try_read(out).unwrap().is_none());
    }

    #[test]
    fn all_empty_labels_are_not_meaningful() {
        // named() requires at least 2 non-empty labels; both empty here.
        let bytes = gdh_bytes(&[(GenericType::Int32 as u32, 0, ""), (GenericType::Int32 as u32, 0, "")]);
        assert!(try_read(bytes).unwrap().is_none());
    }

    #[test]
    fn position_restored_on_rejection() {
        let mut bytes = vec![0xAAu8; 8]; // leading junk before the candidate
        let candidate_start = bytes.len();
        bytes.extend_from_slice(&gdh_bytes(&[])); // n=0, rejected
        let mut r = BinaryReader::new(Cursor::new(bytes));
        r.seek_to(candidate_start as u64).unwrap();
        let saved = r.position();
        assert!(GenericDataHeader::try_read(&mut r).unwrap().is_none());
        assert_eq!(r.position(), saved);
    }

    #[test]
    fn truncated_header_is_eof_not_panic() {
        let mut bytes = gdh_bytes(&[
            (GenericType::Float64 as u32, 0, "RT:"),
            (GenericType::Int32 as u32, 0, "Scan:"),
        ]);
        bytes.truncate(bytes.len() - 2);
        // Either a clean error or a `None` (truncated pascal string content
        // fails UTF-16 decoding / hits EOF) is acceptable; a panic is not.
        let _ = try_read(bytes);
    }

    #[test]
    fn fixed_record_size_sums_all_field_kinds() {
        let bytes = gdh_bytes(&[
            (GenericType::Int8 as u32, 0, "a:"),
            (GenericType::Int32 as u32, 0, "b:"),
            (GenericType::Float64 as u32, 0, "c:"),
            (GenericType::AsciiString as u32, 10, "d:"),
            (GenericType::WideString as u32, 5, "e:"),
        ]);
        let hdr = try_read(bytes).unwrap().unwrap();
        // 1 (Int8) + 4 (Int32) + 8 (Float64) + 10 (Ascii len) + 5*2 (Wide len*2)
        assert_eq!(hdr.fixed_record_size(), 1 + 4 + 8 + 10 + 10);
    }

    #[test]
    fn find_forward_locates_header_after_garbage_prefix() {
        let mut bytes = vec![0x11u8; 64]; // garbage that doesn't look like a valid GDH
        bytes.extend_from_slice(&gdh_bytes(&[
            (GenericType::Float64 as u32, 0, "RT:"),
            (GenericType::Int32 as u32, 0, "Scan:"),
        ]));
        let max_scan = bytes.len() as u64;
        let mut r = BinaryReader::new(Cursor::new(bytes));
        let hdr = GenericDataHeader::find_forward(&mut r, max_scan, None)
            .unwrap()
            .expect("should find the embedded header");
        assert_eq!(hdr.fields.len(), 2);
    }

    #[test]
    fn find_forward_skips_candidate_truncated_at_window_end() {
        // The real header does not match the expected record size, so the
        // first pass scans on to the end of the window...
        let mut bytes = gdh_bytes(&[
            (GenericType::Float64 as u32, 0, "RT:"),
            (GenericType::Int32 as u32, 0, "Scan:"),
        ]);
        // ...where a plausible field count is cut off mid-descriptor.
        bytes.extend_from_slice(&64u32.to_le_bytes());
        bytes.extend_from_slice(&(GenericType::Int32 as u32).to_le_bytes());
        bytes.extend_from_slice(&[0u8; 5]);
        let max_scan = bytes.len() as u64;
        let mut r = BinaryReader::new(Cursor::new(bytes));
        let hdr = GenericDataHeader::find_forward(&mut r, max_scan, Some(999))
            .unwrap()
            .expect("the second pass should still find the real header");
        assert_eq!(hdr.fields.len(), 2);
    }

    #[test]
    fn a_trailer_of_one_flag_per_scan_is_found_only_when_its_records_fill_the_tail() {
        // a lone 1 that is no schema, then the flag, then the schema of the tune data
        let mut bytes = vec![1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0];
        bytes.extend(gdh_bytes(&[(GenericType::Bool as u32, 0, "Scan Flag:")]));
        let end = bytes.len() as u64;
        bytes.extend(gdh_bytes(&[
            (GenericType::Float64 as u32, 0, "Lens:"),
            (GenericType::Int32 as u32, 0, "Gain:"),
        ]));
        let window = bytes.len() as u64;
        let mut r = BinaryReader::new(Cursor::new(bytes));
        for tail in [12, 16] {
            r.seek_to(0).unwrap();
            let hdr = GenericDataHeader::find_one_field(&mut r, window, tail, 12)
                .unwrap()
                .expect("the schema of the flag");
            assert_eq!(hdr.fields[0].label, "Scan Flag:");
            assert_eq!(r.position(), end, "left after the schema");
        }
        for tail in [0, 11, 17, 48] {
            r.seek_to(0).unwrap();
            let none = GenericDataHeader::find_one_field(&mut r, window, tail, 12).unwrap();
            assert!(none.is_none(), "{tail}");
            assert_eq!(r.position(), 0, "left where it was");
        }
    }

    #[test]
    fn find_forward_returns_none_when_absent() {
        let bytes = vec![0x11u8; 128];
        let max_scan = bytes.len() as u64;
        let mut r = BinaryReader::new(Cursor::new(bytes));
        assert!(GenericDataHeader::find_forward(&mut r, max_scan, None)
            .unwrap()
            .is_none());
    }

    #[test]
    fn generic_record_reads_typed_fields() {
        let hdr = GenericDataHeader {
            fields: vec![
                GenericDataDescriptor {
                    field_type: GenericType::Int32,
                    length: 0,
                    label: "Scan:".to_string(),
                },
                GenericDataDescriptor {
                    field_type: GenericType::Float64,
                    length: 0,
                    label: "RT:".to_string(),
                },
                GenericDataDescriptor {
                    field_type: GenericType::AsciiString,
                    length: 8,
                    label: "Note:".to_string(),
                },
            ],
        };
        let mut bytes = 42i32.to_le_bytes().to_vec();
        bytes.extend_from_slice(&1.5f64.to_le_bytes());
        let mut note = b"hi".to_vec();
        note.resize(8, 0); // null-padded fixed-width ASCII field
        bytes.extend_from_slice(&note);

        let mut r = BinaryReader::new(Cursor::new(bytes));
        let record = GenericRecord::read(&mut r, &hdr).unwrap();
        assert_eq!(record.get_i32("Scan:"), Some(42));
        assert_eq!(record.get_f64("RT:"), Some(1.5));
        assert_eq!(record.get_string("Note:"), Some("hi"));
    }

    #[test]
    fn generic_record_truncated_is_eof() {
        let hdr = GenericDataHeader {
            fields: vec![GenericDataDescriptor {
                field_type: GenericType::Float64,
                length: 0,
                label: "RT:".to_string(),
            }],
        };
        let bytes = vec![0u8; 4]; // Float64 needs 8 bytes
        let mut r = BinaryReader::new(Cursor::new(bytes));
        assert!(GenericRecord::read(&mut r, &hdr).is_err());
    }

    #[test]
    fn generic_value_as_f64_converts_numeric_variants() {
        assert_eq!(GenericValue::Float64(2.5).as_f64(), Some(2.5));
        assert_eq!(GenericValue::Int32(7).as_f64(), Some(7.0));
        assert_eq!(GenericValue::UInt8(3).as_f64(), Some(3.0));
        assert_eq!(GenericValue::Gap.as_f64(), None);
        assert_eq!(GenericValue::String("x".into()).as_f64(), None);
    }
}
