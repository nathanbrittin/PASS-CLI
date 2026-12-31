//! A Thermo Xcalibur sequence file (`.sld`) as the document `sequence/1`. The file is the same binary family as a `.raw`: a 1356-byte header, then the table: a count,
//! 96 bytes of column description (not decoded), the names of five header fields, sixteen table strings, the count again and one record per row. The record is the
//! `SeqRow` every `.raw` embeds (`crates/vendor/opentfraw/src/seq_row.rs`). Layout, open points and keys: `docs/agenti/sequence.md`; schema `docs/schemi/sequence-1.json`; command `mzlab-cli file sequence`.
//! A part that is not decoded is a `meta.notDecoded` warning with its place, and its bytes' count and SHA-1 in `fields`; an unknown value is absent, never guessed.

use crate::error::{Error, Result};
use crate::json::Value;
use crate::jsonb::{int, num, text, write, Obj};
use crate::method::sha1_hex_bytes;

const HEADER: usize = 1356;
const MAGIC: u16 = 0xa101;
/// The versions whose row layout this reader knows: 63, 64 (public files) and 66 (Xcalibur 4.x) are checked on files, the rest of the range follows the same rule.
const VERIFIED: [u32; 3] = [63, 64, 66];
const FIRST: u32 = 57;
const LAST: u32 = 66;
const NAMES: usize = 5;
const SLOTS: usize = 16;
/// The shortest row: 64 bytes of injection block, 2 + 14 + 15 text lengths and one number.
const MIN_ROW: usize = 64 + 4 * 31 + 4;

/// One table row.
#[derive(Debug, Default, Clone, PartialEq)]
pub struct Row {
    /// The row number written in the row (it is not always unique in a file).
    pub number: u32,
    pub vial: String,
    pub injection_volume: f64,
    pub sample_weight: f64,
    pub sample_volume: f64,
    pub istd_amount: f64,
    pub dilution: f64,
    pub sample_id: String,
    pub comment: String,
    pub user_labels: Vec<String>,
    pub instrument_method: String,
    pub processing_method: String,
    pub raw_file: String,
    pub data_folder: String,
}

impl Row {
    /// The five numbers of the injection block, in the order of the document.
    fn numbers(&self) -> [f64; 5] {
        [
            self.injection_volume,
            self.sample_weight,
            self.sample_volume,
            self.istd_amount,
            self.dilution,
        ]
    }
}

/// An audit tag of the header.
#[derive(Debug, Default, Clone, PartialEq)]
pub struct Audit {
    /// Seconds since 1970-01-01 (0 = not set).
    pub time: f64,
    pub tag1: String,
    pub tag2: String,
}

#[derive(Debug, Default, Clone, PartialEq)]
pub struct Sequence {
    pub version: u32,
    pub audit_start: Audit,
    pub audit_end: Audit,
    pub tag: String,
    pub field_names: Vec<String>,
    /// The sixteen strings of the table header, empty ones included (which one is the plate type is not settled).
    pub table_strings: Vec<String>,
    /// The row count the file declares.
    pub declared: u32,
    pub rows: Vec<Row>,
    /// Parts not decoded: (place, bytes) where the bytes are kept as count and SHA-1.
    pub undecoded: Vec<(String, Vec<u8>)>,
    /// Rows or bytes the file ends before: (rows read, rows declared).
    pub cut: Option<(usize, u32)>,
}

struct Cur<'a> {
    b: &'a [u8],
    o: usize,
}

impl<'a> Cur<'a> {
    fn take(&mut self, n: usize) -> Option<&'a [u8]> {
        let s = self.b.get(self.o..self.o.checked_add(n)?)?;
        self.o += n;
        Some(s)
    }
    fn u32(&mut self) -> Option<u32> {
        self.take(4)?.try_into().ok().map(u32::from_le_bytes)
    }
    fn f64(&mut self) -> Option<f64> {
        self.take(8)?.try_into().ok().map(f64::from_le_bytes)
    }
    /// A UTF-16 text of `n` bytes, up to its first NUL.
    fn fixed(&mut self, n: usize) -> Option<String> {
        Some(utf16(self.take(n)?, true))
    }
    /// A text of `u32` characters (UTF-16); a length past the end of the file is a cut.
    fn pascal(&mut self) -> Option<(String, &'a [u8])> {
        let n = usize::try_from(self.u32()?).ok()?;
        let raw = self.take(n.checked_mul(2)?)?;
        Some((utf16(raw, false), raw))
    }
}

fn utf16(raw: &[u8], stop_at_nul: bool) -> String {
    let units: Vec<u16> = raw
        .chunks_exact(2)
        .map(|c| u16::from_le_bytes([c[0], c[1]]))
        .take_while(|&u| !stop_at_nul || u != 0)
        .collect();
    String::from_utf16_lossy(&units)
}

fn audit(c: &mut Cur) -> Option<Audit> {
    let ft = u64::from_le_bytes(c.take(8)?.try_into().ok()?);
    let (tag1, tag2) = (c.fixed(50)?, c.fixed(50)?);
    c.take(4)?;
    // a Windows FILETIME (100 ns since 1601); 0 is "not set"
    let time = if ft == 0 {
        0.0
    } else {
        ft as f64 / 1e7 - 11_644_473_600.0
    };
    Some(Audit { time, tag1, tag2 })
}

fn not_sld(name: &str) -> Error {
    Error::new("err.file.notSld").with("name", name)
}

/// The sequence in `bytes` (`name` is the file name, for the errors). A file that is not a sequence, a version this reader does not know, or one cut before its first row is an
/// error with its own key; a cut inside the rows keeps the rows read (`cut`).
pub fn read(bytes: &[u8], name: &str) -> Result<Sequence> {
    let mut c = Cur { b: bytes, o: 0 };
    let mut s = head(&mut c, name)?;
    preamble(&mut c, &mut s, name)?;
    let (mut heads, mut texts) = (Vec::new(), Vec::new());
    rows(&mut c, &mut s, &mut heads, &mut texts);
    if s.rows.is_empty() && s.declared > 0 {
        return Err(Error::new("err.file.sldCut").with("name", name));
    }
    let rest = bytes.get(c.o..).unwrap_or_default();
    unnamed(&mut s, heads, texts, rest);
    Ok(s)
}

/// The 1356-byte header: magic, signature, version, the two audit tags and the tag.
fn head(c: &mut Cur, name: &str) -> Result<Sequence> {
    let magic = c.take(2).map(|m| u16::from_le_bytes([m[0], m[1]]));
    let signature = c.fixed(18);
    if magic != Some(MAGIC) || signature.as_deref() != Some("Finnigan") {
        return Err(not_sld(name));
    }
    c.take(16);
    let version = c.u32().ok_or_else(|| not_sld(name))?;
    if !(FIRST..=LAST).contains(&version) {
        return Err(Error::new("err.file.sldVersion")
            .with("name", name)
            .with("version", version));
    }
    let cut = || Error::new("err.file.sldCut").with("name", name);
    let (audit_start, audit_end) = (audit(c).ok_or_else(cut)?, audit(c).ok_or_else(cut)?);
    c.take(4 + 60).ok_or_else(cut)?;
    let tag = c.fixed(1028).ok_or_else(cut)?;
    if c.o != HEADER {
        return Err(cut());
    }
    Ok(Sequence {
        version,
        audit_start,
        audit_end,
        tag,
        ..Sequence::default()
    })
}

/// The table before the rows: the count, the column description (not decoded), the five names, the sixteen strings and the count again.
fn preamble(c: &mut Cur, s: &mut Sequence, name: &str) -> Result<()> {
    let cut = || Error::new("err.file.sldCut").with("name", name);
    s.declared = c.u32().ok_or_else(cut)?;
    let described = c.take(96).ok_or_else(cut)?;
    s.undecoded.push((
        "Table preamble: column description".into(),
        described.to_vec(),
    ));
    for _ in 0..NAMES {
        s.field_names.push(c.pascal().ok_or_else(cut)?.0);
    }
    for _ in 0..SLOTS {
        s.table_strings.push(c.pascal().ok_or_else(cut)?.0);
    }
    // the count is written twice; two different counts mean the preamble is not what this reader knows
    if c.u32().ok_or_else(cut)? != s.declared {
        return Err(not_sld(name));
    }
    Ok(())
}

/// The rows the file holds (never more than its size allows), and the cut when fewer than declared.
fn rows(c: &mut Cur, s: &mut Sequence, heads: &mut Vec<u8>, texts: &mut Vec<u8>) {
    let declared = usize::try_from(s.declared).unwrap_or(usize::MAX);
    let room = c.b.len().saturating_sub(c.o) / MIN_ROW;
    for _ in 0..declared.min(room.max(1)) {
        match row(c, heads, texts) {
            Some(r) => s.rows.push(r),
            None => break,
        }
    }
    if s.rows.len() < declared {
        s.cut = Some((s.rows.len(), s.declared));
    }
    if s.rows
        .iter()
        .any(|r| !r.numbers().iter().all(|v| v.is_finite()))
    {
        s.undecoded.push((
            "Row numbers that are not finite: left out".into(),
            Vec::new(),
        ));
    }
}

/// What the file holds that no field names: the numbers and texts of the rows when they hold something, the bytes after the last row, a version read by the rule of 66.
fn unnamed(s: &mut Sequence, heads: Vec<u8>, texts: Vec<u8>, rest: &[u8]) {
    if heads.iter().any(|&b| b != 0) {
        s.undecoded.push((
            "Row head: numbers before the vial and after the methods".into(),
            heads,
        ));
    }
    if texts.iter().any(|&b| b != 0) {
        s.undecoded.push((
            "Row texts not named: eighteen per row, after the vial".into(),
            texts,
        ));
    }
    if s.cut.is_none() && !rest.is_empty() {
        s.undecoded
            .push(("Bytes after the last row".into(), rest.to_vec()));
    }
    if !VERIFIED.contains(&s.version) {
        let place = format!(
            "Row layout of version {} assumed from version 66",
            s.version
        );
        s.undecoded.push((place, Vec::new()));
    }
}

/// One row: the injection block, fourteen texts, then (version 57 and later) two texts and a number, and (version 60 and later) fifteen texts. `heads` and `texts` collect
/// the bytes of the numbers and texts that no field names; a cut row is `None`.
fn row(c: &mut Cur, heads: &mut Vec<u8>, texts: &mut Vec<u8>) -> Option<Row> {
    let (unk1, number, unk2) = (c.u32()?, c.u32()?, c.u32()?);
    let fixed_vial = c.fixed(12)?;
    let mut r = Row {
        number,
        ..Row::default()
    };
    (
        r.injection_volume,
        r.sample_weight,
        r.sample_volume,
        r.istd_amount,
        r.dilution,
    ) = (c.f64()?, c.f64()?, c.f64()?, c.f64()?, c.f64()?);
    let mut t = Vec::with_capacity(14);
    for _ in 0..14 {
        t.push(c.pascal()?);
    }
    let (unk_c, unk_d) = (c.pascal()?, c.pascal()?);
    let unk_long = c.u32()?;
    let mut tail = Vec::with_capacity(15);
    for _ in 0..15 {
        tail.push(c.pascal()?);
    }
    for n in [unk1, unk2, unk_long] {
        heads.extend_from_slice(&n.to_le_bytes());
    }
    // slots 0, 1 are unnamed texts; 2 id; 3 comment; 4..9 five user labels; 9 instrument method; 10 processing method; 11 raw file; 12 data folder; 13 vial
    for (_, raw) in t.iter().take(2).chain([&unk_c, &unk_d]).chain(tail.iter()) {
        texts.extend_from_slice(raw);
    }
    let get = |i: usize| t.get(i).map(|(s, _)| s.clone()).unwrap_or_default();
    r.sample_id = get(2);
    r.comment = get(3);
    r.user_labels = (4..9).map(get).collect();
    (
        r.instrument_method,
        r.processing_method,
        r.raw_file,
        r.data_folder,
    ) = (get(9), get(10), get(11), get(12));
    // the fixed vial of the injection block holds six characters: the text after the methods is the whole vial
    r.vial = if get(13).is_empty() {
        fixed_vial
    } else {
        get(13)
    };
    Some(r)
}

fn put_text(o: Obj, key: &str, s: &str) -> Obj {
    if s.is_empty() {
        o
    } else {
        o.put(key, text(s))
    }
}

fn audit_json(a: &Audit) -> Value {
    let o = if a.time != 0.0 {
        Obj::new().put("time", num(a.time))
    } else {
        Obj::new()
    };
    put_text(put_text(o, "tag1", &a.tag1), "tag2", &a.tag2).done()
}

fn row_json(i: usize, r: &Row) -> Value {
    let mut o = Obj::new()
        .put("row", int(i64::try_from(i + 1).unwrap_or(0)))
        .put("number", int(i64::from(r.number)));
    o = put_text(o, "vial", &r.vial);
    let keys = [
        "injection_volume",
        "sample_weight",
        "sample_volume",
        "istd_amount",
        "dilution",
    ];
    for (k, v) in keys.into_iter().zip(r.numbers()) {
        // a number that is not finite is unknown: absent, never null
        if v.is_finite() {
            o = o.put(k, num(v));
        }
    }
    for (k, v) in [
        ("sample_id", &r.sample_id),
        ("comment", &r.comment),
        ("instrument_method", &r.instrument_method),
        ("processing_method", &r.processing_method),
        ("raw_file", &r.raw_file),
        ("data_folder", &r.data_folder),
    ] {
        o = put_text(o, k, v);
    }
    if r.user_labels.iter().any(|l| !l.is_empty()) {
        o = o.put(
            "user_labels",
            Value::Arr(r.user_labels.iter().map(|l| text(l)).collect()),
        );
    }
    o.done()
}

/// The sixteen strings of the table header, the non-empty ones with their slot.
fn table_json(s: &Sequence) -> Value {
    let strings = s
        .table_strings
        .iter()
        .enumerate()
        .filter(|(_, t)| !t.is_empty())
        .map(|(i, t)| {
            Obj::new()
                .put("slot", int(i64::try_from(i).unwrap_or(0)))
                .put("text", text(t))
                .done()
        });
    Obj::new()
        .put(
            "field_names",
            Value::Arr(s.field_names.iter().map(|n| text(n)).collect()),
        )
        .put("strings", Value::Arr(strings.collect()))
        .done()
}

/// The warnings and the `fields` of what is not decoded or was cut.
fn notes_json(s: &Sequence) -> (Value, Value) {
    let (mut warnings, mut fields) = (Vec::new(), Vec::new());
    for (place, bytes) in &s.undecoded {
        warnings.push(
            Obj::new()
                .put("key", text("meta.notDecoded"))
                .put("place", text(place))
                .done(),
        );
        if !bytes.is_empty() {
            let field = |k: &str, v: String| {
                Obj::new()
                    .put("origin", text(place))
                    .put("key", text(k))
                    .put("value", text(&v))
                    .done()
            };
            fields.push(field("undecoded bytes", bytes.len().to_string()));
            fields.push(field("undecoded sha1", sha1_hex_bytes(bytes)));
        }
    }
    if let Some((got, declared)) = s.cut {
        let place = format!("Table rows: {got} of {declared} read");
        warnings.push(
            Obj::new()
                .put("key", text("meta.truncated"))
                .put("place", text(&place))
                .done(),
        );
    }
    (Value::Arr(warnings), Value::Arr(fields))
}

/// The document `sequence/1`.
pub fn to_json(s: &Sequence) -> String {
    let origin = Obj::new()
        .put("format", text("thermo-sld"))
        .put("version", int(i64::from(s.version)))
        .put("verified", Value::Bool(VERIFIED.contains(&s.version)));
    let header = put_text(
        Obj::new()
            .put("audit_start", audit_json(&s.audit_start))
            .put("audit_end", audit_json(&s.audit_end)),
        "tag",
        &s.tag,
    );
    let read = Obj::new()
        .put("rows_declared", int(i64::from(s.declared)))
        .put("rows_read", int(i64::try_from(s.rows.len()).unwrap_or(0)));
    let rows = s.rows.iter().enumerate().map(|(i, r)| row_json(i, r));
    let (warnings, fields) = notes_json(s);
    let doc = Obj::new()
        .put("schema", text("sequence/1"))
        .put("origin", origin.done())
        .put("header", header.done())
        .put("table", table_json(s))
        .put("read", read.done())
        .put("rows", Value::Arr(rows.collect()))
        .put("warnings", warnings)
        .put("fields", fields)
        .done();
    write(&doc)
}

#[path = "sequence_run.rs"]
mod run;
pub use run::run_order;

#[cfg(test)]
#[path = "sequence_tests.rs"]
mod tests;
