//! imzML (imaging mass spectrometry, imzml.org): an mzML whose arrays are in a second file, `NAME.ibd`, beside `NAME.imzML`. The XML names each array with
//! IMS:1000102 (offset), IMS:1000103 (number of values) and IMS:1000104 (bytes); a continuous file gives every pixel the same m/z array, a processed one
//! gives each its own, and both are read by the offsets. The XML goes to the mzML reader of `mzml_numpress`; this layer puts the arrays of the ONE spectrum it
//! asks for back inline. The two files carry the same UUID (IMS:1000080 and the first 16 bytes of the `.ibd`), so the `.ibd` of another image is refused.
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};
use mzlab_core::scantable::{Row, SIZE};

use super::external::{cv_value, drop_term, each_array, with_data, ZLIB};
use super::mzml_numpress::open_data;
use super::np_rewrite::Externals;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "imzml",
    contratto: CONTRATTO,
    estensioni: &[".imzml", ".ibd"],
    riconosci: recognize,
    open,
};

const OFFSET: &str = "IMS:1000102";
const COUNT: &str = "IMS:1000103";
const BYTES: &str = "IMS:1000104";
/// "external data", "true" on every array of the `.ibd`.
const EXTERNAL: &str = "IMS:1000101";
/// The UUID, with its own accession or with the `MS:` one that RAW2IMZML gives it.
const UUID: [&str; 2] = ["IMS:1000080", "MS:1000080"];

/// The type of an array: its accession, the bytes of a value in the `.ibd` and the term the mzML reader knows it by. The first integers of the imaging
/// vocabulary were replaced by those of the PSI-MS one; the short ones have no term there and are widened to 32 bits.
const TYPES: [(&str, u64, &str); 8] = [
    ("MS:1000521", 4, "MS:1000521"),
    ("MS:1000523", 8, "MS:1000523"),
    ("MS:1000519", 4, "MS:1000519"),
    ("MS:1000522", 8, "MS:1000522"),
    ("IMS:1000141", 4, "MS:1000519"),
    ("IMS:1000142", 8, "MS:1000522"),
    ("IMS:1100000", 1, "MS:1000519"),
    ("IMS:1100001", 2, "MS:1000519"),
];

/// Either half of the pair is taken: a lone one is refused by `open` with a message that names the other.
fn recognize(fs: &mut FileSet) -> Fiducia {
    match (fs.find(".imzml"), fs.find(".ibd")) {
        (Some(i), _) => {
            let head = fs.testa(i, 4096);
            if crate::refusal::open_kind(&head) == Some("mzML") {
                Fiducia::Si
            } else {
                Fiducia::No
            }
        }
        (None, Some(_)) if fs.members.len() == 1 => Fiducia::Si,
        _ => Fiducia::No,
    }
}

fn bad(why: &str) -> Error {
    Error::new("err.file.xml").with("detail", why)
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let short = |n: &str| n.rsplit(['/', '\\']).next().unwrap_or(n).to_string();
    let (Some(x), Some(b)) = (fs.find(".imzml"), fs.find(".ibd")) else {
        let name = fs.members.first().map(|m| short(&m.name));
        return Err(Error::new("err.file.imzmlPair").with("name", name.unwrap_or_default()));
    };
    let name = short(&fs.members[x].name);
    let head = fs.testa(x, 1 << 16);
    let start = fs.testa(b, 16);
    let head = String::from_utf8_lossy(&head);
    let uuid = UUID.iter().find_map(|a| cv_value(&head, a));
    let uuid = uuid.unwrap_or_default();
    if !same_uuid(&uuid, &start) {
        return Err(Error::new("err.file.imzmlOther")
            .with("name", name)
            .with("other", short(&fs.members[b].name)));
    }
    let mut take = |i: usize| {
        let m = &mut fs.members[i];
        let data: Box<dyn ReadAt> = std::mem::replace(&mut m.data, Box::new(Vec::<u8>::new()));
        (data, m.dim)
    };
    let (xml, dim) = take(x);
    let (data, size) = take(b);
    let ibd = Ibd {
        pixel: pixel_size(&head),
        data,
        size,
        most: limits.byte,
        starts: Vec::new(),
    };
    open_data(
        name,
        xml,
        dim,
        limits,
        Some((Box::new(ibd), "imzml", false)),
    )
}

/// Whether the UUID of the XML is the one at the start of the `.ibd`, in the order it is written or in that of a Windows GUID. A file that gives no
/// UUID, or an `.ibd` too short to have one (it is cut), is not refused here.
fn same_uuid(text: &str, start: &[u8]) -> bool {
    let digits: Vec<u32> = text.chars().filter_map(|c| c.to_digit(16)).collect();
    if digits.len() != 32 || start.len() < 16 || digits.iter().all(|d| *d == 0) {
        return true;
    }
    let mut u: Vec<u8> = digits
        .chunks_exact(2)
        .map(|d| (d[0] * 16 + d[1]) as u8)
        .collect();
    if u == start[..16] {
        return true;
    }
    u[..4].reverse();
    u[4..6].reverse();
    u[6..8].reverse();
    u == start[..16]
}

/// The value of the term `acc` of `head`: a length in micrometres, the unit of a file that names none.
fn length(head: &str, acc: &str) -> Option<f64> {
    let at = head.find(&format!("accession=\"{acc}\""))?;
    let tag = &head[head[..at].rfind('<')?..];
    let tag = &tag[..=tag.find('>')?];
    let v: f64 = cv_value(tag, acc)?.trim().parse().ok()?;
    let unit = match tag {
        t if t.contains("\"UO:0000016\"") => 1000.0, // mm
        t if t.contains("\"UO:0000018\"") => 0.001,  // nm
        _ => 1.0,
    };
    Some(v * unit).filter(|v| v.is_finite() && *v > 0.0)
}

/// Width and height of a pixel (µm): IMS:1000046 and IMS:1000047. A file with the first alone has square pixels, and some of those give their area: the
/// size of the whole image (IMS:1000044) over its columns (IMS:1000042) tells which.
fn pixel_size(head: &str) -> Option<[f64; 2]> {
    let x = length(head, "IMS:1000046")?;
    if head.contains("\"IMS:1000047\"") {
        return Some([x, length(head, "IMS:1000047")?]);
    }
    let whole = length(head, "IMS:1000044").zip(length(head, "IMS:1000042"));
    let area = whole.is_some_and(|(all, n)| (all / n - x.sqrt()).abs() < (all / n - x).abs());
    Some([if area { x.sqrt() } else { x }; 2])
}

/// The binary half of the pair.
struct Ibd {
    /// The size of a pixel (`pixel_size`).
    pixel: Option<[f64; 2]>,
    data: Box<dyn ReadAt>,
    size: u64,
    /// The most bytes of one array (`Limits::byte`).
    most: u64,
    /// Where each array starts, in order, when the XML says of some that they are longer than the room they have (`overlap`); empty for a file that is right.
    starts: Vec<u64>,
}

/// The number a term of `block` gives (some writers put a decimal point or a space in it).
fn number(block: &str, acc: &str) -> Option<u64> {
    let v = cv_value(block, acc)?;
    let v = v.trim();
    v.split_once('.').map_or(v, |(i, _)| i).parse().ok()
}

impl Externals for Ibd {
    fn run_params(&self) -> Vec<(String, String)> {
        let one = |(n, v): (&str, f64)| (n.to_string(), v.to_string());
        let sizes = self.pixel.into_iter().flatten();
        SIZE.into_iter().zip(sizes).map(one).collect()
    }

    fn fill(&mut self, xml: Vec<u8>) -> Result<Vec<u8>> {
        let mut points = None;
        let own: Vec<Place> = match self.starts.is_empty() {
            true => Vec::new(),
            false => arrays(&String::from_utf8_lossy(&xml)).collect(),
        };
        let most = self.room(&own).unwrap_or(u64::MAX);
        let said = own.iter().map(|a| a.count).max().unwrap_or(0);
        let out = each_array(xml, OFFSET, |block| {
            let (text, n) = self.array(block, most)?;
            points.get_or_insert(n);
            Ok(text)
        })?;
        Ok(match points {
            Some(n) if n < said => with_length(corrected(out, n, said), n),
            Some(n) => with_length(out, n),
            None => out,
        })
    }

    /// One pass over the XML: a spectrum stays when each of its arrays ends inside the `.ibd`.
    fn leave_out(&mut self, xml: &mut dyn ReadAt, rows: &mut Vec<Row>) -> Result<bool> {
        let before = rows.len();
        let Some(end) = rows.iter().map(|r| r.end).max() else {
            return Ok(false);
        };
        let (mut buf, mut from) = (Vec::new(), 0u64);
        let mut ends = Vec::with_capacity(before);
        let mut places = Vec::with_capacity(2 * before);
        for r in rows.iter() {
            if r.start < from || r.end > from + buf.len() as u64 {
                from = r.start;
                let n = (r.end - r.start).max(WINDOW).min(end.saturating_sub(from));
                buf.resize(n as usize, 0);
                xml.read_at(from, &mut buf)?;
            }
            let at = |x: u64| (x - from) as usize;
            let text = String::from_utf8_lossy(&buf[at(r.start)..at(r.end)]);
            let own = places.len();
            places.extend(arrays(&text));
            ends.push(own..places.len());
        }
        self.starts = overlap(&places);
        self.size = self.written(&places, &ends)?;
        let mut k = ends.into_iter();
        rows.retain(|_| {
            let own = &places[k.next().unwrap_or_default()];
            own.iter().all(|a| a.end() <= self.size) || self.room(own).is_some()
        });
        Ok(rows.len() < before)
    }
}

/// Where the zeros at the end of `data` start.
fn last_byte(data: &mut dyn ReadAt, mut to: u64) -> Result<u64> {
    let mut b = vec![0u8; 1 << 16];
    while to > 0 {
        let n = to.min(b.len() as u64);
        let part = &mut b[..n as usize];
        data.read_at(to - n, part)?;
        if let Some(i) = part.iter().rposition(|v| *v != 0) {
            return Ok(to - n + i as u64 + 1);
        }
        to -= n;
    }
    Ok(0)
}

/// How much XML `leave_out` reads at once.
const WINDOW: u64 = 4 << 20;

/// What the XML says of an array of the `.ibd`; 0 for a number it does not give.
struct Place {
    offset: u64,
    count: u64,
    bytes: u64,
}

impl Place {
    /// Where it ends. Its type may be in a param group: without the length in bytes a value is at least one byte.
    fn end(&self) -> u64 {
        let bytes = match self.bytes {
            0 => self.count,
            b => b.min(self.count.saturating_mul(8)),
        };
        self.offset.saturating_add(bytes)
    }
}

/// The arrays of the `.ibd` that the spectrum `text` names.
fn arrays(text: &str) -> impl Iterator<Item = Place> + '_ {
    let own = text
        .split("</binaryDataArray>")
        .filter(|a| a.contains(OFFSET));
    own.map(|a| {
        let n = |acc| number(a, acc).unwrap_or(0);
        Place {
            offset: n(OFFSET),
            count: n(COUNT),
            bytes: n(BYTES),
        }
    })
}

/// The starts of the arrays `places` (start and end), in order, when one runs into the next: IMsol gives the MS/MS images of some instruments the length of
/// another scan, so the start of the next array is where one ends.
fn overlap(places: &[Place]) -> Vec<u64> {
    let mut starts: Vec<u64> = places.iter().map(|p| p.offset).collect();
    mzlab_core::sortc::slice_ord(&mut starts);
    starts.dedup();
    let over = places.iter().any(|p| p.end() > next(&starts, p.offset));
    if over {
        starts
    } else {
        Vec::new()
    }
}

/// The first of `starts` after `offset`.
fn next(starts: &[u64], offset: u64) -> u64 {
    let i = starts.partition_point(|s| *s <= offset);
    starts.get(i).copied().unwrap_or(u64::MAX)
}

/// The spectrum `xml` with a parameter that says how many values were read (`n`) of those the file declares (`said`): it goes into the mzML written.
fn corrected(xml: Vec<u8>, n: u64, said: u64) -> Vec<u8> {
    let at = String::from_utf8_lossy(&xml).find("<scanList");
    let Some(at) = at.filter(|a| xml[*a..].starts_with(b"<scanList")) else {
        return xml;
    };
    let note = format!(
        "<userParam name=\"array length corrected\" value=\"{n} values, the file says {said}\"/>"
    );
    [&xml[..at], note.as_bytes(), &xml[at..]].concat()
}

impl Ibd {
    /// Where the `.ibd` ends: before the zeros at its end when all the arrays of a spectrum lie in them. One of the arrays is its m/z, which are never all zero,
    /// so the copy did not arrive whole. Zeros over intensities alone say nothing: a pixel can be empty.
    fn written(&mut self, places: &[Place], spectra: &[std::ops::Range<usize>]) -> Result<u64> {
        let from = last_byte(&mut *self.data, self.size)?;
        let blank =
            |own: &[Place]| own.len() > 1 && own.iter().all(|a| a.count > 1 && a.offset >= from);
        let blank = spectra.iter().any(|r| blank(&places[r.clone()]));
        Ok(if blank { from } else { self.size })
    }

    /// The values the arrays `own` of a spectrum have room for in a file whose lengths are wrong, when all have room for as many: that is their true length.
    fn room(&self, own: &[Place]) -> Option<u64> {
        if self.starts.is_empty() {
            return None;
        }
        let mut each = own
            .iter()
            .filter(|a| a.count > 0 && a.bytes > 0 && a.bytes % a.count == 0)
            .map(|a| {
                let end = next(&self.starts, a.offset).min(self.size);
                end.saturating_sub(a.offset) / (a.bytes / a.count)
            });
        let first = each.next()?;
        each.all(|n| n == first).then_some(first)
    }

    /// One `<binaryDataArray>` of the XML with its data read from the `.ibd` (at most `most` values), and how many values it has.
    fn array(&mut self, block: &str, most: u64) -> Result<(String, u64)> {
        let offset = number(block, OFFSET).ok_or_else(|| bad("external offset"))?;
        let count = number(block, COUNT).ok_or_else(|| bad("external array length"))?;
        let has = |acc: &str| block.contains(&format!("accession=\"{acc}\""));
        let &(acc, size, known) = TYPES
            .iter()
            .find(|t| has(t.0))
            .ok_or_else(|| bad("external array without its number type"))?;
        let zlib = has(ZLIB);
        let count = if zlib { count } else { count.min(most) };
        let bytes = if zlib {
            number(block, BYTES).ok_or_else(|| bad("external encoded length"))?
        } else {
            count.saturating_mul(size)
        };
        if bytes > self.most {
            return Err(Error::fixed_limit("imzML array", self.most));
        }
        if offset.saturating_add(bytes) > self.size {
            return Err(bad("external array past the end of the .ibd"));
        }
        let mut data = vec![0u8; bytes as usize];
        self.data.read_at(offset, &mut data)?;
        if size < 4 {
            if zlib {
                return Err(bad("compressed 8-bit or 16-bit external array"));
            }
            data = widened(&data, size as usize);
        }
        let mut b = block.replace(
            &format!("accession=\"{acc}\""),
            &format!("accession=\"{known}\""),
        );
        for term in [EXTERNAL, OFFSET, COUNT, BYTES] {
            b = drop_term(&b, term);
        }
        Ok((with_data(b, &data), count))
    }
}

/// Little-endian signed integers of `size` bytes (1 or 2) as 32-bit ones.
fn widened(data: &[u8], size: usize) -> Vec<u8> {
    data.chunks_exact(size)
        .flat_map(|c| {
            let v = match *c {
                [a, b] => i32::from(i16::from_le_bytes([a, b])),
                _ => i32::from(c[0] as i8),
            };
            v.to_le_bytes()
        })
        .collect()
}

/// The element `xml` with `defaultArrayLength` set to `n`: most writers leave it 0.
fn with_length(mut xml: Vec<u8>, n: u64) -> Vec<u8> {
    const KEY: &[u8] = b"defaultArrayLength=\"";
    let end = xml.iter().position(|b| *b == b'>').unwrap_or(0);
    let at = xml[..end]
        .windows(KEY.len())
        .position(|w| w == KEY)
        .map(|i| i + KEY.len());
    if let Some(a) = at
        && let Some(len) = xml[a..end].iter().position(|b| *b == b'"')
    {
        xml.splice(a..a + len, n.to_string().into_bytes());
    }
    xml
}
