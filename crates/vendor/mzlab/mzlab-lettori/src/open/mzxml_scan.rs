//! One scan of an mzXML: the attributes of `<scan>`, of its `<precursorMz>` and `<peaks>`, the `<nameValue>` pairs, and the peaks themselves (base64, big-endian, 32 or 64 bit, zlib or not,
//! `m/z-int` pairs interleaved). Written from the ISB schema (mzXML 2.1 and 3.2); a number read from the file is checked against `Limiti` before it allocates.

use std::borrow::Cow;
use std::io::Read;

use base64::Engine;
use mzlab_core::error::{Error, Result};
use mzlab_core::readers::Limits;

/// The text of a tag without its brackets: `name a="1" b="2"` (a tag ends at the first `>` outside quotes).
pub(super) type Tag<'a> = &'a str;

/// The value of attribute `n` in the tag `t` ("" when it has none; entities are not decoded).
pub(super) fn attr<'a>(t: Tag<'a>, n: &str) -> &'a str {
    let mut v = "";
    each(t, &mut |k, x| {
        if k == n && v.is_empty() {
            v = x;
        }
    });
    v
}

/// Calls `f(name, value)` for every attribute of the tag `t`.
pub(super) fn each<'a>(t: Tag<'a>, f: &mut dyn FnMut(&'a str, &'a str)) {
    let mut r = t.trim_end_matches('/');
    r = r.split_once(char::is_whitespace).map_or("", |(_, x)| x);
    while let Some((k, rest)) = r.split_once('=') {
        let rest = rest.trim_start();
        let Some(q) = rest.chars().next().filter(|c| *c == '"' || *c == '\'') else {
            break;
        };
        let Some((v, remainder)) = rest[1..].split_once(q) else {
            break;
        };
        f(k.trim(), v);
        r = remainder;
    }
}

/// What a tag scan passes over whole, with its end.
const SECTIONS: [(&str, &str); 2] = [("<!--", "-->"), ("<![CDATA[", "]]>")];

/// Whether `t`, the text of a tag, is one: a name and `name="value"` pairs, closed before the next tag, with no control character or character lost in decoding.
fn sound(t: Tag) -> bool {
    if t.contains(char::REPLACEMENT_CHARACTER) {
        return false;
    }
    // where the text stands: a quote is the value it opened
    const NAME: u8 = 0;
    const GAP: u8 = 1;
    const KEY: u8 = 2;
    const KEY_END: u8 = 3;
    const EQUALS: u8 = 4;
    let mut at = NAME;
    for &c in t.trim_end_matches('/').as_bytes() {
        let space = c.is_ascii_whitespace();
        if c < b' ' && !space {
            return false;
        }
        at = match (at, c) {
            (b'"' | b'\'', _) => {
                if c == at {
                    GAP
                } else {
                    at
                }
            }
            (EQUALS, b'"' | b'\'') => c,
            (_, b'"' | b'\'') | (NAME | EQUALS, b'=') => return false,
            (_, b'=') => EQUALS,
            (NAME, _) if space => GAP,
            (KEY, _) if space => KEY_END,
            (GAP, _) if !space => KEY,
            (KEY_END | EQUALS, _) if !space => return false,
            _ => at,
        };
    }
    matches!(at, NAME | GAP) && !t.ends_with('<')
}

/// The tags of `s` in order, as `(text, position after it)`; declarations and comments are skipped. `f` returns `false` to stop.
pub(super) fn tags<'a>(s: &'a str, f: &mut dyn FnMut(Tag<'a>, usize) -> bool) {
    let b = s.as_bytes();
    let mut i = 0;
    while let Some(p) = s.get(i..).and_then(|r| r.find('<')) {
        let a = i + p + 1;
        // a comment or a CDATA section holds no tags, whatever it looks like
        if let Some((_, end)) = SECTIONS
            .iter()
            .find(|(open, _)| b[a - 1..].starts_with(open.as_bytes()))
        {
            match s.get(a..).and_then(|r| r.find(end)) {
                Some(e) => i = a + e + end.len(),
                None => break,
            }
            continue;
        }
        let (mut q, mut quoted) = (a, 0u8);
        while let Some(&c) = b.get(q) {
            match (quoted, c) {
                // the next tag starts inside this one, which is broken: its text keeps the `<`, and `sound` tells it (one in a value is text)
                (x, b'<') if !mzlab_core::mzml::in_value(&b[q..], x).unwrap_or(false) => break,
                (0, b'"' | b'\'') => quoted = c,
                (x, y) if x != 0 && x == y => quoted = 0,
                (0, b'>') => break,
                _ => {}
            }
            q += 1;
        }
        let cut = b.get(q) == Some(&b'<');
        let Some(t) = s.get(a..if cut { q + 1 } else { q }) else {
            break;
        };
        i = if cut { q } else { q + 1 };
        if !t.starts_with(['?', '!']) && !f(t, i) {
            break;
        }
    }
}

/// The name of a tag text (`/scan` for a closing tag).
pub(super) fn name<'a>(t: Tag<'a>) -> &'a str {
    t.split(char::is_whitespace)
        .next()
        .unwrap_or("")
        .trim_end_matches('/')
}

/// An `xs:duration` (`PT1M30.5S`, `P0Y0M0DT0H1M30.5S`) or a plain number of seconds, in minutes. A duration of months or years is no retention time.
pub(super) fn minutes(t: &str) -> Option<f64> {
    let t = t.trim();
    let (sign, r) = t.strip_prefix('-').map_or((1.0, t), |r| (-1.0, r));
    let Some(r) = r.strip_prefix(['P', 'p']) else {
        return t.parse::<f64>().ok().map(|s| s / 60.0);
    };
    let (mut sec, mut num, mut time) = (0.0, String::new(), false);
    for c in r.chars() {
        let f = match (time, c.to_ascii_uppercase()) {
            (false, 'T') if num.is_empty() => {
                time = true;
                continue;
            }
            (true, 'H') => 3600.0,
            (true, 'M') => 60.0,
            (true, 'S') => 1.0,
            (false, 'D') => 86400.0,
            (false, 'Y' | 'M') if num.parse::<f64>().ok()? == 0.0 => 0.0,
            (false, 'Y' | 'M') => return None,
            _ => {
                num.push(c);
                continue;
            }
        };
        sec += num.parse::<f64>().ok()? * f;
        num.clear();
    }
    num.is_empty().then_some(sign * sec / 60.0)
}

/// A level that is no level: the attribute is there and holds no small integer.
pub(super) fn odd_level(t: Tag) -> Option<&'static str> {
    let v = attr(t, "msLevel").trim();
    let ok = v.is_empty() || v.parse::<u8>().is_ok_and(|n| n <= 20);
    (!ok).then_some("msLevel is not a level")
}

/// The start of a scan (everything before `<peaks`), borrowed from its text.
#[derive(Default)]
pub(super) struct Head<'a> {
    pub(super) scan: Tag<'a>,
    /// (tag, value) of each `<precursorMz>`.
    pub(super) precursori: Vec<(Tag<'a>, &'a str)>,
    /// The `<nameValue>` tags.
    pub(super) values: Vec<Tag<'a>>,
    /// The `<peaks>` tag and its text.
    pub(super) peaks: Option<(Tag<'a>, Cow<'a, str>)>,
    /// What is broken in the text of the scan (a tag cut or run into another, peaks with no end): its values are not all the file's.
    pub(super) broken: Option<&'static str>,
}

/// The character data at the start of `t`, up to its next tag, with its CDATA sections opened and its comments left out, and whether that tag is
/// `</peaks`.
fn body(t: &str) -> (Cow<'_, str>, bool) {
    let (mut out, mut rest) = (Cow::Borrowed(""), t);
    loop {
        let at = rest.find('<').unwrap_or(rest.len());
        let (text, next) = rest.split_at(at);
        if out.is_empty() {
            out = Cow::Borrowed(text);
        } else {
            out.to_mut().push_str(text);
        }
        let Some((open, end)) = SECTIONS.iter().find(|(open, _)| next.starts_with(open)) else {
            return (out, next.starts_with("</peaks"));
        };
        let inner = &next[open.len()..];
        let Some((section, after)) = inner.split_once(end) else {
            return (out, false);
        };
        if *end == "]]>" {
            out.to_mut().push_str(section);
        }
        rest = after;
    }
}

/// The scan, its precursors, its `nameValue` pairs and its peaks, out of the text of a scan (at most `tetto` of each kind).
pub(super) fn head(t: &str, cap: usize) -> Result<Head<'_>> {
    let mut r = Head::default();
    let text = |after: usize| {
        t.get(after..)
            .and_then(|x| x.split('<').next())
            .unwrap_or("")
            .trim()
    };
    tags(t, &mut |g, after| {
        // what follows the peaks only adds notes to a scan that is whole
        if r.peaks.is_none() && !sound(g) {
            r.broken.get_or_insert("broken tag");
        }
        match name(g) {
            "scan" if r.scan.is_empty() => r.scan = g,
            "precursorMz" if r.precursori.len() < cap => {
                let mz = text(after);
                if !mz.is_empty() && mz.parse::<f64>().is_err() {
                    r.broken.get_or_insert("precursorMz is not a number");
                }
                r.precursori.push((g, mz));
            }
            // its start is lost
            "/precursorMz" if r.precursori.is_empty() => {
                r.broken.get_or_insert("broken tag");
            }
            "nameValue" if r.values.len() < cap => r.values.push(g),
            // the schema puts the `nameValue` pairs after the peaks
            "peaks" if r.peaks.is_none() => {
                let (text, closed) = if g.ends_with('/') {
                    (Cow::Borrowed(""), true)
                } else {
                    body(t.get(after..).unwrap_or(""))
                };
                if !closed {
                    r.broken.get_or_insert("<peaks> with no end");
                }
                r.peaks = Some((g, text));
            }
            // charges or a ruler may follow the m/z-intensity pairs; other pairs are those of a scan whose own tag is lost
            "peaks" if pairs(g) => {
                r.broken.get_or_insert("two <peaks> in a scan");
            }
            _ => {}
        }
        true
    });
    if r.scan.is_empty() {
        return Err(xml("no <scan> in its bytes"));
    }
    Ok(r)
}

/// The peaks of a scan: m/z, intensities, and whether the file stores 64-bit values.
pub(super) struct Peaks {
    pub(super) mz: Vec<f64>,
    pub(super) intensities: Vec<f64>,
    pub(super) a_64_bit: bool,
}

fn xml(why: &str) -> Error {
    Error::new("err.file.xml").with("detail", why)
}

/// The bytes of the `<peaks>` text: base64, then zlib when the file says so (at most `limit` bytes; what the scan declares, or what the compressed bytes explain when that is more).
fn raw_values(text: &str, zlib: bool, limit: usize, declared: Option<usize>) -> Result<Vec<u8>> {
    let base64 = &mzlab_core::numarray::BASE64;
    // most writers put the text on one line: only one that does not decode is copied without its blanks
    let raw = base64
        .decode(text.trim_ascii())
        .or_else(|_| {
            let solid = |c: &u8| !c.is_ascii_whitespace();
            base64.decode(text.bytes().filter(solid).collect::<Vec<u8>>())
        })
        .map_err(|e| Error::new("err.file.base64").with("detail", e))?;
    // MSConvert writes an empty scan as `<peaks xsi:nil="true" compressionType="zlib"/>`: no text at all, which is no zlib stream
    if !zlib || (raw.is_empty() && declared == Some(0)) {
        return Ok(raw);
    }
    // a wrong count does not stop the values the bytes explain
    let limit = mzlab_core::budget::undeclared_inflate(raw.len())
        .max(declared.unwrap_or(0))
        .min(limit);
    let mut out = Vec::with_capacity(declared.unwrap_or(0).min(8 * raw.len()));
    flate2::read::ZlibDecoder::new(&raw[..])
        .take(limit as u64 + 1)
        .read_to_end(&mut out)
        .map_err(|e| Error::new("err.file.zlib").with("detail", e))?;
    if out.len() > limit {
        return Err(Error::fixed_limit("mzXML peaks", limit as u64));
    }
    Ok(out)
}

/// Whether the `<peaks>` tag `g` holds m/z-intensity pairs.
fn pairs(g: Tag) -> bool {
    ["contentType", "pairOrder"]
        .iter()
        .all(|n| matches!(attr(g, n), "" | "m/z-int"))
}

/// Decodes the `<peaks>` of a scan with the attributes `attr`: `precision`, `byteOrder`, `contentType`/`pairOrder`, `compressionType`; `conteggio` is the `peaksCount` of the scan.
pub(super) fn peaks(tag: Tag, text: &str, count: Option<usize>, limits: &Limits) -> Result<Peaks> {
    let width = match attr(tag, "precision") {
        "" | "32" => 4usize,
        "64" => 8,
        _ => return Err(xml("unsupported <peaks> precision")),
    };
    if !matches!(attr(tag, "byteOrder"), "" | "network" | "big") {
        return Err(xml("unsupported <peaks> byteOrder"));
    }
    if !pairs(tag) {
        return Err(xml("unsupported <peaks> contentType"));
    }
    let zlib = match attr(tag, "compressionType") {
        "" | "none" => false,
        "zlib" => true,
        _ => return Err(xml("unsupported <peaks> compressionType")),
    };
    if let Some(n) = count {
        limits.ok_entries(n as u64)?;
    }
    let limit = usize::try_from(limits.byte)
        .unwrap_or(usize::MAX)
        .min(limits.entries.saturating_mul(2 * width));
    let b = raw_values(
        text,
        zlib,
        limit,
        count.map(|n| n.saturating_mul(2 * width)),
    )?;
    let mut n = b.len() / (2 * width);
    // a part of a pair, or fewer pairs than the scan declares: the text is cut. Whole compressed bytes (they carry a checksum) prove the count wrong
    if b.len() % (2 * width) != 0 || (!zlib && count.is_some_and(|c| n < c)) {
        return Err(xml("<peaks> holds fewer values than peaksCount"));
    }
    // an empty scan is often written as one pair of zeros; any other pair past the count is data, and is read
    if count == Some(0) && b.iter().all(|&x| x == 0) {
        n = 0;
    }
    let (mut mz, mut intensities) = (zeros(n)?, zeros(n)?);
    let places = mz.iter_mut().zip(&mut intensities);
    for (c, (x, y)) in b.chunks_exact(2 * width).zip(places) {
        if let Ok(pair) = <[u8; 8]>::try_from(c) {
            let pair = u64::from_be_bytes(pair);
            *x = f64::from(f32::from_bits((pair >> 32) as u32));
            *y = f64::from(f32::from_bits(pair as u32));
        } else if let Ok(pair) = <[u8; 16]>::try_from(c) {
            let pair = u128::from_be_bytes(pair);
            *x = f64::from_bits((pair >> 64) as u64);
            *y = f64::from_bits(pair as u64);
        }
    }
    Ok(Peaks {
        mz,
        intensities,
        a_64_bit: width == 8,
    })
}

fn zeros(n: usize) -> Result<Vec<f64>> {
    let mut v = Vec::new();
    v.try_reserve_exact(n).map_err(|_| Error::memory_budget())?;
    v.resize(n, 0.0);
    Ok(v)
}

/// The bytes of a scan as text: as they are when they are UTF-8 (nearly always: a quick check), else with the odd ones replaced.
pub(super) fn text(b: &[u8]) -> Cow<'_, str> {
    std::str::from_utf8(b).map_or_else(|_| String::from_utf8_lossy(b), Cow::Borrowed)
}
