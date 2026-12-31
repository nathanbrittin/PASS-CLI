//! `parentms2/1`: the reference MS2 of a parent card (`parent/1`, `ms2: {file, sha256, scan}`) read from its mzML. One pass over the bytes, in
//! blocks: the SHA-256 of the whole file and the one spectrum whose scan number is the card's (the rule of `spectrum get --scan`), so a file of any
//! size is hashed without being held in memory. A scan the file does not hold is `err.parent.scan`, never a silent card. The CLI
//! (`mol parent-ms2`), the engine `.wasm` (`parent_ms2`) and the app (`feat/grafo` kind `parentms2`) call this one function: same bytes.

use std::io::{self, Read};

use sha2::{Digest, Sha256};

use crate::error::{Error, Result};
use crate::idxread::scan_number;
use crate::json::Out;
use crate::mzml::{self, Item, Spectrum};

/// The most intense peaks listed in `top` (the rest stay in `mz`/`intensity`).
const TOP: usize = 10;

/// A reader that hashes every byte it gives.
struct Hashing<R> {
    inner: R,
    hash: Sha256,
    bytes: u64,
}

impl<R: Read> Read for Hashing<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.hash.update(&buf[..n]);
        self.bytes += n as u64;
        Ok(n)
    }
}

/// `parentms2/1` of the mzML `reader` gives: `file` is the name written on the card, `scan` its scan number, `card_sha` the SHA-256 the card
/// keeps (compared, never required). Errors: `err.parent.scan` (no spectrum with that number; `file`, `scan`, `spectra`, `first`, `last`), and
/// the reader's own (`error.mzml*`, a file that is not mzML).
pub fn check<R: Read>(reader: R, file: &str, scan: i64, card_sha: Option<&str>) -> Result<String> {
    let mut h = Hashing {
        inner: reader,
        hash: Sha256::new(),
        bytes: 0,
    };
    let (mut found, mut n, mut first, mut last) =
        (None::<Spectrum>, 0usize, None::<i64>, None::<i64>);
    mzml::parse(&mut h, |it| {
        if let Item::Spectrum(s) = it {
            let no = scan_number(&s.id, s.index);
            first.get_or_insert(no);
            last = Some(no);
            n += 1;
            if no == scan && found.is_none() {
                found = Some(s);
            }
        }
    })?;
    // the bytes after the run (the index of an indexed mzML) belong to the file too
    io::copy(&mut h, &mut io::sink()).map_err(|e| Error::new("error.io").with("detail", e))?;
    let sha: String = h
        .hash
        .finalize()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    let Some(s) = found else {
        return Err(no_scan(file, scan, n, first, last));
    };
    Ok(document(file, (&sha, h.bytes), scan, card_sha, (n, ""), &s))
}

/// The scan's `err.parent.scan`: `spectra` read, the first and last scan numbers.
pub(crate) fn no_scan(
    file: &str,
    scan: i64,
    n: usize,
    first: Option<i64>,
    last: Option<i64>,
) -> Error {
    let no = |v: Option<i64>| v.map_or("none".to_string(), |x| x.to_string());
    Error::new("err.parent.scan")
        .with("file", file)
        .with("scan", scan)
        .with("spectra", n)
        .with("first", no(first))
        .with("last", no(last))
}

/// The document; `extra` is a member written after `spectra` (`,"source":{..}` of a vendor file, empty for an mzML, whose bytes stay as they were).
pub(crate) fn document(
    file: &str,
    (sha, bytes): (&str, u64),
    scan: i64,
    card_sha: Option<&str>,
    (n, extra): (usize, &str),
    s: &Spectrum,
) -> String {
    let y: Vec<f64> = (0..s.mz.len()).map(|i| s.intensity_f64(i)).collect();
    let mut warn: Vec<(&str, String)> = Vec::new();
    if s.level < 2 {
        warn.push((
            "level",
            format!("scan {scan} is MS{}, not a product-ion spectrum", s.level),
        ));
    }
    if s.mz.is_empty() {
        warn.push(("empty", format!("scan {scan} has no peaks")));
    }
    let same = card_sha.map(|c| c.eq_ignore_ascii_case(sha));
    if same == Some(false) {
        warn.push((
            "sha256",
            "the file is not the one the card names: its SHA-256 differs".into(),
        ));
    }
    let mut o = Out::default();
    o.raw("{\"schema\":\"parentms2/1\",\"file\":").str(file);
    o.raw(",\"sha256\":")
        .str(sha)
        .raw(",\"bytes\":")
        .int(bytes as i64);
    o.raw(",\"scan\":").int(scan).raw(",\"card_sha256\":");
    match card_sha {
        Some(c) => o.str(c),
        None => o.raw("null"),
    };
    o.raw(",\"same_file\":").raw(match same {
        Some(true) => "true",
        Some(false) => "false",
        None => "null",
    });
    o.raw(",\"spectra\":").int(n as i64).raw(extra);
    o.raw(",\"spectrum\":");
    spectrum_json(&mut o, s, &y);
    o.raw(",\"warnings\":[");
    for (k, (key, value)) in warn.iter().enumerate() {
        o.raw(if k > 0 { ",{\"key\":" } else { "{\"key\":" })
            .str(key)
            .raw(",\"value\":")
            .str(value)
            .raw("}");
    }
    o.raw("]}");
    o.0
}

/// The `spectrum` member: the scan's facts, the most intense peaks (`top`) and every peak.
fn spectrum_json(o: &mut Out, s: &Spectrum, y: &[f64]) {
    o.raw("{\"index\":")
        .int(s.index as i64)
        .raw(",\"id\":")
        .str(&s.id);
    o.raw(",\"ms_level\":")
        .int(s.level as i64)
        .raw(",\"rt_min\":")
        .num(s.rt);
    o.raw(",\"polarity\":").raw(match s.polarity {
        1 => "\"positive\"",
        -1 => "\"negative\"",
        _ => "null",
    });
    o.raw(",\"precursor_mz\":").opt(s.precursor);
    o.raw(",\"profile\":")
        .raw(if s.profile { "true" } else { "false" });
    o.raw(",\"peaks\":").int(s.mz.len() as i64);
    // the most intense first; equal intensities keep the m/z order
    let mut order: Vec<usize> = (0..s.mz.len()).collect();
    crate::sortc::by(&mut order, |&a, &b| y[b].total_cmp(&y[a]).then(a.cmp(&b)));
    o.raw(",\"top\":[");
    for (k, &i) in order.iter().take(TOP).enumerate() {
        o.raw(if k > 0 { ",[" } else { "[" })
            .num(s.mz[i])
            .raw(",")
            .num(y[i])
            .raw("]");
    }
    o.raw("],\"mz\":")
        .floats(&s.mz)
        .raw(",\"intensity\":")
        .floats(y)
        .raw("}");
}

/// `check` of a request `{"data": "<the file, base64>", "file", "scan", "card_sha256"}`: the app, whose page has no binary request (as `open/1`).
/// A request it cannot read is `err.parent.ms2` with `why`.
pub fn check_json(req: &str) -> Result<String> {
    use base64::Engine;
    let bad = |why: &str| Error::new("err.parent.ms2").with("why", why);
    let v = crate::json::parse(req.as_bytes()).map_err(|_| bad("request"))?;
    let data = v
        .get("data")
        .and_then(crate::json::Value::str)
        .ok_or_else(|| bad("data"))?;
    let bytes = base64::engine::general_purpose::STANDARD
        .decode(data)
        .map_err(|_| bad("data"))?;
    let file = v
        .get("file")
        .and_then(crate::json::Value::str)
        .ok_or_else(|| bad("file"))?;
    let scan = v
        .get("scan")
        .and_then(crate::json::Value::f64)
        .filter(|s| *s >= 0.0 && s.fract() == 0.0)
        .ok_or_else(|| bad("scan"))?;
    let sha = v.get("card_sha256").and_then(crate::json::Value::str);
    check(&bytes[..], file, scan as i64, sha)
}
