//! What an mzML says outside its spectra: the chromatogram list (TIC, BPC, SRM, PDA, pressure and other traces), the arrays of one
//! chromatogram, the instrument metadata and the polarity written in the header (`Run.chromatograms`, `chromatogram`, `chromatogram_unit`,
//! `metadata`, `_read_header` and `Item._header_polarity` of `mzlab/reader/mzml.py`). Text is searched as the Python regular expressions do,
//! without a regex engine (it would cost size in the WASM). The bytes come through a `ReadAt`.

use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::mzmlsrm::ChromTerms;
use crate::spechead::Stage;

pub mod chromid;
mod metadata;
mod params;
mod reading;
mod tags;
mod uvtrace;
mod windows;

pub use metadata::{analyzer_from_components, Metadata};
pub(crate) use tags::find_tag;

/// Values an array may inflate to at least (see `decode`).
const MIN_VALUES: usize = 8 << 20;
const MAX_REGION: u64 = 256 << 20;
/// The most `mobility_kind` reads to find the end of the first spectrum.
const MOBILITY_PROBE: u64 = 32 << 20;

fn part(h: &[u8], a: usize, b: usize) -> &[u8] {
    h.get(a..b).unwrap_or_default()
}

/// The `Chrom` of one `<chromatogram>` header `h` (the text before its arrays) at `start..end` of the file, its terms read as the spectrum path reads
/// them (param groups, either quote). A damaged start tag leaves the id its text shows and no terms.
fn chrom_of(
    h: &str,
    index: usize,
    start: u64,
    end: u64,
    groups: &crate::spechead::Groups,
) -> Chrom {
    let head = crate::spechead::parse(h, groups).unwrap_or_default();
    let cid = if head.id.is_empty() {
        attr_id(h).unwrap_or_default()
    } else {
        head.id.clone()
    };
    let mut d = Chrom {
        index,
        id: cid.clone(),
        start,
        end,
        kind: "other".into(),
        ..Default::default()
    };
    let acc = |x: &str| head.any(&[x]);
    let window = || head.precursors.first().and_then(Stage::target);
    if cid == "TIC" || cid.starts_with("TIC ") {
        d.kind = "tic".into();
    } else if cid == "BPC" || cid.starts_with("BPC ") {
        d.kind = "bpc".into();
    } else if cid == "TWC" || acc("MS:1000812") || acc("MS:1000813") {
        d.kind = "pda".into();
    } else if acc("MS:1003019") || cid.starts_with("Pump Pressure") {
        d.kind = "pressure".into();
    } else if chromid::is_srm(&cid) || (acc("MS:1001473") && !chromid::is_sim(&cid)) {
        d.kind = "srm".into();
        (d.q1, d.q3, d.ce, d.name) = srm_id(&cid);
        // an id that names no Q1 or Q3 leaves them to the isolation windows, then to the bare numbers it may hold
        let (q1, q3) = chromid::bare_ions(&cid);
        d.q1 = d.q1.or_else(window).or(q1);
        d.q3 =
            d.q3.or_else(|| head.products.first().and_then(Stage::target))
                .or(q3);
        d.dwell = head.named("MS_dwell_time");
        d.ce = d.ce.or_else(|| head.named("collision energy"));
    } else if chromid::is_sim(&cid) {
        // a SIM ion of a triple quadrupole (msconvert spelling, `wiff::Wiff::sim_id`): a transition with no Q3; a sample whose method gave no ion has no `Q1=`
        d.kind = "srm".into();
        (_, _, _, d.name) = srm_id(&cid);
        d.q1 = after(&cid, "Q1=")
            .or_else(window)
            .or(chromid::bare_ions(&cid).0);
        d.dwell = head
            .named("MS_dwell_time")
            .or_else(|| after(&cid, "dwell=").map(|ms| ms / 1000.0));
    } else if !head.any(&[
        "MS:1000235",
        "MS:1000627",
        "MS:1000628",
        "MS:1001473",
        "MS:1001472",
    ]) {
        d.kind = "analog".into();
    }
    d.n = head.declared().and_then(|n| i64::try_from(n).ok());
    d
}

pub(crate) fn find(h: &[u8], n: &[u8], from: usize) -> Option<usize> {
    let tail = h.get(from..)?;
    let (first, rest) = n.split_first()?;
    // Scanning for the first byte beats a window compare on XML, where `<` is rare inside base64 runs.
    let mut i = 0;
    loop {
        let at = i + tail.get(i..)?.iter().position(|b| b == first)?;
        if tail.get(at + 1..at + n.len())? == rest {
            return Some(at + from);
        }
        i = at + 1;
    }
}
pub(crate) fn text(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}
fn is_word(c: char) -> bool {
    c.is_alphanumeric() || c == '_'
}

fn pyfloat(s: &str) -> Option<f64> {
    s.trim().parse().ok()
}

/// Header of one `<chromatogram>`: id, kind and, for SRM, Q1, Q3, collision energy, name, dwell time.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Chrom {
    pub index: usize,
    pub id: String,
    pub start: u64,
    pub end: u64,
    pub kind: String,
    pub q1: Option<f64>,
    pub q3: Option<f64>,
    pub ce: Option<f64>,
    pub name: String,
    pub dwell: Option<f64>,
    pub n: Option<i64>,
}

/// `Q1=([0-9.]+)` and its kind: the number after the first occurrence of `key` that is followed by digits or dots.
fn after(id: &str, key: &str) -> Option<f64> {
    let mut from = 0;
    while let Some(p) = id[from..].find(key) {
        let v = &id[from + p + key.len()..];
        let n = v
            .chars()
            .take_while(|c| c.is_ascii_digit() || *c == '.')
            .count();
        if n > 0 {
            return pyfloat(&v[..n]);
        }
        from += p + 1;
    }
    None
}

/// `(Q1, Q3, collision energy, name)` an SRM chromatogram id spells (`SRM SIC Q1=... Q3=... ce=... name=...`).
pub fn srm_id(id: &str) -> (Option<f64>, Option<f64>, Option<f64>, String) {
    let name = id
        .find("name=")
        .map(|p| id[p + 5..].lines().next().unwrap_or("").trim().to_string())
        .unwrap_or_default();
    let ce = after(id, "ce=").or_else(|| after(id, "ce=-").map(|v| -v));
    (after(id, "Q1="), after(id, "Q3="), ce, name)
}

pub struct Mzml<R: ReadAt> {
    pub r: R,
    pub size: u64,
    /// The file's param groups, read from the header the first time a chromatogram refers to one.
    groups: Option<crate::spechead::Groups>,
}

/// The unit (`k0`, `ms` or ``) of the ion mobility arrays of the first spectrum that has an array list, or `None` (no mobility array there, or no spectrum).
/// Reads that one spectrum only, in blocks that grow up to the limit of a region.
pub fn mobility_kind<R: ReadAt>(m: &mut Mzml<R>) -> Result<Option<&'static str>> {
    let mut n: u64 = 1 << 16;
    loop {
        let chunk = m.read(0, n)?;
        let span = find_tag(&chunk, b"<spectrum", 0)
            .and_then(|a| find(&chunk, b"</spectrum>", a).map(|b| (a, b + 11)));
        if let Some(body) = span.and_then(|(a, b)| chunk.get(a..b)) {
            for (head, _) in arrays(body) {
                for acc in head.split("accession=\"").skip(1) {
                    let unit = acc.split("unitAccession=\"").nth(1).unwrap_or("");
                    let of = |s: &'_ str| s.split('"').next().unwrap_or("").to_string();
                    if let Some(u) = crate::mzml::mobility_of_array(&of(acc), &of(unit)) {
                        return Ok(Some(u));
                    }
                }
            }
            return Ok(None);
        }
        if n >= m.size || n >= MOBILITY_PROBE {
            return Ok(None);
        }
        n *= 4;
    }
}

impl<R: ReadAt> Mzml<R> {
    pub fn new(r: R, size: u64) -> Self {
        Mzml {
            r,
            size,
            groups: None,
        }
    }

    pub(crate) fn read(&mut self, a: u64, b: u64) -> Result<Vec<u8>> {
        let b = b.min(self.size);
        if b <= a {
            return Ok(vec![]);
        }
        if b - a > MAX_REGION {
            return Err(Error::fixed_limit("mzML region", MAX_REGION));
        }
        let len = usize::try_from(b - a).map_err(|_| Error::memory_budget())?;
        let mut v = Vec::new();
        v.try_reserve_exact(len)
            .map_err(|_| Error::memory_budget())?;
        v.resize(len, 0);
        self.r.read_at(a, &mut v)?;
        Ok(v)
    }

    /// The header of every `<chromatogram>`; they follow the spectra, so the search starts where the last scan ends (0 without scans).
    pub fn chromatograms(&mut self, scans_end: u64) -> Result<Vec<Chrom>> {
        windows::chromatograms(self, scans_end)
    }

    /// (time in minutes, intensity) of a chromatogram.
    pub fn chromatogram(&mut self, c: &Chrom) -> Result<(Vec<f64>, Vec<f64>)> {
        let chunk = self.read(c.start, c.end)?;
        let groups = self.groups_of(&chunk)?;
        reading::pair_of(&chunk, c, &groups)
    }

    /// The unit of a chromatogram, or "": the terms of its own header and of the file's param groups, as the parse reads them (`mzml::unit_of`).
    pub fn chromatogram_unit(&mut self, c: &Chrom) -> Result<String> {
        Ok(self.chromatogram_says(c)?.0)
    }

    /// The unit and the terms (`ChromTerms`) of a chromatogram, read from its header: a list that comes from the index has neither.
    pub fn chromatogram_says(&mut self, c: &Chrom) -> Result<(String, ChromTerms)> {
        let chunk = self.read(c.start, c.end)?;
        let groups = self.groups_of(&chunk)?;
        let head = crate::spechead::parse(&text(&chunk), &groups).unwrap_or_default();
        Ok((crate::mzml::unit_of(&head), ChromTerms::of(&head)))
    }

    /// The start of the file, read in blocks until `<run ` and `extra` more bytes are in (the whole file when there is no `<run `).
    fn until_run(&mut self, extra: u64) -> Result<Vec<u8>> {
        let limit = self.size.min(MAX_REGION);
        let mut want = (256u64 << 10).min(limit);
        loop {
            let probe = self.read(0, want)?;
            let ok = match find_tag(&probe, b"<run", 0) {
                Some(p) => (p as u64 + extra) <= want,
                None => false,
            };
            if ok || want >= limit {
                return Ok(probe);
            }
            want = (want * 4).min(limit);
        }
    }

    /// The part of the file before `<run `, as text (the header the instrument facts come from).
    fn head(&mut self) -> Result<String> {
        let probe = self.until_run(0)?;
        let end = find_tag(&probe, b"<run", 0).unwrap_or_else(|| probe.len().saturating_sub(1));
        Ok(text(part(&probe, 0, end)))
    }

    /// The start of the file up to `<run ` plus 3000 bytes, as text (where `fileinfo` finds the time stamp and the processing steps).
    pub fn info_head(&mut self) -> Result<String> {
        self.run_head(3000)
    }

    /// The start of the file up to `<run ` plus `extra` bytes, as text (`method/1` needs the whole `userParam` that follows the tag).
    pub fn run_head(&mut self, extra: u64) -> Result<String> {
        let probe = self.until_run(extra)?;
        let run = find_tag(&probe, b"<run", 0);
        let end = run
            .map_or(0, |p| p)
            .saturating_add(usize::try_from(extra).unwrap_or(usize::MAX));
        Ok(text(part(&probe, 0, end.min(probe.len()))))
    }

    /// Thermo nativeID format in the header: the "collision energy" is relative (NCE), not eV.
    pub fn nce(&mut self) -> Result<bool> {
        let probe = self.read(0, self.size.min(200_000))?;
        let end = match find_tag(&probe, b"<run", 0) {
            Some(p) if p > 0 => p,
            _ => probe.len(),
        };
        Ok(find(part(&probe, 0, end), b"accession=\"MS:1000768\"", 0).is_some())
    }
}

/// `\sid="([^"]*)"`
fn attr_id(h: &str) -> Option<String> {
    let mut from = 0;
    while let Some(p) = h[from..].find("id=\"") {
        let at = from + p;
        if at > 0 && h[..at].chars().next_back().is_some_and(char::is_whitespace) {
            let v = &h[at + 4..];
            return v.find('"').map(|e| v[..e].to_string());
        }
        from = at + 1;
    }
    None
}

/// Every `<binaryDataArray ...>...</binaryDataArray>`: (the head up to `<binary>`, the base64 text).
pub(crate) fn arrays(chunk: &[u8]) -> Vec<(String, &[u8])> {
    let mut out = vec![];
    let mut pos = 0;
    while let Some(a) = find_tag(chunk, b"<binaryDataArray", pos) {
        let Some(b) = find(chunk, b"</binaryDataArray>", a) else {
            break;
        };
        let t = part(chunk, a, b + 18);
        let k = find(t, b"<binary>", 0);
        let head = text(part(t, 0, k.unwrap_or(t.len())));
        let data = match (k, find(t, b"</binary>", 0)) {
            (Some(k), Some(e)) if e >= k + 8 => part(t, k + 8, e),
            _ => &[],
        };
        out.push((head, data));
        pos = b + 18;
    }
    out
}

#[cfg(test)]
#[path = "mzmlhead_tests.rs"]
mod tests;
