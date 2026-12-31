//! One scan of a vendor file read straight from its reader, before the index of the file exists: the first window on a file (its TIC from
//! `readers::tic_ms1`, a spectrum at the click) does not wait for the index. The points are the ones the index gives for the same scan once it is
//! built (`mzidx_reader::spettro`, what `source::ReaderSource` reads), and the fields are those of the row of `Reader::index`.

use crate::json::Out;
use crate::readers::{Reader, ScanEntry};
use crate::Result;

pub mod mzml;

/// The scan the first window shows for the time `rt` (minutes): the nearest of the scans of the provisional TIC (`readers::tic_ms1`: the MS1 scans, or
/// every scan of a file with none); the earlier one of two at the same distance. `None` for an empty index or a time that is not a number.
pub fn nearest(entries: &[ScanEntry], rt: f64) -> Option<usize> {
    let rows: Vec<(f64, u8)> = entries.iter().map(|v| (v.rt, v.livello)).collect();
    nearest_rows(&rows, rt)
}

/// [`nearest`] over the time and level of each row (a `.raw` read from its head alone, `rawreader::first`).
pub fn nearest_rows(rows: &[(f64, u8)], rt: f64) -> Option<usize> {
    if rt.is_nan() {
        return None;
    }
    let ms1 = rows.iter().any(|v| v.1 == 1);
    let mut best: Option<(usize, f64)> = None;
    for (k, &(t, level)) in rows.iter().enumerate() {
        if ms1 && level != 1 {
            continue;
        }
        // an infinite time picks the last scan (or the first): every distance to it would be the same
        let d = if rt.is_infinite() {
            -t * rt.signum()
        } else {
            (t - rt).abs()
        };
        if best.is_none_or(|(_, b)| d < b) {
            best = Some((k, d));
        }
    }
    best.map(|(k, _)| k)
}

/// Scan `k` of sample `c` as bytes: the length of a JSON head (u32, little endian), the head
/// `{"schema":"early_scan/1","k","scans","rt","level","polarity","profile","filter","id","no","window","prof","n"}`, then `n` m/z and `n` intensities as little-endian doubles.
/// `err.scan.outside` for a `k` beyond the index.
pub fn bytes(l: &mut dyn Reader, c: usize, k: usize) -> Result<Vec<u8>> {
    let index = l.index(c)?;
    let scans = index.len();
    let Some(e) = index.get(k).cloned() else {
        return Err(crate::Error::new("err.scan.outside"));
    };
    let s = crate::mzidx_reader::spettro(l, c, k)?;
    Ok(bytes_of(&e, k, scans, &s))
}

/// The bytes of [`bytes`] for scan `k` of `scans`, its row `e` and its points `s`.
pub fn bytes_of(e: &ScanEntry, k: usize, scans: usize, s: &crate::mzml::Spectrum) -> Vec<u8> {
    packet(e, k, scans, s, None)
}

/// What the page needs to draw the scan in the panels of the open file: its number (`no`), the m/z range of its filter (`window`), the profile of its
/// analyzer (`prof`, as `prof1` of the file) and, for a product scan, the activation and energy that `/api/scan` states. `null` where the filter is silent.
fn header(o: &mut Out, filter: &str, id: &str, k: usize) {
    o.raw(",\"no\":")
        .int(crate::idxread::scan_number(id, k))
        .raw(",\"window\":");
    match crate::samples::filter_range(filter) {
        Some((a, b)) => o.raw("[").num(a).raw(",").num(b).raw("]"),
        None => o.raw("null"),
    };
    let an = filter.split(' ').next().unwrap_or("");
    o.raw(",\"prof\":");
    crate::iteminfo::profile_json(o, an);
}

/// The activation and energy of a product scan as its filter states them.
fn fragmentation(o: &mut Out, filter: &str) {
    let path = crate::scantable::filter_path(filter);
    let last = path.as_ref().and_then(|p| p.last());
    o.raw(",\"act\":");
    match last {
        Some(p) => o.str(&p.1),
        None => o.raw("null"),
    };
    // a filter that states an energy is Thermo's, where the energy is normalized
    o.raw(",\"ce\":")
        .opt(last.map(|p| p.2))
        .raw(",\"nce\":")
        .raw(if last.is_some() { "true" } else { "false" });
}

/// Optional origin of a dependent product scan. The parent is a physical row, never an RT or a displayed scan number.
pub(crate) struct Product {
    pub parent: usize,
    pub source: &'static str,
    pub prec: f64,
    pub isolation: Option<(f64, f64)>,
}

/// The scan payload stays byte-identical. Only a response to a product request includes the extra fields in the JSON head.
#[inline(never)] // two copies in the .raw module otherwise: +4 kB
pub(crate) fn packet(
    e: &ScanEntry,
    k: usize,
    scans: usize,
    s: &crate::mzml::Spectrum,
    product: Option<Product>,
) -> Vec<u8> {
    packet_with(e, k, scans, s, product, |o| fragmentation(o, &e.filtro))
}

/// [`packet`] for a table that says the activation and energy itself (`told`). Generic: a module that never uses it does not carry it.
fn packet_with(
    e: &ScanEntry,
    k: usize,
    scans: usize,
    s: &crate::mzml::Spectrum,
    product: Option<Product>,
    told: impl FnOnce(&mut Out),
) -> Vec<u8> {
    let (rt, level, polarity, filter, id) = (e.rt, e.livello, e.polarita, &e.filtro, &e.id);
    let n = s.mz.len();
    let mut o = Out::default();
    o.raw("{\"schema\":\"early_scan/1\",\"k\":").int(k as i64);
    o.raw(",\"scans\":")
        .int(scans as i64)
        .raw(",\"rt\":")
        .num(rt);
    o.raw(",\"level\":")
        .int(i64::from(level))
        .raw(",\"polarity\":")
        .int(i64::from(polarity));
    o.raw(",\"profile\":")
        .raw(if s.profile { "true" } else { "false" });
    o.raw(",\"filter\":").str(filter).raw(",\"id\":").str(id);
    header(&mut o, filter, id, k);
    if level > 1 {
        told(&mut o);
    }
    if let Some(p) = product {
        o.raw(",\"parent\":")
            .int(p.parent as i64)
            .raw(",\"parentSource\":")
            .str(p.source)
            .raw(",\"prec\":")
            .num(p.prec)
            .raw(",\"lo\":")
            .opt(p.isolation.map(|w| w.0))
            .raw(",\"hi\":")
            .opt(p.isolation.map(|w| w.1));
    }
    o.raw(",\"n\":").int(n as i64).raw("}");
    let mut out = Vec::with_capacity(4 + o.0.len() + 16 * n);
    out.extend_from_slice(&(o.0.len() as u32).to_le_bytes());
    out.extend_from_slice(o.0.as_bytes());
    s.mz.iter()
        .for_each(|v| out.extend_from_slice(&v.to_le_bytes()));
    (0..n).for_each(|i| out.extend_from_slice(&s.intensity_f64(i).to_le_bytes()));
    out
}

#[cfg(test)]
mod tests;
