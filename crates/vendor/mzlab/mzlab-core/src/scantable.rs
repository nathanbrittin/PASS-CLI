//! The scan table of an mzML: what `mzlab/reader/mzml.py` (`Run._index`, `_read_header`, `_link_parents`) reads from the headers of the
//! spectra, written as the compact JSON rows of `SCAN_COLUMNS` that the `.mzidx` stores. Only the
//! header of each spectrum (up to `<binaryDataArrayList`) is read; a file that names no analyzer also has a few spectra decoded (`resolution`). Text is searched as the Python regular expressions do, without a
//! regex engine (it would cost size in the WASM).

use std::sync::Arc;

use crate::budget::MemBudget;
use crate::error::Result;
use crate::estimate;
use crate::idxread::ReadAt;
use crate::readers::Position;
use head_read::read_head;

mod resolution;
pub use resolution::FROM_DATA;
pub(crate) use resolution::{reader_names_it, Sharp, IMAGE_CURRENT};

const ANALYZERS: [&str; 6] = ["FTMS", "ITMS", "TOFMS", "ASTMS", "TQMS", "SQMS"];

#[derive(Debug, Clone, Default)]
struct Prec {
    target: Option<f64>,
    lo: Option<f64>,
    hi: Option<f64>,
    selected: Option<f64>,
    charge: Option<i64>,
    refer: Option<Arc<str>>,
    act: Option<&'static str>,
    ce: Option<f64>,
    pint: Option<f64>,
}

/// What only a scan with a precursor (or a vendor file) has: kept behind one pointer so that a survey scan does not carry the room for it.
#[derive(Debug, Clone, Default)]
pub struct Detail {
    pub precursor: Option<f64>,
    ce: Option<f64>,
    iso: Option<(f64, f64)>,
    act: Option<Arc<str>>,
    pint: Option<f64>,
    path: Option<Vec<(f64, String, f64)>>,
    precs: Vec<Prec>,
    charge: Option<i64>,
}

impl Detail {
    const EMPTY: Detail = Detail {
        precursor: None,
        ce: None,
        iso: None,
        act: None,
        pint: None,
        path: None,
        precs: Vec::new(),
        charge: None,
    };

    /// Gives back the room that `push` left in the lists (a `Vec` takes room for four precursors at the first one, 576 bytes).
    fn shrink(&mut self) {
        self.precs.shrink_to_fit();
        if let Some(p) = self.path.as_mut() {
            p.shrink_to_fit();
        }
    }

    /// Whether the scan has nothing of what a `Detail` holds (then it has none).
    fn is_empty(&self) -> bool {
        self.precursor.is_none()
            && self.ce.is_none()
            && self.iso.is_none()
            && self.act.is_none()
            && self.pint.is_none()
            && self.path.is_none()
            && self.precs.is_empty()
            && self.charge.is_none()
    }
}

/// Where a scan of a vendor file lies: the number of the scan in `Lettore::index` and its place (written in place of `start`, `end`).
#[derive(Debug, Clone, Copy)]
pub struct Where {
    pub k: usize,
    pub position: Option<Position>,
}

#[derive(Debug, Clone, Default)]
pub struct Row {
    pub start: u64,
    pub end: u64,
    /// A row of a vendor file (`mzidx_reader::rows_json`).
    pub at: Option<Box<Where>>,
    pub level: u8,
    pub rt: f64,
    pub polarity: i8,
    pub tic: f64,
    /// The filter string, shared by all the rows that have the same text (`Rows::intern`).
    pub filter: Arc<str>,
    pub profile: bool,
    parent: Option<usize>,
    res: Option<f64>,
    /// The analyzer: one of `ANALYZERS`, `FROM_DATA`, or `?`.
    pub an: &'static str,
    /// The native id, the same allocation as the key of `Rows::level_of`.
    pub native: Arc<str>,
    /// Scan type that is not a plain full or product-ion scan (`PREC`, `NL`, `NG`, `EMC`, `TDF`, `ER`): see `kind_of`.
    pub kind: Option<&'static str>,
    /// The mobility of the whole scan (a scan attribute) and its unit (`k0` or `ms`).
    pub mob: Option<(f64, &'static str)>,
    /// The ion injection (fill) time of the scan in ms (`MS:1000927`), when the file states one: column 23 of the row.
    pub fill: Option<f32>,
    /// The start time (minutes) of the last scan of a combined spectrum (sum, median or mean of scans): where its time range ends, column 24 of the row.
    pub rt_end: Option<f64>,
    detail: Option<Box<Detail>>,
}

impl Row {
    /// The resolving power the scan declares, if any.
    pub fn resolving_power(&self) -> Option<f64> {
        self.res
    }
    fn d(&self) -> &Detail {
        static NONE: Detail = Detail::EMPTY;
        self.detail.as_deref().unwrap_or(&NONE)
    }

    /// The precursor m/z of the scan.
    pub fn precursor(&self) -> Option<f64> {
        self.d().precursor
    }
}

/// The table, with what the `run` object of the metadata needs.
#[derive(Debug, Default)]
pub struct Table {
    pub rows: Vec<Row>,
    pub nce: bool,
    pub hr1: bool,
    pub n_chromatograms: usize,
    /// The header of each chromatogram of an mzML, in file order (`chromlist`): the index keeps it in `run`, so that opening the file does not scan the tail; `None` for a vendor file.
    pub chromatograms: Option<Vec<crate::mzmlhead::Chrom>>,
    /// Lowest and highest m/z of the scan windows the method declares for the first 50 survey scans (`Run.scan_window_ms1`).
    pub window: Option<(f64, f64)>,
    /// Scans the file declares in `<spectrumList count>` less the optical (DAD) spectra it holds (0 when it does not say); a short count may also be a closed file with an incorrect count.
    pub declared: usize,
    /// Where the optical (DAD) spectra of the list start and end: they are not rows.
    pub optical: Vec<(u64, u64)>,
    /// No scan of the file states a retention time: every `rt` is a 0 that stands for "not stated".
    pub no_times: bool,
    /// Where the scans of an imaging run lie on the sample.
    pub pixels: Pixels,
    /// The lock mass correction the reader applied, or left out (`lock_mass`); `None`: the file has none.
    pub lock_mass: Option<&'static str>,
}

/// The scan windows of the first 50 survey scans, as their union.
#[derive(Default)]
pub(crate) struct DeclaredWindow {
    pub span: Option<(f64, f64)>,
    surveys: usize,
}

impl DeclaredWindow {
    /// From the window a reader gives (the one the header would say).
    pub fn note_span(&mut self, w: Option<(f64, f64)>, level: u8) {
        if level != 1 || self.surveys >= 50 {
            return;
        }
        self.surveys += 1;
        if let Some((a, z)) = w {
            self.span = Some(self.span.map_or((a, z), |(lo, hi)| (lo.min(a), hi.max(z))));
        }
    }
}

impl Table {
    /// The `run` object of the index metadata (`scan_window` only when the scans declare one).
    pub fn run_json(&self) -> String {
        let w = self.window.map_or(String::new(), |(a, b)| {
            format!(",\"scan_window\":[{a:?},{b:?}]")
        });
        let list = crate::chromlist::run_part(self.chromatograms.as_deref());
        let untimed = ["", ",\"no_times\":true"][usize::from(self.no_times)];
        let lock = (self.lock_mass).map_or(String::new(), |s| format!(",\"lock_mass\":\"{s}\""));
        format!(
            "{{\"nce\":{},\"hr1\":{},\"n_chromatograms\":{}{w}{list}{untimed}{}{lock}}}",
            self.nce,
            self.hr1,
            self.n_chromatograms,
            self.pixels.run_part()
        )
    }
}

mod source;
use source::{find, Source};

mod analyzer;
mod guess;
mod head_read;
mod inert;
pub(crate) use inert::extra_inerte;
mod json;
mod listed_check;
mod offsets;
mod pixels;
pub mod raster;
pub use pixels::{place, Pixels, PIXEL, SECTION, SIZE, STAGE};
mod rows;
mod terms;
#[cfg(test)]
mod tests_activations;
mod undeclared;

pub use guess::HrGuess;
pub use json::Columns;
use rows::Head;
pub(crate) use rows::Rows;
use terms::{
    activation_in_filter, analyzer_from_components, attr, float, immediate, is_hr, kind_of,
    path_key, precursor_of,
};
pub(crate) use terms::{fill_of_terms, filter_path, hr_of, mobility_of_terms};

/// The terms of a spectrum of the optical detector: `MS:1000804` and its children emission and absorption.
const OPTICAL: [&str; 3] = ["MS:1000804", "MS:1000805", "MS:1000806"];

fn push(rows: &mut Rows, a: u64, b: u64, h: &[u8]) {
    // a header is nearly always valid UTF-8: the plain check first, the lossy copy only for a damaged one
    match std::str::from_utf8(h) {
        Ok(text) => rows.spectrum(a, b, text),
        Err(_) => rows.spectrum(a, b, &String::from_utf8_lossy(h)),
    }
}

/// Reads the headers of the spectra whose offsets the file lists: the end of the last spectrum, or `None` when it cannot be found.
fn read_listed<R: ReadAt>(
    src: &mut Source<'_, R>,
    offs: &[u64],
    rows: &mut Rows,
) -> Result<Option<u64>> {
    let size = src.size;
    let mut last_end = 0u64;
    if let Some(last) = listed_check::end_tag(src, *offs.last().unwrap())? {
        let limits: Vec<u64> = offs[1..]
            .iter()
            .copied()
            .chain(std::iter::once(last))
            .collect();
        // the start of the next header, read together with the tail of the spectrum before it (each read is a call into OPFS on the site)
        let mut ahead: Vec<u8> = Vec::new();
        let mut first = None;
        if listed_check::one_before(src, offs[0])? {
            return Ok(None);
        }
        for (i, (&a, &limit)) in offs.iter().zip(&limits).enumerate() {
            let mut n: u64 = 4096;
            let mut pre = Some(std::mem::take(&mut ahead));
            let (chunk, c) = loop {
                let end = (a + n).min(limit);
                let want = (end.min(size) - a) as usize;
                let chunk = match pre.take() {
                    Some(mut p) if !p.is_empty() && p.len() >= want => {
                        p.truncate(want);
                        p
                    }
                    _ => src.read(a, end)?,
                };
                let c = find(&chunk, b"<binaryDataArrayList");
                if c.is_some() || a + n >= limit {
                    break (chunk, c);
                }
                if n >= 1 << 20 {
                    return Ok(None); // the walk handles long headers within its budget
                }
                n *= 4;
            };
            let b = match c {
                None => {
                    let Some((_, end)) = source::spectrum_end(&chunk) else {
                        return Ok(None);
                    };
                    a + end as u64
                }
                Some(_) => {
                    let from = limit.saturating_sub(64).max(a);
                    // `limit` is where the next spectrum starts
                    let more = offs
                        .get(i + 1)
                        .map_or(0, |_| 4096.min(limits[i + 1] - limit));
                    let mut blk = src.read(from, limit + more)?;
                    let cut = blk.len().min((limit - from) as usize);
                    ahead = blk.split_off(cut);
                    let Some(end) = listed_check::tail_end(&blk) else {
                        return Ok(None);
                    };
                    from + end as u64
                }
            };
            if listed_check::skipped(&mut first, i, &chunk) {
                return Ok(None);
            }
            push(rows, a, b, &chunk[..c.unwrap_or(chunk.len())]);
            last_end = b;
        }
        return Ok((!listed_check::more_after(src, last_end)?).then_some(last_end));
    }
    Ok(None)
}

/// Finds the spectra by walking the file (no list of offsets); the estimate of the table is made every `EVERY` scans. Returns the end of the last one.
fn read_walked<R: ReadAt>(
    src: &mut Source<'_, R>,
    rows: &mut Rows,
    budget: Option<&MemBudget>,
) -> Result<u64> {
    let size = src.size;
    let mut last_end = 0u64;
    let mut pos = 0u64;
    let mut buf: Vec<u8> = Vec::new();
    let mut buf_off = 0u64;
    while let Some(a) = src.next_markup(&mut buf, &mut buf_off, pos, None)? {
        if let Some(b) = budget {
            estimate::check_walk(b, rows.len(), a, size)?;
        }
        let mut from = (a - buf_off) as usize;
        let mut end = source::spectrum_end(&buf[from..]);
        if end.is_none() && from > 0 && buf_off + (buf.len() as u64) < size {
            // Start the next block at this scan so its successors share the read.
            let old = std::mem::replace(&mut buf, src.read(a, a + (1 << 20))?);
            src.give(old);
            (buf_off, from) = (a, 0);
            end = source::spectrum_end(&buf);
        }
        let chunk = &buf[from..];
        let b = if let Some((p, after)) = end {
            let hdr_end = find(&chunk[..p], b"<binaryDataArrayList").unwrap_or(p);
            push(rows, a, a + after as u64, &chunk[..hdr_end]);
            a + after as u64
        } else {
            let (close, end) = match src.close_span(a + 1, source::SPECTRUM_END)? {
                Some(span) => span,
                // the last spectrum lost its end tag: it ends with the list, and a file cut inside it does not count it
                None => match src.close_span(a, b"</spectrumList")? {
                    Some((list, _)) => (list, list),
                    None => break,
                },
            };
            if let Some(h) = source::closing(chunk, b"<binaryDataArrayList") {
                push(rows, a, end, &chunk[..h]);
            } else {
                // A block boundary in the header: locate the binary section
                // without growing a buffer over the rest of the spectrum.
                let mut header = Source {
                    r: &mut *src.r,
                    size: close,
                    spare: Vec::new(),
                };
                let mut off = a;
                let stop = header
                    .next_markup(&mut Vec::new(), &mut off, a, Some(b"<binaryDataArrayList"))?
                    .unwrap_or(close);
                if let Some(b) = budget {
                    let bytes = usize::try_from(stop - a).unwrap_or(usize::MAX);
                    let need = estimate::table_bytes(rows.len()).saturating_add(bytes);
                    if need > b.left() {
                        return Err(crate::budget::refusal("table", need, b.left()));
                    }
                }
                push(rows, a, end, &src.read(a, stop)?);
            }
            end
        };
        last_end = b;
        pos = b;
    }
    Ok(last_end)
}

/// Reads the scan table of an mzML of `size` bytes.
pub fn read<R: ReadAt>(r: &mut R, size: u64) -> Result<Table> {
    read_in(r, size, None)
}

/// `read` as the headers are written, without the two looks at the peaks (`undeclared`): for a reader that only takes the spans and the header fields; with what it lost.
pub fn read_written<R: ReadAt>(r: &mut R, size: u64) -> Result<Counted> {
    let mut src = Source {
        r,
        size,
        spare: Vec::new(),
    };
    counted(&mut src, None)
}

/// `read` that refuses in order (`error.memoryBudget`, phase `table`) when the rows would not fit in `budget`: the estimate (`stima`) is made from the
/// count of the spectra in the index of offsets before the first row is kept, or from the progress of the walk when the file has no index.
pub fn read_in<R: ReadAt>(r: &mut R, size: u64, budget: Option<&MemBudget>) -> Result<Table> {
    Ok(read_counted(r, size, budget)?.0)
}

pub type Counted = (Table, crate::readers::Losses);

/// Preserve the reason for a short count for both immediate and deferred upload metadata.
pub(crate) fn read_counted<R: ReadAt>(
    r: &mut R,
    size: u64,
    budget: Option<&MemBudget>,
) -> Result<Counted> {
    let mut src = Source {
        r,
        size,
        spare: Vec::new(),
    };
    let (mut table, losses) = counted(&mut src, budget)?;
    undeclared::mark_lock_mass(&mut src, &mut table);
    undeclared::name_functions(&mut table.rows);
    resolution::from_data(&mut src, &mut table);
    Ok((table, losses))
}

/// The table of the headers alone, and what the read lost.
fn counted<R: ReadAt>(src: &mut Source<'_, R>, budget: Option<&MemBudget>) -> Result<Counted> {
    let size = src.size;
    let mut rows = Rows::with(read_head(src)?);

    // the spans of the spectra
    let offs = src.offsets()?;
    if let Some(o) = &offs {
        if let Some(b) = budget {
            estimate::check_table(b, o.len())?;
        }
        rows.reserve(o.len());
    }
    // each header becomes its row as soon as it is read: keeping the headers of every spectrum (about 1.5 KB each) would hold hundreds of MB
    let listed = match &offs {
        Some(o) => read_listed(src, o, &mut rows)?,
        None => None,
    };
    let last_end = match listed {
        Some(e) => e,
        None => {
            // a list set aside (`listed_check`) may have filled rows already
            if offs.is_some() {
                rows = Rows::with(read_head(src)?);
            }
            read_walked(src, &mut rows, budget)?
        }
    };
    // the tail follows the last complete spectrum: the headers it holds go to the index (`chromlist`), and the table counts them
    let mut chroms = crate::mzmlhead::Mzml::new(&mut *src.r, size).chromatograms(last_end)?;
    let (n, odd) = (chroms.len(), rows.odd_rows());
    chroms.extend(rows.uv_total(&chroms));
    let (table, damaged) = finished(rows.finish(n, Some(chroms)));
    let read = table.rows.len();
    let cause = if read < table.declared && src.mzml_closed(last_end)? {
        crate::mzml::FEWER
    } else {
        crate::readers::TRUNCATED
    };
    let losses = crate::readers::Losses::of(table.declared, read, cause)
        .with_damaged(damaged + odd, 0)
        .with_no_times(table.no_times);
    Ok((table, losses))
}

/// A NaN or infinite retention time or TIC of a row reads 0 and the row is counted (`readers::SPECTRUM_DAMAGED`): a damaged header is flagged, never a
/// refusal of the file, and the NaN never reaches the index, the TIC or the charts (the parser reads the spectrum's own RT the same way).
fn finished(mut t: Table) -> (Table, usize) {
    let mut bad = 0;
    for r in t.rows.iter_mut() {
        if !(r.rt.is_finite() && r.tic.is_finite()) {
            bad += 1;
            for x in [&mut r.rt, &mut r.tic] {
                if !x.is_finite() {
                    *x = 0.0;
                }
            }
        }
    }
    (t, bad)
}

#[cfg(test)]
mod tests_header;
#[cfg(test)]
mod tests_listed;
#[cfg(test)]
pub(crate) mod tests_undeclared;
#[cfg(test)]
mod tests_variants;
#[cfg(test)]
mod tests_walk;
#[cfg(test)]
mod tests_window;
