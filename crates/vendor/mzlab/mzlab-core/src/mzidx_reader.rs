//! The `.mzidx` of a vendor file set (`docs/agenti/mzidx.md`, version 3 with `READER_FLAG`), straight from a `Lettore`, with no mzML written and read again:
//! the rows are the ones `scantable` reads from the header of each spectrum as `readers_mzml::write` would write it (built from the scan itself,
//! with no text), and the spectra given to the builder are the ones the mzML would give back. Only the first two columns of a row change:
//! the `Posizione` of the scan in the members of the set and its number `k` in `Lettore::index`.

use crate::error::Result;
use crate::mzidx::First;
use crate::mzidx_spill::Spill;
use crate::mzml::Spectrum;
use crate::mzmlwrite::{self, MzmlWriter};
use crate::readers::{Reader, ScanEntry, Skips};
use crate::readers_centroids::Centroidato;
use crate::readers_mzml;
use crate::scantable::{Rows, Table, Where};

/// Scan `k` of sample `c` as the mzML written by `readers_mzml::write` reads back: the arrays cut to the shorter of m/z and intensity; a scan whose
/// data do not decode has no points, as the mzML writes it (`readers::Skips`).
pub(crate) fn spettro(l: &mut dyn Reader, c: usize, k: usize) -> Result<Spectrum> {
    let s = l.scan(c, k);
    cut(Skips::default().take(l, (c, k), s)?)
}

/// The arrays of `s` cut to the shorter of m/z and intensity.
pub(crate) fn cut(mut s: Spectrum) -> Result<Spectrum> {
    let n =
        s.mz.len()
            .min(s.wide.as_ref().map_or(s.intensity.len(), Vec::len));
    s.mz.truncate(n);
    s.intensity.truncate(n);
    if let Some(w) = s.wide.as_mut() {
        w.truncate(n);
    }
    Ok(s)
}

/// The scan table of sample `c`: every scan is decoded once and its row is built from the scan itself (`Rows::lettore`), the row that `Rows::spectrum`
/// reads from the header text `mzmlwrite::spectrum_head` would write. A scan whose extras say more than that row (precursors and cvParams of
/// `precursori`, accessions in ids, filters or userParams) gets the header as `spechead` would read it, built with no text
/// (`mzmlwrite::spectrum_terms`); the writer is only used for a scan with a text it would escape or replace.
/// `n_chromatograms` counts, as in the mzML, the chromatograms the writer writes (a kind it knows, at least one point); for an mzML input, every declared trace.
pub fn righe(l: &mut dyn Reader, c: usize) -> Result<Table> {
    table(l, c, None)
}

/// The table and pass 1 of the `.mzidx` builder in one decoding of the scans: what `righe` gives and the groups `mzidx::build_after` needs.
pub(crate) fn rows_before<'a>(
    l: &mut dyn Reader,
    c: usize,
    budget: usize,
    spill: Option<&'a mut dyn Spill>,
) -> Result<(Table, First<'a>)> {
    let mut before = First::new(budget, spill);
    let t = table(l, c, Some(&mut before))?;
    Ok((t, before))
}

fn table(l: &mut dyn Reader, c: usize, mut before: Option<&mut First<'_>>) -> Result<Table> {
    let mut rows = empty_rows(l, c)?;
    let n = l.index(c)?.len();
    let mut skips = Skips::default();
    for k in 0..n {
        let s = l.scan(c, k);
        let s = cut(skips.take(l, (c, k), s)?)?;
        row(&mut rows, l, (c, k), &s, before.as_deref_mut())?;
    }
    skips.end(n)?;
    Ok(rows.finish(chromatograms_written(l, c)?, None))
}

/// The rows of a table with no scan yet, from the header of the reader, with room for all of them: a list that doubles holds the old and the new one together.
pub(crate) fn empty_rows(l: &mut dyn Reader, c: usize) -> Result<Rows> {
    let mut rows = rows_of_header(&readers_mzml::table_header(l, c)?)?;
    rows.reserve(l.index(c)?.len());
    Ok(rows)
}

/// `empty_rows` from a header already read (`readerxic::Walker` keeps it: one read of the header, one empty table per piece).
pub(crate) fn rows_of_header(h: &crate::mzmlwrite::Header) -> Result<Rows> {
    Ok(match Rows::da_testata(h) {
        Some(r) => r,
        None => Rows::from_head(&MzmlWriter::new(Vec::new(), h)?.finish()?),
    })
}

/// The row of scan `k` (`s`), and the scan given to the groups of the builder.
pub(crate) fn row(
    rows: &mut Rows,
    l: &mut dyn Reader,
    (c, k): (usize, usize),
    s: &Spectrum,
    before: Option<&mut First<'_>>,
) -> Result<()> {
    // what the writer asks, less what no row reads (`row_extra`: a Thermo `.raw` gives its totals and precursors only there)
    let extra = l.row_extra(c, k, s);
    row_with(rows, k, s, &extra, before)
}

/// `row` with the extras of the scan already asked of a reader.
fn row_with(
    rows: &mut Rows,
    k: usize,
    s: &Spectrum,
    extra: &crate::mzmlwrite::SpectrumExtra,
    before: Option<&mut First<'_>>,
) -> Result<()> {
    let seen = table_row(rows, k, s, extra);
    match before {
        Some(p) => to_first(p, seen, s),
        None => Ok(()),
    }
}

/// What pass 1 needs of the row of a scan: its level and polarity as `build` reads them from the table, and whether it says high resolution
/// (`Rows::last_hr`; asked of an MS1 row only).
pub(crate) type Seen = (u8, i8, Option<bool>);

/// The row of scan `k` added to `rows`.
pub(crate) fn table_row(
    rows: &mut Rows,
    k: usize,
    s: &Spectrum,
    extra: &crate::mzmlwrite::SpectrumExtra,
) -> Seen {
    add_row(rows, s, extra, &prepare(k, s, extra))
}

/// What a row is built from, made with no table at hand (`mzidx_par`: on the thread that decoded the scan).
pub(crate) enum Prep {
    /// The scan itself (`Rows::reader`) and the total `spectrum_head` writes: the maker's, else the sum of the points.
    Direct(f64),
    /// The header as its text would be read, with no text.
    Terms(Box<crate::spechead::Head>),
    /// The text, for a scan whose strings the writer would change.
    Text(String),
}

/// `Prep` of scan `k`.
pub(crate) fn prepare(k: usize, s: &Spectrum, extra: &crate::mzmlwrite::SpectrumExtra) -> Prep {
    if crate::scantable::extra_inerte(s, extra) {
        let tic = extra
            .tic
            .unwrap_or_else(|| (0..s.mz.len()).map(|i| s.intensity_f64(i)).sum());
        return Prep::Direct(tic);
    }
    match mzmlwrite::spectrum_terms(k, s, extra) {
        Some(h) => Prep::Terms(Box::new(h)),
        None => Prep::Text(mzmlwrite::spectrum_head(k, s, extra)),
    }
}

/// The row `prep` makes, added to `rows`.
pub(crate) fn add_row(
    rows: &mut Rows,
    s: &Spectrum,
    extra: &crate::mzmlwrite::SpectrumExtra,
    prep: &Prep,
) -> Seen {
    match prep {
        Prep::Direct(tic) => {
            rows.reader(s, extra, *tic);
        }
        Prep::Terms(h) => rows.parsed(0, 0, h),
        Prep::Text(t) => rows.spectrum(0, 0, t),
    }
    let (level, pol) = rows.last().unwrap_or((s.level, 0));
    (level, pol, (level == 1).then(|| rows.last_hr()))
}

/// Scan `s` given to the groups of pass 1, with what its row says.
pub(crate) fn to_first(p: &mut First<'_>, (level, pol, hr): Seen, s: &Spectrum) -> Result<()> {
    if let Some(hr) = hr {
        p.guess(hr);
    }
    p.add(level, pol, s)
}

/// `righe` the long way, the oracle of the tests: every row read from the header text `mzmlwrite::spectrum_head` writes for the whole `scan_extra`.
#[doc(hidden)]
pub fn rows_by_text(l: &mut dyn Reader, c: usize) -> Result<Table> {
    let mut rows = empty_rows(l, c)?;
    let n = l.index(c)?.len();
    let mut skips = Skips::default();
    for k in 0..n {
        let s = l.scan(c, k);
        let s = cut(skips.take(l, (c, k), s)?)?;
        let extra = l.scan_extra(c, k, &s);
        rows.spectrum(0, 0, &mzmlwrite::spectrum_head(k, &s, &extra));
    }
    skips.end(n)?;
    Ok(rows.finish(chromatograms_written(l, c)?, None))
}

pub(crate) fn chromatograms_written(l: &mut dyn Reader, c: usize) -> Result<usize> {
    use crate::readers::Format::{Altro, Mzml};
    let all = l.chromatograms(c)?;
    if l.format() == Mzml {
        return Ok(all.len());
    }
    // every trace is read: a damaged one is left out and counted in `Reader::losses`, as the conversion does
    let mut n = 0;
    for v in &all {
        match l.chromatogram(c, &v.id) {
            Ok(t) => n += usize::from(!t.time.is_empty()),
            Err(e) if crate::readers::damages_one(&e) => {}
            Err(e) => return Err(e),
        }
    }
    // an mzML declares its traces, empty ones too, and the index says what the file holds; a vendor reader may list a trace it has no points for
    // (a SIM ion that is absent), which the writer leaves out
    let declared = matches!(l.format(), Altro("mzml-numpress"));
    Ok(if declared { all.len() } else { n })
}

/// The two tables of a sample (the scans as the file has them, and as centroids) and pass 1 of the two `.mzidx` builders, from ONE decoding of the scans:
/// every scan is decoded by the reader beneath `l` and `l` centroids that same scan.
pub(crate) fn rows_before_double(
    l: &mut Centroidato,
    c: usize,
    before: &mut First<'_>,
    first_cen: &mut First<'_>,
) -> Result<(Table, Table)> {
    let mut rows = empty_rows(l.simple(), c)?;
    let mut rows_cen = empty_rows(l, c)?;
    let n = l.index(c)?.len();
    let mut skips = Skips::default();
    for k in 0..n {
        let s = l.grezza(c, k);
        let s = cut(skips.take(l.simple(), (c, k), s)?)?;
        row(&mut rows, l.simple(), (c, k), &s, Some(&mut *before))?;
        drop(s);
        let s = spettro(l, c, k)?;
        row(&mut rows_cen, l, (c, k), &s, Some(&mut *first_cen))?;
    }
    skips.end(n)?;
    let ncr = chromatograms_written(l.simple(), c)?;
    Ok((rows.finish(ncr, None), rows_cen.finish(ncr, None)))
}

/// The rows of a vendor-file index: `[membro, offset, length]` (or `null` when the reader gives no position) and `k` in place of `start, end`.
pub fn rows_json(t: &mut Table, entries: &[ScanEntry]) -> String {
    for (k, r) in t.rows.iter_mut().enumerate() {
        r.at = Some(place(k, entries));
    }
    t.rows_json()
}

/// `rows_json` written straight to `out` from `off`, each row freed as it goes: the text of a run of a million scans never stands in memory. Returns its length.
pub(crate) fn write_rows(
    t: &mut Table,
    entries: &[ScanEntry],
    out: &mut dyn crate::mzidx::Output,
    off: u64,
) -> Result<u64> {
    let mut to = off;
    t.drain_pieces(&mut |k| Some(place(k, entries)), &mut |p| {
        out.write_at(to, p.as_bytes())?;
        to += p.len() as u64;
        Ok(())
    })?;
    Ok(to - off)
}

fn place(k: usize, entries: &[ScanEntry]) -> Box<Where> {
    Box::new(Where {
        k,
        position: entries.get(k).and_then(|v| v.position),
    })
}
