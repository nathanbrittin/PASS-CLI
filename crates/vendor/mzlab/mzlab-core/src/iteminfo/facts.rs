//! The facts that only the mzML header and its chromatograms hold: instrument, SRM transitions, PDA, analog traces.

use crate::error::Result;
use crate::idxread::ReadAt;

/// What only the mzML header / chromatogram list say.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Facts {
    pub instrument: String,
    pub n_chromatograms: i64,
    pub srm: usize,
    pub pda: bool,
    /// First optical trace when no wavelength matrix backs it. Kept separate
    /// so the legacy PDA and additional detector lists retain their order.
    pub single_uv: Option<Analog>,
    /// (first, last time, points) of the PDA trace; `None` without a PDA.
    pub pda_rt: Option<(f64, f64, i64)>,
    /// "positive" | "negative" | "mixed" | "unknown", read from the header (used when a file has no scans).
    pub header_polarity: String,
    /// (min, max) retention time over the SRM chromatograms.
    pub srm_rt: Option<(f64, f64)>,
    /// The same of each SRM chromatogram, in the order of the file (a scheduled transition covers only its window); `None` for an empty one.
    pub srm_windows: Vec<Option<(f64, f64)>>,
    /// The non-MS traces that are not the PDA (pressure, flow...): chromatogram index, kind, id, unit, first and last time, points.
    pub analog: Vec<Analog>,
    /// Number of non-MS / additional PDA channels dropped because decoding failed.
    pub analog_skipped: usize,
    /// The `.raw` method the file carries (`method/1` in the `<run>` of a converted `.raw`) has an LC part (`None`: no `.raw` method).
    pub lc: Option<bool>,
    /// The unit (`k0`, `ms` or ``) of the ion mobility arrays of the first spectrum, when it has any (`Mzml::mobility_kind`).
    pub ims: Option<&'static str>,
    /// The header names an electron ionisation source (`ei.rs`).
    pub ei: bool,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Analog {
    pub i: i64,
    pub kind: String,
    pub id: String,
    pub unit: String,
    pub t0: f64,
    pub t1: f64,
    pub n: i64,
}

/// The total ion trace of a run with no scan and no transition: nothing else draws it, so it is listed with the detector traces. A total beside optical
/// spectra is their sum, and the UV trace already shows it.
pub(crate) fn total_alone(chroms: &[crate::mzmlhead::Chrom], scanless: bool) -> Option<usize> {
    let drawn = |c: &crate::mzmlhead::Chrom| c.kind == "srm" || c.sums_spectra();
    let bare = scanless && !chroms.iter().any(drawn);
    let total = chroms.iter().find(|c| c.kind == "tic");
    total.filter(|_| bare).map(|c| c.index)
}

/// Whether the file has no scan, when no index says it: the scans of a vendor file have no place in an mzML (`scans_end` is 0), its reader counts them.
pub(crate) fn scanless<M: ReadAt>(
    m: &mut crate::mzmlhead::Mzml<M>,
    scans_end: u64,
) -> Result<bool> {
    Ok(scans_end == 0
        && match m.r.reader() {
            Some((l, c)) => l.index(c)?.is_empty(),
            None => true,
        })
}

/// The `Facts` of a file, read from its mzML: instrument, chromatograms (SRM, PDA, analog traces). `need_mrm` also reads what a file without
/// scans needs (the polarity of the header and the retention-time range of the SRM chromatograms): it can mean reading a whole small file.
pub fn facts_from<M: ReadAt>(
    m: &mut crate::mzmlhead::Mzml<M>,
    scans_end: u64,
    n_chromatograms: i64,
    need_mrm: bool,
) -> Result<Facts> {
    let chroms = m.chromatograms(scans_end)?;
    let none = scanless(m, scans_end)?;
    facts_with(m, &chroms, (scans_end, none), n_chromatograms, need_mrm)
}

fn has_matrix<M: ReadAt>(
    m: &mut crate::mzmlhead::Mzml<M>,
    c: &crate::mzmlhead::Chrom,
) -> Result<bool> {
    #[cfg(any(not(target_family = "wasm"), feature = "uv-out", feature = "mappa-dad"))]
    if let Some((reader, sample)) = m.r.reader() {
        return Ok(reader.dad_data(sample)?.is_some());
    }
    // The embedded matrix is identified by its array header. Do not inflate
    // the matrix just to list the channels.
    let bytes = m.read(c.start, c.end)?;
    let groups = m.groups_of(&bytes)?;
    let head = crate::spechead::parse(&crate::mzmlhead::text(&bytes), &groups);
    if head.is_some_and(|h| {
        h.arrays
            .iter()
            .any(|a| a.terms.0.iter().any(|t| t.value == "dad_matrix"))
    }) {
        return Ok(true);
    }
    // Standard mzML may instead store the wavelengths in optical spectra
    // alongside a separate 1D chromatogram.
    #[cfg(feature = "mappa-dad")]
    {
        Ok(m.dad_memo()?.is_some())
    }
    #[cfg(not(feature = "mappa-dad"))]
    Ok(false)
}

/// A single wavelength has an independent trace, even in the first position.
fn first_uv<M: ReadAt>(
    m: &mut crate::mzmlhead::Mzml<M>,
    chroms: &[crate::mzmlhead::Chrom],
    f: &mut Facts,
) -> Result<()> {
    use crate::json::round;
    if let Some(c) = chroms.iter().find(|c| c.kind == "pda") {
        let mut t = Vec::new();
        let span = if c.sums_spectra() {
            Some(m.uv_span(c)?)
        } else {
            m.chromatograms_times(&[c], |x| t = x)?;
            crate::itemroutes::rt_bounds(&t).map(|(a, b)| (a, b, t.len() as i64))
        };
        f.pda_rt = span.map(|(a, b, n)| (round(a, 4), round(b, 4), n));
        if let Some((t0, t1, n)) = f.pda_rt
            && !c.sums_spectra()
            && !has_matrix(m, c)?
        {
            f.single_uv = Some(Analog {
                i: c.index as i64,
                kind: c.kind.clone(),
                id: c.id.clone(),
                unit: m.chromatogram_unit(c)?,
                t0,
                t1,
                n,
            });
        }
    }
    Ok(())
}

/// `facts_from` over the chromatogram list already read; `scanless`: the file has no scan.
pub(crate) fn facts_with<M: ReadAt>(
    m: &mut crate::mzmlhead::Mzml<M>,
    chroms: &[crate::mzmlhead::Chrom],
    (scans_end, scanless): (u64, bool),
    n_chromatograms: i64,
    need_mrm: bool,
) -> Result<Facts> {
    use crate::json::round;
    let head = m.metadata()?;
    let mut f = Facts {
        ei: crate::ei::in_components(&head.components),
        instrument: head.instrument,
        n_chromatograms,
        srm: chroms.iter().filter(|c| c.kind == "srm").count(),
        pda: chroms.iter().any(|c| c.kind == "pda"),
        ..Default::default()
    };
    first_uv(m, chroms, &mut f)?;
    let first_pda = chroms.iter().find(|c| c.kind == "pda").map(|c| c.index);
    let total = total_alone(chroms, scanless);
    for c in chroms.iter().filter(|c| {
        matches!(c.kind.as_str(), "pressure" | "analog")
            || (c.kind == "pda" && Some(c.index) != first_pda)
            || Some(c.index) == total
    }) {
        let (t, y) = match m.chromatogram(c) {
            Ok(p) => p,
            Err(e) if crate::readers::damages_one(&e) => {
                f.analog_skipped += 1;
                continue;
            }
            Err(e) => return Err(e),
        };
        let is_total = Some(c.index) == total;
        if is_total && y.iter().all(|v| *v == 0.0) {
            continue;
        }
        if let Some((a, b)) = crate::itemroutes::rt_bounds(&t) {
            f.analog.push(Analog {
                i: c.index as i64,
                kind: if is_total { "analog" } else { c.kind.as_str() }.into(),
                id: c.id.clone(),
                unit: m.chromatogram_unit(c)?,
                t0: round(a, 4),
                t1: round(b, 4),
                n: t.len() as i64,
            });
        }
    }
    f.lc = crate::infusion::raw_lc(m)?;
    f.ims = crate::mzmlhead::mobility_kind(m)?;
    // a file read as it is has no mzML text for its arrays: its first scan says it
    #[cfg(feature = "mobility")]
    if let Some((l, c)) = m.r.reader()
        && matches!(
            l.format().id(),
            "mzpeak"
                | "mzml-numpress"
                | "mzmlb"
                | "imzml"
                | "bruker-tdf"
                | "agilent-d"
                | "uimf"
                | "waters-raw"
                | "mbi"
        )
    {
        f.ims = crate::source::point_mobility(l, c).unwrap_or(None);
    }
    if need_mrm {
        add_mrm(m, chroms, scans_end, &mut f)?;
    }
    Ok(f)
}

/// The part of `facts_from` that `need_mrm` asks for.
pub(crate) fn add_mrm<M: ReadAt>(
    m: &mut crate::mzmlhead::Mzml<M>,
    chroms: &[crate::mzmlhead::Chrom],
    scans_end: u64,
    f: &mut Facts,
) -> Result<()> {
    // The header polarity and the RT range of the SRM traces matter only for a file without scans or with SRM parts: reading a whole file (up to 256 MB) for them is
    // refused as `error.memoryBudget` for a big profile file (HRMS), and a file with scans and no SRM never shows them.
    if scans_end == 0 || f.srm > 0 {
        f.header_polarity = m.header_polarity()?;
        let (mut lo, mut hi): (Option<f64>, Option<f64>) = (None, None);
        let srm: Vec<_> = chroms.iter().filter(|c| c.kind == "srm").collect();
        m.chromatograms_times(&srm, |t| {
            if t.is_empty() {
                f.srm_windows.push(None);
            } else {
                // Ascending times (the norm) make the ends the extremes; anything else (descending, NaN) keeps the fold.
                let (a, b) = if t.windows(2).all(|w| w[0] <= w[1]) {
                    (t[0], t[t.len() - 1])
                } else {
                    (
                        t.iter().copied().fold(f64::INFINITY, f64::min),
                        t.iter().copied().fold(f64::NEG_INFINITY, f64::max),
                    )
                };
                f.srm_windows.push(Some((a, b)));
                lo = Some(lo.map_or(a, |x| x.min(a)));
                hi = Some(hi.map_or(b, |x| x.max(b)));
            }
        })?;
        f.srm_rt = lo.zip(hi);
    }
    Ok(())
}
