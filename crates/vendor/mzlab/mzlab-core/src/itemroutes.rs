//! The routes of one open item that read what the mzML says about its acquisition: `Item.method`, `Item.analog`, the PDA trace and the delay between the PDA and the
//! mass spectrometer (`/api/method`, `/api/analog`, `/api/chrom?kind=pda`, `/api/delay`; `mzlab/explore.py` and `mzlab/app.py`). A high-resolution item also carries
//! `scan_params` (`scanparams.rs`).

use crate::analog::{analog_json, detector_delay};
use crate::error::{Error, Result};
use crate::idxread::{Index, ReadAt, Scan};
use crate::iteminfo::{file_parts, matches, Part};
use crate::json::{round, Out};
use crate::mzmlhead::{Chrom, Mzml};
use crate::routes::Routes;
#[cfg(feature = "mappa-dad")]
use crate::wiff::dad_map::dad_to_map_json;
#[cfg(feature = "mappa-dad")]
use crate::wiff::dad_uv::{dad_propose_json, dad_spectrum_json, dad_wavelength_json};

/// The scans of the item `file` (`name` or `name#tag`): the experiment of a mixed file, else all.
fn item_scans<'a, R: ReadAt>(idx: &'a Index<R>, chroms: &[Chrom], file: &str) -> (Option<Part>, Vec<&'a Scan>) {
    let part = file.split_once('#').and_then(|(_, tag)| file_parts(&idx.scans, chroms.iter().any(|c| c.kind == "srm")).into_iter().find(|p| p.tag == tag));
    let sc = idx.scans.iter().filter(|s| matches(s, part.as_ref())).collect();
    (part, sc)
}

fn median(v: &mut [f64]) -> f64 {
    crate::signal::median_or_in(v, f64::NAN)
}

/// The value of the first `<cvParam accession="acc" ... value="...">` of a scan header (`_cv` of `reader/mzml.py`).
pub(crate) fn cv_value(h: &str, acc: &str) -> Option<String> {
    let key = format!("accession=\"{acc}\"");
    let mut from = 0;
    while let Some(p) = h[from..].find(&key) {
        let rest = &h[from + p + key.len()..];
        let tag = &rest[..rest.find('>').unwrap_or(rest.len())];
        if let Some(v) = tag.find("value=\"") {
            let t = &tag[v + 7..];
            return t.find('"').map(|e| t[..e].to_string());
        }
        from += p + 1;
    }
    None
}

/// `Run.scan_window`: (lowest, highest) m/z of the scan windows of the first 50 scans.
fn scan_window<R: ReadAt, M: ReadAt>(idx: &Index<R>, mzml: &mut M) -> Result<Option<(f64, f64)>> {
    let mut win: Option<(f64, f64)> = None;
    for s in idx.scans.iter().take(50) {
        let h = crate::source::scan_text(mzml, s)?;
        let (Some(a), Some(z)) = (cv_value(&h, "MS:1000501").filter(|v| !v.is_empty()), cv_value(&h, "MS:1000500").filter(|v| !v.is_empty())) else { continue };
        let (Ok(a), Ok(z)) = (a.trim().parse::<f64>(), z.trim().parse::<f64>()) else { continue };
        win = Some(win.map_or((a, z), |(lo, hi)| (lo.min(a), hi.max(z))));
    }
    Ok(win)
}

fn polarity_of(sc: &[&Scan]) -> &'static str {
    let mut pols: Vec<i8> = sc.iter().map(|s| s.polarity).filter(|p| *p != 0).collect();
    crate::sortc::slice_ord(&mut pols);
    pols.dedup();
    match pols.as_slice() {
        [1] => "positive",
        [-1] => "negative",
        [] => "unknown",
        _ => "mixed",
    }
}

/// Retention-time span across PDA and analog/pressure facts when MS scans are empty.
pub(crate) fn chrom_rt(f: &crate::iteminfo::Facts) -> Option<(f64, f64)> {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    if let Some((a, b, _)) = f.pda_rt { lo = lo.min(a); hi = hi.max(b); }
    for a in &f.analog { lo = lo.min(a.t0); hi = hi.max(a.t1); }
    lo.is_finite().then_some((lo, hi))
}

/// Writes the `"analog":[...]` (and `"analog_skipped"` when nonzero) fields of `/api/info`.
pub(crate) fn write_analog_json(o: &mut Out, facts: &crate::iteminfo::Facts) {
    o.raw(",\"analog\":[");
    for (i, a) in facts.analog.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" }).raw("{\"i\":").int(a.i).raw(",\"kind\":").str(&a.kind)
            .raw(",\"id\":").str(&a.id).raw(",\"unit\":").str(&a.unit)
            .raw(",\"rt_min\":").num(a.t0).raw(",\"rt_max\":").num(a.t1).raw(",\"n\":").int(a.n).raw("}");
    }
    o.raw("]");
    if facts.analog_skipped > 0 { o.raw(",\"analog_skipped\":").int(facts.analog_skipped as i64); }
}

/// (min, max) time of a trace: ends when ascending (the norm), fold otherwise.
pub(crate) fn rt_bounds(t: &[f64]) -> Option<(f64, f64)> {
    if t.is_empty() { return None; }
    Some(if t.windows(2).all(|w| w[0] <= w[1]) { (t[0], t[t.len() - 1]) } else { (t.iter().copied().fold(f64::INFINITY, f64::min), t.iter().copied().fold(f64::NEG_INFINITY, f64::max)) })
}

fn empty_chrom_rt<M: ReadAt>(m: &mut Mzml<M>, chroms: &[Chrom]) -> Result<(f64, f64)> {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let total = crate::iteminfo::total_alone(chroms, true);
    for c in chroms.iter().filter(|c| matches!(c.kind.as_str(), "pda" | "pressure" | "analog") || Some(c.index) == total) {
        let span = if c.sums_spectra() {
            m.uv_span(c).map(|(a, b, _)| Some((a, b)))
        } else {
            m.chromatogram(c).map(|(t, _)| rt_bounds(&t))
        };
        let span = match span { Ok(s) => s, Err(e) if crate::readers::damages_one(&e) => None, Err(e) => return Err(e) };
        if let Some((a, b)) = span { lo = lo.min(round(a, 4)); hi = hi.max(round(b, 4)); }
    }
    Ok(if lo.is_finite() { (lo, hi) } else { (0.0, 0.0) })
}

/// Whether a run without scans draws its total trace: one with no point above zero says nothing.
fn total_drawn<M: ReadAt>(m: &mut Mzml<M>, chroms: &[Chrom]) -> Result<bool> {
    let Some(c) = crate::iteminfo::total_alone(chroms, true).and_then(|i| chroms.iter().find(|c| c.index == i)) else { return Ok(false) };
    match m.chromatogram(c) {
        Ok((_, y)) => Ok(y.iter().any(|v| *v != 0.0)),
        Err(e) if crate::readers::damages_one(&e) => Ok(false),
        Err(e) => Err(e),
    }
}

/// `Item.method()` of a low-resolution item: how the data were acquired, as far as the mzML tells. `file` is the name of the item (with `#tag` for a part).
pub fn item_method<R: ReadAt, M: ReadAt>(idx: &Index<R>, m: &mut Mzml<M>, file: &str) -> Result<String> {
    let chroms = idx.layout.chromatograms(m, idx.scans.last().map_or(0, |s| s.end))?;
    let (part, sc) = item_scans(idx, &chroms, file);
    let n1 = idx.scans.iter().filter(|s| s.level == 1).count();
    let kind = match &part {
        Some(p) => match p.mode {
            "ms1" => "full",
            "ms2" => "ms2",
            _ => "mrm",
        },
        None if idx.scans.len() > n1 => "ms2",
        None if n1 > 0 => "full",
        None if chroms.iter().any(|c| c.kind == "srm") => "mrm",
        None if chroms.iter().any(|c| c.kind == "pda") => "pda",
        None if chroms.iter().any(|c| c.kind == "pressure" || c.kind == "analog") || (idx.scans.is_empty() && total_drawn(m, &chroms)?) => "analog",
        None => "empty",
    };
    let md = m.metadata()?;
    let ms2: Vec<&&Scan> = sc.iter().filter(|s| s.level >= 2).collect();
    // the cycle of the level the page shows: MS1, else the first MSn level (3 in an MS3-only file)
    let shown = if kind == "full" { 1 } else { ms2.iter().map(|s| s.level).min().unwrap_or(2) };
    let rts: Vec<f64> = sc.iter().filter(|s| s.level == shown).map(|s| s.rt).collect();
    let cycle = (rts.len() > 2).then(|| median(&mut rts.windows(2).map(|w| w[1] - w[0]).collect::<Vec<_>>()) * 60.0);
    let polarity = if kind == "mrm" || sc.is_empty() { m.header_polarity()? } else { polarity_of(&sc).to_string() };
    let win = scan_window(idx, &mut m.r)?;
    let mut filters: Vec<&str> = sc.iter().map(|s| s.filter.as_str()).filter(|f| !f.is_empty()).collect();
    crate::sortc::slice_ord(&mut filters);
    filters.dedup();
    let mut precs: Vec<f64> = ms2.iter().filter_map(|s| s.precursor.filter(|p| *p != 0.0)).map(|p| round(p, 2)).collect();
    crate::sortc::by(&mut precs, f64::total_cmp);
    precs.dedup();
    let ces = crate::cespread::energies(ms2.iter().filter_map(|s| s.collision_energy));
    let mut o = Out::default();
    o.raw("{\"file\":").str(file).raw(",\"kind\":").str(kind).raw(",\"instrument\":").str(&md.instrument).raw(",\"serial\":").str(&md.serial);
    o.raw(",\"components\":");
    o.strs(&md.components);
    o.raw(",\"analyzers\":");
    o.strs(&md.analyzers);
    o.raw(",\"source_files\":");
    o.strs(&md.source_files);
    o.raw(",\"software\":");
    o.strs(&md.software);
    let (rt_min, rt_max) = if !sc.is_empty() { (sc.iter().map(|s| s.rt).fold(f64::INFINITY, f64::min), sc.iter().map(|s| s.rt).fold(f64::NEG_INFINITY, f64::max)) } else if matches!(kind, "pda" | "analog") { empty_chrom_rt(m, &chroms)? } else { (0.0, 0.0) };
    o.raw(",\"polarity\":").str(&polarity).raw(",\"scans\":").int(sc.len() as i64);
    o.raw(",\"rt_min\":").num(idx.stated(rt_min)).raw(",\"rt_max\":").num(idx.stated(rt_max));
    o.raw(",\"pda\":").raw(if chroms.iter().any(|c| c.kind == "pda") { "true" } else { "false" }).raw(",\"cycle_s\":").opt(cycle).raw(",\"scan_window\":");
    match win {
        Some((a, b)) => o.raw("[").num(a).raw(",").num(b).raw("]"),
        None => o.raw("null"),
    };
    o.raw(",\"filters\":");
    o.strs(&filters.iter().take(6).map(|s| s.to_string()).collect::<Vec<_>>());
    o.raw(",\"precursors\":").floats(&precs).raw(",\"ce\":").floats(&ces).raw(",\"transitions\":[");
    for (i, c) in chroms.iter().filter(|c| c.kind == "srm").enumerate() {
        o.raw(if i > 0 { ",{\"q1\":" } else { "{\"q1\":" }).opt(c.q1).raw(",\"q3\":").opt(c.q3).raw(",\"ce\":").opt(c.ce).raw(",\"name\":").str(&c.name).raw(",\"dwell\":").opt(c.dwell).raw("}");
    }
    o.raw("]");
    crate::scanparams::write(idx, &mut m.r, &md.instrument, &mut o)?;
    o.raw("}");
    Ok(o.0)
}

/// `/api/analog`: one pressure, analog or UV trace, `n` points at most per extreme (10 to 20000).
pub fn analog<M: ReadAt>(m: &mut Mzml<M>, chroms: &[Chrom], i: i64, n: i64) -> Result<String> {
    analog_points(m, chroms, i, n.clamp(10, 20000) as usize)
}

/// [`analog`] without a ceiling on `n`; 0: every point.
pub fn analog_points<M: ReadAt>(m: &mut Mzml<M>, chroms: &[Chrom], i: i64, n: usize) -> Result<String> {
    let none = || Error::new("err.analog.none").with("i", i);
    let c = chroms.iter().find(|c| c.index as i64 == i && !c.sums_spectra() && matches!(c.kind.as_str(), "pressure" | "analog" | "pda" | "tic")).ok_or_else(none)?;
    let (t, y) = m.chromatogram(c)?;
    if t.is_empty() {
        return Err(none());
    }
    let unit = m.chromatogram_unit(c)?;
    Ok(analog_json(i, &c.kind, &c.id, &unit, &t, &y, n))
}

/// `/api/chrom?kind=pda`: the UV trace of the PDA (own time axis), empty when the file has none.
pub fn pda_trace<M: ReadAt>(m: &mut Mzml<M>, chroms: &[Chrom]) -> Result<String> {
    let (t, y) = match chroms.iter().find(|c| c.kind == "pda") {
        Some(c) => m.uv_trace(c)?,
        None => (vec![], vec![]),
    };
    let mut o = Out::default();
    o.raw("{\"rt\":").rounded(&t, 4).raw(",\"y\":").levels(&y).raw("}");
    Ok(o.0)
}

/// `/api/map?kind=pda`: the 2D DAD optical matrix (retention time vs wavelength) from the native reader when available.
pub fn pda_map<M: ReadAt>(m: &mut Mzml<M>) -> Result<String> {
    if let Some((l, c)) = m.r.reader()
        && let Some(json) = l.dad_map(c)? {
            return Ok(json);
        }
    #[cfg(feature = "mappa-dad")]
    if let Some(d) = m.dad_memo()? {
        return Ok(dad_to_map_json(&d));
    }
    Err(Error::new("err.pda.none"))
}

/// The optical matrix of a file as the engine holds it (native reader, else the mzML matrix); `err.pda.none` when it has none.
#[cfg(feature = "mappa-dad")]
pub fn pda_dad<M: ReadAt>(m: &mut Mzml<M>) -> Result<std::sync::Arc<crate::wiff::dad::DadData>> {
    if let Some((l, c)) = m.r.reader()
        && let Some(d) = l.dad_data(c)? {
            return Ok(std::sync::Arc::new(d));
        }
    m.dad_memo()?.ok_or_else(|| Error::new("err.pda.none"))
}

/// The arguments of `/api/pdasub` as every seam (site, app, CLI) gets them: `view` is `map`, `spectrum` (`a`, `b` = rt0, rt1) or `trace` (`a`, `b` = nm0, nm1); `scale` is `none`, `max`, `tic`, `fit` or a factor; `shift` in minutes, or estimated from the two runs when `auto` is set (on the time window of a `spectrum` view; `wiff::dad_align`).
#[cfg(feature = "dad-analisi")]
pub fn pda_sub_args(view: &str, a: f64, b: f64, scale: &str, shift: f64, auto: bool) -> Result<(crate::wiff::dad_ops::SubOpts, PdaView)> {
    let scale = crate::wiff::dad_ops::Scale::parse(scale).ok_or_else(|| Error::new("err.pda.scale").with("scale", scale))?;
    let view = match view {
        "map" => PdaView::Map,
        "spectrum" => PdaView::Spectrum(a, b),
        "trace" => PdaView::Wavelength(a, b),
        v => return Err(Error::new("err.pda.view").with("view", v)),
    };
    let pad = crate::wiff::dad_align::FOCUS_PAD_MIN;
    let focus = match view {
        PdaView::Spectrum(t0, t1) => Some((t0.min(t1) - pad, t0.max(t1) + pad)),
        _ => None,
    };
    Ok((crate::wiff::dad_ops::SubOpts { scale, shift_min: shift, auto_shift: auto, focus }, view))
}

/// What a subtracted DAD map is asked for: the map, the UV spectrum in a window of time, or the trace in a band of wavelengths.
#[cfg(feature = "dad-analisi")]
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PdaView {
    Map,
    Spectrum(f64, f64),
    Wavelength(f64, f64),
}

/// `/api/pdasub`: file A minus the DAD matrix `b` of another file (`wiff::dad_ops::dad_subtract`), as the same JSON the plain routes give plus `"sub"`, the report of
/// what was aligned, interpolated, dropped and scaled. The matrix of A comes from the engine; `b` from [`pda_dad`] of the other file.
#[cfg(feature = "dad-analisi")]
pub fn pda_subtract<M: ReadAt>(a: &mut Mzml<M>, b: &crate::wiff::dad::DadData, o: &crate::wiff::dad_ops::SubOpts, view: PdaView) -> Result<String> {
    let da = pda_dad(a)?;
    pda_subtract_data(&da, b, o, view)
}

/// [`pda_subtract`] on two matrices already in hand (the CLI, the tests).
#[cfg(feature = "dad-analisi")]
pub fn pda_subtract_data(a: &crate::wiff::dad::DadData, b: &crate::wiff::dad::DadData, o: &crate::wiff::dad_ops::SubOpts, view: PdaView) -> Result<String> {
    let (d, rep) = crate::wiff::dad_ops::dad_subtract(a, b, o)?;
    let body = match view {
        PdaView::Map => Some(dad_to_map_json(&d)),
        PdaView::Spectrum(t0, t1) => dad_spectrum_json(&d, t0, t1),
        PdaView::Wavelength(w0, w1) => dad_wavelength_json(&d, w0, w1),
    }
    .ok_or_else(|| Error::new("err.pda.none"))?;
    let end = body.rfind('}').ok_or_else(|| Error::new("err.pda.none"))?;
    Ok(format!("{},\"sub\":{}}}", &body[..end], rep.to_json()))
}

/// `/api/uvxic`: the trace of the DAD at the wavelengths `nm0`..`nm1`; `err.pda.none` when the file has no optical matrix.
pub fn pda_wavelength<M: ReadAt>(m: &mut Mzml<M>, nm0: f64, nm1: f64) -> Result<String> {
    if let Some((l, c)) = m.r.reader()
        && let Some(json) = l.dad_wavelength(c, nm0, nm1)? {
            return Ok(json);
        }
    #[cfg(feature = "mappa-dad")]
    if let Some(json) = m.dad_memo()?.and_then(|d| dad_wavelength_json(&d, nm0, nm1)) {
        return Ok(json);
    }
    Err(Error::new("err.pda.none"))
}

/// `/api/uvspec`: the UV spectrum of the DAD between `rt0` and `rt1` (minutes); `err.pda.none` when the file has no optical matrix (the `.wiff` of the 3200 with the detector and an mzML with a `dad_matrix` or `MS:1000804` spectra have it).
pub fn pda_spectrum<M: ReadAt>(m: &mut Mzml<M>, rt0: f64, rt1: f64) -> Result<String> {
    if let Some((l, c)) = m.r.reader()
        && let Some(json) = l.dad_spectrum(c, rt0, rt1)? {
            return Ok(json);
        }
    #[cfg(feature = "mappa-dad")]
    if let Some(json) = m.dad_memo()?.and_then(|d| dad_spectrum_json(&d, rt0, rt1)) {
        return Ok(json);
    }
    Err(Error::new("err.pda.none"))
}

/// `/api/uvpropose`: the XWC band proposed from the DAD (`{nm, bw, rt, n}`): at the apex of the strongest TWC peak, or in the window `rt0`..`rt1` when both
/// are finite; `err.pda.none` when the file has no optical matrix.
pub fn pda_propose<M: ReadAt>(m: &mut Mzml<M>, rt0: f64, rt1: f64) -> Result<String> {
    if let Some((l, c)) = m.r.reader()
        && let Some(json) = l.dad_propose(c, rt0, rt1)? {
            return Ok(json);
        }
    #[cfg(feature = "mappa-dad")]
    if let Some(json) = m.dad_memo()?.and_then(|d| dad_propose_json(&d, rt0, rt1)) {
        return Ok(json);
    }
    Err(Error::new("err.pda.none"))
}

/// `/api/uvpurity` (`dad-purity/1`, `wiff::dad_purity`): the UV spectra across the peak `rt0`..`rt1` against its apex spectrum, over `nm0`..`nm1` (the
/// whole range when not finite), with the `--set` parameters as JSON `set`; `err.pda.none` when the file has no optical matrix.
#[cfg(feature = "dad-analisi")]
pub fn pda_purity<M: ReadAt>(m: &mut Mzml<M>, rt0: f64, rt1: f64, nm0: f64, nm1: f64, set: &str) -> Result<String> {
    let a = crate::wiff::dad_purity::Ask { rt0, rt1, nm0, nm1, set: set.to_string() };
    crate::wiff::dad_purity::purity_json(&*pda_dad(m)?, &a)
}

/// The UV-Vis slot of a feature (`feature-uv/1`, `uvfeat`) for the DAD of `a`, against the DAD `blank` of the chosen blank or T0 run when there is one.
#[cfg(feature = "dad-analisi")]
pub fn pda_uv<M: ReadAt>(a: &mut Mzml<M>, blank: Option<&crate::wiff::dad::DadData>, query: &str, delay_min: f64, source: &str) -> Result<String> {
    crate::uvfeat::uv_feature_json(&*pda_dad(a)?, blank, query, delay_min, source)
}

/// `/api/chrom` of an MRM file (no scans): the first chromatogram of the mzML with that kind (`tic`, `bpc`, `srm`), empty when it has none. The m/z window, the
/// precursor and the filter do not apply to it. Not the UV route: for `pda` it would answer the TWC whatever the wavelengths, so the page sends `kind=pda` to
/// `pda_trace`/`pda_wavelength` (ops `lr_pda`, `lr_pda_wavelength`).
pub fn mrm_chrom<M: ReadAt>(m: &mut Mzml<M>, chroms: &[Chrom], kind: &str) -> Result<String> {
    let (t, y) = match chroms.iter().find(|c| c.kind == kind) {
        Some(c) => m.chromatogram(c)?,
        None => (vec![], vec![]),
    };
    let mut o = Out::default();
    o.raw("{\"rt\":").rounded(&t, 4).raw(",\"y\":").levels(&y).raw("}");
    Ok(o.0)
}

impl<R: ReadAt> Routes<R> {
    /// `/api/delay` of an item: the delay is the tubing between two detectors, one for the whole file, so a part of a mixed file (`name#tag`) has the answer of its
    /// file (the one of `mzlab-cli dad delay FILE`).
    pub fn delay_item<M: ReadAt>(&mut self, m: &mut Mzml<M>, chroms: &[Chrom], _item: &str) -> Result<String> {
        self.delay(m, chroms)
    }

    /// `/api/delay`: `{"schema": "dad-delay/1", "delay": {delay, peaks, corr} | null}`; `kind_mrm` files read the TIC from their chromatograms.
    pub fn delay<M: ReadAt>(&mut self, m: &mut Mzml<M>, chroms: &[Chrom]) -> Result<String> {
        let mut o = Out::default();
        o.raw("{\"schema\":\"dad-delay/1\",\"delay\":");
        let Some(pda) = chroms.iter().find(|c| c.kind == "pda") else { return Ok(o.raw("null}").0.clone()) };
        let (ta, ya) = m.uv_trace(pda)?;
        let (tb, yb) = if self.has_scans() {
            match self.idx.section_of(1, None) {
                Some(si) => {
                    let ar = self.idx.arrays(si)?;
                    (ar.rt.clone(), ar.sumint.clone())
                }
                None => (vec![], vec![]),
            }
        } else {
            match chroms.iter().find(|c| c.kind == "tic") {
                Some(c) => m.chromatogram(c)?,
                None => (vec![], vec![]),
            }
        };
        match detector_delay(&ta, &ya, &tb, &yb) {
            Some(d) => o.raw("{\"delay\":").num(d.delay).raw(",\"peaks\":").int(d.peaks as i64).raw(",\"corr\":").num(d.corr).raw("}}"),
            None => o.raw("null}"),
        };
        Ok(o.0)
    }
}
