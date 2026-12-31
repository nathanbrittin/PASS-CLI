//! The row of a reader's scan built from the scan itself, with no header text, when nothing in its extras can make the text say more
//! (`inert::extra_inerte`): the fields `Rows::spectrum` would read from `mzmlwrite::spectrum_head`, from the same values.

use super::super::inert::{extra_inerte, tic_read};
use super::*;
use crate::mzml::Spectrum;
use crate::mzmlwrite::SpectrumExtra;

/// `kind_of` for a row of `level`: an MS1 scan has none of its types but the enhanced resolution scan (`ER`: a few narrow windows, no survey), and the filter of a Waters folder names the lock mass at any level (`function 3 lock mass`).
pub(crate) fn kind_at(level: u8, has: impl Fn(&str) -> bool, filter: &str) -> Option<&'static str> {
    if filter.starts_with("function ") && filter.ends_with(" lock mass") {
        return Some(crate::idxread::LOCK);
    }
    super::kind_of(has, filter).filter(|k| level > 1 || *k == "ER")
}

impl Rows {
    /// One scan of a reader, as `spectrum` would read the header `mzmlwrite::spectrum_head(k, sp, extra)` writes for it, without writing it: the same
    /// fields from the same values (`sp` with its arrays cut to the shorter one, `tic` the total the writer writes: `extra.tic`, else the sum of the
    /// intensities). `false` and nothing added when an extra could change what the text says (`extra_inerte`): the caller then gives `spectrum` the text.
    pub(crate) fn reader(&mut self, sp: &Spectrum, extra: &SpectrumExtra, tic: f64) -> bool {
        if !extra_inerte(sp, extra) {
            return false;
        }
        let native = esc(&sp.id);
        // a reader that keeps the voltage as a plain parameter: the same filter the header text gives
        let cv = extra
            .params
            .iter()
            .find(|(k, _)| k.starts_with("MS:1001581 ") || k == "cv:MS:1001581")
            .map(|(_, v)| v.as_str());
        let filt = table_filter(&esc(&sp.filter), cv, extra.sim && sp.level <= 1);
        let filt = filt.as_str();
        let level = sp.level;
        let polarity = match sp.polarity {
            1 => 1,
            -1 => -1,
            _ => 0,
        };
        self.window.note_span(extra.window, level);
        let m = plain_msn(sp, extra, filt);
        let res = extra
            .params
            .iter()
            .find(|(k, _)| k == "opentfraw.resolution")
            .and_then(|(_, v)| float(&esc(v)));
        let act = m.act.map(|a| self.intern(&a));
        let ic = (extra.ic > 0).then(|| format!("IC{}", extra.ic));
        let mut detail = Detail {
            precursor: m.prec,
            ce: m.ce,
            iso: m.iso,
            act,
            pint: m.pint,
            path: m.path,
            precs: m.precs,
            charge: m.charge,
        };
        detail.shrink();
        let row = Row {
            start: 0,
            end: 0,
            at: None,
            level,
            rt: if extra.untimed { f64::NAN } else { sp.rt },
            polarity,
            tic: crate::idxread::tic_cell(Some(tic_read(tic))),
            an: self.head.analyzer(filt, ic.as_deref()),
            kind: kind_at(level, |_| false, filt)
                .or_else(|| crate::wiff::modes::scan_type_param(&extra.params)),
            filter: self.intern(filt),
            profile: sp.profile,
            parent: None,
            res,
            native: self.native_id(&native, level),
            mob: None,
            fill: extra.fill_ms.filter(|v| *v > 0.0).map(|v| v as f32),
            rt_end: extra.rt_end.filter(|_| extra.combination.is_some()),
            detail: (!detail.is_empty()).then(|| Box::new(detail)),
        };
        self.pixels.of_params(self.rows.len(), &extra.params);
        self.timed += usize::from(!extra.untimed);
        self.from_zero |= self.rows.is_empty() && extra.untimed;
        self.rows.push(row);
        true
    }
}

/// The precursor part of a row of a scan whose reader gave a plain precursor: what the writer says of it (its window, with offsets when the reader knows
/// them, its activation and the energy), else the activation of the filter.
fn plain_msn(sp: &Spectrum, extra: &SpectrumExtra, filt: &str) -> Msn {
    let mut m = Msn::default();
    if sp.level <= 1 {
        return m;
    }
    m.path = filter_path(filt);
    if let Some(p) = sp.precursor {
        let half = extra.iso_half.filter(|_| !extra.no_window);
        let act = if extra.beam { "HCD" } else { "CID" };
        m.precs.push(Prec {
            target: Some(p),
            selected: Some(p),
            lo: half.map(|h| p - h),
            hi: half.map(|h| p + h),
            act: Some(act),
            ce: extra.ce,
            charge: extra.charge.filter(|z| *z != 0).map(i64::from),
            ..Prec::default()
        });
        m.prec = Some(p);
        // no window (neutral loss) is no isolation range, not a fabricated ±0.5
        m.iso = (!extra.no_window).then(|| (p - half.unwrap_or(0.5), p + half.unwrap_or(0.5)));
        m.act = Some(act.into());
        m.ce = extra.ce;
        m.charge = extra.charge.filter(|z| *z != 0).map(i64::from);
    } else if extra.whole_range(sp) {
        m.precs.push(Prec {
            act: Some("HCD"),
            ce: extra.ce,
            ..Prec::default()
        });
        m.act = Some("HCD".into());
        m.ce = extra.ce;
    }
    if m.act.is_none() {
        m.act = match &m.path {
            Some(p) => Some(p[p.len() - 1].1.clone()),
            None => activation_in_filter(filt),
        };
    }
    if m.path.is_none() && sp.level > 2 {
        let first = extra
            .params
            .iter()
            .find(|(k, _)| k == crate::wiff::modes::PARENT_PARAM);
        let first = first.and_then(|(_, v)| float(v));
        m.path = stages::listed(&m.precs, first, sp.level, &Default::default());
    }
    m
}

/// The filter of a scan that states a FAIMS compensation voltage (MS:1001581) without naming it in the filter text: the voltage joins the text, before the
/// scan range, so the scan key (and so the channel) tells the voltages apart. A `sim` scan (`MS:1000582`) with no filter text gets `SIM`, for the same reason
/// (msconvert writes no filter for an Agilent run). Only the table sees it; the mzML a scan is written to keeps its own header.
pub(in crate::scantable) fn table_filter(filter: &str, cv: Option<&str>, sim: bool) -> String {
    let filter = match filter.trim_end() {
        "" if sim => "SIM",
        _ => filter,
    };
    // one text per voltage: `-45` and `-45.0` are the same channel
    let v = cv
        .and_then(|v| v.trim().parse::<f64>().ok())
        .filter(|v| v.is_finite())
        .map(|v| v.to_string());
    let Some(v) = v.as_deref().filter(|_| !filter.contains("cv=")) else {
        return filter.to_string();
    };
    let t = filter.trim_end();
    match t.rfind('[').filter(|_| t.ends_with(']')) {
        Some(p) => format!("{} cv={v} {}", t[..p].trim_end(), &t[p..])
            .trim_start()
            .to_string(),
        None => format!("{t} cv={v}").trim_start().to_string(),
    }
}
