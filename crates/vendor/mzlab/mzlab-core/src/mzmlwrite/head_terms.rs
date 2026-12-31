//! The header of a `<spectrum>` as `spechead` reads it back from the text `spectrum_head` writes, built from the scan itself with no text written or
//! read: the same terms in the same order, each value the text the writer would write. The scan table of a vendor file is built from it
//! (`mzidx_reader`), one header per scan.

use super::head::{spectrum_type, totals, LEVEL_UNKNOWN};
use super::*;
use crate::spechead::{Head, Stage, Term};

const MZ: (&str, &str) = ("MS:1000040", "m/z");

/// A text that comes back from the header as it went in: nothing the writer escapes or replaces (`esc_into`), so also safe where it writes a text
/// as it is (accessions, units).
fn plain(t: &str) -> bool {
    !t.bytes()
        .any(|b| matches!(b, b'&' | b'<' | b'>' | b'"' | 0..=0x1F | 0xEF))
}

fn term(acc: &str, name: &str, value: impl ToString, unit: Option<(&str, &str)>) -> Term {
    let (unit_acc, unit_name) = unit.unwrap_or_default();
    Term {
        acc: acc.into(),
        name: name.into(),
        value: value.to_string(),
        unit_acc: unit_acc.into(),
        unit_name: unit_name.into(),
    }
}

#[cfg(feature = "precursori")]
fn given(p: &CvPar) -> Term {
    let unit = p.unit.as_ref().map(|(a, n)| (a.as_str(), n.as_str()));
    term(&p.accession, &p.name, &p.value, unit)
}

#[cfg(feature = "precursori")]
fn given_plain(list: &[CvPar]) -> bool {
    list.iter().all(|p| {
        let unit = p.unit.as_ref();
        plain(&p.accession)
            && plain(&p.name)
            && plain(&p.value)
            && unit.is_none_or(|(a, n)| plain(a) && plain(n))
    })
}

/// Whether every text of the scan and its extras is `plain`.
fn all_plain(sp: &Spectrum, extra: &SpectrumExtra) -> bool {
    #[cfg(feature = "precursori")]
    if !given_plain(&extra.cv_params)
        || !given_plain(&extra.scan_params)
        || !extra.precursors.iter().all(|p| {
            p.spectrum_ref.as_deref().is_none_or(plain)
                && p.activation.iter().all(|(a, n)| plain(a) && plain(n))
        })
    {
        return false;
    }
    plain(&sp.id) && plain(&sp.filter) && extra.params.iter().all(|(k, v)| plain(k) && plain(v))
}

/// The terms of the element, its scan list and its scan, in the order `spectrum_head_into` writes them.
fn item_terms(sp: &Spectrum, extra: &SpectrumExtra) -> Vec<Term> {
    let (tic, base) = totals(sp, extra);
    let mut t = Vec::with_capacity(16 + extra.params.len());
    if sp.level > 0 {
        t.push(term("MS:1000511", "ms level", sp.level, None));
    }
    if let Some((acc, name)) = spectrum_type(sp, extra) {
        t.push(term(acc, name, "", None));
    }
    match sp.polarity {
        1 => t.push(term("MS:1000130", "positive scan", "", None)),
        -1 => t.push(term("MS:1000129", "negative scan", "", None)),
        _ => {}
    }
    if sp.profile {
        t.push(term("MS:1000128", "profile spectrum", "", None));
    } else {
        t.push(term("MS:1000127", "centroid spectrum", "", None));
    }
    if let Some((mz, int)) = base {
        t.push(term("MS:1000504", "base peak m/z", mz, Some(MZ)));
        let counts = ("MS:1000131", "number of detector counts");
        t.push(term("MS:1000505", "base peak intensity", int, Some(counts)));
    }
    t.push(term("MS:1000285", "total ion current", tic, None));
    if let (true, Some(&lo), Some(&hi)) = (extra.observed, sp.mz.first(), sp.mz.last()) {
        t.push(term("MS:1000528", "lowest observed m/z", lo, Some(MZ)));
        t.push(term("MS:1000527", "highest observed m/z", hi, Some(MZ)));
    }
    #[cfg(feature = "precursori")]
    t.extend(extra.cv_params.iter().map(given));
    #[cfg(feature = "cv-extra")]
    for (k, v) in &extra.params {
        if let Some(acc) = k.strip_prefix("cv:") {
            t.push(term(acc, v, "", None));
        }
    }
    if sp.level == 0 {
        t.push(term("", LEVEL_UNKNOWN, "true", None));
    }
    for (k, v) in &extra.params {
        #[cfg(feature = "cv-extra")]
        if k.starts_with("cv:") {
            continue;
        }
        t.push(term("", k, v, None));
    }
    match extra
        .combination
        .and_then(|n| Some((n, combination_name(n)?)))
    {
        Some((n, name)) => t.push(term(&format!("MS:1000{n}"), name, "", None)),
        None => t.push(term("MS:1000795", "no combination", "", None)),
    }
    scan_terms(&mut t, sp, extra);
    t
}

/// The terms of the scan: its times, its filter, what the reader gives of it and its window.
fn scan_terms(t: &mut Vec<Term>, sp: &Spectrum, extra: &SpectrumExtra) {
    let minute = ("UO:0000031", "minute");
    if !extra.untimed {
        t.push(term("MS:1000016", "scan start time", sp.rt, Some(minute)));
    }
    if !sp.filter.is_empty() {
        t.push(term("MS:1000512", "filter string", &sp.filter, None));
    }
    #[cfg(feature = "precursori")]
    t.extend(extra.scan_params.iter().map(given));
    if let Some(v) = extra.preset {
        t.push(term("MS:1000616", "preset scan configuration", v, None));
    }
    if let Some(v) = extra.declustering {
        let volt = ("UO:0000218", "volt");
        t.push(term("MS:1000875", "declustering potential", v, Some(volt)));
    }
    if let Some(v) = extra.fill_ms {
        let ms = ("UO:0000028", "millisecond");
        t.push(term("MS:1000927", "ion injection time", v, Some(ms)));
    }
    if let Some((lo, hi)) = extra.window {
        t.push(term("MS:1000501", "scan window lower limit", lo, Some(MZ)));
        t.push(term("MS:1000500", "scan window upper limit", hi, Some(MZ)));
    }
    if let Some(e) = extra.rt_end.filter(|_| extra.combination.is_some()) {
        t.push(term("MS:1000016", "scan start time", e, Some(minute)));
    }
}

/// The isolation window terms: the target and the offsets that are given.
fn window(target: Option<f64>, lower: Option<f64>, upper: Option<f64>) -> Vec<Term> {
    let names = [
        ("MS:1000827", "isolation window target m/z", target),
        ("MS:1000828", "isolation window lower offset", lower),
        ("MS:1000829", "isolation window upper offset", upper),
    ];
    names
        .into_iter()
        .filter_map(|(a, n, v)| v.map(|v| term(a, n, v, Some(MZ))))
        .collect()
}

/// One precursor the reader gave (`precursor_list_into`).
#[cfg(feature = "precursori")]
fn stage(p: &Precursore) -> Stage {
    let mut ion = Vec::new();
    if let Some(mz) = p.selected_mz {
        ion.push(term("MS:1000744", "selected ion m/z", mz, Some(MZ)));
        if let Some(z) = p.charge {
            ion.push(term("MS:1000041", "charge state", z, None));
        }
        if let Some(i) = p.intensity {
            let counts = ("MS:1000131", "number of detector counts");
            ion.push(term("MS:1000042", "peak intensity", i, Some(counts)));
        }
    }
    let mut activation: Vec<Term> = p
        .activation
        .iter()
        .map(|(a, n)| term(a, n, "", None))
        .collect();
    if activation.is_empty() {
        activation.push(term("MS:1000044", "dissociation method", "", None));
    }
    if let Some((a, v)) = &p.energy
        && let Some((n, ua, un)) = spectrum::energy_term(a)
    {
        activation.push(term(a, n, v, Some((ua, un))));
    }
    Stage::built(
        p.spectrum_ref.clone(),
        window(p.iso_target, p.iso_lower, p.iso_upper),
        ion,
        activation,
    )
}

/// The precursor of a scan whose reader gave only the selected m/z (`plain_precursor_into`).
fn plain_stage(p: Option<f64>, extra: &SpectrumExtra) -> Stage {
    let w = if extra.no_window || p.is_none() {
        Vec::new()
    } else {
        window(p, extra.iso_half, extra.iso_half)
    };
    let charge = p.and(extra.charge);
    let ion = p
        .map(|p| term("MS:1000744", "selected ion m/z", p, Some(MZ)))
        .into_iter()
        .chain(charge.map(|z| term("MS:1000041", "charge state", z, None)))
        .collect();
    let (acc, name) = super::head::plain_activation(extra);
    let mut activation = vec![term(acc, name, "", None)];
    if let Some(ce) = extra.ce {
        let ev = ("UO:0000266", "electronvolt");
        activation.push(term("MS:1000045", "collision energy", ce, Some(ev)));
    }
    Stage::built(None, w, ion, activation)
}

/// What `spechead::parse` reads from `spectrum_head(index, sp, extra)`, without the text. `None` when a text of the scan would not come back as it
/// is, or when the header holds more than the reader keeps (`spechead::MAX_TERMS`, `MAX_STAGES`): the caller then writes the text and reads it.
pub(crate) fn spectrum_terms(index: usize, sp: &Spectrum, extra: &SpectrumExtra) -> Option<Head> {
    if !all_plain(sp, extra) {
        return None;
    }
    #[cfg(feature = "precursori")]
    let (given, stages) = (
        extra.cv_params.len() + extra.scan_params.len(),
        extra.precursors.len(),
    );
    #[cfg(not(feature = "precursori"))]
    let (given, stages) = (0, 0);
    if extra.params.len() + given + 32 > crate::spechead::MAX_TERMS
        || stages > crate::spechead::MAX_STAGES
    {
        return None;
    }
    #[cfg(feature = "precursori")]
    let mut precursors: Vec<Stage> = extra.precursors.iter().map(stage).collect();
    #[cfg(not(feature = "precursori"))]
    let mut precursors: Vec<Stage> = Vec::new();
    if precursors.is_empty() && (sp.precursor.is_some() || extra.whole_range(sp)) {
        precursors.push(plain_stage(sp.precursor, extra));
    }
    Some(Head {
        id: sp.id.clone(),
        index: Some(index),
        length: Some(super::head::points(sp, extra)),
        terms: crate::spechead::Terms(item_terms(sp, extra)),
        ic_ref: (extra.ic > 0).then(|| format!("IC{}", extra.ic)),
        scans: 1 + usize::from(extra.rt_end.is_some() && extra.combination.is_some()),
        precursors,
        products: extra
            .product
            .map(|q3| {
                let w = window(Some(q3), extra.product_half, extra.product_half);
                Stage::built(None, w, Vec::new(), Vec::new())
            })
            .into_iter()
            .collect(),
        ..Head::default()
    })
}
