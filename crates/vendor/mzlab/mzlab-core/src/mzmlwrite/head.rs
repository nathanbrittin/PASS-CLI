//! The header of a `<spectrum>` up to its arrays (`spectrum_head`), which `MzmlWriter` writes and `scantable` reads back.

use super::*;

/// Total ion current and base peak (m/z, intensity): the maker's values where the reader gives them, else taken from the points in one pass over them
/// (only for the one that is missing). On equal intensities the base peak is the last of them.
pub(super) fn totals(sp: &Spectrum, extra: &SpectrumExtra) -> (f64, Option<(f64, f64)>) {
    let (tic, base) = (extra.tic, extra.base_peak);
    if let (Some(t), Some(b)) = (tic, base) {
        return (t, Some(b));
    }
    let (want_tic, want_base) = (tic.is_none(), base.is_none());
    let (mut sum, mut best): (f64, Option<(usize, f64)>) = (0.0, None);
    let mut at = |i: usize, v: f64| {
        if want_tic {
            sum += v;
        }
        if want_base && best.is_none_or(|(_, b)| v.total_cmp(&b).is_ge()) {
            best = Some((i, v));
        }
    };
    match &sp.wide {
        Some(w) if w.len() == sp.mz.len() => w.iter().enumerate().for_each(|(i, &v)| at(i, v)),
        Some(w) => (0..sp.mz.len()).for_each(|i| at(i, w.get(i).copied().unwrap_or(0.0))),
        None if sp.intensity.len() == sp.mz.len() => sp
            .intensity
            .iter()
            .enumerate()
            .for_each(|(i, &x)| at(i, f64::from(x))),
        None => {
            (0..sp.mz.len()).for_each(|i| at(i, sp.intensity.get(i).map_or(0.0, |&x| f64::from(x))))
        }
    }
    (
        tic.unwrap_or(sum),
        base.or(best.map(|(i, v)| (sp.mz[i], v))),
    )
}

/// How many points the spectrum is written with: those of its frame (`SpectrumExtra::frame`) when it has one.
#[cfg(feature = "mobility")]
pub(super) fn points(sp: &Spectrum, extra: &SpectrumExtra) -> usize {
    super::frame::of(sp, extra).map_or(sp.mz.len(), |f| f.mz.len())
}

#[cfg(not(feature = "mobility"))]
pub(super) fn points(sp: &Spectrum, _: &SpectrumExtra) -> usize {
    sp.mz.len()
}

/// Room for the header of `sp`: the fixed elements, the filter and about 130 bytes for each parameter the reader gave.
fn head_capacity(sp: &Spectrum, extra: &SpectrumExtra) -> usize {
    #[cfg(feature = "precursori")]
    let n = extra.params.len()
        + extra.scan_params.len()
        + extra.cv_params.len()
        + 2 * extra.precursors.len();
    #[cfg(not(feature = "precursori"))]
    let n = extra.params.len();
    2048 + sp.filter.len() + 130 * n
}

/// The text of a spectrum up to its arrays (`<spectrum ...>` and every header element before `<binaryDataArrayList`): what `scantable` reads.
pub(crate) fn spectrum_head(index: usize, sp: &Spectrum, extra: &SpectrumExtra) -> String {
    // a header is a few KB: one allocation instead of the doublings of a string that starts empty
    let mut s = String::with_capacity(head_capacity(sp, extra));
    spectrum_head_into(&mut s, index, sp, extra);
    s
}

/// The spectrum types a reader gives as a term of the spectrum: neutral gain and loss, precursor ion, charge inversion, CRM, SRM, enhanced multiply charged,
/// time-delayed fragmentation.
const OWN_TYPES: [&str; 8] = [
    "MS:1000325",
    "MS:1000326",
    "MS:1000341",
    "MS:1000322",
    "MS:1000581",
    "MS:1000583",
    "MS:1000789",
    "MS:1000790",
];

/// The type term of the spectrum, one only because the PSI mapping allows one: none when the reader gives the spectrum a type of its own (it is written with its
/// other terms), SIM in place of MS1, and the parent term for a level the file does not say.
pub(super) fn spectrum_type(
    sp: &Spectrum,
    extra: &SpectrumExtra,
) -> Option<(&'static str, &'static str)> {
    #[cfg(feature = "cv-extra")]
    if extra.params.iter().any(|(k, _)| {
        k.strip_prefix("cv:")
            .is_some_and(|a| OWN_TYPES.contains(&a))
    }) {
        return None;
    }
    #[cfg(feature = "precursori")]
    if extra
        .cv_params
        .iter()
        .any(|p| OWN_TYPES.contains(&p.accession.as_str()))
    {
        return None;
    }
    Some(match (extra.sim, sp.level) {
        (true, _) => ("MS:1000582", "SIM spectrum"),
        (_, 0) => ("MS:1000294", "mass spectrum"),
        (_, 1) => ("MS:1000579", "MS1 spectrum"),
        _ => ("MS:1000580", "MSn spectrum"),
    })
}

/// The userParam that says the file does not give the level of the spectrum.
pub(crate) const LEVEL_UNKNOWN: &str = "mzlab.ms_level_unknown";

/// `spectrum_head` appended to `s`.
pub(crate) fn spectrum_head_into(
    s: &mut String,
    index: usize,
    sp: &Spectrum,
    extra: &SpectrumExtra,
) {
    use std::fmt::Write;
    let (tic, base) = totals(sp, extra);
    s.reserve(head_capacity(sp, extra));
    s.push_str("<spectrum index=\"");
    let _ = write!(s, "{index}\" id=\"");
    esc_into(s, &sp.id);
    let _ = write!(s, "\" defaultArrayLength=\"{}\">", points(sp, extra));
    // level 0: the file does not say it, so no level is written; a userParam says so to the reader of the mzML
    if sp.level > 0 {
        cv_into(s, "MS:1000511", "ms level", sp.level);
    }
    if let Some((acc, name)) = spectrum_type(sp, extra) {
        cv_into(s, acc, name, "");
    }
    match sp.polarity {
        1 => cv_into(s, "MS:1000130", "positive scan", ""),
        -1 => cv_into(s, "MS:1000129", "negative scan", ""),
        _ => {}
    }
    if sp.profile {
        cv_into(s, "MS:1000128", "profile spectrum", "");
    } else {
        cv_into(s, "MS:1000127", "centroid spectrum", "");
    }
    if let Some((mz, int)) = base {
        mz_cv_into(s, "MS:1000504", "base peak m/z", mz);
        unit_cv_into(
            s,
            "MS:1000505",
            "base peak intensity",
            int,
            "MS:1000131",
            "number of detector counts",
        );
    }
    cv_into(s, "MS:1000285", "total ion current", tic);
    if let (true, Some(&lo), Some(&hi)) = (extra.observed, sp.mz.first(), sp.mz.last()) {
        mz_cv_into(s, "MS:1000528", "lowest observed m/z", lo);
        mz_cv_into(s, "MS:1000527", "highest observed m/z", hi);
    }
    params_into_head(s, sp, extra);
    scan_list_into(s, sp, extra);
    #[cfg(feature = "precursori")]
    let plain = extra.precursors.is_empty();
    #[cfg(not(feature = "precursori"))]
    let plain = true;
    #[cfg(feature = "precursori")]
    if !plain {
        precursor_list_into(s, &extra.precursors);
    }
    if plain && (sp.precursor.is_some() || extra.whole_range(sp)) {
        plain_precursor_into(s, sp.precursor, extra);
    }
    if let Some(q3) = extra.product {
        s.push_str("<productList count=\"1\"><product><isolationWindow>");
        isolation_into(s, q3, extra.product_half);
        s.push_str("</isolationWindow></product></productList>");
    }
}

/// The target of an isolation window and its offsets, the half-width each side.
fn isolation_into(s: &mut String, target: f64, half: Option<f64>) {
    mz_cv_into(s, "MS:1000827", "isolation window target m/z", target);
    if let Some(h) = half {
        mz_cv_into(s, "MS:1000828", "isolation window lower offset", h);
        mz_cv_into(s, "MS:1000829", "isolation window upper offset", h);
    }
}

impl SpectrumExtra {
    /// A scan that fragments its whole range (MSe): no ion was selected and no window isolated, but the cell had an energy, which the `<activation>` of
    /// a `<precursor>` with nothing else in it says.
    pub(crate) fn whole_range(&self, sp: &Spectrum) -> bool {
        sp.level > 1 && sp.precursor.is_none() && self.beam && self.ce.is_some()
    }
}

/// The dissociation term of a plain precursor: beam-type CID when the reader says so (`SpectrumExtra::beam`), else CID.
pub(super) fn plain_activation(extra: &SpectrumExtra) -> (&'static str, &'static str) {
    if extra.beam {
        ("MS:1000422", "beam-type collision-induced dissociation")
    } else {
        ("MS:1000133", "collision-induced dissociation")
    }
}

/// The `<precursorList>` of a spectrum whose reader gave only the selected m/z: the schema wants an `<activation>`, which is collision-induced dissociation
/// when the file does not say otherwise. The readers that know a collision energy and an isolation half-width (`SpectrumExtra::ce`, `iso_half`) add them,
/// in every build: the engine reads a `.wiff` without `sciex` or `precursori`, and the row of its index is read back from this text.
fn plain_precursor_into(s: &mut String, p: Option<f64>, extra: &SpectrumExtra) {
    s.push_str("<precursorList count=\"1\"><precursor>");
    if let Some(p) = p {
        if !extra.no_window {
            s.push_str("<isolationWindow>");
            isolation_into(s, p, extra.iso_half);
            s.push_str("</isolationWindow>");
        }
        s.push_str("<selectedIonList count=\"1\"><selectedIon>");
        mz_cv_into(s, "MS:1000744", "selected ion m/z", p);
        if let Some(z) = extra.charge {
            cv_into(s, "MS:1000041", "charge state", z);
        }
        s.push_str("</selectedIon></selectedIonList>");
    }
    s.push_str("<activation>");
    let (acc, name) = plain_activation(extra);
    cv_into(s, acc, name, "");
    if let Some(ce) = extra.ce {
        use std::fmt::Write;
        let _ = write!(s, "<cvParam cvRef=\"MS\" accession=\"MS:1000045\" name=\"collision energy\" value=\"{ce}\" unitCvRef=\"UO\" unitAccession=\"UO:0000266\" unitName=\"electronvolt\"/>");
    }
    s.push_str("</activation></precursor></precursorList>");
}

/// Appends the cvParams the reader gave for the spectrum and its userParams (a `cv:` one is a term of the file: the sciex reader).
fn params_into_head(s: &mut String, sp: &Spectrum, extra: &SpectrumExtra) {
    #[cfg(feature = "precursori")]
    params_into(s, &extra.cv_params);
    // the schema wants every cvParam before the first userParam
    #[cfg(feature = "cv-extra")]
    for (k, v) in &extra.params {
        if let Some(acc) = k.strip_prefix("cv:") {
            // the accession and the term come from the file: escaped like the other texts
            s.push_str("<cvParam cvRef=\"MS\" accession=\"");
            esc_into(s, acc);
            s.push_str("\" name=\"");
            esc_into(s, v);
            s.push_str("\" value=\"\"/>");
        }
    }
    if sp.level == 0 {
        s.push_str("<userParam name=\"");
        s.push_str(LEVEL_UNKNOWN);
        s.push_str("\" value=\"true\"/>");
    }
    for (k, v) in &extra.params {
        #[cfg(feature = "cv-extra")]
        if k.starts_with("cv:") {
            continue;
        }
        s.push_str("<userParam name=\"");
        esc_into(s, k);
        s.push_str("\" value=\"");
        esc_into(s, v);
        s.push_str("\"/>");
    }
}

/// Appends the `<scanList>`: start time, filter string, the reader's scan parameters and the scan window.
fn scan_list_into(s: &mut String, sp: &Spectrum, extra: &SpectrumExtra) {
    use std::fmt::Write;
    let (acc, name) = match extra
        .combination
        .and_then(|n| Some((n, combination_name(n)?)))
    {
        Some((n, name)) => (format!("MS:1000{n}"), name),
        None => ("MS:1000795".into(), "no combination"),
    };
    let end = extra.rt_end.filter(|_| extra.combination.is_some());
    let _ = write!(s, "<scanList count=\"{}\">", 1 + usize::from(end.is_some()));
    cv_into(s, &acc, name, "");
    s.push_str("<scan");
    if extra.ic > 0 {
        let _ = write!(s, " instrumentConfigurationRef=\"IC{}\"", extra.ic);
    }
    s.push('>');
    if !extra.untimed {
        let _ = write!(s, "<cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"{}\" unitCvRef=\"UO\" unitAccession=\"UO:0000031\" unitName=\"minute\"/>", sp.rt);
    }
    // The filter string is a scan-level term: the CV only allows it under <scan>.
    if !sp.filter.is_empty() {
        s.push_str(
            "<cvParam cvRef=\"MS\" accession=\"MS:1000512\" name=\"filter string\" value=\"",
        );
        esc_into(s, &sp.filter);
        s.push_str("\"/>");
    }
    scan_into(s, extra);
    window_into(s, extra.window);
    s.push_str("</scan>");
    if let Some(t) = end {
        let _ = write!(s, "<scan><cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"{t}\" unitCvRef=\"UO\" unitAccession=\"UO:0000031\" unitName=\"minute\"/></scan>");
    }
    s.push_str("</scanList>");
}
