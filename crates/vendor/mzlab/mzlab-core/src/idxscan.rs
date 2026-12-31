//! `Scan::key` (the name of a scan type) and its two text rules: the scan range at the end of a filter and the analyzer and polarity sign at its start.

use std::borrow::Cow;

use crate::idxread::Scan;

/// (m/z, activation, collision energy) of each stage; the energy is NaN where the file states none.
pub type Stages = [(f64, String, f64)];

impl Scan {
    /// The path of an MSn scan, first stage first: the one of the table, or for an MS2 without a filter path its precursor alone. `None` for a scan that
    /// selects no ion (a survey, a precursor-ion or neutral-loss scan) and for an MS3 or higher whose stages the file does not all give.
    pub fn stages(&self) -> Option<Cow<'_, Stages>> {
        if let Some(p) = self.path.as_deref() {
            return Some(Cow::Borrowed(p));
        }
        let mz = self.precursor.filter(|m| m.is_finite() && *m > 0.0)?;
        (self.level == 2 && self.kind_name().is_none()).then(|| {
            let act = self.act.clone().unwrap_or_default();
            Cow::Owned(vec![(mz, act, self.collision_energy.unwrap_or(f64::NAN))])
        })
    }

    /// Name of the TYPE of a scan (`explore.scan_key`): the filter without the precursor mass and the range for the survey and the
    /// product ions, the whole path for MSn.
    pub fn key(&self) -> String {
        let k = self.key_base();
        match faims_cv(&self.filter) {
            Some(v) if !k.contains("cv=") => format!("{k} cv={v}"),
            _ => k,
        }
    }

    fn key_base(&self) -> String {
        let f = self.filter.as_str();
        if self.level <= 1 {
            let t = strip_range(f);
            return match self.kind_name() {
                _ if !t.is_empty() => t.into(),
                Some("ER") => "ms1 er".into(),
                _ => "ms1".into(),
            };
        }
        let pre = match key_prefix(f) {
            Some((a, b)) => format!("{a} {b} "),
            None => String::new(),
        };
        let last = self.path.as_ref().and_then(|p| p.last());
        let act = self
            .act
            .clone()
            .filter(|a| !a.is_empty())
            .or_else(|| last.map(|l| l.1.clone()))
            .unwrap_or_default()
            .to_lowercase();
        match &self.path {
            Some(p) if p.len() > 1 => {
                let ms: Vec<String> = p
                    .iter()
                    .map(|x| format!("{}", x.0.round_ties_even() as i64))
                    .collect();
                format!(
                    "{pre}ms{} {} @{act}{}",
                    self.level,
                    ms.join(" > "),
                    energy(p[p.len() - 1].2)
                )
            }
            _ => format!("{pre}ms{} @{act}", self.level)
                .trim_end_matches([' ', '@'])
                .to_string(),
        }
    }
}

/// The collision energy of a stage as a name shows it: nothing when the file states none.
pub(crate) fn energy(ce: f64) -> String {
    match ce.is_nan() {
        true => String::new(),
        false => crate::json::fmt_g(ce),
    }
}

/// `re.sub(r"\s*\[[^\]]*\]\s*$", "", f)`: the scan range in square brackets at the end of a filter.
pub(crate) fn strip_range(f: &str) -> &str {
    let t = f.trim_end();
    if t.ends_with(']')
        && let Some(p) = t.rfind('[')
        && !t[p + 1..t.len() - 1].contains(']')
    {
        return t[..p].trim_end();
    }
    f
}

/// `^(\w+)\s+([+-])\s` of the filter: the analyzer and the polarity sign.
pub(crate) fn key_prefix(f: &str) -> Option<(&str, char)> {
    let w = f.find(|c: char| !(c.is_alphanumeric() || c == '_'))?;
    if w == 0 {
        return None;
    }
    let rest = &f[w..];
    let t = rest.trim_start();
    if t.len() == rest.len() {
        return None;
    }
    let sign = t.chars().next().filter(|c| *c == '+' || *c == '-')?;
    let after = &t[1..];
    if after.chars().next().is_some_and(char::is_whitespace) {
        Some((&f[..w], sign))
    } else {
        None
    }
}

/// The FAIMS compensation voltage a filter names (`cv=-45.00`), as written: a channel of its own, like a polarity.
pub(crate) fn faims_cv(f: &str) -> Option<&str> {
    let at = f.find("cv=")?;
    if at > 0 && !f[..at].ends_with(char::is_whitespace) {
        return None;
    }
    let v = f[at + 3..]
        .split(|c: char| c.is_whitespace() || c == ']')
        .next()?;
    (!v.is_empty() && v.parse::<f64>().is_ok()).then_some(v)
}

/// Scan number of a native id at `index`: the `scan=N` of the id, otherwise the position + 1 (the rule of `Scan::number`). In the ids of a mobility run
/// (`frame=12 scan=1 frameType=1`, UIMF and Bruker TDF) the scan is counted anew in every frame, so it names no spectrum.
pub fn scan_number(native: &str, index: usize) -> i64 {
    if let Some(p) = native
        .find("scan=")
        .filter(|_| !native.starts_with("frame="))
    {
        let d: String = native[p + 5..]
            .chars()
            .take_while(|c| c.is_ascii_digit())
            .collect();
        if let Ok(n) = d.parse() {
            return n;
        }
    }
    index as i64 + 1
}
