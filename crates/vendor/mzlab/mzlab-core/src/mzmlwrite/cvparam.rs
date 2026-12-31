//! The cvParam writers of the mzML header: a term with a text, a number or a unit, appended to a string without a temporary one per parameter.

use super::esc_into;

pub(super) fn cv(acc: &str, name: &str, value: impl std::fmt::Display) -> String {
    // room for the fixed text and a number: a `format!` starts from the length of its literal and grows while the value is written
    let mut s = String::with_capacity(acc.len() + name.len() + 256);
    cv_into(&mut s, acc, name, value);
    s
}

/// `cv` appended to `s`: the header of a spectrum is written without a temporary string per parameter.
pub(super) fn cv_into(s: &mut String, acc: &str, name: &str, value: impl std::fmt::Display) {
    use std::fmt::Write;
    s.push_str("<cvParam cvRef=\"MS\" accession=\"");
    esc_into(s, acc);
    s.push_str("\" name=\"");
    esc_into(s, name);
    let _ = write!(s, "\" value=\"{value}\"/>");
}

pub(super) fn window_into(s: &mut String, w: Option<(f64, f64)>) {
    if let Some((lo, hi)) = w {
        s.push_str("<scanWindowList count=\"1\"><scanWindow>");
        mz_cv_into(s, "MS:1000501", "scan window lower limit", lo);
        mz_cv_into(s, "MS:1000500", "scan window upper limit", hi);
        s.push_str("</scanWindow></scanWindowList>");
    }
}

pub(super) fn mz_cv(acc: &str, name: &str, value: f64) -> String {
    let mut s = String::with_capacity(acc.len() + name.len() + 160);
    mz_cv_into(&mut s, acc, name, value);
    s
}

pub(super) fn mz_cv_into(s: &mut String, acc: &str, name: &str, value: f64) {
    unit_cv_into(s, acc, name, value, "MS:1000040", "m/z");
}

/// A cvParam with a unit (`MS`) whose value is a number, appended to `s`.
pub(super) fn unit_cv_into(
    s: &mut String,
    acc: &str,
    name: &str,
    value: f64,
    unit_acc: &str,
    unit_name: &str,
) {
    use std::fmt::Write;
    let _ = write!(s, "<cvParam cvRef=\"MS\" accession=\"{acc}\" name=\"{name}\" value=\"{value}\" unitCvRef=\"MS\" unitAccession=\"{unit_acc}\" unitName=\"{unit_name}\"/>");
}

#[cfg(feature = "precursori")]
/// A cvParam with a unit whose value is already text, appended to `s`; `unit_ref` is the CV that defines the unit (`MS` or `UO`).
pub(super) fn unit_cv_str_into(
    s: &mut String,
    acc: &str,
    name: &str,
    value: &str,
    unit_ref: &str,
    unit_acc: &str,
    unit_name: &str,
) {
    for x in [
        "<cvParam cvRef=\"MS\" accession=\"",
        acc,
        "\" name=\"",
        name,
        "\" value=\"",
        value,
        "\" unitCvRef=\"",
        unit_ref,
        "\" unitAccession=\"",
        unit_acc,
        "\" unitName=\"",
        unit_name,
        "\"/>",
    ] {
        s.push_str(x);
    }
}
