//! What the id of an SRM or SIM chromatogram spells. msconvert puts `- ` before the id of a negative channel (`- SRM SIC Q1=… Q3=…`) and nothing before a
//! positive one; from a Thermo file it writes the bare numbers (`SRM SIC 400.2,150.1`, `SIM SIC 400.2`). Our own writers spell `polarity=`.

use super::pyfloat;

/// The id without the polarity sign msconvert puts before `SRM` and `SIM SIC`; any other id as it is.
pub fn bare_id(id: &str) -> &str {
    id.strip_prefix("- ")
        .or_else(|| id.strip_prefix("+ "))
        .filter(|r| r.starts_with("SRM") || r.starts_with("SIM SIC "))
        .unwrap_or(id)
}

pub fn is_srm(id: &str) -> bool {
    bare_id(id).starts_with("SRM")
}

pub fn is_sim(id: &str) -> bool {
    bare_id(id).starts_with("SIM SIC ")
}

/// +1 or -1 as the id says it (`polarity=positive|negative`, else the sign before it), `None` when it says nothing.
pub fn id_polarity(id: &str) -> Option<i8> {
    match id
        .split_whitespace()
        .find_map(|w| w.strip_prefix("polarity="))
    {
        Some("positive") => Some(1),
        Some("negative") => Some(-1),
        _ if bare_id(id).len() == id.len() => None,
        _ => Some(if id.starts_with('-') { -1 } else { 1 }),
    }
}

/// Q1 and Q3 of an id with bare numbers (`SRM SIC 400.2,150.1`, `SIM SIC 400.2`).
pub(super) fn bare_ions(id: &str) -> (Option<f64>, Option<f64>) {
    let mut words = bare_id(id).split(' ').skip(2);
    let mut n = words.next().unwrap_or("").split(',').map(pyfloat);
    (n.next().flatten(), n.next().flatten())
}

#[cfg(test)]
#[path = "chromid_tests.rs"]
mod tests;
