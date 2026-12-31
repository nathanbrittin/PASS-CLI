//! The records in the log of a sample: a value by its key, and the name of the instrument.

/// The first offset where `needle` occurs in `hay`, ASCII case folded (no allocation).
#[inline(never)]
pub(super) fn find_ci(hay: &[u8], needle: &[u8]) -> Option<usize> {
    let mut i = 0;
    while i + needle.len() <= hay.len() {
        if hay[i..i + needle.len()].eq_ignore_ascii_case(needle) {
            return Some(i);
        }
        i += 1;
    }
    None
}

/// The value after `key` up to the next comma; the key matches in any ASCII case (Analyst writes `Component ID:`, SCIEX OS `Component Id:`).
#[inline(never)]
pub(super) fn field<'a>(rec: &'a str, key: &str) -> Option<&'a str> {
    let p = find_ci(rec.as_bytes(), key.as_bytes())?;
    let v = rec[p + key.len()..].split(',').next()?.trim();
    (!v.is_empty()).then_some(v)
}

/// What follows the kind of device in the record of the instrument: `Mass Spectrometer:`, or `MassSpectrometer:` as SCIEX OS writes it for a
/// Triple Quad 7500.
#[inline(never)]
pub(super) fn after_kind(rec: &str) -> Option<&str> {
    ["Mass Spectrometer:", "MassSpectrometer:"]
        .iter()
        .find_map(|k| rec.strip_prefix(k))
}

/// The model in the record of the instrument: its `Component ID`, or the name in `Mass Spectrometer:NAME:0:` where the component is only described
/// («Quadrupole LC/MS/MS Mass Spectr», «5500+ MASS SPECTROMETER»), as some firmware does. A QSTAR whose component still has the name of the triple quadrupole
/// its firmware comes from is a QSTAR.
#[inline(never)]
pub(super) fn model_of(rec: &str) -> Option<&str> {
    let id = field(rec, "Component ID:");
    let described = id.is_none_or(|m| find_ci(m.as_bytes(), b"mass spectr").is_some());
    let name = after_kind(rec)
        .and_then(|r| r.split([':', ',']).next())
        .map(str::trim)
        .filter(|n| !n.is_empty());
    let qstar = |m: Option<&str>| m.is_some_and(|m| find_ci(m.as_bytes(), b"qstar").is_some());
    if described || (qstar(name) && !qstar(id)) {
        name.or(id)
    } else {
        id
    }
}
