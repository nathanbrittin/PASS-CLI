//! What an mzML contains, read from the file itself and not from its name (`explore.sniff` and `App._sniff` of `mzlab/explore.py`,
//! `mzlab/app.py`): kind, number of scans, SRM, polarity, mixed parts, spectrum mode, "heavy high-resolution profile" and the hint of the name.

use crate::error::Result;
use crate::idxread::{Index, ReadAt};
use crate::iteminfo::{file_parts, item_of, Facts, Meta, Whole};
use crate::json::{self, Out};
use crate::mzmlhead::Mzml;
use crate::source::Scansioni;

// `as` saturates and maps NaN to 0, which is what both callers want.
#[allow(clippy::cast_possible_truncation)]
fn to_i64(x: f64) -> i64 {
    x as i64
}

/// The hint the file name gives: "infusion", "mrm", "ms2" or "full" (the first rule that matches the lower-case stem).
pub fn hint(file_name: &str) -> Option<&'static str> {
    let base = file_name.rsplit(['/', '\\']).next().unwrap_or(file_name);
    let stem = match base.rfind('.') {
        Some(i) if i > 0 && i + 1 < base.len() => &base[..i],
        _ => base,
    };
    let n = stem.to_ascii_lowercase();
    let has = |ws: &[&str]| ws.iter().any(|w| n.contains(w));
    if has(&["infus", "fia", "direct", "syringe"]) {
        Some("infusion")
    } else if has(&["mrm", "srm"]) {
        Some("mrm")
    } else if has(&["ms2", "msms", "ms-ms", "product", "epi"]) {
        Some("ms2")
    } else if has(&["full", "q1", "ems", "scan"]) {
        Some("full")
    } else {
        None
    }
}

/// `True` when the first MS1 scan is a PROFILE spectrum of a high-resolution analyzer (Orbitrap, TOF): the heaviest kind of mzML.
fn hr_profile<R: ReadAt, M: Scansioni + ?Sized>(
    idx: &Index<R>,
    src: &mut M,
    instrument: &str,
) -> Result<bool> {
    let Some(s) = idx.scans.iter().find(|s| s.level == 1) else {
        return Ok(false);
    };
    if !s.profile {
        return Ok(false);
    }
    let up = s.filter.to_ascii_uppercase();
    if up.starts_with("FTMS") || up.starts_with("TOFMS") || up.starts_with("ASTMS") {
        return Ok(true);
    }
    // _cv(head, "MS:1000800"): the value of the resolution of the scan header
    let res = src.scan_header(s)?;
    if let Some(f) = res.iter().find(|f| f.cv.as_deref() == Some("MS:1000800"))
        && f.valore.trim().parse::<f64>().is_ok_and(|r| r >= 10000.0)
    {
        return Ok(true);
    }
    let low = instrument.to_ascii_lowercase();
    Ok([
        "orbitrap", "exploris", "exactive", "astral", "tof", "ft-icr", "ltq ft",
    ]
    .iter()
    .any(|w| low.contains(w)))
}

/// High resolution (survey or product-ion scans), as the file list of an opened item reports it.
fn is_hr(v: &json::Value) -> bool {
    ["prof1", "prof2"].iter().any(|k| {
        v.get(k)
            .and_then(|p| p.get("hr"))
            .and_then(json::Value::bool)
            .unwrap_or(false)
    })
}

/// The name of a part of a mixed file: «Full Scan», «MS2» (or «MS3» for the part of one level) or «MRM».
fn part_name(p: &crate::iteminfo::Part) -> String {
    match (p.mode, p.level) {
        ("ms1", _) => "Full Scan".to_string(),
        ("ms2", Some(l)) => format!("MS{l}"),
        ("ms2", None) => "MS2".to_string(),
        _ => "MRM".to_string(),
    }
}

/// `{kind, scans, srm, polarity, mixed, spectrum_mode, hr_profile, hr, hint, msn}` of a whole file (`msn`: `infusion.rs`).
pub fn sniff<R: ReadAt, M: ReadAt>(
    idx: &mut Index<R>,
    m: &mut Mzml<M>,
    facts: &Facts,
    file_name: &str,
) -> Result<String> {
    let whole = Whole::of(&idx.scans, facts, file_name);
    let info = item_of(
        idx,
        facts,
        &Meta {
            file: file_name.into(),
            typ: "sample".into(),
            ..Default::default()
        },
        None,
        &whole,
    )?;
    let v = json::parse(info.as_bytes())?;
    let kind = v.get("kind").and_then(|x| x.str()).unwrap_or("");
    let parts = if kind == "infusion" {
        vec![]
    } else {
        file_parts(&idx.scans, facts.srm > 0)
    };
    let nominal = crate::acquisition::distinct(
        idx.scans
            .iter()
            .filter(|s| s.level >= 2)
            .filter_map(|s| s.precursor.filter(|p| *p != 0.0))
            .map(f64::round_ties_even),
    );
    let hrp = hr_profile(idx, &mut m.r, &facts.instrument)?;
    let hr = is_hr(&v);
    let mut o = Out::default();
    o.raw("{\"kind\":")
        .str(kind)
        .raw(",\"scans\":")
        .int(to_i64(v.get("scans").and_then(|x| x.f64()).unwrap_or(0.0)));
    o.raw(",\"srm\":")
        .int(facts.srm as i64)
        .raw(",\"polarity\":")
        .str(v.get("polarity").and_then(|x| x.str()).unwrap_or(""))
        .raw(",\"mixed\":[");
    for (i, p) in parts.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" })
            .raw("{\"name\":")
            .str(&part_name(p));
        o.raw(",\"pol\":");
        match p.pol {
            Some(v) => o.int(v as i64),
            None => o.raw("null"),
        };
        o.raw(",\"nprec\":");
        if p.mode == "ms2" && !nominal.is_empty() {
            o.int(nominal.len() as i64);
        } else {
            o.raw("null");
        }
        o.raw("}");
    }
    o.raw("],\"spectrum_mode\":")
        .str(v.get("spectrum_mode").and_then(|x| x.str()).unwrap_or(""))
        .raw(",\"hr_profile\":")
        .raw(if hrp { "true" } else { "false" });
    o.raw(",\"hr\":").raw(if hr { "true" } else { "false" });
    o.raw(",\"hint\":");
    match hint(file_name) {
        Some(h) => o.str(h),
        None => o.raw("null"),
    };
    crate::infusion::json(&mut o, whole.msn.as_ref());
    o.raw("}");
    Ok(o.0)
}
