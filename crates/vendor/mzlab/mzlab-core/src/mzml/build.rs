//! A spectrum or chromatogram of the engine's mzML reader built from its header as the shared reader (`spechead`) gives it: level, RT in minutes
//! for every unit, the immediate precursor, the arrays with their number type (refused when the file does not say it) and an SRM's Q1/Q3 from its
//! isolation windows.

use super::{mobility_of, Array, ArrayKind, Chrom, Spec};
use crate::error::{Error, Result};
use crate::numarray::Num;
use crate::spechead::{self, ArrayHead, Head, RtUnit, Stage, Term};

/// The level of the spectra read so far, by id, newest last. A `spectrumRef` names a recent scan (the MS1 of its cycle), so the lookup walks back
/// from the newest over at most `LOOKBACK` of them; one further back falls to the last listed precursor. Kept bounded so large files do not retain
/// every spectrum id.
#[derive(Default)]
pub(super) struct Levels(std::collections::VecDeque<(String, u8)>);

const LOOKBACK: usize = 4096;

impl Levels {
    pub(super) fn push(&mut self, id: String, level: u8) {
        if self.0.len() == LOOKBACK {
            self.0.pop_front();
        }
        self.0.push_back((id, level));
    }
    fn get(&self, id: &str) -> Option<u8> {
        self.0.iter().rev().find(|(k, _)| k == id).map(|&(_, l)| l)
    }
}

/// Where a damaged item is named: its id, else its 1-based position.
fn who(h: &Head, n: usize) -> String {
    super::name_of(&h.id, h.index.unwrap_or(n))
}

/// The kind of an array from its terms (the first m/z, intensity, time or mobility term), the mobility unit and the name of an extra array.
fn kind_of(t: &spechead::Terms) -> (ArrayKind, &'static str, String) {
    let mut kind = ArrayKind::Other;
    let mut mobility = "";
    let mut name = String::new();
    let mut extra: Option<String> = None;
    for term in &t.0 {
        let k = match term.acc.as_str() {
            "MS:1000514" => ArrayKind::Mz,
            // the y values of a flow, pressure or temperature trace have an array of their own
            "MS:1000515" | "MS:1000820" | "MS:1000821" | "MS:1000822" => ArrayKind::Intensity,
            "MS:1000595" => ArrayKind::Time,
            // charge, signal-to-noise and named arrays are kept next to the peaks; they never outrank an m/z, intensity, time or mobility term
            "MS:1000516" | "MS:1000517" | "MS:1000786" => {
                if extra.is_none() {
                    let n = if term.acc == "MS:1000786" {
                        &term.value
                    } else {
                        &term.name
                    };
                    let n = if n.is_empty() { &term.name } else { n };
                    extra = Some(format!("{}\t{n}", term.acc));
                }
                continue;
            }
            acc => match super::mobility_of_array(acc, &term.unit_acc) {
                Some(u) => {
                    mobility = u;
                    ArrayKind::Mobility
                }
                None => continue,
            },
        };
        kind = k;
        break;
    }
    if kind == ArrayKind::Other
        && let Some(n) = extra
    {
        kind = ArrayKind::Extra;
        name = n;
    }
    (kind, mobility, name)
}

/// The array of `a`: its kind (the first m/z, intensity, time or mobility term), number type, zlib flag and the minutes per time unit.
fn array(a: ArrayHead, item: &str, fallback_len: usize) -> Result<Array> {
    let t = &a.terms;
    let (mut kind, mobility, name) = kind_of(t);
    // numpress alone and followed by zlib: read as plain floats, a zlib variant gives garbage or an infinity
    if t.0
        .iter()
        .any(|x| crate::numpress::ACCESSIONS.contains(&x.acc.as_str()))
    {
        return Err(Error::new("err.file.numpress"));
    }
    // zstd arrays (MS:1003780-85) are read by the readers module (`np_rewrite`), as numpress ones are: the engine keeps its refusal
    if t.0
        .iter()
        .any(|x| crate::numarray::ZSTD_ACCESSIONS.contains(&x.acc.as_str()))
    {
        return Err(Error::new("err.file.zstd"));
    }
    let has_data = !a.text.trim().is_empty();
    // the arrays of an imzML are in its `.ibd` (IMS:1000102 says where): read without it, a file full of data would give empty spectra
    if !has_data && t.has("IMS:1000102") {
        return Err(Error::new("err.file.imzmlPair").with("name", item));
    }
    let num = t.0.iter().find_map(|x| Num::of_accession(&x.acc));
    // an extra array that does not state its number type is left out rather than read as 64-bit
    if kind == ArrayKind::Extra && num.is_none() {
        kind = ArrayKind::Other;
    }
    let num = match num {
        Some(n) => n,
        // 32-bit data read as 64-bit is garbage: a file that does not say its number type is refused
        None if has_data && !matches!(kind, ArrayKind::Other | ArrayKind::Extra) => {
            return Err(Error::new("err.file.mzmlPrecision").with("scan", item));
        }
        None => Num::F64,
    };
    // a pre-1.0 draft stores big-endian values: one byte swap here, and the decoders read little-endian as for any file
    let mut zlib = t.has("MS:1000574");
    let mut text = a.text;
    if a.big_endian && has_data {
        match crate::mzmlarray::big_to_little(num, zlib, &text, a.length.unwrap_or(fallback_len)) {
            Ok(le) => (zlib, text) = (false, le),
            // an extra array that cannot be swapped is left out, as one that cannot be decoded is: the peaks stay
            Err(_) if matches!(kind, ArrayKind::Extra | ArrayKind::Other) => {
                (kind, text) = (ArrayKind::Other, String::new())
            }
            Err(e) => return Err(e),
        }
    }
    let minutes = t.get("MS:1000595").map_or(1.0, |x| RtUnit::of(x).minutes());
    Ok(Array {
        kind,
        num,
        zlib,
        minutes,
        mobility,
        name,
        text,
    })
}

fn arrays(h: &mut Head, item: &str) -> Result<Vec<Array>> {
    let mut out = Vec::with_capacity(h.arrays.len());
    let default_len = h.length.unwrap_or(0);
    for a in std::mem::take(&mut h.arrays) {
        out.push(array(a, item, default_len)?);
    }
    Ok(out)
}

/// `arrays`, but an array the reader cannot use (`err.file.*`) leaves the item with no arrays and `true`: its own data are damaged, the file is not.
fn arrays_loose(h: &mut Head, item: &str) -> Result<(Vec<Array>, bool)> {
    match arrays(h, item) {
        Ok(a) => Ok((a, false)),
        // a Numpress array stays a refusal of the file: the page's engine does not decode it, and the loader routes the file to the module that does
        Err(e)
            if e.key != "err.file.numpress"
                && e.key != "err.file.zstd"
                && crate::readers::damages_one(&e) =>
        {
            Ok((Vec::new(), true))
        }
        Err(e) => Err(e),
    }
}

/// The spectrum of header `h` (the `n`-th of the file), `None` for an optical spectrum (`mzml_dad` reads those). `levels` gives the level of the
/// spectra read so far, by id, for the immediate precursor of an MSn scan.
pub(super) fn spectrum(mut h: Head, n: usize, levels: &Levels) -> Result<Option<Spec>> {
    // optical detector (`MS:1000804`) and its emission and absorption children; kept here because `mzml_dad` is behind a feature
    if ["MS:1000804", "MS:1000805", "MS:1000806"]
        .iter()
        .any(|t| h.terms.has(t))
    {
        return Ok(None);
    }
    let item = who(&h, n);
    let level = h.level();
    let loose;
    let stages: &[Stage] =
        if h.precursors.is_empty() && (h.terms.has("MS:1000744") || h.terms.has("MS:1000827")) {
            loose = [Stage::loose(&h.terms)];
            &loose
        } else {
            &h.precursors
        };
    let keys: Vec<_> = stages
        .iter()
        .map(|s| (s.target(), s.selected(), s.refer.as_deref()))
        .collect();
    let precursor = spechead::immediate(&keys, level, None, &|r| levels.get(r))
        .and_then(|i| stages.get(i))
        .and_then(|s| s.selected().or(s.target()));
    // the scan's own mobility first, then one a precursor's selected ion carries
    let mut lists: Vec<&[Term]> = vec![&h.terms.0];
    for s in &h.precursors {
        lists.push(&s.ion.0);
        lists.push(&s.window.0);
    }
    let mobility_scan = lists
        .iter()
        .flat_map(|l| l.iter())
        .find_map(|t| mobility_of(&t.acc).zip(t.float()).map(|(u, v)| (v, u)));
    // before the arrays are taken out of the header
    let len = h.declared().unwrap_or(0);
    let (arrays, unreadable) = arrays_loose(&mut h, &item)?;
    Ok(Some(Spec {
        index: h.index.unwrap_or(n),
        len,
        level,
        rt: h.rt_minutes(),
        polarity: h.polarity(),
        profile: h.profile(),
        filter: h.filter().to_string(),
        precursor,
        mobility_scan,
        arrays,
        odd: h.odd(),
        unreadable,
        id: h.id,
    }))
}

/// The number after `key` in an id ("SRM SIC Q1=400.2 Q3=150.1").
pub(super) fn number_after(id: &str, key: &str) -> Option<f64> {
    let k = id.find(key)? + key.len();
    let rest = &id[k..];
    let end = rest
        .find(|c: char| !(c.is_ascii_digit() || c == '.'))
        .unwrap_or(rest.len());
    rest[..end].parse().ok()
}

/// Follow trace_points_raw: last intensity/pressure array, otherwise first Other/Extra.
/// The writer keeps the unit as the instrument spells it in a userParam: it wins over the name of the vocabulary, and over the counts of an array without a term.
pub(crate) fn unit_of(h: &Head) -> String {
    let mut fallback = "";
    let mut unit = None;
    'arrays: for a in h.arrays.iter().rev() {
        for term in &a.terms.0 {
            match term.acc.as_str() {
                "MS:1000515" | "MS:1000820" | "MS:1000821" | "MS:1000822" => {
                    unit = Some(term.unit_name.as_str());
                    break 'arrays;
                }
                "MS:1000514" | "MS:1000595" => continue 'arrays,
                acc if mobility_of(acc).is_some() => continue 'arrays,
                _ => {}
            }
        }
        fallback = a
            .terms
            .0
            .iter()
            .find(|t| !t.unit_name.is_empty())
            .map_or("", |t| t.unit_name.as_str());
    }
    let unit = unit.unwrap_or(fallback);
    match h.terms.user("unit").or_else(|| h.terms.user("unit\u{e0}")) {
        Some(u) if !u.is_empty() => u.to_string(),
        _ => unit.to_string(),
    }
}

/// One array of an optical row or trace decoded as the spectrum path does (terms from a param group, number type, zlib), with the same refusals:
/// a file that does not say its number type is `err.file.mzmlPrecision`. `limit` caps the values it may inflate to; `want` picks the width kept.
pub(crate) fn decode_head(
    a: ArrayHead,
    item: &str,
    limit: usize,
    inf: &mut crate::mzmlarray::Inflate,
    want: crate::mzmlarray::Want,
) -> Result<(Vec<f64>, Vec<f32>)> {
    let unsaid = !a.text.trim().is_empty()
        && !a
            .terms
            .0
            .iter()
            .any(|x| Num::of_accession(&x.acc).is_some());
    // `limit` only caps the inflate; it is not a declared length (an optical array has none), so the draft conversion keeps its undeclared bound
    let arr = array(a, item, 0)?;
    if unsaid {
        return Err(Error::new("err.file.mzmlPrecision").with("scan", item));
    }
    crate::mzmlarray::decode_array(arr.num, arr.zlib, &arr.text, limit, inf, want)
}

/// The (time in minutes, intensity) of the chromatogram of header `h` (the `n`-th of the file) with its arrays' text kept: what the index reader
/// (`mzmlhead`) decodes with, by the same routine as the parse (`trace_points`). `limit` caps the values an array may inflate to; `with_y` false
/// decodes the time array alone.
pub(crate) fn trace(
    mut h: Head,
    n: usize,
    limit: usize,
    with_y: bool,
    inf: &mut crate::mzmlarray::Inflate,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let item = who(&h, n);
    let arrays = arrays(&mut h, &item)?;
    super::trace_points(&h.id, h.index.unwrap_or(n), limit, &arrays, with_y, inf)
}

/// The chromatogram of header `h` (the `n`-th of the file).
pub(super) fn chromatogram(mut h: Head, n: usize) -> Result<Chrom> {
    let item = who(&h, n);
    // every term of the chromatogram, its arrays and its precursor and product decides its kind (as in `mzlab/reader/mzml.py`)
    let any = |accs: &[&str]| h.any(accs);
    let unit = unit_of(&h);
    let pda = any(&["MS:1000812", "MS:1000813"]);
    let pressure = any(&["MS:1003019"]);
    let srm = any(&["MS:1001473"]);
    let ms_term = any(&[
        "MS:1000235",
        "MS:1000627",
        "MS:1000628",
        "MS:1001473",
        "MS:1001472",
    ]);
    // Q1 and Q3 are the targets of the precursor and product isolation windows; an id in the msconvert form is the fallback
    let q1 = h.precursors.first().and_then(Stage::target);
    let q3 = h.products.first().and_then(Stage::target);
    // before the arrays are taken out of the header
    let len = h.declared().unwrap_or(0);
    let (arrays, unreadable) = arrays_loose(&mut h, &item)?;
    Ok(Chrom {
        index: h.index.unwrap_or(n),
        len,
        arrays,
        unreadable,
        unit,
        pda,
        pressure,
        ms_term,
        srm,
        q1,
        q3,
        id: h.id,
    })
}
