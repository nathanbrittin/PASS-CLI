//! One spectrum of an mzData 1.05 file (the PSI format that came before mzML): the `spectrumDesc` (level, time, polarity, precursors) and the two arrays,
//! base64 with the precision and byte order the file names on each `<data>`. Written from the mzData schema; a length read from the file is checked
//! against `Limits` before it allocates.

use base64::Engine;
use mzlab_core::error::{Error, Result};
use mzlab_core::readers::Limits;

use super::mzxml_scan::{attr, name, tags, Tag};

/// The most precursors kept for a spectrum.
const CAP: usize = 64;

/// A precursor of the spectrum: the terms of `ionSelection` and `activation`.
#[derive(Default, Clone)]
pub(super) struct Precursor {
    pub(super) spectrum_ref: String,
    pub(super) mz: Option<f64>,
    pub(super) charge: Option<f64>,
    pub(super) intensity: Option<f64>,
    pub(super) method: String,
    pub(super) energy: Option<f64>,
}

/// What a spectrum says before its arrays.
#[derive(Default)]
pub(super) struct Desc<'a> {
    pub(super) id: String,
    pub(super) level: Option<u8>,
    /// Minutes.
    pub(super) rt: Option<f64>,
    pub(super) polarity: i8,
    /// `spectrumType="continuous"`.
    pub(super) profile: bool,
    pub(super) scan_mode: String,
    pub(super) window: Option<(f64, f64)>,
    pub(super) precursors: Vec<Precursor>,
    /// The `<data>` tag and text of the m/z array and of the intensity array.
    pub(super) mz: Option<(Tag<'a>, &'a str)>,
    pub(super) inten: Option<(Tag<'a>, &'a str)>,
    /// What is broken in the description (time, level, precursor m/z, method or a tag): the spectrum counts as damaged. A charge or an energy written
    /// with its unit (`25 eV`) is only left out: the spectrum is good without it.
    pub(super) broken: Option<&'static str>,
}

/// Which array the `<data>` that comes next belongs to.
#[derive(Clone, Copy, PartialEq)]
enum Arr {
    None,
    Mz,
    Inten,
    Other,
}

fn num(s: &str) -> Option<f64> {
    s.trim().parse().ok().filter(|x: &f64| x.is_finite())
}

fn opt_num(s: &str, broken: &mut Option<&'static str>, why: &'static str) -> Option<f64> {
    if s.trim().is_empty() {
        return None;
    }
    let v = num(s);
    if v.is_none() {
        broken.get_or_insert(why);
    }
    v
}

/// A cvParam is named by its `name` or by the accession of the PSI vocabulary of mzData (`PSI:10000NN`).
fn is(g: Tag, nm: &str, acc: &str) -> bool {
    attr(g, "name") == nm || attr(g, "accession") == acc
}

fn cv_param(g: Tag, d: &mut Desc<'_>, in_prec: bool) {
    let v = attr(g, "value");
    match d.precursors.last_mut().filter(|_| in_prec) {
        Some(p) => {
            if is(g, "MassToChargeRatio", "PSI:1000040") {
                p.mz = opt_num(v, &mut d.broken, "precursor m/z is not a number");
            } else if is(g, "ChargeState", "PSI:1000041") {
                p.charge = num(v);
            } else if is(g, "Intensity", "PSI:1000042") {
                p.intensity = num(v);
            } else if is(g, "Method", "PSI:1000044") {
                if v.contains('\u{FFFD}') {
                    d.broken
                        .get_or_insert("activation method is not valid UTF-8");
                } else {
                    p.method = v.trim().to_string();
                }
            } else if is(g, "CollisionEnergy", "PSI:1000045") {
                p.energy = num(v);
            }
        }
        None => {
            if is(g, "TimeInMinutes", "PSI:1000038") {
                d.rt = opt_num(v, &mut d.broken, "retention time is not a number");
            } else if is(g, "TimeInSeconds", "PSI:1000039") {
                d.rt =
                    d.rt.or(opt_num(v, &mut d.broken, "retention time is not a number")
                        .map(|s| s / 60.0));
            } else if is(g, "Polarity", "PSI:1000037") {
                d.polarity = match v.trim().to_ascii_lowercase().as_str() {
                    "positive" | "+" => 1,
                    "negative" | "-" => -1,
                    _ => 0,
                };
            } else if is(g, "ScanMode", "PSI:1000036") {
                d.scan_mode = v.trim().to_string();
            }
        }
    }
}

/// Reads the text of one spectrum (from its `<spectrum` to its `</spectrum>`, or a head of it that reaches the arrays).
pub(super) fn desc(t: &str) -> Result<Desc<'_>> {
    let mut d = Desc::default();
    let (mut arr, mut in_prec, mut seen) = (Arr::None, false, false);
    let text = |after: usize| {
        t.get(after..)
            .and_then(|x| x.split('<').next())
            .unwrap_or("")
            .trim()
    };
    tags(t, &mut |g, after| {
        if g.bytes()
            .any(|b| b < 0x20 && !matches!(b, b'\t' | b'\r' | b'\n'))
        {
            d.broken.get_or_insert("broken tag");
        }
        match name(g) {
            "spectrum" if !seen => {
                seen = true;
                d.id = attr(g, "id").trim().to_string();
            }
            "acqSpecification" => d.profile = attr(g, "spectrumType") == "continuous",
            "spectrumInstrument" => {
                let lv = attr(g, "msLevel").trim();
                d.level = if lv.is_empty() {
                    None
                } else {
                    match lv.parse::<u8>().ok().filter(|&n| n <= 20) {
                        Some(n) => Some(n),
                        None => {
                            d.broken.get_or_insert("msLevel is not a level");
                            None
                        }
                    }
                };
                d.window = num(attr(g, "mzRangeStart")).zip(num(attr(g, "mzRangeStop")));
            }
            "precursor" if d.precursors.len() < CAP => {
                in_prec = true;
                d.precursors.push(Precursor {
                    spectrum_ref: attr(g, "spectrumRef").trim().to_string(),
                    ..Precursor::default()
                });
            }
            "/precursor" => in_prec = false,
            "cvParam" => cv_param(g, &mut d, in_prec),
            "mzArrayBinary" => arr = Arr::Mz,
            "intenArrayBinary" => arr = Arr::Inten,
            "supDataArrayBinary" | "supDataBinary" => arr = Arr::Other,
            "data" => {
                let body = if g.ends_with('/') { "" } else { text(after) };
                match arr {
                    Arr::Mz if d.mz.is_none() => d.mz = Some((g, body)),
                    Arr::Inten if d.inten.is_none() => d.inten = Some((g, body)),
                    _ => {}
                }
            }
            _ => {}
        }
        true
    });
    if !seen {
        return Err(xml("no <spectrum> in its bytes"));
    }
    Ok(d)
}

fn xml(why: &str) -> Error {
    Error::new("err.file.xml").with("detail", why)
}

/// The values of one `<data>` array. `precision` 32 or 64 (default 32), `endian` big or little (default little, as the schema's examples), `length` the count.
pub(super) fn values(tag: Tag, body: &str, limits: &Limits) -> Result<(Vec<f64>, bool)> {
    let width = match attr(tag, "precision").trim() {
        "" | "32" => 4usize,
        "64" => 8,
        _ => return Err(xml("unsupported <data> precision")),
    };
    let big = match attr(tag, "endian").trim() {
        "" | "little" => false,
        "big" => true,
        _ => return Err(xml("unsupported <data> endian")),
    };
    let declared = match attr(tag, "length").trim() {
        "" => None,
        s => Some(limits.ok_entries(s.parse::<u64>().map_err(|_| xml("bad <data> length"))?)?),
    };
    let cap = declared.unwrap_or(limits.entries);
    let max_bytes = usize::try_from(limits.byte)
        .unwrap_or(usize::MAX)
        .min(cap.saturating_mul(width));
    let clean: Vec<u8> = body.bytes().filter(|c| !c.is_ascii_whitespace()).collect();
    if clean.len() / 4 * 3 > max_bytes + 3 {
        return Err(Error::fixed_limit("mzData array", max_bytes as u64));
    }
    let raw = mzlab_core::numarray::BASE64
        .decode(&clean)
        .map_err(|e| Error::new("err.file.base64").with("detail", e))?;
    if !raw.len().is_multiple_of(width) {
        return Err(xml("<data> ends inside a value"));
    }
    let n = raw.len() / width;
    if let Some(d) = declared.filter(|&d| d != n) {
        return Err(xml(&format!("<data> declares {d} values and holds {n}")));
    }
    let mut out = Vec::new();
    out.try_reserve_exact(n)
        .map_err(|_| Error::memory_budget())?;
    for c in raw.chunks_exact(width) {
        out.push(match (width, big) {
            (4, true) => f64::from(f32::from_be_bytes([c[0], c[1], c[2], c[3]])),
            (4, false) => f64::from(f32::from_le_bytes([c[0], c[1], c[2], c[3]])),
            (_, true) => f64::from_be_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]),
            _ => f64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]),
        });
    }
    Ok((out, width == 8))
}

/// The m/z and intensity arrays of one spectrum and whether the intensities are 64-bit.
pub(super) fn arrays(t: &str, limits: &Limits) -> Result<(Vec<f64>, Vec<f64>, bool)> {
    let d = desc(t)?;
    // both arrays are required: an empty spectrum writes them with no values
    let get = |a: Option<(&str, &str)>| match a {
        Some((g, b)) => values(g, b, limits),
        None => Err(xml("a spectrum lacks a <data> array")),
    };
    let (mz, _) = get(d.mz)?;
    let (it, wide) = get(d.inten)?;
    if mz.len() != it.len() {
        return Err(xml("the m/z and intensity arrays differ in length"));
    }
    Ok((mz, it, wide))
}
