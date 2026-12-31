//! The arrays of one spectrum decoded (`decode_peaks`) and put together with its header (`assemble`): `finish_spectrum` does both on the parser,
//! the browser's helper workers (`help::corriere`) do the first in another instance and send the arrays back.

use super::peaks_mobility::one_per_mz;
use super::{Array, ArrayKind, Extra, Item, Mobility, Spec, Spectrum};
use crate::error::Result;
use crate::mzmlarray::{decode_array, Inflate, Want};
use crate::numarray::Num;

/// The decoded arrays of a spectrum before they become a `Spectrum` (`assemble`): also what a decoder in another instance sends back (`help::corriere`).
#[derive(Default)]
pub(crate) struct Peaks {
    pub(crate) mz: Vec<f64>,
    pub(crate) it: Vec<f32>,
    pub(crate) wide: Option<Vec<f64>>,
    pub(crate) mob: Option<Vec<f64>>,
    /// Extra arrays as (`accession<TAB>name`, values); one that does not decode is left out, never a damage of the spectrum.
    pub(crate) extra: Vec<(String, Vec<f64>)>,
    /// An array was read at the width its bytes prove, not the one its label says (`Item::Rewidth`).
    pub(crate) rewidth: bool,
}

/// What `decode_peaks` needs of one array.
#[derive(Clone, Copy)]
pub(crate) struct Arr<'a> {
    pub(crate) kind: ArrayKind,
    pub(crate) num: Num,
    pub(crate) zlib: bool,
    pub(crate) text: &'a str,
    pub(crate) name: &'a str,
}

impl Array {
    pub(crate) fn arr(&self) -> Arr<'_> {
        Arr {
            kind: self.kind,
            num: self.num,
            zlib: self.zlib,
            text: &self.text,
            name: &self.name,
        }
    }
}

/// Extra arrays kept per spectrum; the rest are left out.
const MAX_EXTRA: usize = 16;

// one copy in the binary: the parser and the helpers of the browser share it
#[inline(never)]
pub(crate) fn decode_peaks<'a>(
    arrays: impl Iterator<Item = Arr<'a>> + Clone,
    len: usize,
    inf: &mut Inflate,
) -> Result<Peaks> {
    inf.take_rewidth();
    let mut p = decode_all(&mut arrays.clone(), len, inf)?;
    let (seen, again) = inf.take_rewidth();
    // a label that disagrees with the bytes is believed only when every array of the spectrum disagrees the same way (the 0.99 drafts): one array
    // alone that is half or double its declared size is a damaged array, never another width
    if again > 0 && again < seen {
        inf.allow_rewidth = false;
        let r = decode_all(&mut { arrays }, len, inf);
        inf.allow_rewidth = true;
        inf.take_rewidth();
        return r;
    }
    p.rewidth = again > 0;
    Ok(p)
}

// not generic: one copy in the binary for every caller
fn decode_all<'a>(
    arrays: &mut dyn Iterator<Item = Arr<'a>>,
    len: usize,
    inf: &mut Inflate,
) -> Result<Peaks> {
    let mut p = Peaks::default();
    for a in arrays {
        match a.kind {
            ArrayKind::Mobility => {
                p.mob = Some(decode_array(a.num, a.zlib, a.text, len, inf, Want::F64)?.0)
            }
            ArrayKind::Extra => {
                // at most MAX_EXTRA arrays of the declared length (and four times as many of any length) are held per spectrum
                let fits = |v: &Vec<f64>| len == 0 || v.len() == len;
                if p.extra.iter().filter(|(_, v)| fits(v)).count() >= MAX_EXTRA
                    || p.extra.len() >= 4 * MAX_EXTRA
                {
                    continue;
                }
                match decode_array(a.num, a.zlib, a.text, len, inf, Want::F64) {
                    Ok((v, _)) => p.extra.push((a.name.to_string(), v)),
                    // a damaged or oversized extra is left out; a resource error (memory, cancel) still stops the read
                    Err(e)
                        if crate::readers::damages_one(&e)
                            || e.key == "error.fixedLimit"
                            || e.key == "error.memoryBudget" => {}
                    Err(e) => return Err(e),
                }
            }
            ArrayKind::Mz => p.mz = decode_array(a.num, a.zlib, a.text, len, inf, Want::F64)?.0,
            ArrayKind::Intensity => {
                if a.num == Num::F32 {
                    p.it = decode_array(a.num, a.zlib, a.text, len, inf, Want::F32)?.1;
                    p.wide = None;
                } else {
                    let (w, f) = decode_array(a.num, a.zlib, a.text, len, inf, Want::Both)?;
                    p.it = f;
                    p.wide = Some(w);
                }
            }
            _ => {}
        }
    }
    Ok(p)
}

/// A spectrum as the parser delivers it: with its mobility, and whether its own data were damaged (`damaged`: it is the header with no points, or
/// with the points that were finite). The count goes to `Losses` (`readers::SPECTRUM_DAMAGED`), never a refusal of the file.
pub(crate) struct Decoded {
    pub(crate) spectrum: Spectrum,
    pub(crate) mobility: Option<Mobility>,
    pub(crate) extra: Vec<Extra>,
    pub(crate) damaged: bool,
    /// Its arrays were read at the width their bytes prove (`Item::Rewidth`).
    pub(crate) rewidth: bool,
}

impl Decoded {
    /// The items in file order: the damage marker, the mobility (when it has one), the spectrum.
    pub(crate) fn items(self) -> Vec<Item> {
        let mut out = Vec::with_capacity(3);
        if self.damaged {
            out.push(Item::Damaged {
                chromatogram: false,
            });
        }
        if self.rewidth {
            out.push(Item::Rewidth);
        }
        out.extend(self.mobility.map(Item::Mobility));
        out.extend(self.extra.into_iter().map(Item::Extra));
        out.push(Item::Spectrum(self.spectrum));
        out
    }
}

/// The header `s` with no points: its own data do not decode.
pub(crate) fn header_only(s: Spec) -> Decoded {
    Decoded {
        spectrum: with(s, Vec::new(), Vec::new(), None),
        mobility: None,
        extra: Vec::new(),
        damaged: true,
        rewidth: false,
    }
}

fn with(s: Spec, mz: Vec<f64>, it: Vec<f32>, wide: Option<Vec<f64>>) -> Spectrum {
    Spectrum {
        index: s.index,
        id: s.id,
        level: s.level,
        // a NaN or infinite RT reads 0 (counted by the caller)
        rt: if s.rt.is_finite() { s.rt } else { 0.0 },
        polarity: s.polarity,
        profile: s.profile,
        filter: s.filter,
        precursor: s.precursor,
        mz,
        intensity: it,
        wide,
    }
}

/// True when `ok` holds for every value: `&` without short-circuit, so the loop has no branch and vectorises.
fn all<T: Copy>(v: &[T], ok: impl Fn(T) -> bool) -> bool {
    v.iter().fold(true, |a, &x| a & ok(x))
}

/// The values of `v` whose flag in `keep` is set.
pub(super) fn pick<T: Copy>(v: &[T], keep: &[bool]) -> Vec<T> {
    v.iter()
        .zip(keep)
        .filter(|(_, k)| **k)
        .map(|(x, _)| *x)
        .collect()
}

/// The extra arrays of spectrum `index` as items: the key is `accession<TAB>name`.
fn named_extras(index: usize, extra: Vec<(String, Vec<f64>)>) -> Vec<Extra> {
    extra
        .into_iter()
        .map(|(k, values)| {
            let (cv, name) = k.split_once('\t').unwrap_or((&k, ""));
            Extra {
                index,
                cv: cv.to_string(),
                name: name.to_string(),
                values,
            }
        })
        .collect()
}

/// The spectrum of the header `s` with its decoded arrays `p`. A spectrum whose own data are damaged is never a refusal of the file: arrays that do
/// not decode to the declared count or to each other leave the header with no points; a NaN or infinite point is dropped (m/z and intensity, mobility
/// together, the rest kept) and a NaN or infinite RT reads 0; each is counted (`Decoded::damaged`). Both the parser and the helpers' answers pass here.
#[inline(never)]
pub(crate) fn assemble(s: Spec, p: Peaks) -> Result<Decoded> {
    let Peaks {
        mz,
        it,
        wide,
        mob,
        extra,
        rewidth,
    } = p;
    let mob_unit = s
        .arrays
        .iter()
        .rev()
        .find(|a| a.kind == ArrayKind::Mobility)
        .map_or("", |a| a.mobility);
    // arrays that all decode to another count than the spectrum declares were not decoded as written (a compression or number type this
    // reader does not know, changed bytes), and two arrays of other counts do not belong together: the spectrum is damaged, never noise
    // passed for peaks
    let off = |n: usize| s.len > 0 && n > 0 && n != s.len;
    if (off(mz.len()) && (off(it.len()) || it.is_empty())) || mz.len() != it.len() {
        return Ok(header_only(s));
    }
    let n = mz.len();
    // an array of another length does not belong to these peaks
    let mob = mob.filter(|m| m.len() == n && n > 0);
    let extra: Vec<(String, Vec<f64>)> = extra
        .into_iter()
        .filter(|(_, v)| v.len() == n && n > 0)
        .collect();
    // a branch-free pass over each array (vectorised); the rest runs only on a damaged file
    let sani = all(&mz, |v| v.is_finite())
        && all(&it, |v| v.is_finite())
        && wide.as_deref().is_none_or(|w| all(w, |v| v.is_finite()))
        && mob.as_deref().is_none_or(|m| all(m, |v| v.is_finite()))
        && extra.iter().all(|(_, v)| all(v, |x| x.is_finite()));
    let rt_bad = !s.rt.is_finite();
    let (mz, it, wide, mob, extra) = if sani {
        (mz, it, wide, mob, extra)
    } else {
        let fin = |v: &[f64], i: usize| v.get(i).is_none_or(|x| x.is_finite());
        let keep: Vec<bool> = (0..n)
            .map(|i| {
                fin(&mz, i)
                    && it.get(i).is_none_or(|x| x.is_finite())
                    && wide.as_deref().is_none_or(|w| fin(w, i))
                    && mob.as_deref().is_none_or(|m| fin(m, i))
                    && extra.iter().all(|(_, v)| fin(v, i))
            })
            .collect();
        (
            pick(&mz, &keep),
            pick(&it, &keep),
            wide.map(|w| pick(&w, &keep)),
            mob.map(|m| pick(&m, &keep)),
            extra
                .into_iter()
                .map(|(k, v)| (k, pick(&v, &keep)))
                .collect(),
        )
    };
    let damaged = !sani || rt_bad || s.odd;
    // one m/z seen at several mobilities is one peak of the spectrum, as in the readers of the makers' files
    let (mut points, mut mob) = ((mz, it, wide, extra), mob);
    let apart = one_per_mz(&mut points, &mut mob);
    let (mz, it, wide, extra) = points;
    let mobility = (mob.is_some() || s.mobility_scan.is_some()).then_some(Mobility {
        index: s.index,
        values: mob,
        apart,
        unit: mob_unit,
        scan: s.mobility_scan,
    });
    let extra = named_extras(s.index, extra);
    Ok(Decoded {
        spectrum: with(s, mz, it, wide),
        mobility,
        extra,
        damaged,
        rewidth,
    })
}
