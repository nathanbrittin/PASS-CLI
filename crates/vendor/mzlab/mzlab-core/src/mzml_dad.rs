//! The 2D optical (DAD / PDA) matrix of an mzML, read into the `DadData` the `.wiff` reader fills, so `/api/map?kind=pda`, `/api/uvspec` and
//! `/api/uvxic` answer the same JSON for both. Two layouts: a `dad_matrix` array in the PDA `<chromatogram>`, or `<spectrum>` elements with
//! `MS:1000804` (electromagnetic radiation spectrum); the standard 1D `<chromatogram id="TWC">` (`MS:1000813`) fills the total-wavelength trace. Used by `itemroutes`, through `dad_memo`: the matrix is read once per file, then every route slices it in memory.

use std::collections::hash_map::DefaultHasher;
use std::hash::Hasher;
use std::sync::{Arc, Mutex};

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::mzml::decode_head;
use crate::mzmlarray::{Inflate, Want};
use crate::mzmlhead::{find, find_tag, text, Mzml};
use crate::spechead::{self, ArrayHead, Groups, Head, RtUnit};
use crate::wiff::dad::DadData;

/// Bytes read per step when walking the file for UV spectra.
const STEP: u64 = 4 << 20;
/// Bytes of each of the three samples (head, middle, tail) that, with the size, tell one file from another in the memo.
const PROBE: u64 = 64 << 10;
/// Matrices held at most, and their values (f32) in total: the oldest go first.
const HELD_MAX: usize = 16;
const HELD_VALUES: usize = 64 << 20;
/// Values an array may inflate to at least: the declared length of a matrix array is shorter than the array.
const MIN_VALUES: usize = 8 << 20;

/// Terms of an optical spectrum: `MS:1000804` and its children, emission and absorption (the PSI PDA example is typed absorption).
const OPTICAL: [&[u8]; 3] = [b"MS:1000804", b"MS:1000805", b"MS:1000806"];

/// Whether a spectrum header says it is an optical spectrum and not a scan.
pub(crate) fn is_optical(terms: &crate::spechead::Terms) -> bool {
    OPTICAL
        .iter()
        .any(|t| std::str::from_utf8(t).is_ok_and(|t| terms.has(t)))
}

/// The matrices already read, by fingerprint of the file; `None` = the file has none (a file without a DAD is not walked again).
type Held = Vec<(u64, Option<Arc<DadData>>)>;
static HELD: Mutex<Held> = Mutex::new(Vec::new());

impl<R: ReadAt> Mzml<R> {
    /// The optical matrix of the file, or `None` when it has no more than the 1D PDA trace.
    pub fn dad(&mut self) -> Result<Option<DadData>> {
        let tail = self.chrom_tail()?;
        let groups = match &tail {
            Some(t) => self.groups_of(t)?,
            None => Groups::new(),
        };
        let from_tail = match tail.as_deref() {
            Some(t) => matrix_of(t, &groups)?,
            None => None,
        };
        let Some(mut d) = (match from_tail {
            Some(d) => Some(d),
            None => self.dad_spectra()?,
        }) else {
            return Ok(None);
        };
        // the trace is kept only when it has one point per matrix row
        if let Some(twc) = match tail.as_deref() {
            Some(t) => twc_trace(t, &groups)?,
            None => None,
        } && twc.len() == d.time_min.len()
        {
            d.twc_mau = twc;
        }
        Ok(Some(d))
    }

    /// `dad()` read once per file: a click on the PDA trace or a new wavelength only slices the matrix in memory (the `MS:1000804` layout walks the whole file).
    pub fn dad_memo(&mut self) -> Result<Option<Arc<DadData>>> {
        let key = self.fingerprint()?;
        if let Ok(h) = HELD.lock()
            && let Some((_, d)) = h.iter().find(|(k, _)| *k == key)
        {
            return Ok(d.clone());
        }
        let d = self.dad()?.map(Arc::new);
        if let Ok(mut h) = HELD.lock() {
            h.push((key, d.clone()));
            let size = |h: &Held| {
                h.iter()
                    .filter_map(|(_, d)| d.as_ref())
                    .map(|d| d.matrix_mau.len())
                    .sum::<usize>()
            };
            while h.len() > HELD_MAX || (h.len() > 1 && size(&h) > HELD_VALUES) {
                h.remove(0);
            }
        }
        Ok(d)
    }

    /// Size and hash of the first, middle and last `PROBE` bytes: the same bytes give the same matrix, whatever the name or the slot of the file.
    fn fingerprint(&mut self) -> Result<u64> {
        let mut h = DefaultHasher::new();
        h.write_u64(self.size);
        let mid = (self.size / 2).saturating_sub(PROBE / 2);
        for a in [0, mid, self.size.saturating_sub(PROBE)] {
            h.write(&self.read(a, a + PROBE)?);
        }
        Ok(h.finish())
    }

    /// The file from `<chromatogramList` to the end (the chromatograms close the file, so only its tail is read), or `None` without one.
    fn chrom_tail(&mut self) -> Result<Option<Vec<u8>>> {
        let mut n: u64 = 1 << 20;
        loop {
            let from = self.size.saturating_sub(n);
            let tail = self.read(from, self.size)?;
            if let Some(p) = find(&tail, b"<chromatogramList", 0) {
                return Ok(Some(tail[p..].to_vec()));
            }
            if from == 0 {
                return Ok(None);
            }
            n *= 4;
        }
    }

    /// The `MS:1000804` spectra, walking the file in steps (a spectrum that does not fit grows the step).
    fn dad_spectra(&mut self) -> Result<Option<DadData>> {
        let (mut pos, mut step) = (0u64, STEP);
        let (mut times, mut mat): (Vec<f64>, Vec<f32>) = (vec![], vec![]);
        // one inflater and the wavelength axis of the first row: the other rows carry the same text, which is compared, not decoded again
        let (mut inf, mut grid) = (Inflate::new(), Grid::default());
        while pos < self.size {
            let chunk = self.read(pos, (pos + step).min(self.size))?;
            let last = pos + step >= self.size;
            // every complete spectrum of the chunk, so each byte of the file is read about once
            let (mut at, mut done) = (0usize, None);
            while let Some(a) = find_tag(&chunk, b"<spectrum", at) {
                let Some(b) = find(&chunk, b"</spectrum>", a) else {
                    done = Some(a);
                    break;
                };
                let block = &chunk[a..b + 11];
                // the term sits in the block or, with a param group, in the group it refers to: only those blocks are parsed
                let groups = self.groups_of(block)?;
                if (OPTICAL.iter().any(|t| find(block, t, 0).is_some())
                    || find(block, b"referenceableParamGroupRef", 0).is_some())
                    && let Some((t, w, y)) = uv_row(block, &groups, &mut inf, &grid)?
                {
                    if let Some((w, head)) = w
                        && grid.wl.is_empty()
                    {
                        grid = Grid { wl: w, head };
                    }
                    // a row on another wavelength grid cannot join the matrix
                    if y.len() == grid.wl.len() {
                        times.push(t);
                        mat.extend_from_slice(&y);
                    }
                }
                at = b + 11;
            }
            match done {
                Some(_) if last => break,
                // a spectrum longer than the chunk: read twice as much from its start
                Some(0) => step *= 2,
                Some(a) => pos += a as u64,
                None if at > 0 => pos += at as u64,
                None => pos += (chunk.len() as u64).saturating_sub(10).max(1),
            }
        }
        Ok(build(times, grid.wl, mat))
    }
}

/// A decoded array, or `None` for a damaged one (the row is dropped); a file that does not say its number type is refused outright.
fn kept<T>(r: Result<T>) -> Result<Option<T>> {
    match r {
        Ok(v) => Ok(Some(v)),
        Err(e) if e.key == "err.file.mzmlPrecision" => Err(e),
        Err(_) => Ok(None),
    }
}

/// The header of the `<chromatogram>` or `<spectrum>` in `block`, with the text of its arrays.
fn head_of(block: &[u8], groups: &Groups) -> Option<Head> {
    spechead::parse_binary(&text(block), groups)
}

/// The absorbance of the standard `<chromatogram id="TWC">` (`MS:1000813` / `MS:1000812`) in `list`.
fn twc_trace(list: &[u8], groups: &Groups) -> Result<Option<Vec<f64>>> {
    let mut at = 0;
    while let Some(a) = find_tag(list, b"<chromatogram", at) {
        let Some(b) = find(list, b"</chromatogram>", a) else {
            return Ok(None);
        };
        let block = &list[a..b + 15];
        at = b;
        let Some(h) = head_of(block, groups) else {
            return Ok(None);
        };
        if !(h.id == "TWC" || h.terms.has("MS:1000813") || h.terms.has("MS:1000812")) {
            continue;
        }
        let item = h.id.clone();
        let mut y = None;
        for arr in h.arrays {
            if arr.terms.has("MS:1000515") {
                y = kept(decode_head(
                    arr,
                    &item,
                    MIN_VALUES,
                    &mut Inflate::new(),
                    Want::F64,
                ))?
                .map(|v| v.0);
            }
        }
        return Ok(y.filter(|v| !v.is_empty()));
    }
    Ok(None)
}

/// A matrix of `nt` rows by `nl` columns on a uniform grid, or `None` when the shape does not fit the values.
fn build(times: Vec<f64>, wl: Vec<f64>, mat: Vec<f32>) -> Option<DadData> {
    let (nt, nl) = (times.len(), wl.len());
    if nt == 0 || nl == 0 || mat.len() != nt * nl {
        return None;
    }
    let (w0, w1) = (*wl.first()?, *wl.last()?);
    let step = if nl > 1 {
        (w1 - w0) / (nl - 1) as f64
    } else {
        1.0
    };
    Some(DadData {
        duration_min: *times.last()?,
        time_min: times,
        twc_mau: vec![],
        wavelengths_nm: wl,
        wl_start_nm: w0,
        wl_stop_nm: w1,
        wl_step_nm: step,
        matrix_mau: mat,
    })
}

/// The `dad_matrix` array of the chromatograms in `list`, with the time and wavelength axes its `userParam`s give (minutes, nanometres).
fn matrix_of(list: &[u8], groups: &Groups) -> Result<Option<DadData>> {
    let mut at = 0;
    while let Some(a) = find_tag(list, b"<chromatogram", at) {
        let Some(b) = find(list, b"</chromatogram>", a) else {
            break;
        };
        at = b;
        let Some(h) = head_of(&list[a..b + 15], groups) else {
            break;
        };
        let item = h.id.clone();
        if let Some(arr) = h
            .arrays
            .into_iter()
            .find(|x| x.terms.0.iter().any(|t| t.value == "dad_matrix"))
        {
            return from_array(arr, &item);
        }
    }
    Ok(None)
}

fn from_array(arr: ArrayHead, item: &str) -> Result<Option<DadData>> {
    let user = |k: &str| arr.terms.user(k)?.trim().parse::<f64>().ok();
    let axes = (|| {
        Some((
            (user("n_rt")? as usize, user("n_wl")? as usize),
            (user("rt_start")?, user("rt_stop")?),
            (user("wl_start")?, user("wl_step")?),
        ))
    })();
    let Some(((nt, nl), (t0, t1), (w0, step))) = axes else {
        return Ok(None);
    };
    let limit = nt.saturating_mul(nl).max(MIN_VALUES);
    // the matrix holds nt * nl values: the declared count of a draft array without arrayLength
    let arr = ArrayHead {
        length: arr.length.or(Some(nt.saturating_mul(nl))),
        ..arr
    };
    let Some((vals, _)) = kept(decode_head(
        arr,
        item,
        limit,
        &mut Inflate::new(),
        Want::F64,
    ))?
    else {
        return Ok(None);
    };
    let at = |n: usize, a: f64, d: f64| (0..n).map(|i| a + d * i as f64).collect::<Vec<_>>();
    let dt = if nt > 1 {
        (t1 - t0) / (nt - 1) as f64
    } else {
        0.0
    };
    #[allow(clippy::cast_possible_truncation)]
    let mat = vals.iter().map(|&v| v as f32).collect();
    Ok(build(at(nt, t0, dt), at(nl, w0, step), mat))
}

/// (time in minutes, the new wavelength axis with its array, absorbance) of one optical row.
type UvRow = (f64, Option<(Vec<f64>, ArrayHead)>, Vec<f32>);

/// The wavelength axis of the first row and the array (terms and text) it was decoded from.
#[derive(Default)]
struct Grid {
    wl: Vec<f64>,
    head: ArrayHead,
}

/// One `<spectrum>` with `MS:1000804`: (time in minutes, the wavelengths with the array they come from when they are not those of `grid`, absorbance).
/// A row whose wavelength array is the one of `grid` is not decoded again; its length is the one of `grid`.
fn uv_row(block: &[u8], groups: &Groups, inf: &mut Inflate, grid: &Grid) -> Result<Option<UvRow>> {
    let Some(h) = head_of(block, groups).filter(|h| is_optical(&h.terms)) else {
        return Ok(None);
    };
    let Some(rt) = h
        .terms
        .get("MS:1000016")
        .and_then(|t| Some(t.float()? * RtUnit::of(t).minutes()))
    else {
        return Ok(None);
    };
    let item = h.id.clone();
    let (mut wl, mut same, mut ab) = (None, false, None);
    for arr in h.arrays {
        if arr.terms.has("MS:1000617") {
            if !grid.wl.is_empty() && arr == grid.head {
                same = true;
            } else {
                let Some((a, _)) = kept(decode_head(arr.clone(), &item, 0, inf, Want::F64))? else {
                    return Ok(None);
                };
                wl = Some((a, arr));
            }
        } else if arr.terms.has("MS:1000515") {
            let Some((_, b)) = kept(decode_head(arr, &item, 0, inf, Want::F32))? else {
                return Ok(None);
            };
            ab = Some(b);
        }
    }
    let Some(ab) = ab else {
        return Ok(None);
    };
    let n = match (&wl, same) {
        (Some((a, _)), _) => a.len(),
        (None, true) => grid.wl.len(),
        _ => return Ok(None),
    };
    Ok((n == ab.len() && n > 0).then_some((rt, wl, ab)))
}

#[cfg(test)]
#[path = "mzml_dad_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "mzml_dad_grid_tests.rs"]
mod grid_tests;

#[cfg(test)]
#[path = "mzml_dad_terms_tests.rs"]
mod terms_tests;
