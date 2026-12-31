//! The drift times of an ion-mobility function (HDMSe, HDDDA, Cyclic IMS): `_funcNNN.ind`, the sizes and the points of every drift bin of every frame, and
//! `_funcNNN.cdt`, the points themselves (`docs/agenti/waters.md`). `_FUNCnnn.DAT` holds the same frames summed over the bins, with their m/z: a frame is used
//! only when its channels are the points of the DAT, so the spectrum stays the one of the DAT and each m/z is its own. The CCS comes from `mobcal.rs`.

use super::folder::{f32_at, u32_at, Folder};
use super::inf::Extern;
use super::load::Fun;
use super::lzrw3::unpack;
use super::mobcal::Calibration;
use mzlab_core::mzmlwrite::{Frame, DRIFT_ARRAY};

/// The header of `_funcNNN.ind`: version, bins, then seven settings of the flight tube that are not needed.
const HEAD: usize = 36;
/// The three sizes a frame begins with.
const SIZES: usize = 12;
/// How far the time of a frame may lie from the one of its scan (s): both are 32-bit numbers, one in minutes.
const SAME_TIME: f32 = 0.005;
/// Bytes of `_funcNNN.ind` read at a time.
const CHUNK: u64 = 1 << 20;
/// The widest range of channels of a frame: a flight time counted at some GHz for 0.1 ms has less than a million.
const CHANNELS_MAX: u32 = 1 << 22;

/// The two files of a function.
#[derive(Clone, Copy)]
struct Files {
    ind: usize,
    cdt: usize,
}

pub(super) struct Drift {
    files: Files,
    /// The channels and the intensities are packed differences (version 2), not plain numbers (version 0).
    packed: bool,
    pub(super) bins: usize,
    /// Drift time of a bin (ms).
    pub(super) step: f64,
    /// The CCS calibration of the folder.
    pub(super) cal: Option<Calibration>,
    /// The frame of each row of the index: its number and where its points begin; `None` when the files have none for it.
    rows: Vec<Option<(u32, u64)>>,
}

/// Bytes of the record of a frame.
fn record(bins: usize, packed: bool) -> usize {
    SIZES + 4 * bins * if packed { 5 } else { 3 }
}

/// The sum of `n` numbers from `at`.
fn total(r: &[u8], at: usize, n: usize) -> u64 {
    (0..n).map(|k| u64::from(u32_at(r, at + 4 * k))).sum()
}

/// The points of a frame as the files hold them.
struct Points {
    channel: Vec<i32>,
    count: Vec<i32>,
    /// Points of each bin.
    per_bin: Vec<usize>,
}

/// The numbers of a packed block: their differences, 2 bytes each (`signed` or not), start again in every bin; the ones that do not fit stand after the
/// block, as pairs (place in the bin, difference), `wide` bytes of them for each bin.
fn numbers(
    s: &[u8],
    mut far: &[u8],
    wide: &[u8],
    per_bin: &[usize],
    signed: bool,
) -> Option<Vec<i32>> {
    let n = per_bin.iter().sum::<usize>();
    let b = unpack(s, 2 * n)?;
    let one = |p: &[u8]| {
        let v = u16::from_le_bytes([p[0], p[1]]);
        if signed {
            i32::from(v as i16)
        } else {
            i32::from(v)
        }
    };
    let mut v: Vec<i32> = b.chunks_exact(2).map(one).collect();
    let mut rest = v.as_mut_slice();
    for (k, n) in per_bin.iter().enumerate() {
        let (bin, after) = rest.split_at_mut(*n);
        rest = after;
        let (mine, after) = far.split_at_checked(u32_at(wide, 4 * k) as usize)?;
        far = after;
        for p in mine.chunks(8) {
            *bin.get_mut(u32_at(p, 0) as usize)? = u32_at(p, 4) as i32;
        }
        let mut sum = 0i32;
        for x in bin {
            sum = sum.wrapping_add(*x);
            *x = sum;
        }
    }
    far.is_empty().then_some(v)
}

/// The points of the block `b` whose record is `r`; `None` when they do not fit each other.
fn points(r: &[u8], b: &[u8], bins: usize, packed: bool) -> Option<Points> {
    let size = |k: usize| u32_at(r, 4 * k) as usize;
    let column = |k: usize| SIZES + 4 * bins * k;
    let at = column(if packed { 3 } else { 1 });
    let per_bin: Vec<usize> = (0..bins).map(|k| u32_at(r, at + 4 * k) as usize).collect();
    let n = per_bin.iter().sum::<usize>();
    let (channel, count);
    if packed {
        let far = |k: usize| total(r, column(k), bins) as usize;
        let (a, b) = b.split_at_checked(size(0))?;
        let (far_a, b) = b.split_at_checked(far(0))?;
        let (c, b) = b.split_at_checked(size(1))?;
        let (far_c, _) = b.split_at_checked(far(1))?;
        channel = numbers(a, far_a, &r[column(0)..], &per_bin, false)?;
        count = numbers(c, far_c, &r[column(1)..], &per_bin, true)?;
    } else {
        if size(0) != 4 * n || size(1) != 4 * n || b.len() < 8 * n {
            return None;
        }
        let plain = |b: &[u8]| (0..n).map(|k| u32_at(b, 4 * k) as i32).collect();
        channel = plain(b);
        count = plain(&b[4 * n..]);
    }
    Some(Points {
        channel,
        count,
        per_bin,
    })
}

/// The frame of `p` on the m/z of the summed scan, whose intensities become the sums of its points: they are the ones of the DAT, but for a few counts of a
/// Cyclic IMS. `None` when the two do not hold the same points.
fn frame(p: &Points, step: f64, mz: &[f64], intensity: &mut [f32]) -> Option<Frame> {
    let kept = || p.channel.iter().zip(&p.count).filter(|x| *x.1 != 0);
    if kept().any(|(c, y)| *c < 0 || *y < 0) {
        return None;
    }
    let (Some(from), Some(to)) = (kept().map(|x| *x.0).min(), kept().map(|x| *x.0).max()) else {
        return mz.is_empty().then(Frame::default);
    };
    if to.abs_diff(from) >= CHANNELS_MAX {
        return None;
    }
    // points sorted by channel, the ones of a channel in the order of the bins: where each channel begins
    let mut start = vec![0u32; to.abs_diff(from) as usize + 2];
    kept().for_each(|x| start[(x.0 - from) as usize + 1] += 1);
    if start.iter().filter(|n| **n > 0).count() != mz.len() {
        return None;
    }
    let n = kept().count();
    let (mut out, mut own, mut drift) = (vec![0.0f64; n], vec![0.0f32; n], vec![0.0f32; n]);
    let mut sums = Vec::with_capacity(mz.len());
    let mut at = 0u32;
    for s in &mut start[1..] {
        let here = *s;
        *s = at;
        if here > 0 {
            out[at as usize..(at + here) as usize].fill(mz[sums.len()]);
            sums.push(at as usize..(at + here) as usize);
            at += here;
        }
    }
    let bins = p.per_bin.iter().enumerate();
    let bins = bins.flat_map(|(b, n)| std::iter::repeat_n(b, *n));
    for (b, (c, y)) in bins.zip(p.channel.iter().zip(&p.count)) {
        if *y != 0 {
            let place = &mut start[(c - from) as usize + 1];
            own[*place as usize] = *y as f32;
            drift[*place as usize] = (b as f64 * step) as f32;
            *place += 1;
        }
    }
    // from the last point back, as `Frame::belongs` adds them
    let sum = |r: std::ops::Range<usize>| own[r].iter().rev().fold(0.0, |s, y| s + f64::from(*y));
    let sums: Vec<f64> = sums.into_iter().map(sum).collect();
    let (all, dat) = (
        sums.iter().sum::<f64>(),
        intensity.iter().map(|y| f64::from(*y)).sum::<f64>(),
    );
    if (all - dat).abs() > 16.0 + 0.01 * dat {
        return None;
    }
    for (y, s) in intensity.iter_mut().zip(sums) {
        *y = s as f32;
    }
    Some(Frame {
        mz: out,
        intensity: own.into(),
        mobility: drift.into(),
        array: DRIFT_ARRAY,
        curve: None,
    })
}

impl Drift {
    /// The files of function `f`, or what is wrong with them; `Ok(None)` for a function without any.
    pub(super) fn of(c: &mut Folder, f: &Fun, step: Option<f64>) -> Result<Option<Drift>, String> {
        let name = |e: &str| format!("_func{:03}.{e}", f.f.indice);
        let files = match (c.search(&name("ind")), c.search(&name("cdt"))) {
            (None, None) => return Ok(None),
            (Some(ind), Some(cdt)) => Files { ind, cdt },
            (ind, _) => {
                return Err(format!(
                    "{} missing",
                    name(["ind", "cdt"][usize::from(ind.is_some())])
                ))
            }
        };
        let unknown = || format!("unknown layout of {}", name("ind"));
        let head = c
            .read_from(files.ind, 0, HEAD as u64)
            .map_err(|_| unknown())?;
        let packed = match head[..2] {
            [0, 1] => false,
            [2, 1] => true,
            _ => return Err(unknown()),
        };
        let bins = c.limits.ok_entries(u64::from(u32_at(&head, 4)));
        let bins = bins.ok().filter(|n| *n > 0).ok_or_else(unknown)?;
        let step = step.ok_or("no pusher frequency in the .STS tables")?;
        let rows = Self::frames(c, f, files, bins, packed).ok_or_else(unknown)?;
        Ok(Some(Drift {
            files,
            packed,
            bins,
            step,
            cal: None,
            rows,
        }))
    }

    /// The frame of each row, by its time: a function can write a second, empty frame after each one.
    fn frames(
        c: &mut Folder,
        f: &Fun,
        files: Files,
        bins: usize,
        packed: bool,
    ) -> Option<Vec<Option<(u32, u64)>>> {
        let len = record(bins, packed);
        c.limits.fits(len as u64).ok()?;
        let all = (c.fs.members[files.ind].dim - HEAD as u64) / len as u64;
        let end = c.fs.members[files.cdt].dim;
        let some = (CHUNK / len as u64).max(1);
        let mut rows = vec![None; f.righe.len()];
        let (mut row, mut at, mut k) = (0, 0u64, 0u64);
        while k < all {
            let n = some.min(all - k);
            let b = c
                .read_from(files.ind, HEAD as u64 + k * len as u64, n * len as u64)
                .ok()?;
            for r in b.chunks_exact(len) {
                let far = if packed { 2 * bins } else { 0 };
                let next = at + total(r, 0, 3 + far);
                let rt = f32_at(r, SIZES + 4 * far);
                let late = |r: &super::idx::Row| r.rt * 60.0 + SAME_TIME < rt || r.rt.is_nan();
                while f.righe.get(row).is_some_and(late) {
                    row += 1;
                }
                let mine = f
                    .righe
                    .get(row)
                    .is_some_and(|r| (r.rt * 60.0 - rt).abs() <= SAME_TIME);
                if mine && next <= end {
                    rows[row] = Some((k as u32, at));
                    row += 1;
                }
                (at, k) = (next, k + 1);
            }
        }
        Some(rows)
    }

    /// Whether the files have a frame for row `r`.
    pub(super) fn has(&self, r: usize) -> bool {
        self.rows.get(r).is_some_and(Option::is_some)
    }

    /// The points of row `r` with their drift time, and the intensities of its spectrum as their sums. `None`: not read, the spectrum is left as it is.
    pub(super) fn frame(
        &self,
        c: &mut Folder,
        r: usize,
        mz: &[f64],
        intensity: &mut [f32],
    ) -> Option<Frame> {
        let (k, at) = (*self.rows.get(r)?)?;
        let len = record(self.bins, self.packed) as u64;
        let rec = c
            .read_from(self.files.ind, HEAD as u64 + u64::from(k) * len, len)
            .ok()?;
        let far = if self.packed { 2 * self.bins } else { 0 };
        let b = c
            .read_from(self.files.cdt, at, total(&rec, 0, 3 + far))
            .ok()?;
        let n = total(
            &rec,
            SIZES + 4 * if self.packed { 3 } else { 1 } * self.bins,
            self.bins,
        );
        c.limits.ok_entries(n).ok()?;
        let p = points(&rec, &b, self.bins, self.packed)?;
        let f = frame(&p, self.step, mz, intensity)?;
        Some(Frame {
            curve: self.cal.map(|c| c.curve),
            ..f
        })
    }
}

/// The drift time of a bin of function `f` (ms): the pushes of a bin (1 when the method does not say) at the pusher frequency, which a function that does not
/// write it shares with the others.
pub(super) fn step(funs: &[Fun], f: &Fun, ext: &Extern) -> Option<f64> {
    let hertz = |f: &Fun| {
        let t = f.sts.as_ref()?;
        let mut v = (0..f.righe.len()).map_while(|k| t.value("Pusher Frequency", k));
        // a 16-bit column: above 32767 Hz it reads negative
        v.find(|v| *v != 0.0)
            .map(|v| if v < 0.0 { v + 65536.0 } else { v })
    };
    let hz = hertz(f).or_else(|| funs.iter().find_map(hertz))?;
    let pushes = ext.pushes.unwrap_or(1.0);
    Some(pushes * 1000.0 / hz)
}

#[cfg(test)]
#[path = "drift_tests.rs"]
mod tests;
