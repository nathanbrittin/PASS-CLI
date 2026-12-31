//! The points of a Chromeleon channel (docs/agenti/traces.md): sections of a tag of 8 bytes, a length (`u64`, with the tag and itself) and a body, each with
//! about a minute of the run.
use super::lzma2::unpack;

const HEAD: usize = 16;
/// Pairs of `f64` (minutes, value), packed.
const PAIRS: &[u8] = b"PtsDDCmp";
/// Whole numbers, each the step from the one before.
const STEPS: &[u8] = b"PtsLDiff";
/// Whole numbers for time and value, each the change of the step.
const CHANGES: &[u8] = b"PtsLL2Df";
/// The head of a file of spectra: its tag, 1, 0, the count of the spectra, 8.
const SPECTRA: &[u8] = b"3DRawSpc";
const SPECTRA_HEAD: usize = 24;
/// The most bytes a section unpacks to: a real one takes some kB.
const UNPACKED: u64 = 1 << 26;

/// The points of a channel and whether every section of it could be read.
pub(super) fn read(b: &[u8]) -> (Vec<(f64, f64)>, bool) {
    let mut out = Vec::new();
    let mut whole = true;
    let mut at = 0;
    while let Some(head) = b.get(at..at + HEAD) {
        let (tag, size) = head.split_at(8);
        let size = u64::from_le_bytes(size.try_into().unwrap_or_default());
        let end = usize::try_from(size).ok().and_then(|n| at.checked_add(n));
        let end = end.filter(|e| *e >= at + HEAD);
        let cut = end.is_none_or(|e| e > b.len());
        let body = &b[at + HEAD..end.unwrap_or(b.len()).min(b.len())];
        let read = match tag {
            PAIRS => pairs(body, &mut out),
            STEPS => steps(body, &mut out),
            CHANGES => changes(body, &mut out),
            _ => Some(()), // the name of the channel and its injection
        };
        whole &= read.is_some() && !cut;
        match end {
            Some(e) => at = e,
            None => return (out, false),
        }
    }
    (out, whole && at == b.len())
}

/// A whole number at the start of `b`: bit 7 says that another byte follows, bit 6 of the first is the sign, the lowest bits come first.
fn number(b: &mut &[u8]) -> Option<(bool, i64)> {
    let mut next = || {
        let (&c, rest) = b.split_first()?;
        *b = rest;
        Some(c)
    };
    let mut c = next()?;
    let minus = c & 0x40 != 0;
    let mut v = u64::from(c & 0x3f);
    let mut shift = 6;
    while c & 0x80 != 0 {
        c = next()?;
        if shift > 62 {
            return None;
        }
        v |= u64::from(c & 0x7f) << shift;
        shift += 7;
    }
    let v = i64::try_from(v).ok()?;
    Some((minus, if minus { -v } else { v }))
}

fn pairs(mut b: &[u8], out: &mut Vec<(f64, f64)>) -> Option<()> {
    let b = &mut b;
    let (_version, _zero) = (number(b)?, number(b)?);
    let size = u64::try_from(number(b)?.1)
        .ok()
        .filter(|n| *n <= UNPACKED)?;
    let _packed = number(b)?;
    // the size of the window: the output is one
    let (_, stream) = b.split_first()?;
    let (raw, whole) = unpack(stream, size as usize);
    let f = |v: &[u8; 8]| f64::from_le_bytes(*v);
    let both = raw.as_chunks::<8>().0.as_chunks::<2>().0.iter();
    out.extend(both.map(|[t, y]| (f(t), f(y))));
    whole.then_some(())
}

fn steps(b: &[u8], out: &mut Vec<(f64, f64)>) -> Option<()> {
    let first = f64::from_le_bytes(b.get(..8)?.try_into().ok()?);
    let b = &mut &b[8..];
    // the step of the first axis, minutes or nm, is the ratio of these two
    let (step, parts) = (number(b)?.1, number(b)?.1);
    let (up, down) = (number(b)?.1, number(b)?.1);
    if step <= 0 || parts <= 0 || down == 0 {
        return None;
    }
    // as the maker's program does: the whole number times the ratio
    let scale = up as f64 / down as f64;
    let mut v = number(b)?.1;
    let mut k = 0u32;
    loop {
        let along = f64::from(k) * step as f64 / parts as f64;
        out.push((first + along, v as f64 * scale));
        // a zero with a minus ends the section
        match number(b)? {
            (true, 0) => return Some(()),
            (_, step) => v = v.checked_add(step)?,
        }
        k += 1;
    }
}

fn changes(b: &[u8], out: &mut Vec<(f64, f64)>) -> Option<()> {
    let (units, b) = b.split_at_checked(16)?;
    let unit = |k: usize| f64::from_le_bytes(units[k..k + 8].try_into().unwrap_or_default());
    // the units of the two numbers in a minute and in the unit of the trace
    let (minute, one) = (unit(0), unit(8));
    if !(minute > 0.0 && one > 0.0) {
        return None;
    }
    let b = &mut &b[..];
    let mut now = (0i64, 0i64);
    let mut step = (0i64, 0i64);
    let mut k = 0u32;
    loop {
        let t = match number(b)? {
            (true, 0) => return Some(()),
            (_, t) => t,
        };
        let y = number(b)?.1;
        if k == 0 {
            now = (t, y); // the first pair is the point itself, the second the step to the next
        } else {
            step = (step.0.checked_add(t)?, step.1.checked_add(y)?);
            now = (now.0.checked_add(step.0)?, now.1.checked_add(step.1)?);
        }
        out.push((now.0 as f64 / minute, now.1 as f64 / one));
        k = k.saturating_add(1);
    }
}

/// The spectra of a diode array: the wavelengths, then a row (minutes, values) for each.
#[derive(Default)]
pub(super) struct Field {
    pub(super) nm: Vec<f64>,
    pub(super) rows: Vec<(f64, Vec<f32>)>,
}

/// The spectra of a `.sfd` and whether all of them could be read. A spectrum is its time (`f64`), the bytes it takes (`u32`) and sections as those of a channel.
/// One that is damaged, or on other wavelengths than the first, is left out.
pub(super) fn spectra(b: &[u8]) -> (Field, bool) {
    let mut out = Field::default();
    let Some((head, mut rest)) = b.split_at_checked(SPECTRA_HEAD) else {
        return (out, false);
    };
    if !head.starts_with(SPECTRA) {
        return (out, false);
    }
    let count = u32::from_le_bytes([head[16], head[17], head[18], head[19]]);
    let mut whole = true;
    while let Some((at, after)) = rest.split_at_checked(12) {
        let time = f64::from_le_bytes(at[..8].try_into().unwrap_or_default());
        let size = u32::from_le_bytes([at[8], at[9], at[10], at[11]]) as usize;
        let Some((one, next)) = after.split_at_checked(size) else {
            break;
        };
        rest = next;
        let (points, all) = read(one);
        if out.nm.is_empty() && all {
            out.nm = points.iter().map(|p| p.0).collect();
        }
        let same = points.len() == out.nm.len();
        let same = same && points.iter().zip(&out.nm).all(|(p, nm)| p.0 == *nm);
        if !all || !same || !time.is_finite() || out.nm.is_empty() {
            whole = false;
            continue;
        }
        let row = points.into_iter().map(|p| p.1 as f32).collect();
        out.rows.push((time, row));
    }
    let whole = whole && rest.is_empty() && out.rows.len() == count as usize;
    (out, whole)
}
