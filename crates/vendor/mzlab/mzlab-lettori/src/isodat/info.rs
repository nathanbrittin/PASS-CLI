//! What the file says of the run: when, which sample, what the program noted.

use super::parts::{
    as_text, class, f64_at, find, object_at, text_at, texts, u16_at, u32_at, words, EMPTY,
};

/// When the file was made (seconds after 1970).
pub fn date(b: &[u8]) -> Option<u32> {
    let mut mark = as_text("Date");
    mark.extend(as_text("Date"));
    let at = find(b, &mark, class(b, "CTimeObject", 0)?)? + mark.len();
    let [0, _, t] = words(b, at)? else {
        return None;
    };
    // before the first of these programs there was nothing to date
    (t > 631_152_000).then_some(t)
}

/// When a scan was made: near the last bytes of the file.
pub fn scan_date(b: &[u8]) -> Option<u32> {
    let [_, t, 0, 0, 0] = words(b, b.len().checked_sub(20)?)? else {
        return None;
    };
    (t > 631_152_000).then_some(t)
}

/// The line of the sequence as (column, value): the sample, its amount, the method.
pub fn sequence(b: &[u8]) -> Vec<(String, String)> {
    let line = line(b);
    if line.is_empty() {
        grid(b).unwrap_or_default()
    } else {
        line
    }
}

/// Whether the grid with the sequence line is there and whole: it is the last thing of a `.cf`.
pub fn has_grid(b: &[u8]) -> bool {
    grid(b).is_some()
}

/// `.dxf`, `.did`: a list of objects, each a value and the name of its column.
fn line(b: &[u8]) -> Vec<(String, String)> {
    let mark = as_text("Sequence Line Information");
    let Some(at) = find(b, &mark, 0) else {
        return Vec::new();
    };
    let mut at = at + mark.len();
    // the name can be there twice
    if b[at..].starts_with(&mark) {
        at += mark.len();
    }
    let Some([0, _, n]) = words(b, at) else {
        return Vec::new();
    };
    at += 12;
    let mut v = Vec::new();
    for _ in 0..n.min(200) {
        let one = || {
            let from = object_at(b, at)? + 6;
            let (value, from) = text_at(b, from)?;
            let (name, end) = text_at(b, from)?;
            Some((name, value, end + 4))
        };
        let Some((name, value, end)) = one() else {
            break;
        };
        v.push((name, value));
        at = end;
    }
    v
}

/// `.cf`, `.caf`: the cells of a grid, a row of names and a row of values. `None` when it is not whole: only the number of its cells tells a name from a value.
fn grid(b: &[u8]) -> Option<Vec<(String, String)>> {
    let from = class(b, "CSequenceLineInformationGridStorage", 0)?;
    let first = [as_text("Line"), as_text("Row")];
    let mut at = first.iter().filter_map(|t| find(b, t, from)).min()?;
    let mut cells: Vec<String> = Vec::new();
    if at.checked_sub(6).is_none_or(|p| short_cell(b, p).is_none()) {
        // a cell: its text, 116 bytes of how it looks, a tag, 24 bytes
        while let Some((t, end)) = text_at(b, at) {
            cells.push(t);
            at = text_at(b, end + 116)?.1 + 24;
        }
    } else {
        at -= 6;
        while let Some((t, end)) = short_cell(b, at) {
            cells.push(t);
            at = end;
        }
    }
    // a cell cut in two is no end
    u32_at(b, at).filter(|&next| next != 10)?;
    let values = cells.split_off(cells.len() / 2);
    (values.len() == cells.len()).then(|| cells.into_iter().zip(values).collect())
}

/// A cell of the newer grids, and where it ends: 10, the bits of what it has, then only that.
fn short_cell(b: &[u8], at: usize) -> Option<(String, usize)> {
    if u32_at(b, at)? != 10 {
        return None;
    }
    let has = u16_at(b, at + 4)?;
    let mut p = at + 6;
    // its look
    if has & 0x10 != 0 {
        p += 4;
    }
    let mut t = String::new();
    if has & 1 != 0 {
        (t, p) = text_at(b, p)?;
    }
    p += 4;
    if has & 8 != 0 {
        p += 2;
    }
    // a tag
    if has & 2 != 0 {
        p = text_at(b, p)?.1;
    }
    // what the other bits add is not known: the next cell is near
    let next = (p..p + 32).find(|&q| u32_at(b, q) == Some(10));
    Some((t, next.unwrap_or(p)))
}

/// The messages of the program during the run (peak centre, background, dilution).
pub fn messages(b: &[u8]) -> Vec<String> {
    let Some(from) = class(b, "CISLScriptMessageData", 0) else {
        return Vec::new();
    };
    let to = class(b, "CMeasurmentErrors", from).unwrap_or(from + 20_000);
    let mut v = Vec::new();
    let mut before = String::new();
    for (t, ..) in texts(b, from, to) {
        if t == "CUserInfo" && !before.is_empty() {
            v.push(std::mem::take(&mut before));
        }
        before = t;
    }
    v
}

/// The factor of H3+ (ppm/nA) used for hydrogen.
pub fn h3(b: &[u8]) -> Option<f64> {
    let from = class(b, "CH3FactorResult", 0)?;
    let mark = as_text("H3 Factor");
    let at = find(b, &mark, from).filter(|p| p - from < 100)? + mark.len();
    f64_at(b, at + 8).filter(|v| v.is_finite())
}

/// Seconds the collectors are read for at each point.
pub fn integration(b: &[u8]) -> Option<f64> {
    let after = class(b, "CActionPeakCenter", 0)?;
    // the number is the last of the object before
    let ms = u32_at(b, after.checked_sub("CActionPeakCenter".len() + 6 + 5)?)?;
    (1..=3_600_000)
        .contains(&ms)
        .then(|| f64::from(ms) / 1_000.0)
}

/// Whether `b`, the start of a file, is one of these.
pub fn is_isodat(b: &[u8]) -> bool {
    let head = |name: &str| {
        let n = [name.len() as u8, 0];
        b.starts_with(&[0xFF, 0xFF])
            && b.get(4..6) == Some(&n)
            && b[6..].starts_with(name.as_bytes())
    };
    head("CFileHeader") || head("CScanStorage")
}

/// Not a run of a gas: some hold small scans among their own objects.
pub fn may_be_scan(b: &[u8]) -> bool {
    find(b.get(..64).unwrap_or(b), b"CFileHeader", 0).is_none()
}

/// Whether `b`, whose first bytes are damaged, still holds the objects of one.
pub fn looks_isodat(b: &[u8]) -> bool {
    let known = ["CTimeObject", "CDataIndex", "CBinary", "CMeasurmentInfos"];
    find(b, &EMPTY[..3], 0).is_some() && known.iter().any(|c| class(b, c, 0).is_some())
}
