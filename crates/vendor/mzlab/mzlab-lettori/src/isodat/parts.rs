//! The bytes of an Isodat file: objects one after the other, as the MFC library of Windows writes them. A text is `FF FE FF`, its length and UTF-16; the first object of a
//! class is `FF FF`, a version, the length of the name of the class and the name; the next ones are a number of two bytes. That number counts every object before it,
//! so a file read from its middle cannot use it: the parts are found by what they hold, and a file cut or damaged elsewhere still gives them.

/// The start of a text.
const TEXT: [u8; 3] = [0xFF, 0xFE, 0xFF];
/// An empty text.
pub const EMPTY: [u8; 4] = [0xFF, 0xFE, 0xFF, 0];

pub fn u16_at(b: &[u8], at: usize) -> Option<u16> {
    let v = b.get(at..at.checked_add(2)?)?;
    Some(u16::from_le_bytes([v[0], v[1]]))
}

pub fn u32_at(b: &[u8], at: usize) -> Option<u32> {
    let v = b.get(at..at.checked_add(4)?)?;
    Some(u32::from_le_bytes(v.try_into().ok()?))
}

pub fn f32_at(b: &[u8], at: usize) -> Option<f32> {
    u32_at(b, at).map(f32::from_bits)
}

pub fn f64_at(b: &[u8], at: usize) -> Option<f64> {
    let v = b.get(at..at.checked_add(8)?)?;
    Some(f64::from_le_bytes(v.try_into().ok()?))
}

/// `N` numbers in a row.
pub fn words<const N: usize>(b: &[u8], at: usize) -> Option<[u32; N]> {
    let mut out = [0; N];
    for (k, w) in out.iter_mut().enumerate() {
        *w = u32_at(b, at + 4 * k)?;
    }
    Some(out)
}

/// The text at `at` and where it ends.
pub fn text_at(b: &[u8], at: usize) -> Option<(String, usize)> {
    if b.get(at..at.checked_add(3)?)? != TEXT {
        return None;
    }
    let (n, from) = match *b.get(at + 3)? {
        0xFF => (usize::from(u16_at(b, at + 4)?), at + 6),
        n => (usize::from(n), at + 4),
    };
    let raw = b.get(from..from + 2 * n)?;
    let units = raw
        .chunks_exact(2)
        .map(|c| u16::from_le_bytes([c[0], c[1]]));
    let t = char::decode_utf16(units).map(|c| c.unwrap_or('\u{FFFD}'));
    Some((t.collect(), from + 2 * n))
}

/// Where the object that starts at `at` has its fields: after the name of its class, or after its two-byte number.
pub fn object_at(b: &[u8], at: usize) -> Option<usize> {
    if u16_at(b, at)? != 0xFFFF {
        return Some(at + 2);
    }
    let n = usize::from(u16_at(b, at + 4)?);
    let name = b.get(at + 6..at + 6 + n)?;
    (name.first() == Some(&b'C') && name.iter().all(u8::is_ascii_alphanumeric))
        .then_some(at + 6 + n)
}

/// The first place of `what` from `from` on.
pub fn find(b: &[u8], what: &[u8], from: usize) -> Option<usize> {
    let first = *what.first()?;
    let mut at = from;
    loop {
        at += b.get(at..)?.iter().position(|&c| c == first)?;
        if b[at..].starts_with(what) {
            return Some(at);
        }
        at += 1;
    }
}

/// Where the first object of class `name` starts its fields.
pub fn class(b: &[u8], name: &str, from: usize) -> Option<usize> {
    let mut mark = vec![name.len() as u8, 0];
    mark.extend(name.bytes());
    let mut at = from;
    loop {
        at = find(b, &mark, at)?;
        if at >= 4 && b[at - 4..at - 2] == [0xFF, 0xFF] {
            return Some(at + mark.len());
        }
        at += 1;
    }
}

/// `t` as a text of the file.
pub fn as_text(t: &str) -> Vec<u8> {
    let units: Vec<u16> = t.encode_utf16().collect();
    let mut v = TEXT.to_vec();
    v.push(units.len() as u8);
    v.extend(units.iter().flat_map(|u| u.to_le_bytes()));
    v
}

/// The texts from `from` to `to`, each with where it starts and ends.
pub struct Texts<'a> {
    b: &'a [u8],
    at: usize,
    to: usize,
}

pub fn texts(b: &[u8], from: usize, to: usize) -> Texts<'_> {
    Texts {
        b,
        at: from,
        to: to.min(b.len()),
    }
}

impl Iterator for Texts<'_> {
    type Item = (String, usize, usize);

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            let at = find(&self.b[..self.to], &TEXT, self.at)?;
            if let Some((t, end)) = text_at(self.b, at) {
                self.at = end;
                return Some((t, at, end));
            }
            self.at = at + 1;
        }
    }
}

/// The rows of a table of points: an abscissa of four bytes and `columns` numbers of eight. A row with a number that is not finite ends it.
pub struct Rows {
    pub x: Vec<f64>,
    pub y: Vec<Vec<f64>>,
}

pub fn rows(b: &[u8], columns: usize) -> Rows {
    let mut r = Rows {
        x: Vec::new(),
        y: vec![Vec::new(); columns],
    };
    for row in b.chunks_exact(4 + 8 * columns) {
        let x = f32_at(row, 0).map_or(f64::NAN, f64::from);
        let y: Vec<f64> = (0..columns)
            .filter_map(|k| f64_at(row, 4 + 8 * k))
            .collect();
        if !x.is_finite() || y.iter().any(|v| !v.is_finite()) {
            break;
        }
        r.x.push(x);
        for (to, v) in r.y.iter_mut().zip(y) {
            to.push(v);
        }
    }
    r
}
