//! Little-endian numbers and counted texts of the MASsoft files.

/// A place in the bytes of a file. Every read past the end answers `None`.
pub(super) struct Cursor<'a> {
    pub(super) b: &'a [u8],
    pub(super) at: usize,
}

impl<'a> Cursor<'a> {
    pub(super) fn new(b: &'a [u8], at: usize) -> Self {
        Cursor { b, at }
    }

    pub(super) fn take(&mut self, n: usize) -> Option<&'a [u8]> {
        let part = self.b.get(self.at..self.at.checked_add(n)?)?;
        self.at += n;
        Some(part)
    }

    pub(super) fn u32(&mut self) -> Option<u32> {
        Some(u32::from_le_bytes(self.take(4)?.try_into().ok()?))
    }

    pub(super) fn f64(&mut self) -> Option<f64> {
        Some(f64::from_le_bytes(self.take(8)?.try_into().ok()?))
    }

    /// A text with its length before it, one byte per character.
    pub(super) fn text(&mut self) -> Option<String> {
        let n = self.u32()? as usize;
        Some(self.take(n)?.iter().map(|&c| char::from(c)).collect())
    }

    /// Goes past `what`, when it is next.
    pub(super) fn skip(&mut self, what: &[u8]) -> bool {
        let there = self.b.get(self.at..).is_some_and(|r| r.starts_with(what));
        if there {
            self.at += what.len();
        }
        there
    }
}

/// The start of an object of class `name`: a bracket and the counted name.
pub(super) fn object(name: &str) -> Vec<u8> {
    let mut v = vec![b'['];
    v.extend((name.len() as u32).to_le_bytes());
    v.extend(name.as_bytes());
    v
}

/// Where each `what` ends in `b`.
pub(super) fn after<'a>(b: &'a [u8], what: &'a [u8]) -> impl Iterator<Item = usize> + 'a {
    let n = what.len();
    let found = b.windows(n).enumerate().filter(move |(_, w)| *w == what);
    found.map(move |(i, _)| i + n)
}
