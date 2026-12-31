//! A binary file copied in text mode (FTP in ASCII mode, a version control that converts line ends): every LF got a CR in front, so every offset after the
//! first is wrong. Taking those CRs away gives back the very bytes of the original (a CR the file had before an LF is now one of two). `undo` puts such a view over
//! the member of a dataset; the file on disk stays as it is.

use mzlab_core::error::Result;
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::FileSet;

/// The bytes looked at to tell such a copy; `MORE` when `HEAD` holds too few line feeds to say.
const HEAD: usize = 64 << 10;
const MORE: usize = 1 << 20;
/// Line feeds, all after a CR, that make a copy in text mode: in a binary file one in 256 is after a CR.
const ENOUGH: usize = 8;
/// The bytes of the copy between two known places of the view.
const BLOCK: u64 = 64 << 10;
/// The formats of one binary file that only this crate reads (the text formats keep the line ends they have).
const BINARY: [&str; 42] = [
    ".raw", ".qgd", ".lcd", ".uimf", ".mbi", ".h5", ".cdf", ".nc", ".mzpeak", ".t2d", ".xms",
    ".sms", ".gcd", ".unt", ".u2", ".cmbx", ".ch", ".uv", ".dx", ".prm", ".dat", ".res", ".result",
    ".itm", ".ita", ".itmx", ".itax", ".epos", ".pos", ".rhit", ".mcd", ".im", ".sac", ".icp",
    ".dxf", ".cf", ".did", ".caf", ".scn", ".peg", ".smp", ".iarc",
];

/// The start of a binary file that has a head of text with a CR before each LF of its own (`rare/trift.rs`); a copy in text mode has two.
const TEXT_HEAD: &[u8] = b"SOFH\r\n";

/// (line feeds, those not after a CR); `before` is the byte that precedes `b`.
fn feeds(b: &[u8], mut before: u8) -> (usize, usize) {
    let (mut all, mut bare) = (0, 0);
    for &x in b {
        if x == b'\n' {
            all += 1;
            bare += usize::from(before != b'\r');
        }
        before = x;
    }
    (all, bare)
}

/// Does the start of member `i` look like a binary file copied in text mode?
fn suspect(fs: &mut FileSet, i: usize) -> bool {
    let mut head = fs.testa(i, HEAD);
    if head.starts_with(TEXT_HEAD) || !head.contains(&0) || feeds(&head, 0).1 > 0 {
        return false;
    }
    if feeds(&head, 0).0 < ENOUGH {
        head = fs.testa(i, MORE);
    }
    let (all, bare) = feeds(&head, 0);
    all >= ENOUGH && bare == 0
}

/// The original bytes of a copy in text mode.
struct Original {
    copy: Box<dyn ReadAt>,
    size: u64,
    /// CRs taken away before each `BLOCK` of the copy.
    gone: Vec<u64>,
    /// The block of the copy held last, without its CRs.
    held: Option<(usize, Vec<u8>)>,
}

impl Original {
    /// Block `k` of the copy, and the byte after it.
    fn block(copy: &mut dyn ReadAt, size: u64, k: usize) -> Result<Vec<u8>> {
        let at = k as u64 * BLOCK;
        let mut b = vec![0u8; (size.saturating_sub(at)).min(BLOCK + 1) as usize];
        copy.read_at(at, &mut b)?;
        Ok(b)
    }

    /// The view over `copy`, and its size; the copy itself when a line feed has no CR.
    fn over(
        mut copy: Box<dyn ReadAt>,
        size: u64,
        leco: Option<u64>,
    ) -> (Box<dyn ReadAt>, Option<u64>) {
        let (mut gone, mut n, mut before) = (Vec::new(), 0u64, 0u8);
        for k in 0..size.div_ceil(BLOCK) as usize {
            let Ok(b) = Self::block(&mut *copy, size, k) else {
                return (copy, None);
            };
            let b = &b[..b.len().min(BLOCK as usize)];
            let (all, bare) = feeds(b, before);
            if bare > 0 {
                return (copy, None);
            }
            before = b.last().copied().unwrap_or(before);
            // the CR of a line feed that opens a block closed the block before it
            let first = b.first() == Some(&b'\n');
            n += u64::from(first && k > 0);
            gone.push(n);
            n += (all - usize::from(first)) as u64;
        }
        let whole = size - n;
        let held = None;
        #[rustfmt::skip]
        let mut view = Original { copy, size, gone, held };
        if leco.is_some_and(|budget| !view.restores_leco(whole, budget)) {
            return (view.copy, None);
        }
        (Box::new(view), Some(whole))
    }

    // A matrix can contain arbitrary CR-LF words. Require the offsets to
    // agree only after repair before substituting the view.
    #[cfg(feature = "leco")]
    fn restores_leco(&mut self, whole: u64, budget: u64) -> bool {
        // The copy offsets and old, incoming and decoded blocks can coexist.
        let remaining = budget.saturating_sub(self.gone.capacity() as u64 * 8 + 4 * BLOCK + 1);
        crate::leco::intact(&mut self.copy, self.size, remaining) == Some(false)
            && crate::leco::intact(self, whole, remaining) == Some(true)
    }

    #[cfg(not(feature = "leco"))]
    fn restores_leco(&mut self, _: u64, _: u64) -> bool {
        false
    }

    /// Where block `k` starts in the view.
    fn start(&self, k: usize) -> u64 {
        k as u64 * BLOCK - self.gone[k]
    }
}

impl ReadAt for Original {
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
        let mut done = 0;
        while done < buf.len() {
            let at = off + done as u64;
            let blocks = self.gone.len();
            let (mut a, mut z) = (0, blocks);
            while a < z {
                let m = (a + z) / 2;
                if self.start(m) <= at {
                    a = m + 1;
                } else {
                    z = m;
                }
            }
            let k = a.saturating_sub(1);
            if self.held.as_ref().is_none_or(|h| h.0 != k) {
                let b = Self::block(&mut *self.copy, self.size, k)?;
                let n = b.len().min(BLOCK as usize);
                let plain = (0..n)
                    .filter(|&i| b[i] != b'\r' || b.get(i + 1) != Some(&b'\n'))
                    .map(|i| b[i])
                    .collect();
                self.held = Some((k, plain));
            }
            let from = (at - self.start(k)) as usize;
            let plain = self.held.as_ref().map_or(&[][..], |h| &h.1);
            let part = plain.get(from..).unwrap_or_default();
            let n = part.len().min(buf.len() - done);
            if n == 0 {
                return Err(mzlab_core::idxread::read_error(off, buf.len()));
            }
            buf[done..done + n].copy_from_slice(&part[..n]);
            done += n;
        }
        Ok(())
    }
}

/// Does this build read one of `BINARY`? The SCIEX, Agilent and Waters modules of the site do not, and leave this code out.
const READS_ONE: bool = cfg!(any(
    feature = "leco",
    feature = "thermo",
    feature = "shimadzu",
    feature = "uimf",
    feature = "andi",
    feature = "mzpeak",
    feature = "t2d"
));

/// Gives the members of `fs` that are copies in text mode their original bytes; the name of the first one, if any.
pub fn undo(fs: &mut FileSet, budget: u64) -> Option<String> {
    if !READS_ONE {
        return None;
    }
    let mut first = None;
    for i in 0..fs.members.len() {
        let n = fs.members[i].name.to_ascii_lowercase();
        if !BINARY.iter().any(|e| n.ends_with(e)) || !suspect(fs, i) {
            continue;
        }
        let m = &mut fs.members[i];
        let copy = std::mem::replace(&mut m.data, Box::new(Vec::new()));
        let (view, size) = Original::over(
            copy,
            m.dim,
            (n.ends_with(".peg") || n.ends_with(".smp")).then_some(budget),
        );
        m.data = view;
        if let Some(size) = size {
            m.dim = size;
            let name = m.name.rsplit(['/', '\\']).next().unwrap_or(&m.name);
            first.get_or_insert_with(|| name.to_string());
        }
    }
    first
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every place of the view, also across the edges of the blocks, against the original.
    #[test]
    fn the_view_is_the_original_at_every_edge() {
        let mut x = 7u32;
        let mut next = || {
            x = x.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            [b'\n', b'\r', 0, b'a', b'\r', b'b'][(x >> 24) as usize % 6]
        };
        let whole: Vec<u8> = (0..200_000).map(|_| next()).collect();
        let mut copy = Vec::new();
        for &b in &whole {
            if b == b'\n' {
                copy.push(b'\r');
            }
            copy.push(b);
        }
        let size = copy.len() as u64;
        let (mut v, n) = Original::over(Box::new(copy), size, None);
        assert_eq!(n, Some(whole.len() as u64));
        for step in [1usize, 777, 65_536, 200_000] {
            let mut got = vec![0u8; whole.len()];
            for (k, part) in got.chunks_mut(step).enumerate() {
                v.read_at((k * step) as u64, part).unwrap();
            }
            assert!(got == whole, "{step}");
        }
        assert!(v.read_at(whole.len() as u64 - 1, &mut [0; 2]).is_err());
    }
}
