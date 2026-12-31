//! Where the scans of an mzXML lie (ISB mzXML 2.x and 3.x): one pass over the bytes that finds every `<scan ` (the `<index>` at the end of the file is not trusted: the heads of all scans are read anyway).
//! A scan owns the bytes from its `<scan ` to the next `<scan ` (nested scans of mzXML 2: the MS2 scans inside an MS1 start later, so the MS1 ends where the first one begins).
//! A damaged copy (cut short, or a block of zeros) loses scans: a scan holding a NUL byte (never in XML) or cut before its peaks close is left out and counted, and the `<offset>`s of an
//! `<index>` after the run say how many the file had.

use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::Limits;

/// The bytes of one scan.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Row {
    pub(super) start: u64,
    pub(super) end: u64,
}

/// The block of the pass over the file.
const BLOCK: usize = 1 << 20;

const COMMENT: &[u8] = b"<!--";
const CDATA: &[u8] = b"<![CDATA[";

/// What the pass over the file finds.
pub(super) struct Pass {
    /// The intact scans.
    pub(super) rows: Vec<Row>,
    /// The scans left out: they hold a NUL byte, or the file ends before their peaks close.
    pub(super) discarded: usize,
    /// The `<offset>`s of the `<index>` after the run (0: no index).
    pub(super) indexed: usize,
}

/// The rows of the scans of the file, from one pass over its bytes.
pub(super) fn rows(data: &mut dyn ReadAt, dim: u64, limits: &Limits) -> Result<Pass> {
    pass(data, dim, limits)
}

fn read(data: &mut dyn ReadAt, da: u64, n: u64) -> Result<Vec<u8>> {
    let mut b = vec![0u8; usize::try_from(n).map_err(|_| Error::memory_budget())?];
    data.read_at(da, &mut b)?;
    Ok(b)
}

/// The first `<` or NUL of `b`, eight bytes at a time: almost all the file is base64, which has neither.
fn mark(b: &[u8]) -> Option<usize> {
    const ONES: u64 = u64::MAX / 255;
    let nul = |x: u64| x.wrapping_sub(ONES) & !x & (ONES << 7);
    let mut i = 0;
    for c in b.chunks_exact(8) {
        let x = <[u8; 8]>::try_from(c).map_or(0, u64::from_ne_bytes);
        if nul(x) | nul(x ^ (ONES * u64::from(b'<'))) != 0 {
            break;
        }
        i += 8;
    }
    let p = b[i..].iter().position(|&c| c == b'<' || c == 0)?;
    Some(i + p)
}

/// The tag that starts at `b[0]` (`b[0] == b'<'`): 1 a `<scan `, 2 a `</scan>`, 3 a `</msRun>`, 4 a `</peaks>`, 0 anything else.
fn tag(b: &[u8]) -> u8 {
    let blank = |c: Option<&u8>| matches!(c, Some(b' ' | b'\t' | b'\r' | b'\n' | b'>' | b'/'));
    if b.starts_with(b"<scan") && blank(b.get(5)) {
        1
    } else if b.starts_with(b"</scan") && blank(b.get(6)) {
        2
    } else if b.starts_with(b"</msRun") {
        3
    } else if b.starts_with(b"</peaks") {
        4
    } else {
        0
    }
}

/// The `<offset` tags in the bytes after the end of the run (at most `limiti.byte` of them read).
fn offset_after(data: &mut dyn ReadAt, da: u64, dim: u64, limits: &Limits) -> Result<usize> {
    let b = read(data, da, (dim - da).min(limits.byte))?;
    Ok(b.windows(7).filter(|w| w == b"<offset").count())
}

/// The scans from `starts` up to the end `fine` of the run without the ones that hold a NUL and, in a file of `dim` bytes cut inside the run, the
/// last one when no tag closes after its start (`closed`: the last closing tag, or `dim` for a whole run).
fn intact_rows(starts: &[u64], nul: &[u64], fine: u64, dim: u64, closed: u64) -> Vec<Row> {
    let row = |(k, &start): (usize, &u64)| Row {
        start,
        end: starts.get(k + 1).copied().unwrap_or(fine).max(start),
    };
    let intact = |r: &Row| {
        let k = nul.partition_point(|&p| p < r.start);
        nul.get(k).is_none_or(|&p| p >= r.end) && (r.end < dim || closed > r.start)
    };
    starts.iter().enumerate().map(row).filter(intact).collect()
}

/// What ends the comment or the CDATA section that opens at the start of `b`, whose tags are not tags, and the length of its opening.
fn section(b: &[u8]) -> Option<(&'static [u8], usize)> {
    if b.starts_with(COMMENT) {
        Some((b"-->", COMMENT.len()))
    } else {
        b.starts_with(CDATA).then_some((b"]]>", CDATA.len()))
    }
}

/// Keeps the NUL at `at`: one per scan is enough to leave the scan out.
fn note_nul(nul: &mut Vec<u64>, starts: &[u64], at: u64) {
    if nul
        .last()
        .is_none_or(|&u| starts.last().is_some_and(|&s| u < s))
    {
        nul.push(at);
    }
}

/// One pass over the file in blocks of 1 MB: the starts of the scans, the nesting depth against the limit, the end of the run, and what is damaged.
fn pass(data: &mut dyn ReadAt, dim: u64, limits: &Limits) -> Result<Pass> {
    let (mut starts, mut fine_run): (Vec<u64>, Option<u64>) = (Vec::new(), None);
    let (mut pos, mut depth, mut closed) = (0u64, 0usize, 0u64);
    let (mut remainder, mut nul): (Vec<u8>, Vec<u64>) = (Vec::new(), Vec::new());
    // inside a `section`: what ends it
    let mut until: Option<&[u8]> = None;
    'file: while pos < dim || !remainder.is_empty() {
        let n = (dim - pos).min(BLOCK as u64);
        let mut buf = std::mem::take(&mut remainder);
        let base = pos - buf.len() as u64;
        buf.extend(read(data, pos, n)?);
        pos += n;
        let last_one = pos >= dim;
        let mut i = 0;
        loop {
            if let Some(end) = until {
                let Some(p) = buf[i..].windows(3).position(|w| w == end) else {
                    if !last_one {
                        remainder = buf[buf.len().saturating_sub(2).max(i)..].to_vec();
                    }
                    continue 'file;
                };
                (until, i) = (None, i + p + 3);
            }
            let Some(p) = mark(&buf[i..]) else {
                break;
            };
            let at = i + p;
            if buf[at] == 0 {
                note_nul(&mut nul, &starts, base + at as u64);
                i = at + 1;
                continue;
            }
            if !last_one && buf.len() - at < CDATA.len() {
                remainder = buf[at..].to_vec();
                continue 'file;
            }
            if let Some((end, long)) = section(&buf[at..]) {
                (until, i) = (Some(end), at + long);
                continue;
            }
            match tag(&buf[at..]) {
                1 => {
                    depth += 1;
                    limits.profondita_ok(depth)?;
                    limits.ok_entries(starts.len() as u64 + 1)?;
                    starts.push(base + at as u64);
                }
                2 => {
                    depth = depth.saturating_sub(1);
                    closed = base + at as u64;
                }
                3 => {
                    fine_run = Some(base + at as u64);
                    break 'file;
                }
                4 => closed = base + at as u64,
                _ => {}
            }
            i = at + 1;
        }
        if last_one {
            break;
        }
    }
    let fine = fine_run.unwrap_or(dim);
    let cut_from = if fine_run.is_some() { dim } else { closed };
    let righe = intact_rows(&starts, &nul, fine, dim, cut_from);
    let indicizzate = match fine_run {
        Some(f) => offset_after(data, f, dim, limits)?,
        None => 0,
    };
    Ok(Pass {
        discarded: starts.len() - righe.len(),
        rows: righe,
        indexed: indicizzate,
    })
}

#[test]
fn a_mark_is_the_first_tag_or_nul_wherever_it_lies() {
    // `;` and `=` differ from `<` by one, 0x01 and 0x80 are the bytes a borrow could confuse
    let mut b: Vec<u8> = b";=\x01\x80\xbcA/+".repeat(5);
    assert_eq!(mark(&b), None);
    for k in 0..b.len() {
        for c in [b'<', 0] {
            let was = std::mem::replace(&mut b[k], c);
            assert_eq!(mark(&b), Some(k));
            assert_eq!(mark(&b[..k]), None);
            b[k] = was;
        }
    }
}
