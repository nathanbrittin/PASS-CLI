//! The pass over the bytes of an mzData file: where each `<spectrum>` starts and ends, and what is left out as damaged; used by `mzdata`.

use mzlab_core::error::Result;
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::Limits;

const BLOCK: usize = 1 << 20;

#[derive(Clone, Copy)]
pub(super) struct Row {
    pub(super) start: u64,
    pub(super) end: u64,
}

/// The tag at `b[0] == '<'`: 1 a `<spectrum `, 2 a `</spectrum>`.
fn tag(b: &[u8]) -> u8 {
    let blank = |c: Option<&u8>| matches!(c, Some(b' ' | b'\t' | b'\r' | b'\n' | b'>'));
    if b.starts_with(b"<spectrum") && blank(b.get(9)) {
        1
    } else if b.starts_with(b"</spectrum>") {
        2
    } else {
        0
    }
}

/// The intact spectra and how many were left out (cut before their end, or holding a NUL byte).
pub(super) fn pass(data: &mut dyn ReadAt, dim: u64, limits: &Limits) -> Result<(Vec<Row>, usize)> {
    let (mut rows, mut dropped) = (Vec::new(), 0usize);
    let (mut pos, mut open, mut dirty) = (0u64, None::<u64>, false);
    let mut rest: Vec<u8> = Vec::new();
    while pos < dim || !rest.is_empty() {
        let n = (dim - pos).min(BLOCK as u64) as usize;
        let mut buf = std::mem::take(&mut rest);
        let base = pos - buf.len() as u64;
        let at = buf.len();
        buf.resize(at + n, 0);
        data.read_at(pos, &mut buf[at..])?;
        pos += n as u64;
        let last = pos >= dim;
        let mut i = 0;
        while let Some(p) = buf[i..].iter().position(|&c| c == b'<' || c == 0) {
            let a = i + p;
            if buf[a] == 0 {
                dirty = true;
                i = a + 1;
                continue;
            }
            if !last && buf.len() - a < 12 {
                rest = buf[a..].to_vec();
                break;
            }
            match tag(&buf[a..]) {
                1 => {
                    if open.is_some() {
                        dropped += 1;
                    }
                    open = Some(base + a as u64);
                    dirty = false;
                }
                2 => {
                    if let Some(start) = open.take() {
                        if dirty {
                            dropped += 1;
                        } else {
                            limits.ok_entries(rows.len() as u64 + 1)?;
                            rows.push(Row {
                                start,
                                end: base + a as u64 + 11,
                            });
                        }
                    }
                }
                _ => {}
            }
            i = a + 1;
        }
    }
    if open.is_some() {
        dropped += 1;
    }
    Ok((rows, dropped))
}
