//! A plain mzML (or an indexed one whose index is wrong) made indexed without touching its `<mzML>` element: the same bytes wrapped in `indexedmzML`,
//! with the byte offset of every spectrum and chromatogram, the index list and the SHA-1 checksum that `MzmlWriter::indicizzato` writes (`index.rs`).
//! One pass, no spectrum decoded or written again; `flow archive` uses it so every mzML of an archive carries an index (docs/agenti/archive.md).

use std::io::{BufRead, BufReader, Read, Write};

use super::index::{tail, Index};
use super::{io, Result, INDEXED_OPEN};
use crate::error::Error;

/// Longest start tag read whole (a `<spectrum ...>` is a few hundred bytes; base64 text never holds `<`).
const TAG_MAX: usize = 1 << 20;

fn bad(detail: &str) -> Error {
    Error::new("err.file.mzmlInvalid").with("detail", detail)
}

/// The output and the running index: every byte written is counted and hashed.
struct Sink<'a> {
    out: &'a mut dyn Write,
    idx: Index,
}

impl Sink<'_> {
    fn put(&mut self, b: &[u8]) -> Result<()> {
        self.idx.feed(b);
        self.out.write_all(b).map_err(io)
    }
}

/// The bytes of the next tag after its `<`, up to and including its `>` (a comment up to its `-->`).
fn tag_of<R: BufRead>(r: &mut R) -> Result<Vec<u8>> {
    let mut t = Vec::new();
    loop {
        let n = r.read_until(b'>', &mut t).map_err(io)?;
        if n == 0 || t.len() > TAG_MAX {
            return Err(bad("a tag that does not end"));
        }
        if !t.starts_with(b"!--") || t.ends_with(b"-->") {
            return Ok(t);
        }
    }
}

/// The element name of a tag text (`spectrum`, `/mzML`, `?xml`).
fn name_of(t: &[u8]) -> &[u8] {
    let end = t
        .iter()
        .position(|c| c.is_ascii_whitespace() || *c == b'>' || *c == b'/' && t[0] != b'/')
        .unwrap_or(t.len());
    &t[..end]
}

/// The `id` attribute of a start tag, as written (entities kept: the index repeats the attribute text).
fn id_of(t: &[u8]) -> Option<String> {
    let s = std::str::from_utf8(t).ok()?;
    let mut rest = &s[name_of(t).len()..];
    while let Some(eq) = rest.find('=') {
        let key = rest[..eq].trim();
        let after = rest[eq + 1..].trim_start();
        let q = after.chars().next()?;
        if q != '"' && q != '\'' {
            return None;
        }
        let end = after[1..].find(q)?;
        if key == "id" {
            return Some(after[1..1 + end].to_string());
        }
        rest = &after[end + 2..];
    }
    None
}

/// Reads the mzML `src` and writes it to `out` as an `indexedmzML`: the prolog as it is (an old `<indexedmzML>` start tag dropped), the
/// `<mzML>` element byte for byte, then the index of `index.rs`; anything after `</mzML>` (an old index) is left out. Answers the number of
/// spectra and chromatograms indexed. The caller checks the file written (`mzml_validate::check_written`).
pub fn plain_to_indexed<R: Read>(src: R, out: &mut dyn Write) -> Result<(usize, usize)> {
    let mut r = BufReader::with_capacity(1 << 20, src);
    let mut s = Sink {
        out,
        idx: Index::new(),
    };
    let (mut text, mut dropped) = (Vec::new(), false);
    // prolog: XML declaration, comments, white space; the first element must be <mzML> or <indexedmzML>
    loop {
        text.clear();
        if r.read_until(b'<', &mut text).map_err(io)? == 0 {
            return Err(bad("no <mzML> element"));
        }
        let t = tag_of(&mut r)?;
        match name_of(&t) {
            b"mzML" => {
                // the white space after a dropped <indexedmzML> goes with it: an indexed file comes out as it went in
                if !dropped {
                    s.put(&text[..text.len() - 1])?;
                }
                s.put(INDEXED_OPEN.as_bytes())?;
                s.put(b"<")?;
                s.put(&t)?;
                break;
            }
            b"indexedmzML" => {
                s.put(&text[..text.len() - 1])?;
                dropped = true;
            }
            n if n.starts_with(b"?") || n.starts_with(b"!") => {
                s.put(&text)?;
                s.put(&t)?;
            }
            _ => return Err(bad("the first element is not <mzML>")),
        }
    }
    loop {
        text.clear();
        if r.read_until(b'<', &mut text).map_err(io)? == 0 {
            return Err(bad("no </mzML> end tag"));
        }
        let at = s.idx.pos + text.len() as u64 - 1;
        s.put(&text)?;
        let t = tag_of(&mut r)?;
        s.put(&t)?;
        let name = name_of(&t);
        if name == b"/mzML" {
            break;
        }
        let list = match name {
            b"spectrum" => &mut s.idx.spectra,
            b"chromatogram" => &mut s.idx.chroms,
            _ => continue,
        };
        let id = id_of(&t).ok_or_else(|| bad("a spectrum or chromatogram without id"))?;
        list.push((id, at));
    }
    s.put(b"\n")?;
    let counts = (s.idx.spectra.len(), s.idx.chroms.len());
    let rest = tail(s.idx);
    s.out.write_all(rest.as_bytes()).map_err(io)?;
    Ok(counts)
}

#[cfg(test)]
#[path = "tests_reindex.rs"]
mod tests;
