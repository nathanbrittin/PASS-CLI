//! The bytes of an mzML as the XML reader gets them, with every broken place cut out and marked. In XML a tag never holds a `<` or a control character
//! before its `>` (a `<` that a writer left in a value aside, `in_value`): a tag that does is broken there, and the read goes on from the next `<`. Without this a lost quote hides the rest of the file from the
//! XML reader. A sound file goes through as it is: the blocks are lent, not copied.
#![allow(clippy::indexing_slicing)] // every index is a place found in the slice, or `at <= ok <= n <= buf.len()`

use std::io::{BufRead, Read, Result};

/// Name of the empty element that stands for a broken place.
pub(super) const TORN: &str = "mzlab-torn";
const MARK: &[u8] = b"<mzlab-torn/>";
const BOM: &[u8] = b"\xEF\xBB\xBF";
const BLOCK: usize = 1 << 16;
/// A DOCTYPE longer than this is not one.
const DOCTYPE_MAX: usize = 1 << 20;
/// A tag longer than this is not one (a hole of zeros after a `<`): it is never held whole.
const TAG_MAX: usize = 1 << 24;

pub(super) struct Mend<R> {
    inner: R,
    buf: Vec<u8>,
    /// `buf[at..ok]` is checked and not read yet, `buf[ok..n]` is not checked.
    at: usize,
    ok: usize,
    n: usize,
    eof: bool,
    /// Bytes given in place of a broken place, before `buf[at..]`, and how many of them were read.
    patch: Vec<u8>,
    given: usize,
    /// End of the comment, instruction or CDATA section the check stands in.
    until: Option<&'static [u8]>,
    /// The text the check stands in is marked already: once is enough up to the next tag.
    marked: bool,
    /// Nothing of the file is checked yet.
    first: bool,
    /// The file says it is in ISO-8859-1 or windows-1252.
    latin: bool,
}

/// What the check finds at `buf[ok..]`.
enum Step {
    /// So many bytes are sound.
    Pass(usize),
    /// So many bytes are dropped and these are given instead.
    Swap(usize, Vec<u8>),
    /// The block ends inside a tag.
    More,
}

/// A byte that is never in the text of an mzML (white space and base64).
fn foreign(c: u8) -> bool {
    c >= 0x80 || control(c)
}

fn control(c: u8) -> bool {
    c < b' ' && !matches!(c, b'\t' | b'\n' | b'\r')
}

/// Whether `tag` opens an element `name` with attributes: what the scan table counts as an item.
fn opens(tag: &[u8], name: &[u8]) -> bool {
    tag.strip_prefix(name)
        .and_then(<[u8]>::first)
        .is_some_and(|c| matches!(c, b' ' | b'\t' | b'\r' | b'\n'))
}

/// The broken tag `tag`: an item that starts here still counts, with nothing of its header.
fn torn(tag: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for (name, open) in [
        (&b"<spectrum"[..], &b"<spectrum id=\"\">"[..]),
        (b"<chromatogram", b"<chromatogram id=\"\">"),
    ] {
        if opens(tag, name) {
            out.extend_from_slice(open);
        }
    }
    out.extend_from_slice(MARK);
    out
}

/// A value with a `<` in it is looked at up to here for its end.
const VALUE_MAX: usize = 4096;

/// Whether the `<` at the start of `h` lies in an attribute value that some writer left unescaped (`location="<PATH>"`): the value ends with its
/// `quote`, and the tag goes on or ends after it. After a lost quote the next one opens a value, and text follows it. `None`: `h` is too short to say.
pub fn in_value(h: &[u8], quote: u8) -> Option<bool> {
    if quote == 0 {
        return Some(false);
    }
    match h.iter().take(VALUE_MAX).position(|&c| c == quote) {
        Some(p) => h
            .get(p + 1)
            .map(|c| matches!(c, b' ' | b'\t' | b'\r' | b'\n' | b'/' | b'>' | b'?')),
        None => (h.len() >= VALUE_MAX).then_some(false),
    }
}

/// windows-1252 characters of 0x80..0x9F (0 where it has none: the C1 control of ISO-8859-1 is kept).
const C1: [u16; 32] = [
    0x20AC, 0, 0x201A, 0x0192, 0x201E, 0x2026, 0x2020, 0x2021, 0x02C6, 0x2030, 0x0160, 0x2039,
    0x0152, 0, 0x017D, 0, 0, 0x2018, 0x2019, 0x201C, 0x201D, 0x2022, 0x2013, 0x2014, 0x02DC,
    0x2122, 0x0161, 0x203A, 0x0153, 0, 0x017E, 0x0178,
];

/// The character of a byte of a windows-1252 text.
pub fn windows_1252(c: u8) -> char {
    match c {
        0x80..=0x9F => match C1[c as usize - 0x80] {
            0 => c as char,
            u => char::from_u32(u as u32).unwrap_or(c as char),
        },
        _ => c as char,
    }
}

/// The XML declaration at the start of `b`.
fn declaration(b: &[u8]) -> Option<&[u8]> {
    let b = b.strip_prefix(b"\xef\xbb\xbf").unwrap_or(b);
    let near = &b[..b.len().min(1024)];
    near.starts_with(b"<?xml")
        .then(|| near.get(..find(near, b"?>")? + 2))?
}

/// Whether the declaration names an encoding of one byte that is read as windows-1252 (the two are the same for every printable character).
fn says_latin(declaration: &[u8]) -> bool {
    let text = String::from_utf8_lossy(declaration).to_ascii_lowercase();
    let label = text.split_once("encoding").map_or("", |(_, t)| t);
    let label = label.split(['"', '\'']).nth(1).unwrap_or("");
    matches!(
        label,
        "iso-8859-1" | "iso_8859-1" | "latin1" | "latin-1" | "windows-1252" | "cp1252"
    )
}

/// A piece of a file as UTF-8, with the encoding named at the start of the file (`head`). A piece that is UTF-8 already is given back as it is, also
/// under a Latin label; so is one of a file that names no such encoding (its broken places are told by the read).
pub fn in_utf8(piece: Vec<u8>, head: &[u8]) -> Vec<u8> {
    if std::str::from_utf8(&piece).is_ok() || !declaration(head).is_some_and(says_latin) {
        return piece;
    }
    latin_text(&piece).into_bytes()
}

fn latin_text(b: &[u8]) -> String {
    b.iter().map(|&c| windows_1252(c)).collect()
}

/// The byte order mark of UTF-8 at the start `h` of a file: it is not text of the file. `None`: there is none.
fn start(h: &[u8], eof: bool) -> Option<Step> {
    if h.starts_with(BOM) {
        return Some(Step::Pass(BOM.len()));
    }
    (BOM.starts_with(h) && !eof).then_some(Step::More)
}

/// The tag at the start of `h` (`eof`: nothing follows `h`; `latin`: the file says it is in that encoding).
fn tag(h: &[u8], eof: bool, latin: bool) -> Step {
    let name = match h.get(1) {
        Some(b'/') => h.get(2),
        c => c,
    };
    let Some(&first) = name else {
        return Step::More;
    };
    let mut sound = first.is_ascii_alphabetic() || matches!(first, b'_' | b':' | 0x80..);
    // the name ends at a white space: a quote or a `=` in it is what is left of an attribute
    sound &= !h[1..]
        .iter()
        .take_while(|c| !matches!(c, b' ' | b'\t' | b'\r' | b'\n' | b'>' | b'<'))
        .any(|c| matches!(c, b'=' | b'"' | b'\''));
    let mut quote = 0u8;
    for (i, &c) in h.iter().enumerate().skip(1) {
        match c {
            b'<' => match in_value(&h[i..], quote) {
                Some(true) => {}
                None if !eof => return Step::More,
                _ => return Step::Swap(i, torn(&h[..i])),
            },
            b'>' if quote == 0 || !sound => {
                let t = &h[..=i];
                return if !sound {
                    Step::Swap(i + 1, torn(t))
                } else if t.is_ascii() || std::str::from_utf8(t).is_ok() {
                    Step::Pass(i + 1)
                } else if latin {
                    Step::Swap(i + 1, latin_text(t).into_bytes())
                } else {
                    // a text in another encoding: the tag stays, the change is told
                    let mut lossy = String::from_utf8_lossy(t).into_owned().into_bytes();
                    lossy.extend_from_slice(MARK);
                    Step::Swap(i + 1, lossy)
                };
            }
            _ if control(c) => sound = false,
            b'"' | b'\'' if quote == 0 => quote = c,
            _ if c == quote => quote = 0,
            _ => {}
        }
    }
    if h.len() > TAG_MAX {
        return Step::Swap(h.len(), torn(h));
    }
    Step::More
}

/// The end of the DOCTYPE at the start of `h` (its subset can hold tags, quoted text and comments).
fn doctype_end(h: &[u8]) -> Option<usize> {
    let (mut quote, mut subset, mut i) = (0u8, false, 0);
    while let Some(&c) = h.get(i) {
        if quote != 0 {
            quote = if c == quote { 0 } else { quote };
        } else if h[i..].starts_with(b"<!--") {
            i += 4 + find(&h[i + 4..], b"-->")? + 3;
            continue;
        } else {
            match c {
                b'"' | b'\'' => quote = c,
                b'[' => subset = true,
                b']' => subset = false,
                b'>' if !subset => return Some(i + 1),
                _ => {}
            }
        }
        i += 1;
    }
    None
}

/// The text at the start of `h`, up to the next tag (`marked`: it has its mark already).
fn text(h: &[u8], marked: bool) -> Step {
    // a fold with no early exit, so that long base64 is checked in vectors
    let mut len = 0;
    for block in h.chunks(4096) {
        let p = block.iter().position(|&c| c == b'<');
        let text = &block[..p.unwrap_or(block.len())];
        if text.iter().fold(false, |a, &c| a | foreign(c)) {
            let bad = text.iter().position(|&c| foreign(c)).unwrap_or(0);
            let run = h[len + bad..]
                .iter()
                .position(|&c| !foreign(c))
                .unwrap_or(h.len() - len - bad);
            return if len + bad > 0 {
                Step::Pass(len + bad)
            } else {
                Step::Swap(run, if marked { Vec::new() } else { MARK.to_vec() })
            };
        }
        len += text.len();
        if p.is_some() {
            break;
        }
    }
    Step::Pass(len)
}

fn find(h: &[u8], pat: &[u8]) -> Option<usize> {
    h.windows(pat.len()).position(|w| w == pat)
}

impl<R: Read> Mend<R> {
    pub(super) fn new(inner: R) -> Self {
        Mend {
            inner,
            buf: Vec::new(),
            at: 0,
            ok: 0,
            n: 0,
            eof: false,
            patch: Vec::new(),
            given: 0,
            until: None,
            marked: false,
            first: true,
            latin: false,
        }
    }

    /// Reads another block after the unchecked bytes, which go to the start of the buffer (nothing checked is waiting).
    fn more(&mut self) -> Result<()> {
        self.buf.copy_within(self.ok..self.n, 0);
        self.n -= self.ok;
        (self.at, self.ok) = (0, 0);
        if self.buf.len() < BLOCK || self.n > self.buf.len() / 2 {
            let len = (self.buf.len() * 2).max(BLOCK);
            self.buf.resize(len, 0);
        }
        let got = loop {
            match self.inner.read(&mut self.buf[self.n..]) {
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                r => break r?,
            }
        };
        self.eof = got == 0;
        self.n += got;
        Ok(())
    }

    fn step(&mut self) -> Step {
        let h = &self.buf[self.ok..self.n];
        if h.is_empty() {
            return Step::More;
        }
        if let Some(mark) = std::mem::take(&mut self.first)
            .then(|| start(h, self.eof))
            .flatten()
        {
            self.first = matches!(mark, Step::More);
            return mark;
        }
        if let Some(end) = self.until {
            return match find(h, end) {
                Some(p) => {
                    self.until = None;
                    Step::Pass(p + end.len())
                }
                None if h.len() >= end.len() => Step::Pass(h.len() + 1 - end.len()),
                None => Step::More,
            };
        }
        if h[0] != b'<' {
            return text(h, self.marked);
        }
        self.marked = false;
        if h.starts_with(b"<?xml") {
            match declaration(h) {
                Some(d) => self.latin = says_latin(d),
                None if h.len() < 1024 && !self.eof => return Step::More,
                None => {}
            }
        }
        for (open, end) in [
            (&b"<!--"[..], &b"-->"[..]),
            (b"<?", b"?>"),
            (b"<![CDATA[", b"]]>"),
        ] {
            if h.starts_with(open) {
                self.until = Some(end);
                return Step::Pass(open.len());
            }
            if open.starts_with(h) && !self.eof {
                return Step::More;
            }
        }
        const DOCTYPE: &[u8] = b"<!DOCTYPE";
        if DOCTYPE.starts_with(h) && !self.eof {
            return Step::More;
        }
        if h.starts_with(DOCTYPE) {
            return match doctype_end(h) {
                Some(end) => Step::Pass(end),
                None if h.len() > DOCTYPE_MAX => Step::Swap(DOCTYPE.len(), MARK.to_vec()),
                None => Step::More,
            };
        }
        tag(h, self.eof, self.latin)
    }

    /// Checks on until there is something to give or the file ends.
    fn check(&mut self) -> Result<()> {
        while self.given == self.patch.len() {
            match self.step() {
                Step::Pass(k) => {
                    self.ok += k;
                    // one block at a time is enough to give
                    if self.ok == self.n || self.ok - self.at >= BLOCK {
                        return Ok(());
                    }
                }
                _ if self.at < self.ok => return Ok(()),
                Step::Swap(k, patch) => {
                    self.ok += k;
                    self.at = self.ok;
                    self.marked = true;
                    (self.patch, self.given) = (patch, 0);
                }
                // what is left is the cut end of a tag
                Step::More if self.eof => {
                    self.ok = self.n;
                    self.at = self.n;
                    return Ok(());
                }
                Step::More => self.more()?,
            }
        }
        Ok(())
    }
}

impl<R: Read> Read for Mend<R> {
    fn read(&mut self, out: &mut [u8]) -> Result<usize> {
        let k = {
            let have = self.fill_buf()?;
            let k = have.len().min(out.len());
            out[..k].copy_from_slice(&have[..k]);
            k
        };
        self.consume(k);
        Ok(k)
    }
}

impl<R: Read> BufRead for Mend<R> {
    fn fill_buf(&mut self) -> Result<&[u8]> {
        if self.given == self.patch.len() && self.at == self.ok {
            self.check()?;
        }
        Ok(if self.given < self.patch.len() {
            &self.patch[self.given..]
        } else {
            &self.buf[self.at..self.ok]
        })
    }

    fn consume(&mut self, k: usize) {
        if self.given < self.patch.len() {
            self.given += k;
        } else {
            self.at += k;
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    /// Gives at most `step` bytes at a time.
    struct Slow<'a>(&'a [u8], usize);
    impl Read for Slow<'_> {
        fn read(&mut self, out: &mut [u8]) -> Result<usize> {
            let k = self.0.len().min(self.1).min(out.len());
            out[..k].copy_from_slice(&self.0[..k]);
            self.0 = &self.0[k..];
            Ok(k)
        }
    }

    fn mended(b: &[u8]) -> String {
        let mut want = None;
        for step in [1, 2, 3, 7, 64, usize::MAX] {
            let mut out = Vec::new();
            Mend::new(Slow(b, step)).read_to_end(&mut out).unwrap();
            assert_eq!(want.get_or_insert(out.clone()), &out, "{step} bytes a read");
        }
        String::from_utf8(want.unwrap()).unwrap()
    }

    #[test]
    fn a_sound_file_goes_through_as_it_is() {
        let s = "\n<?xml version='1.0'?><!DOCTYPE a [<!ENTITY b \"<c>\"> <!-- > ] -->]><a b='1 > 0' c=\"d'\">\n<!-- <e \" --><![CDATA[<f>&]]>QUJD=<g/>\u{e9}</a >\n";
        let sound = s.replace('\u{e9}', "");
        assert_eq!(mended(sound.as_bytes()), sound);
        let long = format!(
            "<a b=\"{}\">{}</a>",
            "x".repeat(200_000),
            "QUJD".repeat(60_000)
        );
        let mut out = String::new();
        Mend::new(long.as_bytes()).read_to_string(&mut out).unwrap();
        assert_eq!(out, long);
        // characters outside base64 in the text are a broken place
        assert_eq!(mended(s.as_bytes()), s.replace('\u{e9}', "<mzlab-torn/>"));
    }

    #[test]
    fn a_broken_tag_ends_at_the_next_one() {
        for (given, want) in [
            ("<a b=\"1><c/>", "<mzlab-torn/><c/>"),
            ("<a b=\"1\0\"><c/>", "<mzlab-torn/><c/>"),
            ("<a\0<c/>", "<mzlab-torn/><c/>"),
            ("<<c/>", "<mzlab-torn/><c/>"),
            ("<#><c/>", "<mzlab-torn/><c/>"),
            ("QU\0\0JD<c/>", "QU<mzlab-torn/>JD<c/>"),
            (
                "<spectrum index=\"1<c/>",
                "<spectrum id=\"\"><mzlab-torn/><c/>",
            ),
            // a `<` that a writer left in a value is text
            ("<a b=\"<P>\" c=\"2\"/><c/>", "<a b=\"<P>\" c=\"2\"/><c/>"),
            ("<a b=\"1 <c d=\"2\"/>", "<mzlab-torn/><c d=\"2\"/>"),
            ("<spectrumList count=\"1<c/>", "<mzlab-torn/><c/>"),
            ("<c/><a b=\"", "<c/>"),
        ] {
            assert_eq!(mended(given.as_bytes()), want, "{given:?}");
        }
        assert_eq!(mended(b"<a b='\xff'/>"), "<a b='\u{fffd}'/><mzlab-torn/>");
    }
}
