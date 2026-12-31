//! The index of an `indexedmzML`: a reader that hashes what the parser has consumed, and the comparison of offsets, `indexListOffset` and `fileChecksum`
//! with what the pass saw.

use std::collections::HashMap;
use std::io::{self, BufRead, BufReader, Read};

use sha1::{Digest as _, Sha1};

use super::{Problem, Severity};

/// Hex of a hasher's digest.
fn hex(h: Sha1) -> String {
    h.finalize().iter().map(|b| format!("{b:02x}")).collect()
}

/// A buffered reader whose SHA-1 covers exactly the bytes the parser has consumed, so the checksum can be read at the `<fileChecksum>` tag
/// (the file checksum covers every byte up to and including that opening tag).
pub(super) struct Tee<R: Read> {
    inner: BufReader<R>,
    sha: Sha1,
    // Bound what quick-xml can append during one read_event_into, including
    // bytes already fetched by BufReader for the previous event.
    remaining: usize,
    first: Option<u8>,
    pub(super) exceeded: bool,
    /// The last consumed byte, held back so the hash of the prefix without it can be read too (ProteoWizard stops before the `>` of the tag).
    last: Option<u8>,
}

impl<R: Read> Tee<R> {
    pub fn new(r: R) -> Self {
        Tee {
            inner: BufReader::with_capacity(1 << 16, r),
            sha: Sha1::new(),
            remaining: usize::MAX,
            first: None,
            exceeded: false,
            last: None,
        }
    }

    pub(super) fn begin_event(&mut self, limit: usize) {
        self.remaining = limit;
        self.first = None;
    }

    /// The SHA-1 (hex) of the bytes consumed so far.
    pub fn hex(&self) -> String {
        let mut h = self.sha.clone();
        if let Some(b) = self.last {
            h.update([b]);
        }
        hex(h)
    }

    /// The same without the last byte consumed: at the `<fileChecksum>` tag that is the prefix ProteoWizard hashes (it leaves the `>` out).
    pub fn hex_before_last(&self) -> String {
        hex(self.sha.clone())
    }
}

impl<R: Read> Read for Tee<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        let n = self.fill_buf()?.len().min(out.len());
        out[..n].copy_from_slice(&self.inner.buffer()[..n]);
        self.consume(n);
        Ok(n)
    }
}

impl<R: Read> BufRead for Tee<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        let available = self.inner.fill_buf()?;
        if self.exceeded || (self.remaining == 0 && !available.is_empty()) {
            // quick-xml ends text by peeking at the next markup or reference.
            // Do not expose an extra byte inside a tag, comment or reference.
            if !self.exceeded
                && self.first.is_some_and(|b| !matches!(b, b'<' | b'&'))
                && matches!(available.first(), Some(b'<' | b'&'))
            {
                return Ok(&available[..1]);
            }
            self.exceeded = true;
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "XML event too large",
            ));
        }
        Ok(&available[..available.len().min(self.remaining)])
    }

    fn consume(&mut self, amt: usize) {
        let b = self.inner.buffer();
        let got = &b[..amt.min(b.len())];
        if let Some((end, rest)) = got.split_last() {
            self.first.get_or_insert(got[0]);
            if let Some(held) = self.last.replace(*end) {
                self.sha.update([held]);
            }
            self.sha.update(rest);
        }
        // A peek is free only if the delimiter stays in the buffer.
        self.exceeded |= got.len() > self.remaining;
        self.remaining = self.remaining.saturating_sub(got.len());
        self.inner.consume(amt);
    }
}

/// What the pass collects about the index.
#[derive(Default)]
pub(super) struct Idx {
    /// (id, byte position of the `<spectrum` tag) in file order, and the same for chromatograms.
    pub seen_spectra: Vec<(String, u64)>,
    pub seen_chroms: Vec<(String, u64)>,
    /// The `<offset>` entries of each `<index name=...>`.
    pub spectra: Vec<(String, u64)>,
    pub chroms: Vec<(String, u64)>,
    /// Name of the `<index>` being read and the `idRef` of the `<offset>` being read.
    pub list: String,
    pub id_ref: String,
    pub list_at: Option<u64>,
    pub list_offset: Option<u64>,
    pub checksum: Option<String>,
    pub computed: Option<String>,
    /// The same prefix without the `>` of the tag: what ProteoWizard writes (most real files).
    pub computed_pwiz: Option<String>,
    /// Where the whitespace before `<indexList` begins: an offset that points there is the start of that line, not a wrong offset.
    pub list_ws_at: Option<u64>,
    pub present: bool,
}

impl Idx {
    /// The findings of the index once the whole file has been read.
    pub fn check(&self, out: &mut Vec<Problem>) {
        if !self.present {
            return;
        }
        compare(
            &self.seen_spectra,
            &self.spectra,
            "spectrum",
            "/indexedmzML/indexList",
            out,
        );
        compare(
            &self.seen_chroms,
            &self.chroms,
            "chromatogram",
            "/indexedmzML/indexList",
            out,
        );
        // ProteoWizard points the offset at the line before `<indexList`: anything inside that run of whitespace is the same place.
        let in_the_whitespace =
            |at: u64, off: u64| off < at && self.list_ws_at.is_some_and(|ws| ws <= off);
        match (self.list_at, self.list_offset) {
            (Some(at), Some(off)) if at != off && !in_the_whitespace(at, off) => out.push(problem(
                "/indexedmzML/indexListOffset",
                "index.listOffset",
                format!("indexListOffset is {off} and the index list starts at {at}"),
            )),
            (None, _) => out.push(problem("/indexedmzML", "required", "no indexList".into())),
            (_, None) => out.push(problem(
                "/indexedmzML",
                "required",
                "no indexListOffset".into(),
            )),
            _ => {}
        }
        let pwiz = self.computed_pwiz.as_deref().unwrap_or("");
        match (&self.checksum, &self.computed) {
            (Some(c), Some(h))
                if !c.trim().eq_ignore_ascii_case(h) && !c.trim().eq_ignore_ascii_case(pwiz) =>
            {
                out.push(problem(
                    "/indexedmzML/fileChecksum",
                    "index.checksum",
                    format!(
                        "fileChecksum is {} and the SHA-1 of the file is {h}",
                        c.trim()
                    ),
                ))
            }
            (None, _) | (_, None) => out.push(problem(
                "/indexedmzML",
                "required",
                "no fileChecksum".into(),
            )),
            _ => {}
        }
    }
}

fn problem(path: &str, code: &'static str, message: String) -> Problem {
    Problem {
        severity: Severity::Error,
        path: path.to_string(),
        code,
        message,
    }
}

fn compare(
    seen: &[(String, u64)],
    listed: &[(String, u64)],
    what: &str,
    path: &str,
    out: &mut Vec<Problem>,
) {
    if seen.len() != listed.len() {
        let (l, n) = (listed.len(), seen.len());
        let m = format!("the index lists {l} {what} entries and the file holds {n}");
        out.push(problem(path, "index.count", m));
    }
    // a repeated id (reported as `duplicateId`) has one entry per place
    let mut at: HashMap<&str, Vec<u64>> = HashMap::new();
    for (id, p) in seen {
        at.entry(id.as_str()).or_default().push(*p);
    }
    for (id, off) in listed {
        out.extend(match at.get(id.as_str()) {
            None => Some(problem(
                path,
                "index.unknownId",
                format!("the index lists a {what} \"{id}\" that the file lacks"),
            )),
            Some(p) if !p.contains(off) => Some(problem(
                path,
                "index.offset",
                format!("offset of {what} \"{id}\" is {off}, it starts at {}", p[0]),
            )),
            _ => None,
        });
    }
}
