//! The total UV trace of an mzML that holds the spectra of a diode array and no chromatogram of them (msconvert writes none): a row of the chromatogram
//! list, made by the index from the optical spectra, whose points are the sum of each spectrum over its wavelengths. The routes read it as any other trace.
use super::{find, find_tag, part, text, Chrom, Mzml};
use crate::error::Result;
use crate::idxread::ReadAt;

/// The id of the row: it says where the trace comes from, and no file writes it.
const ID: &str = "TWC (sum of the UV spectra)";

/// Bytes read at first to find the header of one spectrum.
const HEADER: u64 = 64 << 10;

impl Chrom {
    /// The row of the optical spectra at `spans`, after the chromatograms `list` of the file; `None` without spectra or when the file has a UV trace of its own.
    pub(crate) fn of_uv_spectra(list: &[Chrom], spans: &[(u64, u64)]) -> Option<Chrom> {
        let (first, last) = (spans.first()?, spans.last()?);
        list.iter().all(|c| c.kind != "pda").then(|| Chrom {
            index: list.len(),
            id: ID.into(),
            start: first.0,
            end: last.1,
            kind: "pda".into(),
            n: i64::try_from(spans.len()).ok(),
            ..Default::default()
        })
    }

    /// Whether the row stands for the optical spectra: the file has no chromatogram there.
    pub fn sums_spectra(&self) -> bool {
        self.kind == "pda" && self.id == ID
    }
}

impl<R: ReadAt> Mzml<R> {
    /// (first time, last time, points) of the trace of `c`, from the headers of its first and last spectrum: the spectra between are not read.
    pub(crate) fn uv_span(&mut self, c: &Chrom) -> Result<(f64, f64, i64)> {
        let head = self.first_spectrum(c)?;
        let a = self.uv_time(&head)?;
        let mut len = HEADER;
        let last = loop {
            let from = c.end.saturating_sub(len).max(c.start);
            let tail = self.read(from, c.end)?;
            let mut at = None;
            while let Some(p) = find_tag(&tail, b"<spectrum", at.map_or(0, |p| p + 1)) {
                at = Some(p);
            }
            if let Some(p) = at {
                break part(&tail, p, tail.len()).to_vec();
            }
            if from == c.start {
                break head;
            }
            len *= 2;
        };
        let b = self.uv_time(&last)?;
        Ok((a.min(b), a.max(b), c.n.unwrap_or(0)))
    }

    /// The bytes of the first spectrum of `c`.
    fn first_spectrum(&mut self, c: &Chrom) -> Result<Vec<u8>> {
        let mut len = HEADER;
        loop {
            let end = c.start.saturating_add(len).min(c.end);
            let mut block = self.read(c.start, end)?;
            if let Some(p) = find(&block, b"</spectrum>", 0) {
                block.truncate(p + 11);
                return Ok(block);
            }
            if end == c.end {
                return Ok(block);
            }
            len *= 2;
        }
    }

    fn uv_time(&mut self, block: &[u8]) -> Result<f64> {
        let groups = self.groups_of(block)?;
        let cut = find(block, b"<binaryDataArrayList", 0).unwrap_or(block.len());
        let head = crate::spechead::parse(&text(part(block, 0, cut)), &groups).unwrap_or_default();
        Ok(head.rt_minutes())
    }

    /// `chromatogram` of a UV trace: the row of the spectra has one point per row of the optical matrix. Apart from `chromatogram`, so a module that only
    /// reads the traces of a file does not carry the reader of the matrix.
    pub(crate) fn uv_trace(&mut self, c: &Chrom) -> Result<(Vec<f64>, Vec<f64>)> {
        if !c.sums_spectra() {
            return self.chromatogram(c);
        }
        #[cfg(feature = "mappa-dad")]
        if let Some(d) = self.dad_memo()? {
            return Ok((d.time_min.clone(), d.row_sums()));
        }
        Ok((Vec::new(), Vec::new()))
    }
}
