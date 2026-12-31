//! The mzML validator: strict XML 1.0 well-formedness first (`wellformed`), then structure (required elements, `count`, array lengths, order of m/z), the PSI-MS vocabulary (accession, name, unit, required
//! terms) and, for `indexedmzML`, the offsets, `indexListOffset` and the SHA-1 `fileChecksum`. One streaming pass, nothing of the file kept but the
//! spectrum being read (and the index, which is as long as the list of spectra). The same pass hands each spectrum and chromatogram to the caller
//! (`analizza`), which is how `examples/mzml_compare.rs` reads two files. Native, and in the `aperti` readers module of the page (feature `valida`).
//! `mzlab-cli file validate` is the command, the action «Validate mzML» of the page and the app prints the same JSON (`json_file`); the vocabulary is `data/psims-cv.json` (`tools/psims_tabella.py`).

mod array;
mod cv;
mod elements;
mod index;
mod names;
mod structure;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_broken;
#[cfg(test)]
mod tests_examples;
#[cfg(test)]
mod tests_other_writers;
mod wellformed;

use std::io::Read;

use crate::error::Result;
use crate::json::Out;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Severity {
    Error,
    Warning,
}

impl Severity {
    pub fn as_str(self) -> &'static str {
        match self {
            Severity::Error => "error",
            Severity::Warning => "warning",
        }
    }
}

/// One finding: where in the XML (`/indexedmzML/mzML/run/spectrumList/spectrum[3]/...`), a short stable `code` and the sentence.
#[derive(Debug, Clone, PartialEq)]
pub struct Problem {
    pub severity: Severity,
    pub path: String,
    pub code: &'static str,
    pub message: String,
}

/// A spectrum as the file holds it, for the callers that compare files.
#[derive(Debug, Clone, Default)]
pub struct SpecInfo {
    pub index: usize,
    pub id: String,
    pub level: u8,
    /// +1, -1 or 0 (not said)
    pub polarity: i8,
    /// Scan start time in minutes.
    pub rt: Option<f64>,
    /// (selected ion m/z, charge) of each precursor.
    pub precursors: Vec<(Option<f64>, Option<i32>)>,
    pub mz: Vec<f64>,
    pub intensity: Vec<f64>,
}

#[derive(Debug, Clone, Default)]
pub struct ChromInfo {
    pub index: usize,
    pub id: String,
    /// Accession of the chromatogram type (`MS:1000235` TIC, ...).
    pub kind: String,
    pub q1: Option<f64>,
    pub q3: Option<f64>,
    pub time: Vec<f64>,
    pub intensity: Vec<f64>,
}

pub enum Item {
    Spectrum(SpecInfo),
    Chromatogram(ChromInfo),
}

#[derive(Debug, Default)]
pub struct Report {
    pub problems: Vec<Problem>,
    /// Warnings past the first thousand: counted, not in `problems`.
    pub unlisted: usize,
    pub spectra: usize,
    pub chromatograms: usize,
    /// The file is an `indexedmzML`.
    pub indexed: bool,
}

impl Report {
    pub fn errors(&self) -> usize {
        self.problems
            .iter()
            .filter(|p| p.severity == Severity::Error)
            .count()
    }

    /// Every warning of the file, listed or not (the `limit` line is about the list, not about the file).
    pub fn warnings(&self) -> usize {
        let listed = |p: &&Problem| p.severity == Severity::Warning && p.code != "limit";
        self.problems.iter().filter(listed).count() + self.unlisted
    }

    pub fn is_valid(&self) -> bool {
        self.errors() == 0
    }
}

/// Reads the whole mzML once, calling `sink` for every spectrum and chromatogram in file order. An error is a read that failed; a malformed file is a
/// `Problem` of the report.
pub fn analyze<R: Read>(reader: R, sink: &mut dyn FnMut(Item)) -> Result<Report> {
    structure::run(reader, sink, usize::MAX)
}

/// `analizza` with nobody listening.
pub fn validate<R: Read>(reader: R) -> Result<Report> {
    analyze(reader, &mut |_| {})
}

/// Like validate, but refuse an XML event or captured text field larger than
/// the given byte budget. The budget resets between events, regardless of file size.
pub fn validate_with_event_limit<R: Read>(reader: R, bytes: usize) -> Result<Report> {
    structure::run(reader, &mut |_| {}, bytes)
}

/// The check every conversion makes on the mzML it has just written: `Ok` when the validator finds no error, else `err.file.mzmlInvalid` with the first
/// error (`detail`: code, place, sentence). A writer fault never leaves the program as a file that third-party readers refuse.
pub fn check_written<R: Read>(reader: R) -> Result<()> {
    let r = validate(reader)?;
    match r.problems.iter().find(|p| p.severity == Severity::Error) {
        None => Ok(()),
        Some(p) => Err(crate::error::Error::new("err.file.mzmlInvalid")
            .with("detail", format!("{} at {}: {}", p.code, p.path, p.message))),
    }
}

pub use cv::Class;

/// Whether the term `acc` is one of `class`; the writer of mzPeak asks it too.
pub fn is_term(acc: &str, class: Class) -> bool {
    cv::get().is(acc, class)
}

/// The name the vocabulary gives the term `acc`.
pub fn term_name(acc: &str) -> Option<&'static str> {
    cv::get().term(acc).map(|(name, _)| name)
}

/// The number of terms in the vocabulary table.
pub fn terms() -> usize {
    cv::get().len()
}

/// The JSON object of one file as `mzlab-cli file validate --json` prints it (and the page shows it): `{file, valid, indexed, spectra, chromatograms, problems: [{severity, path, code, message}]}`, and `unlisted_warnings` when the list leaves some out.
pub fn json_file(o: &mut Out, file: &str, r: &Report) {
    o.raw("{\"file\":").str(file);
    o.raw(&format!(
        ",\"valid\":{},\"indexed\":{},\"spectra\":{},\"chromatograms\":{},\"problems\":[",
        r.is_valid(),
        r.indexed,
        r.spectra,
        r.chromatograms
    ));
    for (i, p) in r.problems.iter().enumerate() {
        o.raw(if i == 0 {
            "{\"severity\":"
        } else {
            ",{\"severity\":"
        })
        .str(p.severity.as_str());
        o.raw(",\"path\":")
            .str(&p.path)
            .raw(",\"code\":")
            .str(p.code)
            .raw(",\"message\":")
            .str(&p.message)
            .raw("}");
    }
    o.raw("]");
    if r.unlisted > 0 {
        o.raw(&format!(",\"unlisted_warnings\":{}", r.unlisted));
    }
    o.raw("}");
}

/// The document `mzlab-cli file validate --json` prints, `{"schema":"mzml-validation/1","files":[...]}` and a newline: one object per file, in the
/// order given. The page and the app ask for one file, the command for any number: the same bytes for the same file.
pub fn json_files(files: &[(String, Report)]) -> String {
    let mut o = Out::default();
    o.raw("{\"schema\":\"mzml-validation/1\",\"files\":[");
    for (i, (name, r)) in files.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" });
        json_file(&mut o, name, r);
    }
    o.raw("]}\n");
    o.0
}

/// `json_files` of one file: what the page and the app show.
pub fn json_un_file(file: &str, r: &Report) -> String {
    let mut o = Out::default();
    o.raw("{\"schema\":\"mzml-validation/1\",\"files\":[");
    json_file(&mut o, file, r);
    o.raw("]}\n");
    o.0
}
