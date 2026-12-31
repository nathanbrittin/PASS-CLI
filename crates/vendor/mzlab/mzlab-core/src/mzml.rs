//! mzML reader driven by events (quick-xml) over any `Read`: the browser feeds blocks, the desktop a memory map.
//! Spectra: level, RT (minutes), polarity, precursor, filter string, m/z `f64`, intensity `f32`. Chromatograms: TIC/BPC/SRM/PDA.
//! Numpress is not supported (an error with a key, as in the Python reader).

use crate::mzmlarray::Inflate;
mod build;
mod events;
pub(crate) use build::{decode_head, trace, unit_of};
pub(crate) mod help;
mod mend;
mod trace;
use trace::{finish_chromatogram, trace_points};
mod peaks;
mod peaks_mobility;
pub use peaks_mobility::added as add_equal_mz;
mod scan_extra;
pub use scan_extra::ScanExtra;
#[cfg(test)]
pub(crate) mod tests_damaged;
#[cfg(test)]
mod tests_head;
#[cfg(test)]
mod tests_local;
#[cfg(test)]
mod tests_resync;
#[cfg(test)]
mod tests_width;
use crate::numarray::Num;
use crate::spechead::{self, tags::local};
pub use help::courier::{Corriere, Decodificatore};
pub use mend::{in_utf8, in_value, windows_1252};
use std::borrow::Cow;
use std::io::Read;

use quick_xml::events::BytesStart;

use crate::error::{Error, Result};
use crate::mzmlsrm::ChromTerms;
use crate::readers::Losses;

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Spectrum {
    pub index: usize,
    pub id: String,
    pub level: u8,
    /// Retention time in minutes.
    pub rt: f64,
    /// +1, -1 or 0 (not said).
    pub polarity: i8,
    pub profile: bool,
    pub filter: String,
    /// Selected ion m/z, or the isolation target when the file has no selected ion.
    pub precursor: Option<f64>,
    pub mz: Vec<f64>,
    pub intensity: Vec<f32>,
    /// The intensities with the precision of the file, only when it stores them as 64-bit (`None`: `intensity` as `f64` is exact).
    pub wide: Option<Vec<f64>>,
}

/// The kind of a mobility array or scan attribute from its accession: `k0` (inverse reduced), `ms` (drift time) or `` (generic); `None` for any other accession.
pub fn mobility_of(acc: &str) -> Option<&'static str> {
    match acc {
        "MS:1002815" | "MS:1003006" | "MS:1003008" | "MS:1003155" => Some("k0"),
        "MS:1002476" | "MS:1002477" | "MS:1003153" | "MS:1003156" => Some("ms"),
        "MS:1002816" | "MS:1003007" | "MS:1003154" | "MS:1002893" => Some(""),
        _ => None,
    }
}

/// `mobility_of` for an array: the generic term (`MS:1003007`, which msconvert writes for a drift tube) says its kind by the unit.
pub(crate) fn mobility_of_array(acc: &str, unit: &str) -> Option<&'static str> {
    Some(match (mobility_of(acc)?, unit) {
        ("", "UO:0000028") => "ms",
        ("", "MS:1002814") => "k0",
        (kind, _) => kind,
    })
}

impl Spectrum {
    /// Drops the 64-bit intensities when the 32-bit ones hold every one of them. One rule for all the formats (`readers_finite`) and for what a module
    /// of the site sends (`transport`), so the site, the app and the CLI write the same bytes.
    pub fn narrow(&mut self) {
        let same = |w: &Vec<f64>| {
            let (n, m) = (w.len(), self.intensity.len());
            let alike = |(&a, &b): (&f64, &f32)| a == f64::from(b) || (a.is_nan() && b.is_nan());
            n == m && w.iter().zip(&self.intensity).all(alike)
        };
        if self.wide.as_ref().is_some_and(same) {
            self.wide = None;
        }
    }

    /// Intensity of peak `i` as the file wrote it.
    pub fn intensity_f64(&self, i: usize) -> f64 {
        match &self.wide {
            Some(w) => w.get(i).copied().unwrap_or(0.0),
            None => self.intensity.get(i).map_or(0.0, |&x| x as f64),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ChromKind {
    Tic,
    Bpc,
    Pda,
    /// Pump pressure (MS:1003019, or an id that starts with "Pump Pressure").
    Pressure,
    Srm,
    /// Trace of one SIM ion (MS:1001472); the id is "SIC <m/z>" (or "SIM SIC Q1=<m/z> ..." from msconvert, whose m/z is `q1`).
    Sic,
    /// Any other detector or device trace: it carries no mass-spectrometer term.
    Analog,
    Other,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Chromatogram {
    pub index: usize,
    pub id: String,
    pub kind: ChromKind,
    pub q1: Option<f64>,
    pub q3: Option<f64>,
    /// `unitName` of the intensity array ("" when it has none).
    pub unit: String,
    /// Minutes.
    pub time: Vec<f64>,
    pub intensity: Vec<f64>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Item {
    Spectrum(Spectrum),
    /// The ion mobility of the spectrum that follows, only for a spectrum that has any (an ion mobility array or a scan attribute).
    Mobility(Mobility),
    /// An extra per-peak array (charge, signal-to-noise, a named one) of the spectrum that follows, only when it has as many values as the spectrum has peaks.
    Extra(Extra),
    /// What the header of the spectrum that follows says besides its fields: only from `parse_whole`.
    Header(Box<ScanExtra>),
    /// What the header of the chromatogram that follows says besides its fields, only when it says any: only from `parse_whole`.
    Terms(ChromTerms),
    Chromatogram(Chromatogram),
    /// Name of a cvParam of an `<analyzer>` component (instrumentConfiguration), e.g. "quadrupole", "orbitrap".
    Analyzer(String),
    /// The item just before (or this chromatogram) has damaged data and is delivered with no points, or with its finite points: only a marker, counted
    /// by `parse` into `Losses` (`readers::SPECTRUM_DAMAGED`) and never handed to the caller of `parse` or `read`.
    Damaged {
        chromatogram: bool,
    },
    /// The spectrum just after has an array whose label (32 or 64 bit) disagrees with its bytes, which hold exactly the declared count at the other
    /// width (the 0.99 drafts): it was read at the width the bytes prove. Counted by `parse` into `Losses::rewidth`, never handed to the caller.
    Rewidth,
}

/// The ion mobility of one spectrum: `unit` is `k0` (inverse reduced mobility, V·s/cm²), `ms` (drift time) or `` (an array the CV does not name more precisely).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Mobility {
    pub index: usize,
    /// One value per point as the file has them, only when the array has as many values as the spectrum has points: per peak of the spectrum, or per
    /// point of `apart`.
    pub values: Option<Vec<f64>>,
    /// The m/z and the intensity of each point of the file, when points of equal m/z were added to give the spectrum (`peaks_mobility.rs`).
    pub apart: Option<(Vec<f64>, Vec<f64>)>,
    pub unit: &'static str,
    /// The mobility of the whole scan (`MS:1002815` or `MS:1002476`) and its unit.
    pub scan: Option<(f64, &'static str)>,
}

/// One extra per-peak array of a spectrum: `cv` is its accession, `name` the CV name or the name given by the file.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Extra {
    pub index: usize,
    pub cv: String,
    pub name: String,
    pub values: Vec<f64>,
}

#[derive(Debug, Default)]
pub struct Run {
    pub spectra: Vec<Spectrum>,
    pub chromatograms: Vec<Chromatogram>,
    /// Names of the analyzer components of the instrument (lower case), in file order.
    pub analyzers: Vec<String>,
    /// The spectra the file declares and the spectra read (`parse_counted`).
    pub losses: Losses,
}

/// Reads the whole file into memory.
pub fn read<R: Read>(reader: R) -> Result<Run> {
    let mut run = Run::default();
    let losses = parse_counted(reader, |item| match item {
        Item::Spectrum(s) => run.spectra.push(s),
        Item::Chromatogram(c) => run.chromatograms.push(c),
        Item::Analyzer(n) => run.analyzers.push(n.to_ascii_lowercase()),
        Item::Mobility(_)
        | Item::Extra(_)
        | Item::Header(_)
        | Item::Terms(_)
        | Item::Damaged { .. }
        | Item::Rewidth => {}
    })?;
    run.losses = losses;
    Ok(run)
}

#[derive(Clone, Copy, PartialEq)]
enum ArrayKind {
    Mz,
    Intensity,
    Time,
    /// An ion mobility array; the unit is in `Array.mobility`.
    Mobility,
    /// A charge (`MS:1000516`), signal-to-noise (`MS:1000517`) or named non-standard (`MS:1000786`) array: one value per peak, kept as `Item::Extra`.
    Extra,
    Other,
}

struct Array {
    kind: ArrayKind,
    num: Num,
    zlib: bool,
    /// Minutes per unit of a time array.
    minutes: f64,
    mobility: &'static str,
    /// An `Extra` array: its accession, a tab and its name (the CV name, or the value of `MS:1000786`).
    name: String,
    text: String,
}

/// Attributes of one XML element: up to 8 inline on the stack (no heap allocation for `<cvParam>`, `<spectrum>`, `<binary>`, etc.), heap fallback beyond 8.
#[allow(clippy::large_enum_variant)]
enum Attrs<'a> {
    Stack([(&'a str, Cow<'a, str>); 8], usize),
    Heap(Vec<(&'a str, Cow<'a, str>)>),
}

impl<'a> Attrs<'a> {
    fn as_slice(&self) -> &[(&'a str, Cow<'a, str>)] {
        match self {
            Attrs::Stack(buf, n) => buf.get(..*n).unwrap_or(&[]),
            Attrs::Heap(v) => v.as_slice(),
        }
    }
}

/// The attributes of an element as borrowed text (no allocation when the value has no escapes). With them whether some text is no
/// attribute (a lost quote or `=`): what the tag says is not all known. A repeated attribute is no error.
fn attrs<'a>(e: &'a BytesStart) -> (Attrs<'a>, bool) {
    let mut stack = [const { ("", Cow::Borrowed("")) }; 8];
    let mut n = 0usize;
    let mut heap: Option<Vec<(&'a str, Cow<'a, str>)>> = None;
    let mut bad = false;
    for a in e.attributes().with_checks(false) {
        let Ok(a) = a else {
            bad = true;
            continue;
        };
        let v = a
            .normalized_value(quick_xml::XmlVersion::Implicit1_0)
            .unwrap_or_default();
        // `Attribute::key` borrows the element's buffer, not the temporary `a`
        let key = local(a.key.into_inner());
        if let Some(vec) = &mut heap {
            vec.push((key, v));
        } else if let Some(slot) = stack.get_mut(n) {
            *slot = (key, v);
            n += 1;
        } else {
            let mut vec = Vec::with_capacity(16);
            vec.extend_from_slice(&stack);
            vec.push((key, v));
            heap = Some(vec);
        }
    }
    let out = match heap {
        Some(v) => Attrs::Heap(v),
        None => Attrs::Stack(stack, n),
    };
    (out, bad)
}

fn get<'a>(a: &'a [(&str, Cow<str>)], name: &str) -> Option<&'a str> {
    a.iter().find(|(k, _)| *k == name).map(|(_, v)| v.as_ref())
}

fn xml_error(e: &dyn std::fmt::Display) -> Error {
    Error::new("err.file.xml").with("detail", e.to_string())
}

struct Spec {
    index: usize,
    id: String,
    len: usize,
    level: u8,
    /// Minutes.
    rt: f64,
    polarity: i8,
    profile: bool,
    filter: String,
    /// The selected ion (or isolation target) of the immediate precursor.
    precursor: Option<f64>,
    mobility_scan: Option<(f64, &'static str)>,
    arrays: Vec<Array>,
    /// A level or a total ion current that is no number (`spechead::Head::odd`): the points stay, the spectrum counts as damaged.
    odd: bool,
    /// An array head the reader cannot use (`err.file.numpress`, a number type the file does not say): the spectrum has no points.
    unreadable: bool,
}

struct Chrom {
    index: usize,
    id: String,
    len: usize,
    arrays: Vec<Array>,
    unreadable: bool,
    unit: String,
    /// Terms of the chromatogram: they decide its kind like in `mzlab/reader/mzml.py`.
    pda: bool,
    pressure: bool,
    ms_term: bool,
    /// `MS:1001473` (selected reaction monitoring chromatogram).
    srm: bool,
    /// The targets of the precursor and product isolation windows.
    q1: Option<f64>,
    q3: Option<f64>,
}

fn finish_spectrum(s: Spec, inf: &mut Inflate) -> Result<peaks::Decoded> {
    if s.unreadable {
        return Ok(peaks::header_only(s));
    }
    match peaks::decode_peaks(s.arrays.iter().map(Array::arr), s.len, inf) {
        Ok(p) => peaks::assemble(s, p),
        // the spectrum's own bytes do not decode: the header with no points, counted; any other error (memory, cancel) stops the read
        Err(e) if crate::readers::damages_one(&e) => Ok(peaks::header_only(s)),
        Err(e) => Err(e),
    }
}

/// Parses an mzML stream, calling `f` for every spectrum and chromatogram in file order. Spare cores decode the arrays (`help`); the items and their
/// order are the same without them.
pub fn parse<R: Read, F: FnMut(Item)>(reader: R, f: F) -> Result<()> {
    parse_counted(reader, f).map(|_| ())
}

/// `parse` that also says how many spectra the file declares (its `spectrumList` count) and how many were read: fewer read is a cut file
/// (`readers::TRUNCATED`) or a list whose count is wrong (`warn.file.mzmlFewer`), never silent.
pub fn parse_counted<R: Read, F: FnMut(Item)>(reader: R, mut f: F) -> Result<Losses> {
    parse_spare(reader, &mut f, false)
}

/// `parse` that hands an `Item::Header` before every spectrum: for a copy of the file that keeps what its scans say.
pub fn parse_whole<R: Read, F: FnMut(Item)>(reader: R, mut f: F) -> Result<()> {
    parse_spare(reader, &mut f, true).map(|_| ())
}

fn parse_spare<R: Read>(reader: R, f: &mut dyn FnMut(Item), whole: bool) -> Result<Losses> {
    #[cfg(not(target_family = "wasm"))]
    {
        let lease = crate::spare::lease(help::pool::HELPERS);
        help::pool::parse_helped(reader, f, lease.count(), whole)
    }
    #[cfg(target_family = "wasm")]
    help::parse_with(reader, f, &mut help::Plain(Inflate::new()), whole)
}

/// `parse_counted` of one `<spectrum>` already in memory, decoded on the calling thread: starting the helper threads costs more than one spectrum's arrays.
pub fn parse_one(spectrum: &[u8], mut f: impl FnMut(Item)) -> Result<Losses> {
    help::parse_with(spectrum, &mut f, &mut help::Plain(Inflate::new()), false)
}

/// The bytes of one spectrum for `parse_one`, with what only the start of the file says of them: the text in UTF-8 (`in_utf8`) and, for a draft
/// before 1.0 (`<spectrumDescription>`: its arrays are big-endian), inside the root of the file. The start is read with `head` (the first bytes
/// of the file, all before `start`). Any other spectrum is given back as it is, with no read.
pub(crate) fn with_start(
    spectrum: Vec<u8>,
    start: u64,
    head: impl FnOnce(&mut [u8]) -> Result<()>,
) -> Result<Vec<u8>> {
    const HEAD: usize = 4096;
    let find = |b: &[u8], what: &[u8]| b.windows(what.len()).position(|w| w == what);
    let near = spectrum.get(..HEAD).unwrap_or(&spectrum);
    let draft = find(near, b"<spectrumDescription").is_some();
    if !draft && std::str::from_utf8(&spectrum).is_ok() {
        return Ok(spectrum);
    }
    let mut first = vec![0; usize::try_from(start).map_or(HEAD, |s| s.min(HEAD))];
    head(&mut first)?;
    let spectrum = in_utf8(spectrum, &first);
    let root = find(&first, b"<mzML ").and_then(|a| first.get(a..));
    match root.and_then(|r| r.get(..=find(r, b">")?)) {
        Some(root) if draft => Ok([root, &spectrum, b"</mzML>"].concat()),
        _ => Ok(spectrum),
    }
}

/// `parse` with the arrays decoded by another instance through `c` (the browser's helper workers, `help::corriere`): the same items in the same order.
pub fn parse_corriere<R: Read, F: FnMut(Item)>(
    reader: R,
    f: F,
    c: &mut dyn Corriere,
) -> Result<()> {
    parse_corriere_counted(reader, f, c).map(|_| ())
}

/// `parse_corriere` that also says what the read lost (`parse_counted`): the damaged spectra counted by `Losses::damaged`.
pub fn parse_corriere_counted<R: Read, F: FnMut(Item)>(
    reader: R,
    mut f: F,
    c: &mut dyn Corriere,
) -> Result<Losses> {
    help::parse_with(reader, &mut f, &mut help::courier::Sent::new(c), false)
}

/// A spectrum or chromatogram whose two arrays differ in length: a damaged file, never cut to the shorter.
#[cold]
pub(crate) fn lengths(id: &str, index: usize, a: usize, b: usize) -> Error {
    Error::new("err.file.mzmlLengths")
        .with("scan", name_of(id, index))
        .with("a", a)
        .with("b", b)
}

/// How a damaged item is named: its id, else its 1-based position.
pub(crate) fn name_of(id: &str, index: usize) -> String {
    if id.is_empty() {
        (index + 1).to_string()
    } else {
        id.to_string()
    }
}

/// Cause of a complete file whose `spectrumList` declares more spectra than it holds.
pub const FEWER: &str = "warn.file.mzmlFewer";

/// Minutes per unit of a time cvParam, from its `unitAccession` or `unitName` (either alone is enough): the `RtUnit` rule of the parser, so seconds,
/// milliseconds and hours read the same in every mzML reader of the engine.
pub(crate) fn rt_minutes(unit_name: Option<&str>, unit_acc: Option<&str>) -> f64 {
    let t = spechead::Term {
        unit_acc: unit_acc.unwrap_or("").to_string(),
        unit_name: unit_name.unwrap_or("").to_string(),
        ..Default::default()
    };
    spechead::RtUnit::of(&t).minutes()
}

#[cfg(test)]
#[path = "mzml_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "mzml_draft_tests.rs"]
mod draft_tests;
