//! The contract of the readers of vendor files (`docs/agenti/extending.md`): a `Lettore` serves the scans of a file by position, one at a time, so that the pages
//! read a `.raw`, a `.wiff` or a `.D` as they read an mzML, and the conversion to mzML is one export among the others (`write_mzml`, the one writer).
//! A format is a `ReaderEntry` (how to recognise it, how to open it) in the static registry `LETTORI`; nothing is loaded at run time.
//! `Limiti` is passed to every `open`: depth, entries and bytes that a damaged or hostile file may ask for are bounded by construction.

use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::mzml::{ChromKind, Chromatogram, Spectrum};
use crate::mzmlsrm::ChromTerms;
use crate::mzmlwrite::{Header, SpectrumExtra};

/// Version of this contract; a `ReaderEntry` states the one it was written for.
pub const CONTRATTO: u16 = 1;

/// The formats the readers know (the `id` is the one of the registry and of `method/1.origin.format`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    ThermoRaw,
    SciexWiff,
    SciexDam,
    AgilentD,
    Mzml,
    Altro(&'static str),
}

impl Format {
    pub fn id(&self) -> &'static str {
        match self {
            Format::ThermoRaw => "thermo-raw",
            Format::SciexWiff => "sciex-wiff",
            Format::SciexDam => "sciex-dam",
            Format::AgilentD => "agilent-d",
            Format::Mzml => "mzml",
            Format::Altro(id) => id,
        }
    }
}

/// How sure a reader is that a set of files is its format.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Fiducia {
    No,
    Forse,
    Si,
}

/// What a damaged or hostile file may ask for. Every reader checks the numbers it reads from a file against these before it allocates or recurses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Limits {
    /// Nesting of elements, directories, chains.
    pub profondita: usize,
    /// Entries of any table (scans, directory entries, records).
    pub entries: usize,
    /// Bytes held in memory at once.
    pub byte: u64,
}

/// The refusal of `Limits::fits`: two params, out of line and cold, as it sits in every reader .wasm, each under its cap.
#[cold]
fn whole(held: u64, byte: u64) -> Error {
    let mb = 1u64 << 20;
    Error::memory_budget()
        .with("fase", "whole")
        .with("stima_mb", held.div_ceil(mb))
        .with("budget_mb", byte / mb)
}

impl Limits {
    /// The browser: the floor of its budgets, 192 MB (`budget::WASM_BUDGET_MB`); a bigger budget changes the way (memory or slabs), not these limits.
    pub const fn sito() -> Limits {
        Limits {
            profondita: 256,
            entries: 5_000_000,
            byte: (crate::budget::WASM_BUDGET_MB as u64) << 20,
        }
    }
    /// The desktop app.
    pub const fn desktop() -> Limits {
        Limits {
            profondita: 256,
            entries: 50_000_000,
            byte: (crate::budget::NATIVE_BUDGET_MB as u64) << 20,
        }
    }
    /// Bytes the caller already holds in memory (a `.dam`, the container of a `.wiff`): only entries and depth are checked, both as on the site.
    pub const fn held() -> Limits {
        Limits {
            byte: u64::MAX,
            ..Limits::sito()
        }
    }
    /// `want` bytes held at once: `error.memoryBudget` phase `whole` when they pass `byte` (a fixed limit of this target, not the memory left).
    pub fn fits(&self, want: u64) -> Result<()> {
        self.fits_in(want, self.byte)
    }
    /// The same when only `free` of `byte` are left (other members already held): `stima_mb` is then all that would be held.
    #[inline(never)]
    pub fn fits_in(&self, want: u64, free: u64) -> Result<()> {
        if want <= free {
            return Ok(());
        }
        Err(whole(
            self.byte.saturating_sub(free).saturating_add(want),
            self.byte,
        ))
    }
    /// `n` entries asked by a file: an error with a key when they are more than the limit (and so never an allocation).
    pub fn ok_entries(&self, n: u64) -> Result<usize> {
        usize::try_from(n)
            .ok()
            .filter(|&n| n <= self.entries)
            .ok_or_else(Error::memory_budget)
    }
    /// A nesting depth: an error with a key when it passes the limit.
    pub fn profondita_ok(&self, d: usize) -> Result<()> {
        if d <= self.profondita {
            Ok(())
        } else {
            Err(Error::new("err.dam.unreadable").with("message", "nested too deeply"))
        }
    }
}

impl Default for Limits {
    fn default() -> Limits {
        Limits::sito()
    }
}

/// One file of a set, with the bytes at any offset.
pub struct Member {
    pub name: String,
    pub dim: u64,
    pub data: Box<dyn ReadAt>,
    /// SHA-1 of the whole member when the caller already has it (taken during the copy of the file): the reader that writes the header of an mzML uses it instead of reading the file again.
    pub sha1: Option<String>,
}

/// Is `name` a `._NAME`, which macOS writes beside NAME on a disk that is not its own (exFAT, network shares)? It holds no data of the run.
pub fn is_mac_companion(name: &str) -> bool {
    let file = name.rsplit(['/', '\\']).next().unwrap_or(name);
    file.starts_with("._")
}

/// The files that make one dataset: `X.wiff` + `X.wiff.scan`, the members of a `.raw` or `.D` folder, or a single file. The names are logical (relative to the dataset).
#[derive(Default)]
pub struct FileSet {
    pub members: Vec<Member>,
}

impl FileSet {
    /// `err.file.notAccepted` for this set, named by its first member (the name the page and the CLI show).
    pub fn not_accepted(&self) -> Error {
        let name = self
            .members
            .first()
            .map(|m| m.name.as_str())
            .unwrap_or_default();
        Error::new("err.file.notAccepted").with("name", name)
    }
    /// Index of the member whose name ends with `suffisso`, ignoring case; never a companion file of macOS.
    pub fn find(&self, suffisso: &str) -> Option<usize> {
        let s = suffisso.to_ascii_lowercase();
        self.members
            .iter()
            .position(|m| m.name.to_ascii_lowercase().ends_with(&s) && !is_mac_companion(&m.name))
    }
    /// The first `n` bytes of member `i` (fewer when it is shorter): what `riconosci` looks at, never the extension alone.
    pub fn testa(&mut self, i: usize, n: usize) -> Vec<u8> {
        let Some(m) = self.members.get_mut(i) else {
            return Vec::new();
        };
        let mut b = vec![0u8; n.min(usize::try_from(m.dim).unwrap_or(usize::MAX))];
        if m.data.read_at(0, &mut b).is_err() {
            b.clear();
        }
        b
    }
}

/// A sample of a file (a `.wiff` has several; the other formats one).
#[derive(Debug, Clone, PartialEq)]
pub struct Sample {
    pub id: u32,
    pub name: String,
    pub scansioni: usize,
    pub size: Option<u64>,
}

/// Where the bytes of a scan lie in the original: member of the `FileSet`, offset, length (what the `.mzidx` of a vendor file will store).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Position {
    pub membro: u16,
    pub offset: u64,
    pub length: u32,
}

/// One row of the index of a sample: what is known of a scan before its peaks are read.
#[derive(Debug, Clone, PartialEq)]
pub struct ScanEntry {
    pub id: String,
    /// Minutes.
    pub rt: f64,
    /// MS level, 0 when the file does not say it.
    pub livello: u8,
    /// +1, -1 or 0 (not said).
    pub polarita: i8,
    pub tic: f64,
    pub base_peak: Option<f64>,
    pub filtro: String,
    pub precursore: Option<f64>,
    pub position: Option<Position>,
}

/// A name, a value and, when the file or the CV says so, a unit and an accession (`MS:1000927`): what the header of a scan holds besides its peaks.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Field {
    pub name: String,
    pub valore: String,
    pub unita: Option<String>,
    pub cv: Option<String>,
}

/// A chromatogram of the file without its points.
#[derive(Debug, Clone, PartialEq)]
pub struct ChromatogramEntry {
    pub id: String,
    pub tipo: ChromKind,
    pub unita: String,
    /// Polarity, collision energy, dwell and window offsets, for a reader whose ids do not spell them.
    pub terms: ChromTerms,
}

pub use listing::{empty_ids, list_samples, samples_json, Listing, Summary};
/// Peak rows with nonfinite masses were discarded. Other peaks in the spectrum survive.
pub const INVALID_PEAK: &str = "warn.file.invalidPeak";
/// Lines or header values of a text of spectra were not read. The rest of the spectrum survives.
pub const UNREAD_LINES: &str = "warn.file.unreadLines";

/// For a cause that keeps part of each spectrum concerned: what was lost and what stays.
fn spectra_kept(cause: &str) -> Option<(&'static str, &'static str)> {
    match cause {
        INVALID_PEAK => Some(("discarded invalid peak rows", "Valid peaks were retained")),
        UNREAD_LINES => Some((
            "unreadable lines or header values",
            "What could be read was kept",
        )),
        _ => None,
    }
}

pub use outcome::DETECTOR_LOST; // on its own line: the list above is edited by every new cause
pub use outcome::{
    cause_key, losses_if_cut, Losses, ReadOutcome, ReadOutcomes, AGILENT_DAMAGED, ARRAY_WIDTH,
    BRUKER_CUT_BIN, BRUKER_NO_CALIBRATION, BRUKER_RECALIBRATION, CHECKSUM, CYCLES, DAMAGED,
    EVENTS_REFUSED, HEADER_DAMAGED, HEADER_REBUILT, MEMBER_MISSING, NO_TIMES, RAW_DAMAGED,
    RECORD_WIDTH, STREAMS, TRUNCATED, WATERS_DAMAGED,
};
pub use outcome::{
    AGILENT_MASS_CAL, AGILENT_NO_PEAKS, AGILENT_NO_PROFILE, NO_ROOM, SHIMADZU_PROFILE,
};
pub use outcome::{WIFF_DIRECTORY, WIFF_NO_MASSES};
pub use reduced::PROFILE_REDUCED;
pub use shown::{CUT_END, SETTINGS_CUT, START_DAMAGED, TEXT_COPY, TRACES_ONLY, TRAILER_LOST};
pub use sim::filter_with_ions;
pub use skips::{damages_one, Skips, NO_CALIBRATION, SPECTRUM_DAMAGED};

/// A reader of one dataset. Random access: `indice` is read once, `scansione` reads only the bytes of one scan; streaming is `scansione(c, 0..n)`.
/// An error is a key (`err.file.*`), never a panic; what a file lacks is absent from the answer, not an error.
pub trait Reader {
    fn format(&self) -> Format;
    /// At least one.
    fn samples(&self) -> &[Sample];
    /// The scans of sample `c`, in the order of time.
    fn index(&mut self, c: usize) -> Result<&[ScanEntry]>;
    /// The rows of `indice` for a caller that does not read their `tic`: a reader that sums it from the points of spectra it must decode (Bruker MS2) may leave it 0.
    #[rustfmt::skip]    fn index_without_tic(&mut self, c: usize) -> Result<&[ScanEntry]> { self.index(c) }
    #[rustfmt::skip]    fn join_moving_windows(&mut self, _c: usize) -> Result<Option<(usize, usize)>> { Ok(None) } // joins the MS2 spectra of an isolation window that moves at every ion mobility scan (synchro-PASEF), asked before the index: the spectra before and after, `None` when no window moves.
    #[rustfmt::skip]    fn leave_lock_mass(&mut self, _c: usize) -> Result<bool> { Ok(false) } // gives from here on the m/z as they were measured, without the lock mass correction the reader applies. False: sample `c` has no such correction to leave.
    #[rustfmt::skip]    fn leave_profiles(&mut self) -> usize { 0 } // leaves the profile scans out of the index, where the sample has centroid scans too, and counts them as lost (`NO_ROOM`); asked before the index by the site, when the browser has no room for them. How many
    /// Scan `k` of the index of sample `c`.
    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum>;
    #[rustfmt::skip]    fn worker_cache_bytes(&self) -> usize { 0 }
    /// A parallel worker can decline a packet before decoding. The caller reads it serially.
    #[rustfmt::skip]    fn worker_scan(&mut self, _c: usize, _k: usize, _input_limit: usize) -> Option<Spectrum> { None }
    /// Scan `k` for a caller that holds the index already (the module of the readers, `transport.rs`): the points, level, polarity, profile, RT and precursor as `scansione` gives them; `id` and `filter` may be empty (they are the ones of the row of the index).
    fn scan_data(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.scan(c, k)
    }
    /// Scan `k` with the profile points of the file where the reader keeps them next to the vendor's centroids; `None` when it has no profile of its own.
    fn scan_profile(&mut self, _c: usize, _k: usize) -> Result<Option<Spectrum>> {
        Ok(None)
    }
    /// The header fields of scan `k` (collision energy, isolation, trailer): `name`, `value`, `unit`, `cv`.
    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>>;
    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>>;
    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram>;
    /// Optical DAD / PDA 2D map JSON for sample `c`, if present.
    fn dad_map(&mut self, c: usize) -> Result<Option<String>> {
        optical::map(self, c)
    }
    /// UV spectrum JSON of the DAD / PDA of sample `c` between the times `rt0` and `rt1`, if it has the optical matrix.
    fn dad_spectrum(&mut self, c: usize, rt0: f64, rt1: f64) -> Result<Option<String>> {
        optical::spectrum(self, c, rt0, rt1)
    }
    /// Trace of the DAD / PDA of sample `c` at the wavelengths `nm0`..`nm1` (JSON `{rt, y, nm0, nm1, n}`), if it has the optical matrix.
    fn dad_wavelength(&mut self, c: usize, nm0: f64, nm1: f64) -> Result<Option<String>> {
        optical::wavelength(self, c, nm0, nm1)
    }
    /// The XWC band proposed from the DAD / PDA of sample `c` (JSON `{nm, bw, rt, n}`, `wiff::dad_uv::dad_propose_json`), if it has the optical matrix.
    #[rustfmt::skip]    fn dad_propose(&mut self, c: usize, rt0: f64, rt1: f64) -> Result<Option<String>> { optical::propose(self, c, rt0, rt1) }
    /// The optical (DAD / PDA) matrix of sample `c` as the reader holds it, for `convert.mzml` with `dad`; `None` when the sample has none.
    #[cfg(any(not(target_family = "wasm"), feature = "uv-out", feature = "mappa-dad"))]
    fn dad_data(&mut self, _c: usize) -> Result<Option<crate::wiff::dad::DadData>> {
        Ok(None)
    }
    /// The `method/1` document of the sample (`docs/agenti/method.md`).
    fn method(&mut self, c: usize) -> Result<String>;
    /// The header of the mzML of sample `c` (instrument, sources, hashes); `None`: `readers_mzml::write` makes a plain one from the format.
    fn mzml_header(&mut self, _c: usize) -> Result<Option<Header>> {
        Ok(None)
    }
    /// What the scan table needs of `testata_mzml` (instrument, sources, analyzers); a reader whose header is costly gives a lighter one. Default: `testata_mzml`.
    fn table_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.mzml_header(c)
    }
    /// What the mzML says of a spectrum besides its points (SIM mark, scan window).
    fn extra_mzml(&self, _s: &Spectrum) -> SpectrumExtra {
        SpectrumExtra::default()
    }
    /// `extra_mzml` for a reader that has to read the file again to answer (the trailer of a Thermo scan): scan `k` of sample `c`, whose points are `s`. The mzML writer and the rows of an index built from the reader (`mzidx_reader`, `source::scan_text`) ask this one, so both hold what only it gives. `row_extra` is `scan_extra` for a row of the scan table: a reader may leave out there the userParams no row reads, never what would change the row read from the whole header.
    #[rustfmt::skip]    fn scan_extra(&mut self, _c: usize, _k: usize, s: &Spectrum) -> SpectrumExtra { self.extra_mzml(s) }
    #[rustfmt::skip]    fn row_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra { self.scan_extra(c, k, s) }
    /// What the format holds and the mzML of the conversion does not carry, as (field, reason) with the reasons of `conv`: the account `conversion/1` gives.
    #[rustfmt::skip]    fn not_carried(&self) -> &'static [(&'static str, &'static str)] { &[] }
    #[rustfmt::skip]    fn unindexed(&self) -> (usize, usize) { (0, 0) }    #[cfg(not(target_os = "unknown"))] #[rustfmt::skip]    fn share(&mut self, _with: &std::sync::Arc<crate::readers_centroids::Shared>) {} // the readers of the threads of one build (`mzidx_par`) are given the same `Shared` before they read a scan
    #[rustfmt::skip]    fn decoded_elsewhere(&mut self, _c: usize, _k: usize, _s: &Spectrum) -> Result<()> { Ok(()) } // scan `k` of sample `c`, decoded by a reader of another thread (`mzidx_par`): a wrapper that counts or stops does it here and forwards it, a reader that notes something of its scans takes it from `s`
    #[rustfmt::skip]    fn listing(&mut self) -> Listing { Listing::default() } // `unindexed`: data sections the index lacks (an incomplete copy): (recovered, left out); `listing`: what `list_samples` adds, from the index alone; a wrapper forwards it
    #[rustfmt::skip]    fn centroids_note(&self, _c: usize) -> Option<String> { None } // `centroids::Note::json` of the profile scans of sample `c` this reader has reduced so far (`Centroidato`): its index keeps it
    #[rustfmt::skip]    fn missing(&mut self, _c: usize) -> usize { 0 } // scans of sample `c` the index lists beyond the end of the data file (a truncated copy): not in the index
    #[rustfmt::skip]    fn refused(&mut self, _c: usize) -> Option<Error> { None } // why sample `c` will not be read (its method, a damaged block): the listing carries it; a wrapper forwards it
    /// The scans of sample `c` the file declares and the ones read (`ReadOutcomes` pairs them with the data). A reader that drops scans for another reason than a cut file overrides this; a wrapper forwards it. `declared` counts every scan of the file; `read` those with their points; a scan not read may keep a row of the index with no points or have none, whatever the cause: the site gets `declared` too (`external.rs`). Default: the rows of `index_without_tic` plus `missing`.
    fn losses(&mut self, c: usize) -> Result<Losses> {
        outcome::default_losses(self, c)
    }
    /// True when the engine's reader would not read sample `c` as the file is (another instrument model, a scan type it does not know): the readers module is then the one to open it (`docs/agenti/readers-module.md`).
    #[cfg(feature = "sciex")]
    fn variant(&mut self, _c: usize) -> bool {
        false
    }
}

/// A format in the registry.
pub struct ReaderEntry {
    pub id: &'static str,
    /// Version of the contract the reader was written for (`CONTRATTO`).
    pub contratto: u16,
    /// Extensions that suggest the format (for messages and for the `accept=` of the file pickers), lower case with the dot.
    pub estensioni: &'static [&'static str],
    pub riconosci: fn(&mut FileSet) -> Fiducia,
    pub open: fn(FileSet, &Limits) -> Result<Box<dyn Reader>>,
}

/// The formats, one line each. A new format is a module that implements `Lettore`, its `ENTRY` and a line here; nothing else changes.
pub static LETTORI: &[ReaderEntry] = &[
    #[cfg(feature = "agilent-d")]
    crate::agilent::reader::ENTRY,
    #[cfg(feature = "agilent-d")]
    crate::agilent::reader::dx::ENTRY,
    #[cfg(feature = "wiff-reader")]
    crate::wiff::reader::ENTRY,
    #[cfg(feature = "thermo")]
    crate::rawreader::ENTRY,
    #[cfg(feature = "thermo")]
    crate::methreader::ENTRY,
];

/// The entry of `registro` that is surest of `fs` (the first among equals), `None` when none is at least `Forse`.
pub fn riconosci_in<'a>(registry: &'a [ReaderEntry], fs: &mut FileSet) -> Option<&'a ReaderEntry> {
    let mut best: Option<(Fiducia, &ReaderEntry)> = None;
    for v in registry.iter().filter(|v| v.contratto == CONTRATTO) {
        let f = (v.riconosci)(fs);
        if f > Fiducia::No && best.is_none_or(|(b, _)| f > b) {
            best = Some((f, v));
        }
    }
    best.map(|(_, v)| v)
}

/// `riconosci_in` over `LETTORI`.
pub fn riconosci(fs: &mut FileSet) -> Option<&'static ReaderEntry> {
    riconosci_in(LETTORI, fs)
}

/// Opens `fs` with the reader that recognises it, behind the non-finite guard (`readers_finite::Finished`); `err.file.notAccepted` when none does.
pub fn open(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let mut fs = fs;
    let refused = fs.not_accepted();
    let v = riconosci(&mut fs).ok_or(refused)?;
    let l = (v.open)(fs, limits)?;
    Ok(Box::new(crate::readers_finite::Finished::new(l)))
}

/// `open` for a listing (`list_samples`): a SCIEX pair is read from its container and its index alone, the `.wiff.scan` is not read (its scan counts are the
/// index's, and sections the index lacks are not looked for); any other format opens as `open` does.
pub fn open_listing(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let mut fs = fs;
    let refused = fs.not_accepted();
    let v = riconosci(&mut fs).ok_or(refused)?;
    #[cfg(feature = "wiff-reader")]
    let l = if v.id == crate::wiff::reader::ENTRY.id {
        crate::wiff::reader::open_listing(fs, limits)?
    } else {
        (v.open)(fs, limits)?
    };
    #[cfg(not(feature = "wiff-reader"))]
    let l = (v.open)(fs, limits)?;
    Ok(Box::new(crate::readers_finite::Finished::new(l)))
}

/// Every extension of `registro`, in order and without repeats: the `accept=` of the pickers comes from here.
pub fn extensions_in(registry: &[ReaderEntry]) -> Vec<&'static str> {
    let mut out: Vec<&'static str> = Vec::new();
    for e in registry.iter().flat_map(|v| v.estensioni.iter().copied()) {
        if !out.contains(&e) {
            out.push(e);
        }
    }
    out
}

pub fn estensioni() -> Vec<&'static str> {
    extensions_in(LETTORI)
}

/// The MS1 retention times and TICs of an index, in scan order (every scan when none is MS1): the trace the page draws while the `.mzidx` of a sample is
/// built, the same rule as for an mzML (`earlyTicInputs` of idx-aiuti.js over the scan table of `upload`).
pub fn tic_ms1(entries: &[ScanEntry]) -> (Vec<f64>, Vec<f64>) {
    tic_ms1_rows(entries.iter().map(|v| (v.rt, v.tic, v.livello)))
}

/// [`tic_ms1`] over `(rt, tic, level)` rows, for a reader that knows them without an index (`rawreader::early_tic`).
pub fn tic_ms1_rows<I: Iterator<Item = (f64, f64, u8)> + Clone>(rows: I) -> (Vec<f64>, Vec<f64>) {
    let ms1 = rows.clone().any(|(_, _, l)| l == 1);
    rows.filter(|&(_, _, l)| !ms1 || l == 1)
        .map(|(rt, tic, _)| (rt, tic))
        .unzip()
}

pub mod label;
mod listing;
mod optical;
mod outcome;
pub mod plausible;
pub mod ranges;
mod reduced;
pub mod report;
pub mod selection;
mod shown;
pub(crate) mod sim;
mod skips;
pub mod text_end;

#[cfg(test)]
mod tests;
