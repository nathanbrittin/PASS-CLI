//! mzML writer over any `Write`, spectrum by spectrum, for readers of vendor files that have no mzML writer of their own (`wiff::to_mzml`).
//! What it writes is what `mzml::read` and `mzlab/reader/mzml.py` read: spectra (level, polarity, profile or centroid, RT in minutes, precursor,
//! m/z as 64-bit floats, intensities as 64-bit when the spectrum has `wide`, otherwise 32-bit, both zlib), and TIC, BPC and SRM chromatograms
//! (the SRM masses are in the `id`, as msconvert writes them, and as isolation windows). No index unless `MzmlWriter::indicizzato`. Numpress only when asked (`Opzioni::numpress`: lossy).

use std::io::Write;

use crate::error::{Error, Result};
use crate::mzml::{ChromKind, Chromatogram, Spectrum};
use crate::mzmlsrm::ChromTerms;

/// The version of the PSI-MS CV every file declares, indexed or not.
const CV_VERSION: &str = "4.2.6";

/// The zlib level of the arrays (zlib-rs). Level 1 of zlib-rs is its quick mode and writes a 35 % larger file than level 2 on the noisy profile matrix of `mzml_dad_tests`; level 2 costs the same time and 7 % more bytes than miniz at level 1.
pub const ZLIB_LEVEL: u32 = 2;

/// How the arrays are written.
#[derive(Debug, Clone, Copy)]
pub struct Options {
    /// zlib level 0-9 (`ZLIB_LEVEL`).
    pub livello: u32,
    /// m/z of the spectra with MS-Numpress linear prediction (MS:1002312) and intensities with short logged float (MS:1002314), each followed by zlib (MS:1002746,
    /// MS:1002748) when that is smaller. Lossy: the relative error of the intensities is about 1e-4 and the m/z are rounded to 1e-7 of their range's fixed point.
    pub numpress: bool,
    /// Threads that encode the arrays when the spectra come through `MzmlWriter::spettri` (`default_threads`); 0 and 1 encode on the calling thread. The bytes written do not depend on it.
    pub thread: usize,
    /// Also write the optical (DAD / PDA) matrix of the sample, one `MS:1000804` spectrum per instant, after the scans (`MzmlWriter::uv_spectrum`). Off: the file is the same as without it.
    pub dad: bool,
    /// The PDA/UV detector delay moved onto the MS clock (`dad_delay.rs`); off: the file is the same as without it.
    pub dad_delay: crate::dad_delay::DadDelay,
    /// The privacy rule of a converted file: the run keeps no folder, computer or user name (`method_origin::scrub`, `is_identity_param`). Off here: the readers
    /// that open a file for the app's own use keep them; `compression_options` (the download, `file convert`) turns it on, `--keep-origin` turns it off.
    pub scrub_origin: bool,
}

impl Default for Options {
    fn default() -> Self {
        Options { livello: ZLIB_LEVEL, numpress: false, thread: default_threads(), dad: false, dad_delay: crate::dad_delay::DadDelay::Off, scrub_origin: false }
    }
}

impl<W: Write> MzmlWriter<W> {
    /// Writes the header and opens `<run>`.
    pub fn new(out: W, h: &Header) -> Result<Self> {
        Self::with_options(out, h, Options::default())
    }

    /// As `new`, with the zlib level and the numpress choice of `opz`.
    pub fn with_options(out: W, h: &Header, opz: Options) -> Result<Self> {
        Self::start(out, h, opz, false)
    }

    fn start(out: W, h: &Header, opz: Options, indexed: bool) -> Result<Self> {
        let indexed = indexed && cfg!(any(not(target_family = "wasm"), feature = "indice"));
        let s = head_text(h, indexed, opz.scrub_origin);
        let mut w = MzmlWriter { out, spectra: 0, chroms: 0, opz, enc: Encoding::new(opz), text: String::new(), chrom_ids: Vec::new(), spectrum_ids: Default::default(), idx: indexed.then(index::Index::new) };
        w.put(s.as_bytes())?;
        Ok(w)
    }


    /// The number of threads the writer encodes with (`Opzioni::thread`).
    pub fn thread(&self) -> usize {
        self.opz.thread
    }

    pub fn open_spectra(&mut self, count: usize) -> Result<()> {
        self.put(format!("<spectrumList count=\"{count}\" defaultDataProcessingRef=\"conversion\">\n").as_bytes())
    }

    pub fn close_spectra(&mut self) -> Result<()> {
        self.put(b"</spectrumList>\n")
    }

    pub fn open_chromatograms(&mut self, count: usize) -> Result<()> {
        self.put(format!("<chromatogramList count=\"{count}\" defaultDataProcessingRef=\"conversion\">\n").as_bytes())
    }

    pub fn close_chromatograms(&mut self) -> Result<()> {
        self.put(b"</chromatogramList>\n")
    }

    pub fn spectrum(&mut self, sp: &Spectrum) -> Result<()> {
        self.spectrum_with(sp, &SpectrumExtra::default())
    }

    /// As `spectrum`, with the SIM mark, the observed range, the scan window and userParams of `extra`.
    pub fn spectrum_with(&mut self, sp: &Spectrum, extra: &SpectrumExtra) -> Result<()> {
        let mut s = std::mem::take(&mut self.text);
        s.clear();
        let mut id = sp.id.clone();
        content::unique_spectrum_id(&mut self.spectrum_ids, &mut id);
        let renamed = (id != sp.id).then(|| Spectrum { id: id.clone(), ..sp.clone() });
        let res = self.enc.spettro(self.spectra, renamed.as_ref().unwrap_or(sp), extra, &mut s);
        self.spectra += 1;
        self.mark(true, &id);
        let w = self.put(s.as_bytes());
        self.text = s;
        res.and(w)
    }

    /// The whole list of chromatograms with their terms; nothing for none.
    pub(crate) fn chromatogram_list(&mut self, list: &[(Chromatogram, ChromTerms)]) -> Result<()> {
        if list.is_empty() {
            return Ok(());
        }
        self.open_chromatograms(list.len())?;
        for (c, terms) in list {
            self.chromatogram_with(c, terms)?;
        }
        self.close_chromatograms()
    }

    /// Every trace of a reader: the mass-spectrometer kinds with their term, the other ones (pressure, detector, device) as `chromatogram type` (a temperature or a flow rate as such) with the unit in a userParam.
    pub fn chromatogram(&mut self, c: &Chromatogram) -> Result<()> {
        self.chromatogram_with(c, &ChromTerms::default())
    }

    /// As `chromatogram`, with the polarity, the collision energy, the dwell and the window offsets of `terms`; what they leave out comes from the id.
    pub fn chromatogram_with(&mut self, c: &Chromatogram, terms: &ChromTerms) -> Result<()> {
        let id = content::unique_id(&mut self.chrom_ids, &c.id);
        let mut s = format!("<chromatogram index=\"{}\" id=\"{}\" defaultArrayLength=\"{}\">{}", self.chroms, esc(&id), c.time.len(), content::kind_term(c.kind, &c.id, &c.unit));
        if content::unit_said(c.kind, &c.unit) {
            s += &format!("<userParam name=\"unit\" value=\"{}\"/>", esc(&c.unit));
        }
        s += chromatogram_polarity(&c.id, terms);
        match (c.q1, c.q3) {
            (Some(q1), Some(q3)) => s += &srm_windows(c, q1, q3, terms),
            (Some(q1), None) if c.kind == ChromKind::Sic => s += &sim_window(c, q1, terms),
            _ => {}
        }
        s += "<binaryDataArrayList count=\"2\">\n";
        self.enc.array(&mut s, "time", "time", Data::F64(&c.time))?;
        let (kind, unit) = content::values(c.kind, &c.unit);
        self.enc.array(&mut s, kind, unit, Data::F64(&c.intensity))?;
        s += "</binaryDataArrayList></chromatogram>\n";
        self.chroms += 1;
        self.mark(false, &id);
        self.put(s.as_bytes())
    }

    pub fn finish(mut self) -> Result<W> {
        self.put(b"</run>\n</mzML>\n")?;
        self.close_index()?;
        Ok(self.out)
    }
}

/// What the header says about the run.
#[derive(Debug, Clone, Default)]
pub struct Header {
    /// `run id` (the name of the source file without extension).
    pub run: String,
    /// Names of the files the data come from.
    pub sources: Vec<String>,
    /// (accession, name) of the instrument model, e.g. ("MS:1000651", "3200 QTRAP").
    pub instrument: Option<(String, String)>,
    /// Components in order: ("source" | "analyzer" | "detector", accession, name).
    pub components: Vec<(String, String, String)>,
    /// One component list per instrument configuration (`IC1`, `IC2`, ...) when the scans of the run are read by different analyzers: a spectrum
    /// names its own in `SpectrumExtra::ic`. Fewer than two: one configuration written from `components`.
    pub configs: Vec<Vec<(String, String, String)>>,
    /// Name and version of the program that wrote the file.
    pub software: (String, String),
    /// `startTimeStamp` of the run, ISO 8601 as the instrument wrote it (with its offset).
    pub acquired: Option<String>,
    /// `MS:1000529` instrument serial number.
    pub serial: Option<String>,
    /// SHA-1 (hex) of each file of `sources`, in the same order (shorter or empty: none).
    pub source_sha1: Vec<String>,
    /// (accession, name) cvParams given to every source file: the format and the nativeID format of the maker.
    pub source_cv: Vec<(String, String)>,
    /// `sampleList`: (id, name).
    pub sample: Option<(String, String)>,
    /// userParams of `<run>`: (name, value).
    pub run_params: Vec<(String, String)>,
    /// More terms of `fileContent`: (accession, name).
    pub content: Vec<(String, String)>,
    /// The run has no MS1 spectrum: `fileContent` leaves out `MS:1000579` (a reader that does not know leaves it false).
    pub no_ms1: bool,
    /// More software (the acquisition program of the maker): (accession, name, version).
    pub extra_software: Vec<(String, String, String)>,
    /// The spectra were reduced to one point per peak by mzLab (adds the `MS:1000035` processing step).
    pub centroided: bool,
    /// Steps of a workflow that changed the spectra after the conversion, one `processingMethod` each (written in order).
    pub steps: Vec<ProcStep>,
    /// `contact` and `scanSettingsList` of the original, carried as they are.
    pub opaque: opaque::Opaque,
}

/// One workflow step as an mzML `processingMethod`: a PSI-MS term, the program that ran it and its parameters.
#[derive(Debug, Clone, Default)]
pub struct ProcStep {
    /// PSI-MS accession and name of the processing term, e.g. ("MS:1000035", "peak picking").
    pub accession: String,
    pub name: String,
    /// Program (the step id, e.g. `features.detect@1`) and its version.
    pub software: String,
    pub version: String,
    /// userParams: (name, value).
    pub params: Vec<(String, String)>,
}

/// The `software` elements of the steps, `step1`, `step2`, ... (the first id the methods refer to).
#[cfg(not(target_family = "wasm"))]
fn step_software(steps: &[ProcStep]) -> String {
    let one = |(i, p): (usize, &ProcStep)| format!("<software id=\"step{}\" version=\"{}\">{}</software>", i + 1, esc(&p.version), cv("MS:1000799", "custom unreleased software tool", esc(&p.software)));
    steps.iter().enumerate().map(one).collect()
}

/// The `processingMethod` elements of the steps; each closes the previous one, the caller closes the last.
#[cfg(not(target_family = "wasm"))]
fn step_methods(h: &Header) -> String {
    let first = 1 + h.centroided as usize;
    let mut s = String::new();
    for (i, p) in h.steps.iter().enumerate() {
        s += &format!("</processingMethod><processingMethod order=\"{}\" softwareRef=\"step{}\">{}", first + i, i + 1, cv(&p.accession, &p.name, ""));
        s += &p.params.iter().map(|(k, v)| format!("<userParam name=\"{}\" value=\"{}\"/>", esc(k), esc(v))).collect::<String>();
    }
    s
}

// The browser build writes no workflow steps (the indexed mzML is native only).
#[cfg(target_family = "wasm")]
fn step_software(_: &[ProcStep]) -> String {
    String::new()
}
#[cfg(target_family = "wasm")]
fn step_methods(_: &Header) -> String {
    String::new()
}

/// What a spectrum has besides `Spectrum`: kept apart so that the readers that do not need it do not change.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SpectrumExtra {
    /// `MS:1000582` selected-ion-monitoring spectrum.
    pub sim: bool,
    /// `MS:1000528` / `MS:1000527` lowest and highest observed m/z.
    pub observed: bool,
    /// Scan window (lower, upper) m/z.
    pub window: Option<(f64, f64)>,
    /// `MS:1000045` collision energy (eV) and half-width of the isolation window (m/z) of a spectrum with a plain `Spectrum::precursor`: written in its `<precursor>`.
    pub ce: Option<f64>,
    pub iso_half: Option<f64>,
    /// `MS:1000041` charge state of the ion of that `<precursor>`.
    pub charge: Option<i32>,
    /// No `<isolationWindow>` in that `<precursor>`, only the selected ion: a neutral-loss scan, whose selected ion is its loss, as ProteoWizard writes it.
    pub no_window: bool,
    /// The ion of that `<precursor>` was fragmented in a beam-type cell: `MS:1000422` instead of the `MS:1000133` written when the reader does not say.
    pub beam: bool,
    /// Target m/z of the product isolation window (the Q3 of an SRM transition kept by a spectrum, or the one a precursor-ion scan holds) and its
    /// half-width: written as a `<productList>` after the precursors.
    pub product: Option<f64>,
    pub product_half: Option<f64>,
    /// userParams of the spectrum: (name, value).
    pub params: Vec<(String, String)>,
    /// The precursors, in order (the chain of an MSn scan is one per level, outermost first). Empty: `Spectrum::precursor` is written as target and selected ion.
    #[cfg(feature = "precursori")]
    pub precursors: Vec<Precursore>,
    /// `MS:1000285` total ion current as the maker reports it (a `.wiff` takes the header of the block, in every build); `None`: summed from the points.
    pub tic: Option<f64>,
    /// `MS:1000504` / `MS:1000505` base peak (m/z, intensity) as the maker reports it; `None`: found in the points.
    pub base_peak: Option<(f64, f64)>,
    /// `MS:1000875` declustering potential (V) of the scan, written in `<scan>` in every build (unlike `scan_params`): the site, the app and the CLI
    /// convert a `.wiff` to the same mzML.
    pub declustering: Option<f64>,
    /// `MS:1000927` ion injection time (ms) of a scan of an ion trap, written in `<scan>` in every build like `declustering`.
    pub fill_ms: Option<f64>,
    /// `MS:1000616` preset scan configuration: the number of the experiment of a `.wiff` scan, written in `<scan>` in every build like `declustering`.
    pub preset: Option<u32>,
    /// Number (1 = `IC1`) of the instrument configuration that read the scan: written as `instrumentConfigurationRef` of `<scan>`. 0: not named (the run default).
    pub ic: u8,
    /// How the scans of a spectrum were combined, as the number of the term (`MS:1000571` sum of spectra: 571; 573 median; 575 mean). `None`: no combination.
    pub combination: Option<u16>,
    /// Start time (minutes) of the last scan of a combined spectrum: the end of its time range, written as a second `<scan>`. `Spectrum::rt` is the start.
    pub rt_end: Option<f64>,
    /// The file states no retention time in any scan: no scan start time is written (the `rt` of the spectrum is a 0 that stands for "not stated").
    pub untimed: bool,
    /// cvParams of `<scan>` (ion injection time, FAIMS voltage, ...) and of `<spectrum>` (any other term with an accession).
    #[cfg(feature = "precursori")]
    pub scan_params: Vec<CvPar>,
    #[cfg(feature = "precursori")]
    pub cv_params: Vec<CvPar>,
    /// Extra per-peak arrays (charge, signal-to-noise, named ones) written after intensity, each with one value per peak: what the reader keeps as `mzml::Item::Extra`.
    pub arrays: Vec<crate::mzml::Extra>,
    /// The points of the spectrum before they were added over the ion mobility: written, with their mobility array, in place of its own (`Frame::belongs`).
    #[cfg(feature = "mobility")]
    pub frame: Option<Frame>,
}

/// The start tag of an indexed file (PSI `mzML1.1.2_idx.xsd`), on its own line.
const INDEXED_OPEN: &str = "<indexedmzML xmlns=\"http://psi.hupo.org/ms/mzml\" xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\" xsi:schemaLocation=\"http://psi.hupo.org/ms/mzml http://psi.hupo.org/ms/mzml/mzML1.1.2_idx.xsd\">\n";

/// The header of the mzML up to the `userParam`s of `<run>`; not generic over the writer, so one copy whatever `W`.
fn head_text(h: &Header, indexed: bool, scrub: bool) -> String {
    let mut s = String::from("<?xml version=\"1.0\" encoding=\"utf-8\"?>\n");
    if indexed { s += INDEXED_OPEN; }
    s += "<mzML xmlns=\"http://psi.hupo.org/ms/mzml\" version=\"1.1.0\" id=\"mzlab\">\n";
    s += &format!("<cvList count=\"2\"><cv id=\"MS\" fullName=\"Proteomics Standards Initiative Mass Spectrometry Ontology\" version=\"{CV_VERSION}\" URI=\"https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo\"/><cv id=\"UO\" fullName=\"Unit Ontology\" version=\"09:04:2014\" URI=\"https://raw.githubusercontent.com/bio-ontology-research-group/unit-ontology/master/unit.obo\"/></cvList>\n");
    let ms1 = if h.no_ms1 { String::new() } else { cv("MS:1000579", "MS1 spectrum", "") };
    let content = ms1 + &h.content.iter().map(|(a, n)| cv(a, n, "")).collect::<String>();
    s += &format!("<fileDescription><fileContent>{content}</fileContent>{}{}</fileDescription>\n", source_list(h), h.opaque.contact_text());
    if let Some((id, name)) = &h.sample {
        s += &format!("<sampleList count=\"1\"><sample id=\"{}\" name=\"{}\"/></sampleList>\n", xml_id(id), esc(name));
    }
    s += &format!("<softwareList count=\"{}\"><software id=\"mzlab\" version=\"{}\">{}</software>{}</softwareList>\n", 1 + h.centroided as usize + h.extra_software.len() + h.steps.len(), esc(&h.software.1), cv("MS:1000799", "custom unreleased software tool", esc(&h.software.0)),
        h.extra_software.iter().enumerate().map(|(i, (a, n, v))| format!("<software id=\"acq{}\" version=\"{}\">{}</software>", i + 1, esc(v), header_term(a, n))).collect::<String>() + &if h.centroided { format!("<software id=\"mzlab-centroids\" version=\"{}\">{}</software>", esc(&h.software.1), cv("MS:1000799", "custom unreleased software tool", "mzLab centroids")) } else { String::new() } + &step_software(&h.steps));
    let many = h.configs.len() >= 2;
    s += &format!("{}<instrumentConfigurationList count=\"{}\">", h.opaque.settings_text(), if many { h.configs.len() } else { 1 });
    for (i, comps) in if many { h.configs.iter().collect() } else { vec![&h.components] }.into_iter().enumerate() {
        s += &format!("<instrumentConfiguration id=\"IC{}\">", i + 1);
        s += &instrument_terms(h);
        s += &component_list(comps);
        s += "<softwareRef ref=\"mzlab\"/></instrumentConfiguration>";
    }
    s += "</instrumentConfigurationList>\n";
    s += "<dataProcessingList count=\"1\"><dataProcessing id=\"conversion\"><processingMethod order=\"0\" softwareRef=\"mzlab\">";
    s += &cv("MS:1000544", "Conversion to mzML", "");
    if h.centroided {
        s += &format!("</processingMethod><processingMethod order=\"1\" softwareRef=\"mzlab-centroids\">{}", cv("MS:1000035", "peak picking", ""));
    }
    s += &step_methods(h);
    s += &format!("</processingMethod></dataProcessing></dataProcessingList>\n<run id=\"{}\" defaultInstrumentConfigurationRef=\"IC1\"{}>\n", xml_id(&h.run), h.acquired.as_ref().map(|t| format!(" startTimeStamp=\"{}\"", esc(t))).unwrap_or_default());
    let run_at = s.rfind("<run ").unwrap_or(s.len());
    for (k, v) in h.run_params.iter().filter(|(k, _)| !(scrub && crate::method_origin::is_identity_param(k))) {
        let open = format!("<userParam name=\"{}\" value=\"", esc(k));
        // the readers of the document read DOC_MAX bytes after `<run`: a longer one is cut to that room, never lost whole (`method_fit`)
        let v = if k == crate::method::USERPARAM {
            let scrubbed;
            let v = if scrub { scrubbed = crate::method_origin::scrub(v); &scrubbed } else { v };
            let room = crate::method_fit::DOC_MAX.saturating_sub(s.len() - run_at + open.len() + 4);
            crate::method_fit::fit(v, room, &|d| esc(d).len())
        } else {
            v.clone()
        };
        s += &format!("{open}{}\"/>\n", esc(&v));
    }
    s
}

pub struct MzmlWriter<W: Write> {
    out: W,
    spectra: usize,
    chroms: usize,
    opz: Options,
    enc: Encoding,
    /// The text of the spectrum, kept from one spectrum to the next.
    text: String,
    /// Chromatogram ids already written, sorted.
    chrom_ids: Vec<String>,
    spectrum_ids: std::collections::HashSet<u64>,
    /// Positions and checksum, only for `MzmlWriter::indicizzato`.
    #[cfg_attr(target_family = "wasm", allow(dead_code))]
    idx: Option<index::Index>,
}

pub(crate) fn io(_: std::io::Error) -> Error {
    Error::new("err.file.mzmlWrite")
}

/// The dwell time (userParam in seconds, read back by `mzmlhead`), then the precursor with its activation and the product of an SRM transition. The collision energy and the dwell
/// are the ones the id spells (`ce=`, `dwell=` in ms), written by every build: a readers module without `sciex` gives the same mzML as `mzlab-cli file convert`.
fn srm_windows(c: &Chromatogram, q1: f64, q3: f64, terms: &ChromTerms) -> String {
    let dwell = crate::mzmlsrm::dwell_param(&c.id, terms);
    let ce = terms.ce.or_else(|| crate::mzmlhead::srm_id(&c.id).2).map_or(String::new(), |e| format!("<cvParam cvRef=\"MS\" accession=\"MS:1000045\" name=\"collision energy\" value=\"{e}\" unitCvRef=\"UO\" unitAccession=\"UO:0000266\" unitName=\"electronvolt\"/>"));
    format!("{dwell}<precursor><isolationWindow>{}</isolationWindow><activation><cvParam cvRef=\"MS\" accession=\"MS:1000133\" name=\"collision-induced dissociation\" value=\"\"/>{ce}</activation></precursor><product><isolationWindow>{}</isolationWindow></product>", isolation(q1, terms.q1), isolation(q3, terms.q3))
}

/// The target of an isolation window and the offsets the file gives.
fn isolation(target: f64, offsets: [Option<f64>; 2]) -> String {
    let mut s = mz_cv("MS:1000827", "isolation window target m/z", target);
    for (v, (acc, name)) in offsets.into_iter().zip([("MS:1000828", "isolation window lower offset"), ("MS:1000829", "isolation window upper offset")]) {
        s += &v.map_or(String::new(), |v| mz_cv(acc, name, v));
    }
    s
}

/// The scan polarity of a chromatogram: that of its terms, or the one its id spells (`polarity=` or the sign of msconvert), else nothing.
fn chromatogram_polarity(id: &str, terms: &ChromTerms) -> &'static str {
    match Some(terms.polarity).filter(|p| *p != 0).or_else(|| crate::mzmlhead::chromid::id_polarity(id)) {
        Some(1) => "<cvParam cvRef=\"MS\" accession=\"MS:1000130\" name=\"positive scan\" value=\"\"/>",
        Some(-1) => "<cvParam cvRef=\"MS\" accession=\"MS:1000129\" name=\"negative scan\" value=\"\"/>",
        _ => "",
    }
}

/// The dwell time (as for SRM) and the precursor of a SIM chromatogram: its Q1 as the isolation window target, with no activation (nothing is fragmented).
fn sim_window(c: &Chromatogram, q1: f64, terms: &ChromTerms) -> String {
    let dwell = crate::mzmlsrm::dwell_param(&c.id, terms);
    format!("{dwell}<precursor><isolationWindow>{}</isolationWindow><activation/></precursor>", isolation(q1, terms.q1))
}

/// The `sourceFileList` of the header; the schema wants at least one child, so no source means no list.
fn source_list(h: &Header) -> String {
    if h.sources.is_empty() {
        return String::new();
    }
    let mut s = format!("<sourceFileList count=\"{}\">", h.sources.len());
    let named = source_terms::by_name(&h.sources);
    for (i, f) in h.sources.iter().enumerate() {
        let mut inner: String = match h.source_cv.is_empty() {
            true => named[i].iter().filter(|(a, _)| !a.is_empty()).map(|(a, n)| cv(a, n, "")).collect(),
            false => h.source_cv.iter().map(|(a, n)| cv(a, n, "")).collect(),
        };
        if let Some(x) = h.source_sha1.get(i) {
            inner += &cv("MS:1000569", "SHA-1", esc(x));
        }
        s += &format!("<sourceFile id=\"SRC{}\" name=\"{}\" location=\"file:///\">{inner}</sourceFile>", i + 1, esc(f));
    }
    s + "</sourceFileList>"
}

mod content;
pub(crate) use content::file_content;
mod cvparam;
use cvparam::{cv, cv_into, mz_cv, mz_cv_into, unit_cv_into, window_into};
#[cfg(feature = "precursori")]
use cvparam::unit_cv_str_into;
mod encoding;
pub mod opaque;
mod source_terms;
/// The terms of the sources whose name says what they are, for the readers of a header (`scantable`).
pub(crate) fn terms_by_name(names: &[String]) -> impl Iterator<Item = &'static str> {
    source_terms::by_name(names).into_iter().flatten().map(|(a, _)| *a)
}
mod compression;
pub use compression::compression_options;
mod matrix;
#[cfg(any(not(target_family = "wasm"), feature = "uv-out"))]
mod uv;
mod thread;
pub use thread::default_threads;
use encoding::{Encoding, Data};
#[cfg(not(target_family = "wasm"))]
mod pool;
mod head;
pub(crate) use head::{spectrum_head, spectrum_head_into, LEVEL_UNKNOWN};
mod head_terms;
pub(crate) use head_terms::spectrum_terms;
#[cfg(feature = "precursori")]
mod spectrum;
#[cfg(feature = "precursori")]
pub use spectrum::{activation_from_name, CvPar, Precursore};
#[cfg(feature = "precursori")]
use spectrum::{params_into, precursor_list_into};

/// The name of a combination term by its number (`MS:1000<n>`): the ones of the CV that say how scans were put together.
pub fn combination_name(n: u16) -> Option<&'static str> {
    match n {
        571 => Some("sum of spectra"),
        573 => Some("median of spectra"),
        575 => Some("mean of spectra"),
        _ => None,
    }
}

/// Appends the cvParams of `<scan>` the reader gives besides the start time and the filter.
fn scan_into(s: &mut String, extra: &SpectrumExtra) {
    #[cfg(feature = "precursori")]
    params_into(s, &extra.scan_params);
    if let Some(v) = extra.preset {
        use std::fmt::Write;
        let _ = write!(s, "<cvParam cvRef=\"MS\" accession=\"MS:1000616\" name=\"preset scan configuration\" value=\"{v}\"/>");
    }
    if let Some(v) = extra.declustering {
        use std::fmt::Write;
        let _ = write!(s, "<cvParam cvRef=\"MS\" accession=\"MS:1000875\" name=\"declustering potential\" value=\"{v}\" unitCvRef=\"UO\" unitAccession=\"UO:0000218\" unitName=\"volt\"/>");
    }
    if let Some(v) = extra.fill_ms {
        use std::fmt::Write;
        let _ = write!(s, "<cvParam cvRef=\"MS\" accession=\"MS:1000927\" name=\"ion injection time\" value=\"{v}\" unitCvRef=\"UO\" unitAccession=\"UO:0000028\" unitName=\"millisecond\"/>");
    }
    #[cfg(not(feature = "precursori"))]
    let _ = (s, extra);
}
#[cfg(any(not(target_family = "wasm"), feature = "indice"))]
mod index;
#[cfg(all(target_family = "wasm", not(feature = "indice")))]
#[path = "mzmlwrite/index_wasm.rs"]
mod index;
#[cfg(not(target_family = "wasm"))]
pub mod reindex;
#[cfg(feature = "mobility")]
mod frame;
#[cfg(feature = "mobility")]
pub(crate) use frame::unit_of;
#[cfg(feature = "mobility")]
pub use frame::{Column, Frame, ARRAYS as MOBILITY_ARRAYS, DRIFT as DRIFT_ARRAY};
mod text;
pub use text::{generic_name, generic_term, generic_user_name};
// `xml_char` is used by the validator and `method_raw`; a module with neither (`wiffwrite`) leaves it unused
#[allow(unused_imports)]
pub(crate) use text::{esc, esc_into, xml_char};
use text::xml_id;
use text::{component_list, header_term, instrument_terms};
#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_index;
#[cfg(all(test, feature = "precursori"))]
mod tests_precursors;
#[cfg(test)]
mod tests_xsd;
#[cfg(test)]
mod tests_xsd_instrument;
#[cfg(test)]
mod tests_xmlchar;
#[cfg(test)]
mod tests_head_terms;
#[cfg(all(test, not(target_family = "wasm")))]
mod tests_pool;
#[cfg(test)]
mod tests_units;
