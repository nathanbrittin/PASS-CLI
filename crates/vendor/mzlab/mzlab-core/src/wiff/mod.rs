//! Reader of SCIEX Analyst `.wiff` + `.wiff.scan` pairs (3200 QTRAP), in pure Rust on top of `ole`: the container gives the index of each
//! sample (`idx`) and the method, the `.scan` gives the points (`scan`). What is and is not known of the format: `docs/agenti/wiff.md`.
//! The container layout was first studied in OpenSXRaw (Sigilweaver, Apache-2.0); the blocks of the 3200 differ from it and
//! were decoded against ProteoWizard mzML of the same files. The code here is written anew.
//! The scans are PROFILE data as the file holds them (no peak picking): `Spectrum::profile` is true.

mod bpc;
mod chromatograms;
mod container;
pub use container::{container, container_at, container_partial, container_within};
mod growing;
pub use growing::{check_stable, completeness, unlisted_sections, Completeness, RECENT_S};
pub mod dad;
#[cfg(feature = "dad-analisi")]
pub mod dad_align;
#[cfg(feature = "mappa-dad")]
pub mod dad_map;
#[cfg(feature = "dad-analisi")]
pub mod dad_ops;
#[cfg(feature = "mappa-dad")]
pub mod dad_peaks;
#[cfg(feature = "dad-analisi")]
pub mod dad_purity;
#[cfg(feature = "mappa-dad")]
pub mod dad_uv;
mod devices;
pub mod idx;
#[cfg(feature = "wiffwrite")]
pub mod inventory;
#[cfg(feature = "wiffwrite")]
mod inventory_verify;
pub mod embedded;
mod experiments;
pub mod listing;
mod open_modes;
mod periods;
#[cfg(feature = "sciex")]
mod probe;
mod losses;
mod mass_check;
mod method_name;
pub mod modes;
#[cfg(test)]
mod modes_labels_tests;
pub mod names;
mod points;
pub mod reader;
mod reader_extra;
mod reader_method;
mod run;
#[cfg(not(feature = "estesi"))]
pub mod scan;
pub mod tof;
mod tof_tokens;
mod unindexed;
mod window;

use crate::error::{Error, Result};
use crate::methodinfo::{self, Method};
use experiments::{activation, dependent_scans};
use crate::ole::Ole;

pub(super) const SAMPLES: &str = "SampleSubtree/";
use modes::Output;
/// The method that holds the experiments of `sample`: its own `MethodN`, or, when the file stores fewer methods than it has samples (a batch run with one
/// method), the nearest one before it if it acquires what the sample's own blocks hold (scans or MRM); otherwise none is borrowed.
pub(crate) fn method_no(ole: &Ole, sample: u32) -> u32 {
    if let Some(k) = method_name::by_name(ole, sample) {
        return k;
    }
    // one pass over the paths, not one search per method number below `sample`: a table of 2 000 samples was 2 000 x 10 000 path searches
    let nearest = ole
        .paths_list()
        .filter_map(|p| {
            let d = p
                .strip_prefix("MethodSubtree/Method")?
                .strip_suffix("/DeviceMethod0/Period0/Experiment0/ExperimentHeader")?;
            d.parse::<u32>().ok().filter(|k| k.to_string() == d)
        })
        .filter(|&k| (1..=sample.min(10_000)).contains(&k))
        .max();
    match nearest {
        Some(k) if k == sample || borrow_agrees(ole, sample, k) => k,
        _ => sample,
    }
}

/// Whether the method `k` fits the blocks of `sample`: an MRM sample never takes a scan method, nor a scan sample an MRM one. The Idx rows say which
/// blocks are scans (a point count above 0); a sample without rows takes the method as it is.
fn borrow_agrees(ole: &Ole, sample: u32, k: u32) -> bool {
    let rows = ole
        .read(&format!("{SAMPLES}Sample{sample}/Idx"))
        .map(|b| idx::parse(&b))
        .unwrap_or_default();
    if rows.is_empty() {
        return true;
    }
    let own_scans = rows.iter().any(|r| r.points > 0.0);
    let method_scans = experiments::experiments(ole, k).iter().any(|e| {
        e.code
            .and_then(modes::mode)
            .is_some_and(|m| m.output == Output::Spettro)
    });
    own_scans == method_scans
}

impl Wiff {
    /// The method says experiment `e` acquires scans: a block of it that is not a readable scan is not an MRM block.
    pub(crate) fn scan_experiment(&self, e: usize) -> bool {
        let code = self.experiments.get(e).and_then(|x| x.code);
        (modes::nativo(code) || matches!(code, Some(modes::CODE_ER | modes::CODE_EMC)))
            && code
                .and_then(modes::mode)
                .is_some_and(|m| m.output == Output::Spettro)
    }

    /// The engine (no `estesi`) reads the native scan types only: a sample with an experiment of another code is refused when its data are read, never
    /// taken for level-1 scans (the `sciex` module reads it; `Wiff::variante` routes the pair there). The other samples of the pair stay readable.
    pub(crate) fn readable(&self) -> Result<()> {
        if let Some(e) = &self.failure {
            return Err(e.clone());
        }
        #[cfg(not(feature = "estesi"))]
        if let Some((k, e)) = self
            .experiments
            .iter()
            .enumerate()
            .find(|(_, e)| e.code.is_some() && !modes::nativo(e.code))
        {
            return Err(scan_type_error(e.code.unwrap_or(0), k + 1));
        }
        Ok(())
    }
}

/// One acquisition experiment (the scans of a cycle alternate between those of the period).
#[derive(Debug, Clone, Default)]
pub struct Experiment {
    pub code: Option<u32>,
    /// 1 for a full scan (and unknown types), 2 for a product-ion scan.
    pub level: u8,
    pub precursor: Option<f64>,
    /// The first precursor of an MS3 experiment (`precursor` is the second one, isolated from the fragments of the first).
    pub parent: Option<f64>,
    /// The loss (Da) of a neutral-loss scan: its `constant neutral loss` parameter (`precursor` holds the same mass, the selected ion ProteoWizard writes).
    pub fixed: Option<f64>,
    /// Collision energy (eV) of a product-ion experiment, when the method gives one value for it.
    pub ce: Option<f64>,
    /// Collision energy spread (eV) and declustering potential (V) of the experiment, when the method gives one value for it.
    pub ces: Option<f64>,
    pub dp: Option<f64>,
    /// Code of the Q1 resolution in the header (`experiments::half_width`).
    pub q1: Option<u16>,
    /// Half-width (m/z) of the isolation window of a product-ion experiment.
    pub iso_half: Option<f64>,
    /// First and last m/z the experiment scans, as the method gives them.
    pub range: Option<[f64; 2]>,
    /// Detection window (s) of a scheduled MRM experiment (sMRM), when the method says it is scheduled.
    pub window_s: Option<u32>,
    /// Start and end (min) of the acquisition of each transition, when the sample says them (the instrument made the windows longer during the run).
    pub acquired: Vec<[f64; 2]>,
    /// Polarity of the scans from the header (1 positive, -1 negative); `None` when the header does not say.
    pub polarity: Option<i8>,
    /// How the trap is filled for the scans of an EMS or EPI experiment, when the method says it.
    pub fill: Option<crate::methodinfo::fill::Fill>,
}

/// A block of the index placed in the `.wiff.scan`.
#[derive(Debug, Clone, Copy)]
pub struct Record {
    /// Start of the payload and of the next one (the end of the data of this block).
    pub at: u64,
    pub end: u64,
    /// Length of the payload as the index row tells it.
    pub size: u32,
    pub time_min: f64,
    pub tic: f64,
    pub cycle: usize,
    pub experiment: usize,
    /// The point count of the scan as the index row tells it (0 for an empty scan, NaN when the row is not known or holds none: IDA). On the row of
    /// an MRM or SIM cycle it is 0 or, on newer acquisition software, the highest value of the cycle: never a point count (`losses::cycles`).
    pub points: f64,
    /// The index row says the block is a scan (`idx::Entry::scan`): one with no scan head may hold m/z and intensity pairs (`scan::pairs`).
    pub scan: bool,
    /// How a TOF (TDC) block turns into m/z, `None` for the other blocks.
    pub tof: Option<tof::Tof>,
}

impl Record {
    /// The block does not lie whole in a `.wiff.scan` of `scan_len` bytes (a copy cut short): the last block ends at the file end, so its length tells.
    /// A row of size 0 (a cycle with no ion) has no block to lose, wherever its offset falls.
    pub fn cut(&self, scan_len: u64) -> bool {
        self.size > 0
            && (self.at >= scan_len
                || self.end > scan_len
                || self.at.saturating_add(u64::from(self.size)) > scan_len)
    }
    /// The index row says the block holds points (+26 > 0) and it has no scan head (`head` false): left out, counted (`warn.wiff.damaged`). The value
    /// at +26 is not compared with the head's point count: on sparse product-ion scans it is not one; `scan::read_scan_block` checks the block's bytes.
    /// A row with no bytes and no ion current is an experiment the cycle did not acquire (scheduled TOF MRM-HR, a dependent scan with no trigger):
    /// SCIEX OS writes 1 at +26 there and the vendor library gives no spectrum, so nothing is lost. A row of an IDA sample holds no count (NaN): there a
    /// row that says scan, with bytes and an ion current, held points when the method says its experiment acquires scans (`scans`).
    pub fn damaged(&self, head: bool, scans: bool) -> bool {
        let points = if self.points.is_nan() {
            scans && self.scan && self.size > 0 && self.tic > 0.0
        } else {
            self.points > 0.0
        };
        !head && points && !(self.size == 0 && self.tic == 0.0)
    }
    /// Where the block's bytes end: its own length when the index row gives one, else the start of the next block. A row with no length and no ion
    /// current has no block: the bytes there are the next one's (a damaged skipped row would read them as its own scan).
    pub fn data_end(&self) -> u64 {
        match self.size {
            0 if self.tic == 0.0 => self.at,
            0 => self.end,
            n => self.end.min(self.at.saturating_add(u64::from(n))),
        }
    }
}

/// One sample (injection) of a `.wiff`.
pub struct Wiff {
    pub sample: u32,
    pub records: Vec<Record>,
    pub experiments: Vec<Experiment>,
    /// +1, -1, or 0 when the method has no ion spray voltage.
    pub polarity: i8,
    pub method: Option<Method>,
    /// Optical DAD / PDA 3D matrix and TWC when the sample has a `DAD` storage.
    pub dad: Option<dad::DadData>,
    /// The precursors the survey picked at each cycle of an IDA sample (`DDERealTimeData`); empty for any other sample.
    pub dde: Vec<dad::DdeEntry>,
    /// The DAD stream was not read when the sample was opened (`open_or_refuse`: it is most of a `.wiff` and nobody may ask for it): `load_dad` reads it.
    pub(crate) dad_unread: bool,
    pub devices: Vec<crate::mzml::Chromatogram>, // pressure, flow, ... of `Devices/Device_N/DevData` (`devices.rs`)
    /// `Component ID` of the mass spectrometer in the Log, and the start time of the sample (else the creation time of the file): the header of the mzML.
    pub model: Option<String>,
    pub serial: Option<String>,
    pub source_type: Option<String>,
    pub created: Option<String>,
    /// SHA-1 (hex) of the `.wiff`, for the `sourceFile` of the mzML; the caller that has the bytes sets it (`Ole::sha1_hex`).
    pub wiff_sha1: Option<String>,
    /// Set when the sample is a section of the `.wiff.scan` that the `.wiff` index does not list: its name, method and times are those of this indexed sample.
    pub inferred_from: Option<u32>,
    scan_len: u64,
    /// Index rows that place no block (`idx::place`: zeroed, or the sample has no section): counted by `losses`.
    pub(crate) unplaced: usize,
    /// The cycle and the experiment of each index row.
    layout: periods::Layout,
    /// Why this sample could not be opened (its method is refused): it has no records, and reading its data gives this error while the other samples stay readable.
    failure: Option<Error>,
}

/// A scan type the reader does not read: the code, the experiment and the name of the type (`modi`), so that the message says what it is.
pub(crate) fn scan_type_error(code: u32, experiment: usize) -> Error {
    let kind = modes::mode(code).map_or("unknown", |m| m.tag);
    Error::new("err.file.wiffScanType")
        .with("code", code)
        .with("experiment", experiment)
        .with("type", kind)
}

/// `head + width * n` bytes, `None` when it does not fit a `usize`: on a 32-bit target (the site) a count of 2^29 rows would wrap to a few bytes,
/// pass a length check that the 64-bit app fails, and start a loop of 2^29 turns.
pub(crate) fn span(head: usize, width: usize, n: usize) -> Option<usize> {
    n.checked_mul(width)?.checked_add(head)
}

fn bad(detail: &str) -> Error {
    Error::new("err.file.wiff").with("detail", detail)
}

/// The numbers of the samples of the sample table, in order: an injection that acquired nothing (no `Idx` stream) is a sample with no scans,
/// listed like the others so that the site and `mzlab-cli file convert` both show it as empty instead of dropping it unsaid.
pub fn samples(ole: &Ole) -> Vec<u32> {
    let mut v: Vec<u32> = ole
        .read(&format!("{SAMPLES}SampleIdxTable"))
        .map(|t| idx::sections(&t).into_iter().map(|s| s.0).collect())
        .unwrap_or_default();
    crate::sortc::slice_ord(&mut v);
    v.dedup();
    v
}

/// The number of periods of method `method` (the `PeriodN` storages of its first device method).
pub(crate) fn period_count(ole: &Ole, method: u32) -> usize {
    let prefix = format!("MethodSubtree/Method{method}/DeviceMethod0/Period");
    let mut n = 0;
    for p in ole.paths_list() {
        if let Some(rest) = p.strip_prefix(&prefix) {
            let digits: String = rest.chars().take_while(char::is_ascii_digit).collect();
            if let Ok(k) = digits.parse::<usize>() {
                n = n.max(k + 1);
            }
        }
    }
    n
}

fn open_wiff(ole: &Ole, name: &str, scan_len: Option<u64>, sample: u32, with_dad: bool) -> Result<Wiff> {
    let scan_len = scan_len.ok_or_else(|| Error::new("err.file.wiffNoScan").with("name", name))?;
    let table = ole
        .read(&format!("{SAMPLES}SampleIdxTable"))
        .ok_or_else(|| bad("no sample table"))?;
    let section = idx::sections(&table)
        .into_iter()
        .find(|s| s.0 == sample)
        .ok_or_else(|| bad("no such sample"))?
        .1;
    let entries = ole
        .read(&format!("{SAMPLES}Sample{sample}/Idx"))
        .map(|b| idx::parse(&b))
        .unwrap_or_default();
    let mut experiments = experiments::experiments(ole, method_no(ole, sample));
    #[cfg(not(feature = "estesi"))]
    if experiments.is_empty() {
        experiments = experiments::experiments(ole, sample);
    }
    #[cfg(feature = "estesi")]
    {
        experiments = extended::refine(ole, sample, experiments)?;
        extended::mark_windows(ole, sample, &mut experiments);
    }
    let ida = dependent_scans(ole, sample, &mut experiments);
    let n_exp = experiments.len().max(1);
    let layout = periods::Layout::of(ole, (sample, method_no(ole, sample)), &experiments, entries.len(), ida)?;
    let (mut records, unplaced) = idx::place(&entries, section, scan_len, &layout, ida);
    tof::mark(ole, sample, &experiments, &mut records)?;
    let no = method_no(ole, sample);
    let no = if ole.has(&format!(
        "MethodSubtree/Method{no}/DeviceMethod0/Period0/Experiment0/ExperimentHeader"
    )) {
        no
    } else {
        sample
    };
    mass_check::check(ole, no, &experiments)?;
    let method = methodinfo::spectrometer_of_sample(ole, method_no(ole, sample));
    let method = method.or_else(|| methodinfo::spectrometer_of_sample(ole, sample));
    activation(&mut experiments, &method);
    let dad = if with_dad { dad::DadData::read(ole, sample) } else { None };
    let dde = if ida { dad::dde_records(ole, sample, n_exp) } else { Vec::new() };
    let (model, created, serial, source_type) = crate::method_wiff::run_facts_full(ole, sample);
    Ok(Wiff {
        sample,
        records,
        experiments,
        polarity: modes::source_polarity(method.as_ref()),
        method,
        dad,
        dde,
        dad_unread: !with_dad,
        devices: devices::traces(ole, sample),
        model,
        serial,
        source_type,
        created,
        wiff_sha1: None,
        inferred_from: None,
        scan_len,
        unplaced,
        layout,
        failure: None,
    })
}

impl Wiff {
    /// A sample whose method the reader refuses, kept in the list with no scans: `readable` gives `failure` when its data are asked for (never the file).
    pub fn refused(sample: u32, scan_len: u64, failure: Error) -> Wiff {
        Wiff {
            sample,
            records: Vec::new(),
            experiments: Vec::new(),
            polarity: 0,
            method: None,
            dad: None,
            dde: Vec::new(),
            dad_unread: false,
            devices: Vec::new(),
            model: None,
            serial: None,
            source_type: None,
            created: None,
            wiff_sha1: None,
            inferred_from: None,
            scan_len,
            unplaced: 0,
            layout: periods::Layout::single(1),
            failure: Some(failure),
        }
    }

    /// Sample `sample` of the container, or (a scan type the reader does not know, several periods, a `.wiff2`) the sample kept with its reason: only a file-level error ends the open.
    pub fn open_or_refuse(ole: &Ole, name: &str, scan_len: u64, sample: u32) -> Result<Wiff> {
        match open_wiff(ole, name, Some(scan_len), sample, false) {
            Err(e) if e.key.starts_with("err.file.wiff") && e.key != "err.file.wiffNoScan" => {
                // a table a copy cut short lost is not a layout the reader does not know
                let e = match ole.cut_short() {
                    Some(n) if matches!(e.key, "err.file.wiff" | "err.file.wiffMassRange") => {
                        container::truncated(name, ole.held_len(), n)
                    }
                    _ => e,
                };
                Ok(Wiff::refused(sample, scan_len, e))
            }
            other => other,
        }
    }

    /// A pair where no sample opens is refused with the reason of the first one; with one readable (or empty) sample the others stay listed.
    pub fn all_refused<'a>(samples: impl Iterator<Item = &'a Wiff>) -> Result<()> {
        let mut first = None;
        for w in samples {
            match &w.failure {
                Some(e) => first = first.or(Some(e)),
                None => return Ok(()),
            }
        }
        first.map_or(Ok(()), |e| Err(e.clone()))
    }

    /// Sample `sample` of the container. `scan_len` is the size of the `.wiff.scan`, `None` when that file is missing (`err.file.wiffNoScan`).
    pub fn open(ole: &Ole, name: &str, scan_len: Option<u64>, sample: u32) -> Result<Wiff> {
        open_wiff(ole, name, scan_len, sample, true)
    }

    /// Reads the DAD stream of a sample opened without it (`open_or_refuse`); once, and not at all for a sample nobody asks the optical data of.
    pub(crate) fn load_dad(&mut self, ole: &Ole) {
        if std::mem::take(&mut self.dad_unread) {
            self.dad = dad::DadData::read(ole, self.sample);
        }
    }

    /// The polarity of the scans of experiment `e`: the one of its header (offset 86, u32: 0 positive, 1 negative), else the sign of the ion spray voltage of the method.
    pub(crate) fn polarity_of(&self, e: &Experiment) -> i8 {
        e.polarity.unwrap_or(self.polarity)
    }
}

#[cfg(feature = "estesi")]
pub(crate) mod extended;
#[cfg(feature = "estesi")]
#[path = "scan_extended.rs"]
pub mod scan;
