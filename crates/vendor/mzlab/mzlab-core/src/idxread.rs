//! Reader of the `.mzidx` index (format in `docs/agenti/mzidx.md`): header, metadata, scan table and, on request, slices of the arrays.
//! The peaks are never loaded whole: a window of m/z reads only the blocks it needs. Bytes come from a `ReadAt` (a file, a slice, a JS callback).

use crate::error::{Error, Result};
use crate::idxrows::nativo;
pub use crate::idxscan::scan_number;
use crate::json::{self, Value};
use crate::readers::Position;

pub const BLOCK: u64 = 16384;
pub(crate) const HEADER: usize = 64;
/// Bit 0 of `flags` (version 3): the rows locate the scans in the members of a vendor file set, not in an mzML.
pub const READER_FLAG: u32 = 1;

/// Bytes at an offset. `&mut self` so that a JS callback or a cache can keep state.
pub trait ReadAt {
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()>;
    /// The reader and the sample behind the bytes when they are not an mzML (`source::Scansioni` reads the scans from it): `None` for a file read as it is.
    fn reader(&mut self) -> Option<(&mut dyn crate::readers::Reader, usize)> {
        None
    }
}

impl<T: ReadAt + ?Sized> ReadAt for Box<T> {
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
        (**self).read_at(off, buf)
    }
    fn reader(&mut self) -> Option<(&mut dyn crate::readers::Reader, usize)> {
        (**self).reader()
    }
}

pub(crate) use crate::readat::index_bytes;
pub use crate::readat::read_error;

/// One row of the scan table (`SCAN_COLUMNS`).
#[derive(Debug, Clone, Default)]
pub struct Scan {
    /// Bytes of the spectrum in the mzML (0 in the index of a vendor file).
    pub start: u64,
    pub end: u64,
    /// Index of a vendor file: where the scan lies in the members of the set (`None` when the reader does not say) and its number `k` in `Lettore::index`.
    pub position: Option<Position>,
    pub k: Option<usize>,
    pub level: u8,
    pub rt: f64,
    pub polarity: i8,
    pub tic: f64,
    pub precursor: Option<f64>,
    pub collision_energy: Option<f64>,
    pub filter: String,
    pub profile: bool,
    pub parent: Option<i64>,
    pub iso: Option<(f64, f64)>,
    /// An isolation window was present in the index but its bounds were unusable.
    pub invalid_isolation: bool,
    pub act: Option<String>,
    pub res: Option<f64>,
    pub an: Option<String>,
    pub pint: Option<f64>,
    /// ((m/z, activation, collision energy), ...) of the filter string, else of the precursors listed (MS3 and above, `Scan::stages` for an MS2).
    pub path: Option<Vec<(f64, String, f64)>>,
    pub charge: Option<i64>,
    pub native: String,
    /// The scan type, 0 for an ordinary scan, else the position + 1 in `KINDS` (column 21 of the row); a byte, because the scan table is held whole in memory.
    pub kind: u8,
    /// The mobility of the whole scan (a scan attribute, as `f32`, `NaN` for none), and its unit: 0 none, 1 `k0`, 2 `ms` (column 22 of the row).
    pub mob: f32,
    pub mob_unit: u8,
    /// The ion injection (fill) time of the scan in ms (column 23 of the row, `MS:1000927`), `NaN` when the file states none or the index is of version 3.
    pub fill: f32,
    /// The time range of a combined spectrum: its end time minus `rt`, in minutes (column 24 of the row); 0 for a spectrum of one scan or an index older than version 5.
    pub rt_span: f32,
    /// The fixed loss or gain (Da) of a neutral-loss or gain scan, 0 for any other scan. The row keeps it in the precursor column; here it is never
    /// a `precursor` (`scanrow`).
    pub shift: f32,
}

/// The scan types as the row of the index names them: the first `SPECIAL` are not a plain full or product-ion scan (a part of their own); the
/// others only name the SCIEX experiment of a plain scan (`wiff::modi::SCAN_TYPE_PARAM`): an EPI is an MS2 scan like a product-ion one.
pub const KINDS: [&str; 12] = [
    "PREC", "NL", "NG", "EMC", "TDF", "ER", "EPI", "PI", "EMS", "Q1", "MS3", LOCK,
];
/// The scans of a lock-mass function (`scantable::undeclared`): a part of their own, though listed after the plain types (the numbers of the others stay).
pub const LOCK: &str = "LOCK";
pub const SPECIAL: usize = 6;

impl Scan {
    /// The mobility of the whole scan and its unit (`k0`, `ms`), `None` when the scan has none.
    pub fn mobility(&self) -> Option<(f64, &'static str)> {
        let unit = match self.mob_unit {
            1 => "k0",
            2 => "ms",
            _ => return None,
        };
        (!self.mob.is_nan()).then_some((f64::from(self.mob), unit))
    }

    /// The ion injection (fill) time of the scan in ms, `None` when the file states none (or the index is of version 3).
    pub fn fill_ms(&self) -> Option<f64> {
        let f = f64::from(self.fill);
        (f > 0.0 && f.is_finite()).then_some(f)
    }

    /// The end time (minutes) of a combined spectrum (sum, median or mean of several scans), `None` for a spectrum of one scan.
    pub fn rt_end(&self) -> Option<f64> {
        (self.rt_span > 0.0 && self.rt_span.is_finite()).then(|| self.rt + f64::from(self.rt_span))
    }

    /// `PREC`, `NL`, `NG`, `EMC`, `TDF`, `ER` or `LOCK`, `None` for an ordinary scan.
    pub fn kind_name(&self) -> Option<&'static str> {
        usize::from(self.kind)
            .checked_sub(1)
            .filter(|i| *i < SPECIAL || *i == KINDS.len() - 1)
            .and_then(|i| KINDS.get(i).copied())
    }

    /// The SCIEX experiment of a plain scan (`EPI`, `PI`, `EMS`, `Q1`, `MS3`), `None` when the file does not name it.
    pub fn scan_type(&self) -> Option<&'static str> {
        usize::from(self.kind)
            .checked_sub(1)
            .filter(|i| (SPECIAL..KINDS.len() - 1).contains(i))
            .and_then(|i| KINDS.get(i).copied())
    }

    /// A survey scan of a part of the range only, SIM or the enhanced resolution scan of a QTRAP: a trace never joins it with full scans (`scanturn`).
    pub fn is_narrow(&self) -> bool {
        crate::ionscale::has_sim(&self.filter) || self.kind_name() == Some("ER")
    }

    /// A scan of the lock-mass function: a calibration of the instrument, never an MS2 spectrum of the sample.
    pub fn is_lock(&self) -> bool {
        usize::from(self.kind) == KINDS.len()
    }

    /// The selected ion (the precursor the file states), else the centre of the isolation window, else `none` (the value the callers use for
    /// "no precursor"). A neutral-loss or gain scan answers with its loss: it is what tells its experiment from the others. `ion` leaves it out.
    pub fn prec(&self, none: f64) -> f64 {
        let centre = self.iso.map(|(a, b)| (a + b) / 2.0);
        let selected = self.precursor.filter(|p| *p != 0.0);
        self.fixed_shift().or(selected).or(centre).unwrap_or(none)
    }

    /// `prec` for a question about ions: a fixed loss is not one.
    pub fn ion(&self, none: f64) -> f64 {
        match self.fixed_shift() {
            Some(_) => none,
            None => self.prec(none),
        }
    }

    /// The fixed loss or gain (Da, to 0.0001) of a neutral-loss or gain scan.
    pub fn fixed_shift(&self) -> Option<f64> {
        (self.shift > 0.0).then(|| (f64::from(self.shift) * 1e4).round() / 1e4)
    }

    /// The isolation window when it is a DIA one (at least `acquisition::DIA_WIDTH` wide: SWATH, SONAR, MSe): every ion in it was fragmented, and its
    /// centre, which such a file gives as the precursor, is no ion. No neutral loss is counted from it.
    pub fn wide_window(&self) -> Option<(f64, f64)> {
        self.iso
            .filter(|(a, b)| crate::acquisition::dia_wide(b - a))
    }

    /// Scan number as the instrument software shows it: the `scan=N` of the id, otherwise the position + 1.
    pub fn number(&self, index: usize) -> i64 {
        scan_number(&self.native, index)
    }
}

#[derive(Debug, Clone)]
pub struct Section {
    pub level: u8,
    pub f4: bool,
    pub n_scans: usize,
    pub n_peaks: u64,
    pub n_fence: usize,
    pub(crate) off: [u64; 10],
    /// Of a view (`idxsample`), the place of each scan of the file in it.
    pub(crate) view: Option<std::sync::Arc<Vec<u32>>>,
    /// Of a view, whether a place can be several scans (`idxcycle`).
    pub(crate) joined: bool,
}

/// The TIC cell of a scan table row. `+0.0` means the file states none, so a stated zero is kept as `-0.0`: the two stay apart through the index.
pub fn tic_cell(stated: Option<f64>) -> f64 {
    stated.map_or(0.0, |v| if v == 0.0 { -0.0 } else { v })
}

/// The TIC every answer shows for a scan: the stated one, else `sum` (that of its points, as the TIC trace), with `true` when it is the sum.
pub fn tic_shown(cell: f64, sum: f64) -> (f64, bool) {
    if cell.to_bits() == 0 {
        (sum, true)
    } else {
        // `-0.0 + 0.0` is `0.0`: a stated zero prints as `0`
        (cell + 0.0, false)
    }
}

pub(crate) const NAMES: [&str; 10] = [
    "rt", "tic", "scan_ids", "sumint", "bp_mz", "bp_inten", "fence", "mz", "inten", "pos",
];

pub use crate::idxsample::ScanArrays;

pub struct Index<R: ReadAt> {
    pub(crate) r: R,
    /// Shared by every `over` of this index: the slots of one file hold one table (~1 KB per DDA scan), not one each.
    pub scans: std::sync::Arc<Vec<Scan>>,
    pub keys: Vec<(String, usize)>,
    pub sections: Vec<Section>,
    /// The version of the header: 5 adds the end-time column (24) to the rows, 4 has the fill-time column (23), 3 does not (`Scan::fill_ms` is then `None` for every scan).
    pub version: u32,
    pub source: Value,
    pub run: Value,
    pub(crate) cache: Vec<(usize, u8, u64, Vec<u8>, u64)>, // (section, array, block, bytes, tick of the last use)
    pub(crate) arrays: Vec<Option<ScanArrays>>,
    pub(crate) arrays_tick: Vec<u64>, // tick of the last use of each section's arrays (see idxcache.rs)
    pub(crate) fences: Vec<Option<Vec<f64>>>, // per section, the first m/z of each block (the `fence` array), read at the first search
    /// Each MS1 section asked for with `survey_of`, and what it gave.
    pub(crate) surveys: Vec<(usize, Option<usize>)>,
    pub(crate) only: Option<(usize, usize)>, // while a question reads one type of scan: a section and the view in its place (`Routes::in_type`)
    /// Each section `survey_of` joined by FAIMS cycle, and the section it gave.
    pub(crate) cycles: Vec<(usize, usize)>,
    /// What `trace_cycles` gives for each section asked so far.
    pub(crate) traced: Vec<(usize, usize)>,
    pub(crate) crcs: Vec<f64>, // the `crc32` of the 10 arrays of each section in turn (NaN when the section has none)
    /// The chromatogram list and facts of the mzML, read once for all the open routes (`entry`, `items`, `canali`): see `layout.rs`.
    pub layout: crate::layout::Layout,
    /// The label check of this index (`lrscreen::label_check`), probed at the first ask; `Some(None)`: nothing to check.
    pub label: Option<Option<crate::rawinfo::LabelCheck>>,
    /// The bin of the detector the MS1 points are on (`centroids::bin_of`), looked for at the first ask; `Some(None)`: they are not on one.
    pub bin: Option<Option<f64>>,
    /// Where the joined peaks of each section are (`centroids::joined`), counted at the first ask.
    pub(crate) joined: Option<std::sync::Arc<Vec<crate::centroids::Joined>>>,
    pub(crate) part: Option<std::sync::Arc<crate::iteminfo::Part>>, // the experiment this index was narrowed to (`keep_part`)
    pub(crate) shared: crate::idxshared::All, // the sections that read their peaks from the table of another
}

/// The `len` bytes at `off`.
fn read_span<R: ReadAt>(r: &mut R, off: u64, len: u64) -> Result<Vec<u8>> {
    let mut b = Vec::new();
    b.try_reserve_exact(len as usize)
        .map_err(|_| Error::memory_budget())?;
    b.resize(len as usize, 0);
    index_bytes(r, off, &mut b)?;
    Ok(b)
}

/// What `Index::open` parses, as read from the file: the header and the bytes of the meta and of the scan table. Two reads with the same `Head`
/// give the same `Index` (the peaks are read from the file when asked), so a caller that keeps a parsed index compares heads and does not parse
/// the scan table again (`Index::over`).
#[derive(PartialEq, Eq)]
pub struct Head {
    pub(crate) h: [u8; HEADER],
    size: u64,
    pub(crate) meta: Vec<u8>,
    pub(crate) rows: Option<Vec<u8>>,
}

impl Head {
    /// `size` = size of the index file (the header says how long it must be).
    pub fn read<R: ReadAt>(r: &mut R, size: u64) -> Result<Head> {
        Self::read_rows(r, size, true)
    }

    /// `read`, with the scan table only when `rows` (`None` in `Head::rows` when it was left unread, `Index::open_lean`).
    fn read_rows<R: ReadAt>(r: &mut R, size: u64, rows: bool) -> Result<Head> {
        let bad = || Error::new("error.badIndex");
        let mut h = [0u8; HEADER];
        if size < HEADER as u64 {
            return Err(bad());
        }
        index_bytes(r, 0, &mut h)?;
        if let Some(v) = crate::idx_newer::newer_version(&h) {
            // never taken for damaged: it is a file of a newer program, to be left as it is
            return Err(Error::new("error.newerFormat")
                .with("kind", "mzidx")
                .with("version", v));
        }
        if &h[..8] != b"MZIDX001" || u64_at(&h, 48) != size {
            return Err(bad());
        }
        nativo(&h).ok_or_else(bad)?;
        let (moff, mlen, soff, slen) = (
            u64_at(&h, 16),
            u64_at(&h, 24),
            u64_at(&h, 32),
            u64_at(&h, 40),
        );
        if moff.saturating_add(mlen) > size || soff.saturating_add(slen) > size {
            return Err(bad());
        }
        Ok(Head {
            h,
            size,
            meta: read_span(r, moff, mlen)?,
            rows: rows.then(|| read_span(r, soff, slen)).transpose()?,
        })
    }

    /// Bytes held: the meta and the scan table.
    pub fn len(&self) -> usize {
        self.meta.len() + self.rows.as_ref().map_or(0, Vec::len)
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

pub(crate) fn u64_at(b: &[u8], at: usize) -> u64 {
    u64::from_le_bytes(b[at..at + 8].try_into().unwrap())
}

impl<R: ReadAt> Index<R> {
    /// `size` = size of the index file (the header says how long it must be).
    pub fn open(mut r: R, size: u64) -> Result<Self> {
        let head = Head::read(&mut r, size)?;
        Self::open_head(r, &head)
    }

    /// `open` without the scan table, neither read nor parsed (`scans` empty): for a reader of the arrays only (the gap filling of the page).
    pub fn open_lean(mut r: R, size: u64) -> Result<Self> {
        let head = Head::read_rows(&mut r, size, false)?;
        Self::open_head(r, &head)
    }

    /// `open` of the file whose `Head` was read through `r`.
    pub fn open_head(r: R, head: &Head) -> Result<Self> {
        let bad = || Error::new("error.badIndex");
        let size = head.size;
        let nativo = nativo(&head.h).ok_or_else(bad)?;
        let meta = json::parse(&head.meta)?;
        // row by row: the rows are held as bytes and as `Scan`s, never as one JSON tree as well
        let mut scans: Vec<Scan> = Vec::new();
        if let Some(rows) = head.rows.as_deref() {
            scans = crate::scanrow::scans_of(rows, nativo)?;
        }
        let (mut sections, mut crcs) = (Vec::new(), Vec::new());
        for s in meta.get("sections").ok_or_else(bad)?.arr() {
            let n = |k: &str| s.get(k).and_then(Value::f64).ok_or_else(bad);
            let o = (s
                .get("off")
                .and_then(crate::idxcheck::ten)
                .ok_or_else(bad)?)
            .map(|x| x as u64);
            sections.push(Section {
                level: n("level")? as u8,
                f4: s.get("dtype").and_then(Value::str) == Some("<f4"),
                n_scans: n("n_scans")? as usize,
                n_peaks: n("n_peaks")? as u64,
                n_fence: n("n_fence")? as usize,
                off: o,
                view: None,
                joined: false,
            });
            crate::idxcheck::crcs(s, &mut crcs)?;
        }
        let keys: Vec<(String, usize)> = match meta.get("keys") {
            Some(Value::Obj(o)) => o
                .iter()
                .filter_map(|(k, v)| v.f64().map(|i| (k.clone(), i as usize)))
                .collect(),
            _ => return Err(bad()),
        };
        crate::idxcheck::check(&sections, &keys, size)?;
        let source: Value = meta.get("source").cloned().unwrap_or(Value::Null);
        let layout = crate::layout::Layout::of_index(&source, &scans);
        let run = meta.get("run").cloned().unwrap_or(Value::Null);
        layout.seed(&run, nativo).ok_or_else(bad)?;
        let version = u32::from_le_bytes(head.h[8..12].try_into().unwrap());
        let tables = (std::sync::Arc::new(scans), keys, sections);
        let mut index = Self::of_tables(r, tables, version, (source, run), layout);
        index.crcs = crcs;
        index.find_narrow(&meta, size)?;
        index.find_shared(&meta, size)?;
        Ok(index)
    }

    /// This index over `r`, another reader of the same bytes: the tables `open` read, with empty caches, so it is what `open` would give on
    /// `r` without reading and parsing the file again.
    pub fn over<S: ReadAt>(&self, r: S) -> Index<S> {
        let n = self.sections.len();
        Index {
            r,
            scans: self.scans.clone(),
            keys: self.keys.clone(),
            sections: self.sections.clone(),
            version: self.version,
            source: self.source.clone(),
            run: self.run.clone(),
            cache: Vec::new(),
            arrays: vec![None; n],
            arrays_tick: vec![0; n],
            fences: vec![None; n],
            surveys: self.surveys.clone(),
            only: None,
            cycles: self.cycles.clone(),
            traced: self.traced.clone(),
            crcs: self.crcs.clone(),
            layout: self.layout.clone(),
            label: None,
            bin: None,
            joined: None,
            part: self.part.clone(),
            shared: self.shared.over(),
        }
    }

    /// Index of the section of a level and polarity (`None` = both), or `None` when the file has no such group.
    pub fn section_of(&self, level: u8, pol: Option<i8>) -> Option<usize> {
        let p = match pol {
            None => "all",
            Some(1) => "+",
            Some(-1) => "-",
            _ => "?",
        };
        let k = format!("{level}/{p}");
        self.keys.iter().find(|(n, _)| *n == k).map(|(_, i)| *i)
    }

    /// [`tic_shown`] of scan `sid`; `None` when the file states none and no section holds its points.
    pub fn scan_tic(&mut self, sid: usize) -> Result<Option<(f64, bool)>> {
        let Some((cell, level, pol)) = self.scans.get(sid).map(|s| (s.tic, s.level, s.polarity))
        else {
            return Ok(None);
        };
        if cell.to_bits() != 0 {
            return Ok(Some(tic_shown(cell, 0.0)));
        }
        let Some(si) = self
            .section_of(level, None)
            .or_else(|| self.section_of(level, Some(pol)))
        else {
            return Ok(None);
        };
        let ar = self.arrays(si)?;
        let j = ar.scan_ids.iter().position(|&i| i == sid as i64);
        Ok(j.and_then(|j| ar.sumint.get(j)).map(|&sum| (sum, true)))
    }

    pub fn hr1(&self) -> bool {
        self.run.get("hr1").and_then(Value::bool).unwrap_or(false)
    }

    /// The 8-byte elements of array `k` of section `si`, as bytes, checked against the sum of the section.
    pub(crate) fn read_bytes(&mut self, si: usize, k: usize) -> Result<Vec<u8>> {
        let (off, n) = (self.sections[si].off[k], self.sections[si].stored());
        let len = n
            .checked_mul(8)
            .ok_or_else(|| Error::new("error.badIndex"))?;
        let mut b = Vec::new();
        b.try_reserve_exact(len)
            .map_err(|_| Error::memory_budget())?;
        b.resize(len, 0);
        self.bytes(off, &mut b)?;
        crate::idxcheck::sum(&self.crcs, si, k, &b)?;
        Ok(b)
    }

    fn read_f64(&mut self, si: usize, k: usize) -> Result<Vec<f64>> {
        Ok(self
            .read_bytes(si, k)?
            .chunks_exact(8)
            .map(|c| f64::from_le_bytes(c.try_into().unwrap()))
            .collect())
    }

    /// The arrays of a section together with the scan table, so a caller can walk both without copying the arrays.
    pub fn arrays_scans(&mut self, si: usize) -> Result<(&ScanArrays, &[Scan])> {
        self.arrays(si)?;
        let a = self.arrays[si].as_ref().expect("arrays read before use");
        Ok((a, &self.scans))
    }

    /// The per-scan arrays of a section, read once.
    pub fn arrays(&mut self, si: usize) -> Result<&ScanArrays> {
        if self.arrays[si].is_none() {
            let rt = self.read_f64(si, 0)?;
            let scan_ids: Vec<i64> = self
                .read_bytes(si, 2)?
                .chunks_exact(8)
                .map(|c| i64::from_le_bytes(c.try_into().unwrap()))
                .collect();
            crate::idxcheck::scan_ids(&scan_ids, self.scans.len())?;
            let sumint = self.read_f64(si, 3)?;
            let bp_mz = self.read_f64(si, 4)?;
            let bp_inten = self.read_f64(si, 5)?;
            let all = ScanArrays {
                rt,
                scan_ids,
                sumint,
                bp_mz,
                bp_inten,
            };
            self.arrays[si] = Some(all.seen_in(&self.sections[si]));
        }
        Ok(self.touch_arrays(si))
    }
}
