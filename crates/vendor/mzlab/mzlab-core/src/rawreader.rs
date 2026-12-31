//! The Thermo `.raw` as a `Lettore` (`readers.rs`): the scans by position, one at a time. The container is opened through a `Read + Seek` view of the
//! member (indexes only, no scan is read); a scan reads only its own packet. The index comes from the scan index and the scan events (`scan_metadata`),
//! so listing a run touches no peak data. Peaks are what the file holds (the centroid list of a scan, its profile when it has no other), as `raw::read`.

use std::collections::BTreeSet;

use opentfraw::extra::scan_extras_with;
use opentfraw::mzml::{extract_arrays, scan_metadata, ScanMetadata};
use opentfraw::{ExtraFields, RawFileReader, ScanParams};

use crate::error::{Error, Result};
use crate::mzml::{ChromKind, Chromatogram, Spectrum};
use crate::mzmlwrite::{Header, SpectrumExtra};
use crate::readers::{
    ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Losses, Position, Reader,
    ReaderEntry, Sample, ScanEntry, CONTRATTO, EVENTS_REFUSED, RAW_DAMAGED, TRAILER_LOST,
    TRUNCATED,
};
pub use early::{early_tic, early_tic_or_index, from_head as early_tic_of_head};
pub use first::{apex, first, First, Warm, Which};
use stream::Stream;
#[cfg(test)]
use stream::{SKIP_WINDOW, WINDOW};

mod chroms;
mod damage;
mod early;
mod extra;
use extra::field;
mod first;
mod header;
mod labels;
#[cfg(not(target_arch = "wasm32"))]
mod memory;
mod pda;
mod stream;

const MAGIC: [u8; 18] = *b"\x01\xA1F\0i\0n\0n\0i\0g\0a\0n\0";

fn riconosci(fs: &mut FileSet) -> Fiducia {
    let Some(i) = fs.find(".raw") else {
        return Fiducia::No;
    };
    if fs.testa(i, MAGIC.len()) == MAGIC {
        Fiducia::Si
    } else {
        Fiducia::No
    }
}

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "thermo-raw",
    contratto: CONTRATTO,
    estensioni: &[".raw"],
    riconosci,
    open,
};

pub struct RawReader {
    raw: RawFileReader,
    src: Stream,
    name: String,
    campioni: Vec<Sample>,
    indice: Vec<ScanEntry>,
    /// For each row of `indice` the row of its parent scan (`extra::parents`), built once with the index.
    parents: Vec<Option<u32>>,
    /// SHA-1 of the file: the one the caller gave (`Membro::sha1`) or read the first time the mzML header is asked for (`Some(None)`: it could not be read).
    sha1: Option<Option<String>>,
    /// The traces of the analog controllers (pressure, temperatures, UV channels), read the first time they are asked for.
    analogiche: Option<Vec<(String, ChromKind, opentfraw::AnalogTrace)>>,
    /// The axes and the total of the diode-array field, read the first time they are asked for (`pda::field`).
    pda: Option<Option<opentfraw::PdaField>>,
    /// Detectors found unreadable when `analogiche` and `pda` were read (`chroms::lost_detectors`).
    lost_detectors: usize,
    /// What the metadata of the scans leave to a notice, counted while the index is built.
    notes: crate::raw::ScanNotes,
    /// Rows whose packet cannot be read: the ones the open found pointing past the end of the file, then any whose decoding fails. Each gives its row with
    /// no points and is counted in `losses` (`warn.raw.damaged`); one damaged scan never refuses the file.
    damaged: BTreeSet<usize>,
    /// Rows whose trailer held a value no instrument writes (`extra::screen`), or every row when no trailer could be read: read with every point, counted in `losses` (`warn.raw.headerDamaged`).
    headers: BTreeSet<usize>,
    /// Rows whose packet failed inside `scan_profile` (counted once by `readers_finite::Finished`).
    profile_err: BTreeSet<usize>,
    /// The metadata and trailer of the scan decoded last (`raw::Kept`): its extra fields, asked next by a scan table, read them instead of decoding again.
    kept: Option<(usize, crate::raw::Kept)>,
    /// The points of the last survey scans the MS2 name as parent (row, m/z, intensity), for `MS:1000042` (`extra::keep_parent`).
    parent_points: extra::Parents,
    /// The analyzer terms of the run in the order of its instrument configurations (`header::analyzer_order`), built the first time a scan asks.
    ic_order: Option<Vec<&'static str>>,
}

fn raw_error(e: impl std::fmt::Display) -> Error {
    Error::new("err.file.raw").with("detail", e)
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs
        .find(".raw")
        .ok_or_else(|| Error::new("err.file.raw").with("detail", "no .raw member"))?;
    let m = fs
        .members
        .get_mut(i)
        .ok_or_else(|| Error::new("err.file.raw").with("detail", "member"))?;
    let name = m
        .name
        .rsplit(['/', '\\'])
        .next()
        .unwrap_or("x.raw")
        .to_string();
    let mut src = Stream::new(
        std::mem::replace(&mut m.data, Box::new(Vec::<u8>::new())),
        m.dim,
    );
    let sha1 = m.sha1.take().map(Some);
    let raw = RawFileReader::open(&mut src).map_err(|e| crate::raw::open_error(&e, &mut src))?;
    limits.ok_entries(u64::from(raw.num_scans))?;
    let mut notes = crate::raw::ScanNotes::default();
    let index: Vec<ScanEntry> = (0..raw.num_scans)
        .filter_map(|k| scan_metadata(&raw, &mut src, k))
        .map(|m| {
            notes.add(&m);
            entry(&raw, &m)
        })
        .collect();
    let damaged = raw.damaged.iter().map(|&k| k as usize).collect();
    let headers = if crate::raw::trailer_refused(&raw) {
        (0..index.len()).collect()
    } else {
        BTreeSet::new()
    };
    let stem = name
        .rsplit_once('.')
        .map_or(&name[..], |(s, _)| s)
        .to_string();
    let samples = vec![Sample {
        id: 1,
        name: stem,
        scansioni: index.len(),
        size: None,
    }];
    let parents = extra::parents(&index);
    Ok(Box::new(RawReader {
        ic_order: None,
        raw,
        src,
        name,
        campioni: samples,
        indice: index,
        parents,
        sha1,
        analogiche: None,
        pda: None,
        lost_detectors: 0,
        notes,
        damaged,
        headers,
        profile_err: BTreeSet::new(),
        kept: None,
        parent_points: extra::Parents::new(),
    }))
}

/// The row of the index of a scan, from its metadata alone.
fn entry(raw: &RawFileReader, m: &ScanMetadata) -> ScanEntry {
    // a scan the open found pointing past the end of the file has no place to read
    let at = raw
        .scan_index
        .get(m.index)
        .filter(|_| raw.damaged.binary_search(&(m.index as u32)).is_err())
        .map(|e| (raw.data_addr.saturating_add(e.offset), e.data_size));
    ScanEntry {
        id: format!("controllerType=0 controllerNumber=1 scan={}", m.scan_number),
        rt: m.retention_time_min,
        // 0: the file does not say the level (no readable event)
        livello: m.ms_level.map_or(0, |l| u8::try_from(l).unwrap_or(u8::MAX)),
        polarita: match m.polarity {
            Some(opentfraw::Polarity::Positive) => 1,
            Some(opentfraw::Polarity::Negative) => -1,
            None => 0,
        },
        tic: m.total_ion_current,
        base_peak: Some(m.base_peak_mz).filter(|x| *x > 0.0),
        filtro: m.filter.clone().unwrap_or_default(),
        precursore: m
            .precursor
            .as_ref()
            .and_then(|p| p.selected_mz.or(p.target_mz)),
        position: at.map(|(offset, length)| Position {
            membro: 0,
            offset,
            length,
        }),
    }
}

impl RawReader {
    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    /// The scan-index position of row `k` (the index lists every scan of the file in order).
    fn row(&self, k: usize) -> Result<u32> {
        self.indice
            .get(k)
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        u32::try_from(k).map_err(|_| raw_error("scan number"))
    }

    /// Scan `k` of sample `c` decoded, with the profile points when `profilo` and otherwise the centroids the file holds; a scan whose packet cannot be
    /// read gives its row with no points and is counted (`damaged`).
    fn decodificata(&mut self, c: usize, k: usize, profilo: bool) -> Result<(Spectrum, bool)> {
        self.one(c)?;
        let idx = self.row(k)?;
        let (s, bad, kept) = crate::raw::scan_or_row_kept(&self.raw, &mut self.src, idx, profilo)
            .ok_or_else(|| raw_error("scan cannot be decoded"))?;
        self.kept = kept.map(|m| (k, m));
        if bad && !self.profile_err.contains(&k) {
            self.damaged.insert(k);
        }
        Ok((s, bad))
    }
}

impl Reader for RawReader {
    fn format(&self) -> Format {
        Format::ThermoRaw
    }
    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        crate::conv::THERMO
    }
    fn samples(&self) -> &[Sample] {
        &self.campioni
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        Ok(&self.indice)
    }
    #[cfg(not(target_arch = "wasm32"))]
    #[rustfmt::skip]    fn worker_cache_bytes(&self) -> usize { memory::reader_bytes(&self.raw) }
    #[rustfmt::skip]
    fn worker_scan(&mut self, c: usize, k: usize, limit: usize) -> Option<Spectrum> { self.bounded_scan(c, k, limit) }
    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.decodificata(c, k, false).map(|(s, _)| s)
    }

    fn scan_profile(&mut self, c: usize, k: usize) -> Result<Option<Spectrum>> {
        let (s, bad) = self.decodificata(c, k, true)?;
        if bad {
            self.damaged.remove(&k);
            self.profile_err.insert(k);
            return Err(raw_error("scan cannot be decoded"));
        }
        Ok(s.profile.then_some(s))
    }

    /// The points of the scan and the rest from the row of the index: no trailer, no filter, no precursors read again.
    fn scan_data(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.one(c)?;
        let idx = self.row(k)?;
        let arrays = (!self.damaged.contains(&k) && !self.profile_err.contains(&k))
            .then(|| extract_arrays(&self.raw, &mut self.src, idx))
            .flatten();
        // a packet that cannot be read: the row with no points, counted
        let (mz, intensity, mode) = arrays.unwrap_or_else(|| {
            if !self.profile_err.contains(&k) {
                self.damaged.insert(k);
            }
            (Vec::new(), Vec::new(), None)
        });
        // a survey scan with an MS2 after it: the rows of its MS2 ask for these points (`extra::precursor_intensity`)
        let level = |k: usize| self.indice.get(k).map(|v| v.livello);
        if level(k) == Some(1) && level(k + 1) == Some(2) {
            extra::keep_parent(&mut self.parent_points, k, mz.clone(), intensity.clone());
        }
        let v = self
            .indice
            .get(k)
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        Ok(Spectrum {
            index: k,
            id: String::new(),
            level: v.livello,
            rt: v.rt,
            polarity: v.polarita,
            profile: mode == Some(opentfraw::ScanMode::Profile),
            filter: String::new(),
            precursor: v.precursore,
            mz,
            intensity,
            wide: None,
        })
    }

    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        extra::scan_header(self, c, k)
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.one(c)?;
        Ok(chroms::list(self))
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        chroms::one(self, id)
    }

    #[cfg(any(not(target_family = "wasm"), feature = "uv-out", feature = "mappa-dad"))]
    fn dad_data(&mut self, c: usize) -> Result<Option<crate::wiff::dad::DadData>> {
        self.one(c)?;
        pda::matrix(self)
    }

    fn missing(&mut self, _c: usize) -> usize {
        crate::raw::cut_scans(&self.raw)
    }
    /// A cut file lacks the scans past its end; a damaged scan (a packet that cannot be read) keeps its row with no points; a refused table of scan events
    /// leaves the scans after it without their event (read, level and polarity unknown). The damaged ones are those found so far: asked after the scans
    /// are decoded (index, conversion), the count is whole. A cut file counts its damaged scans with the cut ones, as the engine's external reader does.
    fn losses(&mut self, c: usize) -> Result<Losses> {
        self.one(c)?;
        let (n, cut) = (self.indice.len(), crate::raw::cut_scans(&self.raw));
        let bad = self.damaged.len();
        let detectors = chroms::lost_detectors(self);
        let trailer = crate::raw::trailer_lost(&self.raw);
        let losses = if cut > 0 {
            Losses::of(n + cut + bad, n, TRUNCATED)
        } else if bad > 0 {
            Losses::of(n, n - bad, RAW_DAMAGED)
        } else if crate::raw::events_refused(&self.raw) {
            Losses::of(n, self.notes.with_event, EVENTS_REFUSED)
        } else {
            Losses::complete(n)
        }
        .with_headers(self.headers.len())
        .with_rebuilt_header(crate::raw::header_rebuilt(&self.raw))
        .with_detectors(detectors);
        Ok(if trailer {
            losses.with_other_mz(TRAILER_LOST)
        } else {
            losses
        })
    }
    fn method(&mut self, c: usize) -> Result<String> {
        self.one(c)?;
        Ok(crate::raw::method_sha1(
            &self.raw,
            &mut self.src,
            &self.name,
            None,
            &self.notes,
        ))
    }

    #[rustfmt::skip]    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> { header::complete(self, c) }
    #[rustfmt::skip]    fn table_header(&mut self, c: usize) -> Result<Option<Header>> { header::leggera(self, c) }
    #[rustfmt::skip]    fn scan_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra { extra::di_scansione(self, c, k, s, false) }
    #[rustfmt::skip]    fn row_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra { extra::di_scansione(self, c, k, s, true) }
}

/// The header fields of a scan: what the isolation and the activation say, the injection time, and every `opentfraw.*` value of the scan (the trailer).
fn header_fields(
    raw: &RawFileReader,
    params: Option<ScanParams<'_>>,
    m: &ScanMetadata,
) -> Vec<Field> {
    let mut out = Vec::new();
    let add = |out: &mut Vec<Field>, v: Option<f64>, n, u, cv| {
        if let Some(x) = v {
            out.push(field(n, x, u, cv));
        }
    };
    if let Some(p) = &m.precursor {
        let ce = if p.ce_is_nce {
            ("normalized collision energy", None, Some("MS:1000138"))
        } else {
            ("collision energy", Some("electronvolt"), Some("MS:1000045"))
        };
        for (v, n, u, cv) in [
            (p.collision_energy, ce.0, ce.1, ce.2),
            (
                p.target_mz,
                "isolation window target m/z",
                Some("m/z"),
                Some("MS:1000827"),
            ),
            (
                p.isolation_width,
                "isolation window width",
                Some("m/z"),
                None,
            ),
        ] {
            add(&mut out, v, n, u, cv);
        }
        if let Some(v) = p.charge {
            out.push(field("charge state", v, None, Some("MS:1000041")));
        }
        out.extend(crate::rawreader_reactions::reaction_fields(p));
    }
    add(
        &mut out,
        m.ion_injection_time_ms,
        "ion injection time",
        Some("millisecond"),
        Some("MS:1000927"),
    );
    add(
        &mut out,
        m.faims_cv,
        "FAIMS compensation voltage",
        Some("volt"),
        Some("MS:1001581"),
    );
    out.extend(
        scan_extras_with(raw, params, m, &ExtraFields::All)
            .into_iter()
            .map(|(k, v)| field(&k, v, None, None)),
    );
    out
}

#[cfg(test)]
#[path = "rawreader_stream_tests.rs"]
mod stream_tests;

#[cfg(test)]
#[path = "rawreader_pressure_tests.rs"]
mod pressure_tests;
