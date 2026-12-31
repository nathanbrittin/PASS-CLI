//! A Bruker `.d` folder with `analysis.baf` as a `Reader`: the index from the spectrum records, the summary table and the segments; the points from the profile block, or from the
//! line block when there is no profile (as msconvert does).

use super::blocks;
use super::broken;
use super::calib::{self, Calibration, Masses};
use super::header::BafHeader;
use super::listing::{Leading, Listing, Start};
use super::offsets::{self, Offsets};
use super::records::{self as rec, Acquisition, Source};
use super::row::Row;
use crate::bruker::lc::Lc;
use crate::bruker::recal::{Recal, State};
use mzlab_core::error::{Error, Result};
use mzlab_core::method::SrcFile;
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Header, SpectrumExtra};
use mzlab_core::readers::{
    ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Losses, Member, Reader,
    ReaderEntry, Sample, ScanEntry, CONTRATTO, SPECTRUM_DAMAGED, TRUNCATED,
};
use mzlab_core::sortc::SortC as _;

use mzlab_core::wiff::dad::DadData;

const UNITS: &str = "Arbitrary Intensity Units";
/// The `id` of `ENTRY`.
const ID: &str = ENTRY.id;
/// The largest `Calibrator.ami` read.
const MAX_AMI: u64 = 64 << 20;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "bruker-baf",
    contratto: CONTRATTO,
    estensioni: &[".d"],
    riconosci: recognize,
    open,
};

/// A folder with `analysis.baf` and no timsTOF data; one that does not start as a BAF is `Forse`, and `open` says what is wrong.
fn recognize(fs: &mut FileSet) -> Fiducia {
    let tims = [
        "analysis.tdf",
        "analysis.tsf",
        "analysis.tdf_bin",
        "analysis.tsf_bin",
    ];
    match data_file(fs) {
        Some(i) if tims.iter().all(|n| fs.find(n).is_none()) => {
            let first = fs
                .testa(i, 8)
                .get(4..)
                .map(|t| t == rec::POINTERS.to_le_bytes());
            if first == Some(true) {
                Fiducia::Si
            } else {
                Fiducia::Forse
            }
        }
        _ => Fiducia::No,
    }
}

fn open(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    BafReader::open(fs, limits).map(|r| Box::new(r) as Box<dyn Reader>)
}

/// The member with the spectra: `analysis.baf`, or the one `.baf` of a run that has another name (`runfolder::renamed_baf`).
fn data_file(fs: &FileSet) -> Option<usize> {
    let names: Vec<&str> = fs.members.iter().map(|m| m.name.as_str()).collect();
    fs.find("analysis.baf")
        .or_else(|| mzlab_core::runfolder::renamed_baf(&names))
}

fn take(fs: &mut FileSet, name: &str) -> Option<Member> {
    fs.find(name).map(|i| fs.members.remove(i))
}

/// The spectra of `analysis.baf_idx` and the last place it names (`offsets::listed`); nothing without the file.
fn listed(fs: &mut FileSet, limits: &Limits) -> (usize, u64) {
    let file = take(fs, "analysis.baf_idx").and_then(|m| content(m, limits).ok());
    file.map(|(_, b)| offsets::listed(&b)).unwrap_or_default()
}

/// The spectra not read and whether the file is cut. A cut between two records leaves a whole chain: the index still names what was after it.
fn unread(
    (listed, last): (usize, u64),
    dim: u64,
    (summed, read): (usize, usize),
    damaged: usize,
    cut: bool,
) -> (usize, bool) {
    let cut = cut || last >= dim;
    let missing = summed.max(listed).saturating_sub(read);
    (missing.max(damaged + usize::from(cut)), cut)
}

/// The name and the bytes of a small member.
fn content(mut m: Member, limits: &Limits) -> Result<(String, Vec<u8>)> {
    limits.fits(m.dim)?;
    let mut b = vec![0u8; m.dim as usize];
    m.data.read_at(0, &mut b)?;
    Ok((m.name, b))
}

/// A file of the folder: its name and its bytes.
type Named = (String, Vec<u8>);

/// Whether the folder has a `Calibrator.ami`, and the file when it is whole: of a copy cut short nothing is applied, as the calibrations at its end are missing.
fn recalibration(fs: &mut FileSet, limits: &Limits) -> Result<(bool, Option<Named>)> {
    let ami = take(fs, "Calibrator.ami");
    let given = ami.is_some();
    let ami = ami.filter(|m| m.dim <= MAX_AMI);
    let ami = ami.map(|m| content(m, limits)).transpose()?;
    Ok((given, ami.filter(|(_, b)| calib::whole(b))))
}

/// The segments at the offsets `at`.
fn segments(src: &mut Source, at: &[u64], limits: &Limits) -> Result<Vec<rec::Segment>> {
    at.iter()
        .map(|&at| rec::segment(&src.record(at, rec::SEGMENT, limits)?))
        .collect()
}

/// Gives `masses` the last state of `calibration.sqlite`, which the maker's programs use also beside a `Calibrator.ami` (`given`). Whether a recalibration is there
/// and cannot be used.
fn lost(
    masses: &mut Masses,
    recal: &mut Recal,
    state: Option<State>,
    spectra: usize,
    given: bool,
    first: &Option<Calibration>,
) -> bool {
    let ft = first.as_ref().filter(|c| c.is_ft());
    if let Some(s) = state {
        if let Some(&Calibration::Ft { n, high, .. }) = ft {
            // a law that gives no m/z on the axis of this run is not used
            let usable = |&(mode, c): &(u32, [f64; 3])| Calibration::ft(mode, c, n, high).is_some();
            let laws = s.each_ft(spectra).filter(|l| l.iter().all(usable));
            masses.ft_states = laws.unwrap_or_default();
            recal.lost = masses.ft_states.is_empty();
        } else {
            masses.states = s.each(spectra).unwrap_or_default();
            recal.lost = masses.states.is_empty();
        }
        masses.about = s.about().to_vec();
    }
    let used =
        ft.is_some() || masses.recalibrated() || masses.unchanged() || !masses.states.is_empty();
    recal.lost || (given && !used)
}

/// The `.d` folder of a member (`\` in a folder picked on Windows).
fn folder(name: &str) -> &str {
    name.rsplit_once(['/', '\\']).map_or(name, |x| x.0)
}

struct BafReader {
    name: String,
    source: Source,
    ami: Option<(String, Vec<u8>)>,
    limits: Limits,
    acquisition: Acquisition,
    masses: Masses,
    header: BafHeader,
    rows: Vec<Row>,
    index: Vec<ScanEntry>,
    samples: Vec<Sample>,
    /// Spectra the file declares and that cannot be read, and why.
    missing: usize,
    /// `Calibrator.ami` is there and cannot be used: the m/z are those of the acquisition.
    not_recalibrated: bool,
    start_damaged: bool,
    recal: Recal,
    cause: &'static str,
    lc: Lc,
    sha1: Option<Option<String>>,
}

impl BafReader {
    fn open(mut fs: FileSet, limits: &Limits) -> Result<BafReader> {
        let at = data_file(&fs).ok_or_else(|| fs.not_accepted())?;
        let baf = fs.members.remove(at);
        let (given, ami) = recalibration(&mut fs, limits)?;
        let (mut recal, state) = Recal::open(&mut fs, limits);
        let listed = listed(&mut fs, limits);
        let lc = Lc::take(&mut fs, limits);
        let mut src = Source::new(baf.data, baf.dim);
        let start = Start::read(&mut src, limits)?;
        let Leading {
            writer,
            serial,
            acquisition,
            end,
        } = start.leading;
        let (offsets, cut) = Offsets::of(&mut src, start.trailer_at, end, limits)?;
        let summary_at = start.summary_at.unwrap_or(offsets.summary);
        let sums = src
            .record(summary_at, rec::SUMMARY, limits)
            .map(|r| rec::summary(&r))
            .unwrap_or_default();
        let segments = segments(&mut src, &offsets.segments, limits)?;
        let Listing {
            mut list,
            first,
            damaged,
            calibrated,
        } = Listing::read(&mut src, &offsets, &acquisition, &segments, &sums, limits);
        if !calibrated {
            return Err(broken(if list.is_empty() {
                "no spectrum"
            } else {
                "no m/z calibration this program knows"
            }));
        }
        list.sortc_by_key(|(t, r, _)| (*t, r.id));
        let (missing, cut) = unread(listed, src.dim, (sums.len(), list.len()), damaged, cut);
        let last = list
            .iter()
            .fold(sums.len(), |n, (_, r, _)| n.max(r.id as usize));
        let mut masses = Masses::new(
            &acquisition,
            &segments,
            first.0.as_ref(),
            ami.as_ref().map_or(&[], |a| &a.1),
            last,
        );
        let ft = first.0.as_ref().is_some_and(Calibration::is_ft);
        let not_recalibrated = lost(&mut masses, &mut recal, state, last, given, &first.0);
        let header = BafHeader::new(
            &acquisition,
            &segments,
            &first.1,
            (writer, serial),
            &masses,
            ft,
        );
        let (rows, index): (Vec<Row>, Vec<ScanEntry>) =
            list.into_iter().map(|(_, r, e)| (r, e)).unzip();
        Ok(BafReader {
            samples: vec![Sample {
                id: 0,
                name: folder(&baf.name).to_string(),
                scansioni: rows.len(),
                size: None,
            }],
            name: baf.name,
            source: src,
            ami,
            limits: *limits,
            acquisition,
            masses,
            header,
            rows,
            index,
            missing,
            not_recalibrated,
            start_damaged: start.damaged,
            recal,
            cause: if cut { TRUNCATED } else { SPECTRUM_DAMAGED },
            lc,
            sha1: baf.sha1.map(Some),
        })
    }

    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn row(&self, k: usize) -> Result<&Row> {
        self.rows
            .get(k)
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))
    }

    /// The points of spectrum `k` as sample indices and intensities, and whether they are a profile.
    fn points(&mut self, k: usize) -> Result<(Vec<f64>, Vec<f64>, bool)> {
        let r = self.row(k)?;
        let (id, profile, lines, has) = (r.id, r.profile, r.lines, r.blocks);
        if (has & 1 != 0 && profile.is_none()) || (has & 2 != 0 && lines.is_none()) {
            return Err(broken(format!("the data of spectrum {id} are missing")));
        }
        if let Some(at) = profile {
            let b = self.source.record(at, rec::PROFILE, &self.limits)?;
            let y = blocks::profile(&b, id, &self.limits)?;
            let (x, y) = blocks::without_gaps(&y);
            if !y.is_empty() {
                return Ok((x, y, true));
            }
        }
        match lines {
            Some(at) => {
                let b = self.source.record(at, rec::LINES, &self.limits)?;
                blocks::lines(&b, id).map(|(x, y)| (x, y, false))
            }
            None => Ok(Default::default()),
        }
    }

    fn files(&mut self) -> Vec<SrcFile> {
        let sha1 = self
            .sha1
            .get_or_insert_with(|| {
                mzlab_core::method::sha1_dyn(&mut *self.source.data, self.source.dim).ok()
            })
            .clone();
        let mut out = vec![SrcFile {
            name: self.name.clone(),
            sha1,
            bytes: self.source.dim,
        }];
        if let Some((name, b)) = &mut self.ami {
            let n = b.len() as u64;
            out.push(SrcFile {
                name: name.clone(),
                sha1: mzlab_core::method::sha1_dyn(b, n).ok(),
                bytes: n,
            });
        }
        out.extend(self.recal.file());
        out.extend(self.lc.files());
        out
    }
}

impl Reader for BafReader {
    fn format(&self) -> Format {
        Format::Altro(ID)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        crate::not_carried::BRUKER_BAF
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn missing(&mut self, _c: usize) -> usize {
        self.missing
    }

    fn losses(&mut self, c: usize) -> Result<Losses> {
        self.one(c)?;
        let n = self.rows.len();
        let l = Losses::of(n + self.missing, n, self.cause);
        // the masses first: a recalibration that is lost changes every m/z
        let l = l.with_lost_recalibration(self.not_recalibrated);
        Ok(self.lc.told(l.with_start_damaged(self.start_damaged)))
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        Ok(&self.index)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.one(c)?;
        let at = self.row(k)?.at;
        let own = rec::spectrum(&self.source.record(at, rec::SPECTRUM, &self.limits)?)?;
        let cal = calib::parse(&own.calibration).ok_or_else(|| {
            broken(format!(
                "the m/z calibration of spectrum {} is of an unknown kind",
                own.id
            ))
        })?;
        let cal = self.masses.of(cal, own.id);
        let (x, y, profile) = self.points(k)?;
        let mz = x.iter().map(|&i| cal.mz(i)).collect();
        let e = &self.index[k];
        Ok(Spectrum {
            index: k,
            id: e.id.clone(),
            level: e.livello,
            rt: e.rt,
            polarity: e.polarita,
            profile,
            filter: e.filtro.clone(),
            precursor: e.precursore,
            mz,
            intensity: y.iter().map(|&v| v as f32).collect(),
            wide: y.iter().any(|&v| f64::from(v as f32) != v).then_some(y),
        })
    }

    /// Every variable the instrument wrote for the spectrum.
    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.one(c)?;
        let at = self.row(k)?.at;
        let s = rec::spectrum(&self.source.record(at, rec::SPECTRUM, &self.limits)?)?;
        Ok(self.header.variables(&self.acquisition, &s.values))
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.one(c)?;
        let one = |(id, tipo): (&str, ChromKind)| ChromatogramEntry {
            id: id.into(),
            tipo,
            unita: UNITS.into(),
            terms: Default::default(),
        };
        Ok([("TIC", ChromKind::Tic), ("BPC", ChromKind::Bpc)]
            .map(one)
            .into_iter()
            .chain(self.lc.entries())
            .collect())
    }

    /// TIC and BPC of the survey scans (of every scan in a run with none), from the sums of the file, or a trace of the LC.
    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        let (index, kind) = match id {
            "TIC" => (0, ChromKind::Tic),
            "BPC" => (1, ChromKind::Bpc),
            _ => return self.lc.trace(id, 2),
        };
        let ms1 = self.index.iter().any(|e| e.livello == 1);
        let rows = || self.index.iter().filter(|e| !ms1 || e.livello == 1);
        let y = |e: &ScanEntry| {
            if index == 0 {
                e.tic
            } else {
                e.base_peak.unwrap_or(0.0)
            }
        };
        Ok(Chromatogram {
            index,
            id: id.into(),
            kind,
            q1: None,
            q3: None,
            unit: UNITS.into(),
            time: rows().map(|e| e.rt).collect(),
            intensity: rows().map(y).collect(),
        })
    }

    fn dad_data(&mut self, c: usize) -> Result<Option<DadData>> {
        self.one(c)?;
        Ok(self.lc.dad())
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.one(c)?;
        let f = self.files();
        Ok(self.header.document(f))
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.one(c)?;
        let f = self.files();
        let folder = folder(&self.name).to_string();
        Ok(Some(self.header.mzml(&folder, f)))
    }

    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        let Some(r) = self.rows.get(s.index) else {
            return SpectrumExtra::default();
        };
        let tic = self.index[s.index].tic;
        // the sums are the file's own (of its lines, also when the profile is written), as msconvert gives them
        let top = (0..s.mz.len())
            .max_by(|&a, &b| s.intensity[a].total_cmp(&s.intensity[b]).then(b.cmp(&a)));
        SpectrumExtra {
            window: r.window,
            precursors: r.chain(s.precursor),
            tic: (tic > 0.0).then_some(tic),
            base_peak: top.filter(|_| r.base > 0.0).map(|i| (s.mz[i], r.base)),
            ..SpectrumExtra::default()
        }
    }
}
