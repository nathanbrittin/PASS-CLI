//! The samples of one file, whatever the format: the reader of the format finds the scans, the traces and the diode array, `Run` answers for them as a `Reader`.

use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::method::{self, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field as MethodField;
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{activation_from_name, Header, Precursore, SpectrumExtra};
use mzlab_core::readers::{
    ChromatogramEntry, Field, Format, Losses, Member, Reader, Sample, ScanEntry, INVALID_PEAK,
    NO_CALIBRATION, TRUNCATED, UNREAD_LINES,
};
use mzlab_core::wiff::dad::DadData;

pub(crate) const COUNTS: &str = "number of detector counts";

/// The m/z values and the intensities of a scan.
pub(crate) type Points = (Vec<f64>, Vec<f32>);

/// The part of a format that reads the points of scan `k` of sample `c`, in the order of m/z.
pub(crate) trait Layout {
    /// Distinct damaged channels when a trace-only file identifies them.
    fn damaged_traces(&self) -> usize {
        0
    }

    /// Spectra whose m/z nothing in the run gives: they leave the list and are counted, their traces stay.
    fn uncalibrated(&self) -> usize {
        0
    }

    fn points(&mut self, data: &mut dyn ReadAt, c: usize, k: usize) -> Result<Points>;

    /// The points read last are fewer than the file declares: for a format that finds it only as it reads.
    fn short(&self) -> bool {
        false
    }

    /// The SHA-1 of the file, for a format whose reader keeps the file itself.
    fn sha1(&mut self) -> Option<String> {
        None
    }
}

/// How the ions of a spectrum were chosen and broken, when the file says it.
#[derive(Debug, Clone, Default)]
pub(crate) struct Isolated {
    pub(crate) width: Option<f64>,
    /// eV.
    pub(crate) energy: Option<f64>,
    pub(crate) method: Option<&'static str>,
    /// The charge of the precursor, without its sign, and its intensity.
    pub(crate) charge: Option<i32>,
    pub(crate) height: Option<f64>,
}

/// One spectrum of the run as the index shows it.
#[derive(Debug, Clone, Default)]
pub(crate) struct Scan {
    /// Minutes; `None` when the file does not say it.
    pub(crate) time: Option<f64>,
    /// Its line in the lists of scans, when the file names the experiment.
    pub(crate) filter: String,
    pub(crate) level: u8,
    pub(crate) polarity: i8,
    pub(crate) precursor: Option<f64>,
    pub(crate) isolated: Isolated,
    pub(crate) profile: bool,
    pub(crate) total: f64,
    /// `total` is a number of the instrument, not the sum of the points.
    pub(crate) stated: bool,
    pub(crate) top: f64,
    /// Some of its points are missing from the file.
    pub(crate) partial: bool,
    /// A peak row was discarded even though the spectrum may have a complete end.
    pub(crate) invalid_peak: bool,
    /// A line or a header value of a text was not read; the file goes on after it.
    pub(crate) unread_line: bool,
    /// What the file says of this spectrum alone: (name, value).
    pub(crate) fields: Vec<(String, String)>,
}

impl Scan {
    /// The precursor of the mzML, for a file that says more of it than its m/z.
    fn chain(&self) -> Option<Precursore> {
        let i = &self.isolated;
        let term = i.method.and_then(activation_from_name);
        let ion = i.charge.is_some() || i.height.is_some();
        if i.width.is_none() && i.energy.is_none() && term.is_none() && !ion {
            return None;
        }
        let half = i.width.map(|w| w / 2.0);
        Some(Precursore {
            selected_mz: self.precursor,
            iso_target: self.precursor,
            iso_lower: half,
            iso_upper: half,
            activation: term
                .map(|(id, name)| (id.into(), name.into()))
                .into_iter()
                .collect(),
            energy: i.energy.map(|e| ("MS:1000045".to_string(), e)),
            charge: i.charge,
            intensity: i.height,
            ..Precursore::default()
        })
    }

    /// The total, the highest point and the kind of a spectrum with these points.
    pub(crate) fn of(points: &Points) -> Scan {
        Scan {
            level: 1,
            total: points.1.iter().map(|v| f64::from(*v)).sum(),
            top: f64::from(points.1.iter().copied().fold(0.0, f32::max)),
            profile: super::looks_profile(&points.0, &points.1),
            ..Scan::default()
        }
    }
}

/// What the file says of a whole sample.
#[derive(Debug, Clone, Default)]
pub(crate) struct About {
    /// ISO 8601.
    pub(crate) acquired: Option<String>,
    pub(crate) maker: Option<String>,
    pub(crate) model: Option<String>,
    pub(crate) sample: Option<String>,
    /// ("source" | "analyzer" | "detector", accession, name).
    pub(crate) components: Vec<(String, String, String)>,
    /// (accession, name) of the source file, when its ending names another format.
    pub(crate) source: Vec<(String, String)>,
    /// (name in the file, value, does it name a person or a place).
    pub(crate) fields: Vec<(String, String, bool)>,
    /// The file of the settings or of the list of the scans ends before its end (`SETTINGS_CUT`).
    pub(crate) cut: bool,
}

/// One sample of the file.
#[derive(Default)]
pub(crate) struct One {
    /// `None` takes the name of the file.
    pub(crate) name: Option<String>,
    pub(crate) scans: Vec<Scan>,
    /// Traces of the file itself; without one of its own, a sample with scans gets their total and highest point.
    pub(crate) traces: Vec<Chromatogram>,
    pub(crate) dad: Option<DadData>,
    /// Scans, rows of the diode array or traces the file declares and does not hold.
    pub(crate) lost: usize,
    pub(crate) about: About,
}

pub(crate) struct Run {
    pub(crate) id: &'static str,
    pub(crate) not_carried: &'static [(&'static str, &'static str)],
    pub(crate) file: Member,
    pub(crate) samples: Vec<One>,
    pub(crate) layout: Box<dyn Layout>,
}

/// The diode array of these rows (minutes, values by wavelength) and its total as a trace. `unit` empty: the file does not say what the values are.
pub(crate) fn detector(
    mut waves: Vec<f64>,
    rows: Vec<(f64, Vec<f64>)>,
    (scale, unit): (f64, &str),
) -> Option<(Chromatogram, DadData)> {
    let down = waves.first() > waves.last();
    if down {
        waves.reverse();
    }
    let (start, stop) = (*waves.first()?, *waves.last()?);
    let (mut time, mut total, mut matrix) = (Vec::new(), Vec::new(), Vec::new());
    for (minutes, mut row) in rows {
        if down {
            row.reverse();
        }
        time.push(minutes);
        total.push(row.iter().sum::<f64>() * scale);
        matrix.extend(row.iter().map(|v| (v * scale) as f32));
    }
    let trace = Chromatogram {
        index: 0,
        id: "DAD TWC".into(),
        kind: ChromKind::Pda,
        q1: None,
        q3: None,
        unit: unit.into(),
        time: time.clone(),
        intensity: total.clone(),
    };
    let dad = DadData {
        duration_min: time.last().copied().unwrap_or(0.0),
        time_min: time,
        twc_mau: total,
        wl_start_nm: start,
        wl_stop_nm: stop,
        wl_step_nm: (stop - start) / (waves.len().max(2) - 1) as f64,
        wavelengths_nm: waves,
        matrix_mau: matrix,
    };
    Some((trace, dad))
}

/// The name of a member without its folders but its `.d`, and the name of the run: that of the folder, or of the file.
fn run_of(name: &str) -> (&str, &str) {
    let file = base(name);
    let dirs = name[..name.len() - file.len()].trim_end_matches(['/', '\\']);
    let dir = base(dirs);
    if dir.to_ascii_lowercase().ends_with(".d") {
        (&name[dirs.len() - dir.len()..], dir)
    } else {
        (file, file)
    }
}

/// The name of a member without its folders.
pub(crate) fn base(name: &str) -> &str {
    name.rsplit(['/', '\\']).next().unwrap_or(name)
}

impl One {
    /// The total and the highest point of the scans as the first traces, when the file has no total of its own; the traces get their numbers.
    fn complete(&mut self) {
        if self.scans.iter().any(|s| s.time.is_some())
            && !self.traces.iter().any(|t| t.kind == ChromKind::Tic)
        {
            let made = |(id, kind, y): (&str, ChromKind, fn(&Scan) -> f64)| {
                // Missing times give no point on the time axis. A recorded zero is valid.
                let (time, intensity) = self
                    .scans
                    .iter()
                    .filter_map(|s| s.time.map(|t| (t, y(s))))
                    .unzip();
                Chromatogram {
                    index: 0,
                    id: id.into(),
                    kind,
                    q1: None,
                    q3: None,
                    unit: COUNTS.into(),
                    time,
                    intensity,
                }
            };
            let mut own: Vec<Chromatogram> = vec![
                made(("TIC", ChromKind::Tic, |s| s.total)),
                made(("BPC", ChromKind::Bpc, |s| s.top)),
            ];
            own.append(&mut self.traces);
            self.traces = own;
        }
        for (k, t) in self.traces.iter_mut().enumerate() {
            t.index = k;
        }
    }

    fn index(&self) -> Vec<ScanEntry> {
        let scans = self.scans.iter().enumerate();
        let entry = |(k, s): (usize, &Scan)| ScanEntry {
            id: format!("scan={}", k + 1),
            rt: s.time.unwrap_or(0.0),
            livello: s.level,
            polarita: s.polarity,
            tic: s.total,
            base_peak: Some(s.top),
            filtro: s.filter.clone(),
            precursore: s.precursor,
            position: None,
        };
        scans.map(entry).collect()
    }

    fn untimed(&self) -> bool {
        !self.scans.is_empty() && self.scans.iter().all(|s| s.time.is_none())
    }
}

impl Run {
    pub(crate) fn boxed(mut self) -> Box<dyn Reader> {
        for s in &mut self.samples {
            s.complete();
            if self.layout.uncalibrated() > 0 {
                s.lost += std::mem::take(&mut s.scans).len();
            }
        }
        let (_, file) = run_of(&self.file.name);
        let all = self.samples.iter().enumerate();
        Box::new(Open {
            index: self.samples.iter().map(One::index).collect(),
            samples: all
                .map(|(id, s)| Sample {
                    id: id as u32,
                    name: s.name.clone().unwrap_or_else(|| file.to_string()),
                    scansioni: s.scans.len(),
                    size: None,
                })
                .collect(),
            last: 0,
            sha1: None,
            run: self,
        })
    }
}

struct Open {
    run: Run,
    index: Vec<Vec<ScanEntry>>,
    samples: Vec<Sample>,
    /// The sample of the last spectrum read: `extra_mzml` is not told which one it is.
    last: usize,
    sha1: Option<Option<String>>,
}

impl Open {
    fn one(&self, c: usize) -> Result<&One> {
        let s = self.run.samples.get(c);
        s.ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn at(&self, c: usize, k: usize) -> Result<&Scan> {
        let s = self.one(c)?.scans.get(k);
        s.ok_or_else(|| Error::new("error.badIndex").with("k", k))
    }

    fn sum(&mut self) -> Option<String> {
        let (m, layout) = (&mut self.run.file, &mut self.run.layout);
        let sum = self.sha1.get_or_insert_with(|| {
            let known = m.sha1.clone().or_else(|| layout.sha1());
            known.or_else(|| method::sha1_dyn(&mut *m.data, m.dim).ok())
        });
        sum.clone()
    }

    fn document(&mut self, c: usize) -> Result<String> {
        let files = vec![SrcFile {
            sha1: self.sum(),
            name: self.run.file.name.clone(),
            bytes: self.run.file.dim,
        }];
        let (format, a) = (self.run.id, &self.one(c)?.about);
        let src = Source {
            format,
            files,
            sample: (self.samples.len() > 1).then_some(c as u32),
        };
        let fields = a.fields.iter().filter_map(|(name, value, personal)| {
            let f = MethodField::new(&format!("{format}:field"), name, value);
            if *personal { f.id() } else { f }.json()
        });
        let of = |t: &Option<String>| t.as_deref().and_then(text);
        let doc = obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            ("origin", method::origin(&src, a.acquired.as_deref())),
            ("sample", obj(vec![("name", of(&a.sample))])),
            (
                "instrument",
                obj(vec![
                    ("manufacturer", of(&a.maker)),
                    ("model", of(&a.model)),
                ]),
            ),
            ("fields", Some(V::Arr(fields.collect()))),
        ]);
        Ok(doc.map_or_else(String::new, |d| d.json()))
    }
}

impl Reader for Open {
    fn format(&self) -> Format {
        Format::Altro(self.run.id)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        self.run.not_carried
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn missing(&mut self, c: usize) -> usize {
        self.losses(c).map_or(0, |l| l.lost())
    }

    /// A spectrum cut inside its points keeps those before: it counts as declared and not read.
    fn losses(&mut self, c: usize) -> Result<Losses> {
        let s = self.one(c)?;
        if self.run.layout.uncalibrated() > 0 {
            return Ok(Losses::of(s.lost, 0, NO_CALIBRATION));
        }
        if s.scans.is_empty() && !s.traces.is_empty() {
            // the file has traces alone: what is cut is theirs, no spectrum is missing
            return Ok(Losses::complete(0)
                .with_cut_end(s.lost > 0)
                .with_traces(self.run.layout.damaged_traces().saturating_sub(1)));
        }
        let all = s.scans.len() + s.lost;
        // Count each incomplete spectrum once. A cut file still needs its truncation warning.
        let mut incomplete = s.lost;
        let mut truncated = s.lost > 0;
        let mut unread = false;
        for scan in &s.scans {
            incomplete += usize::from(scan.partial || scan.invalid_peak || scan.unread_line);
            truncated |= scan.partial;
            unread |= scan.unread_line;
        }
        let cause = if truncated {
            TRUNCATED
        } else if unread {
            UNREAD_LINES
        } else {
            INVALID_PEAK
        };
        Ok(Losses::of(all, all - incomplete, cause)
            .with_settings_cut(s.about.cut)
            .with_no_times(s.untimed()))
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        Ok(&self.index[c])
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        let s = self.at(c, k)?.clone();
        self.last = c;
        let (mz, intensity) = self.run.layout.points(&mut *self.run.file.data, c, k)?;
        if self.run.layout.short() {
            self.run.samples[c].scans[k].partial = true;
        }
        Ok(Spectrum {
            index: k,
            id: self.index[c][k].id.clone(),
            level: s.level,
            rt: s.time.unwrap_or(0.0),
            polarity: s.polarity,
            profile: s.profile,
            filter: s.filter,
            precursor: s.precursor,
            mz,
            intensity,
            wide: None,
        })
    }

    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        let fields = self.at(c, k)?.fields.iter();
        Ok(fields
            .map(|(name, value)| Field {
                name: name.clone(),
                valore: value.clone(),
                unita: None,
                cv: None,
            })
            .collect())
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        let traces = self.one(c)?.traces.iter();
        Ok(traces
            .map(|t| ChromatogramEntry {
                id: t.id.clone(),
                tipo: t.kind,
                unita: t.unit.clone(),
                terms: Default::default(),
            })
            .collect())
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        let found = self.one(c)?.traces.iter().find(|t| t.id == id);
        found
            .cloned()
            .ok_or_else(|| Error::new("err.channel.unknown").with("id", id))
    }

    fn dad_data(&mut self, c: usize) -> Result<Option<DadData>> {
        Ok(self.one(c)?.dad.clone())
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.document(c)
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        let (sum, document) = (self.sum(), self.document(c)?);
        let (source, name) = run_of(&self.run.file.name);
        let a = &self.run.samples[c].about;
        let model = a.model.as_ref();
        Ok(Some(Header {
            run: match self.samples.len() {
                1 => name.rsplit_once('.').map_or(name, |(s, _)| s),
                _ => &self.samples[c].name,
            }
            .into(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            instrument: model.map(|m| ("MS:1000031".to_string(), m.clone())),
            acquired: a.acquired.clone(),
            components: a.components.clone(),
            source_cv: a.source.clone(),
            sources: vec![source.replace('\\', "/")],
            source_sha1: sum.into_iter().collect(),
            run_params: vec![(method::USERPARAM.to_string(), document)],
            ..Header::default()
        }))
    }

    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        let sample = self.run.samples.get(self.last);
        let own = sample.and_then(|o| o.scans.get(s.index));
        SpectrumExtra {
            params: own.map_or_else(Vec::new, |s| s.fields.clone()),
            precursors: own.and_then(Scan::chain).into_iter().collect(),
            tic: own.filter(|s| s.stated).map(|s| s.total),
            untimed: own.is_some_and(|scan| scan.time.is_none()),
            ..SpectrumExtra::default()
        }
    }
}
