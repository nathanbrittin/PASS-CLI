//! A run with ion traces and no spectra: what the isotope-ratio and the ICP sector instruments write (`isodat`, `element`). The format module fills a `TraceRun`,
//! this file is its `Reader`: one chromatogram per trace, `method/1` with what the file says, the header of the mzML.

use mzlab_core::error::{Error, Result};
use mzlab_core::method::{self, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field as MethodField;
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlsrm::ChromTerms;
use mzlab_core::mzmlwrite::Header;
use mzlab_core::readers::{
    ChromatogramEntry, Field, Format, Limits, Losses, Member, Reader, Sample, ScanEntry, TRUNCATED,
};

/// One trace: a collector (isotope ratios) or a mass read by one detector (ICP).
pub struct Trace {
    /// m/z the collector or the magnet was set to; `None` when the file does not say it (its labels were cut away).
    pub mz: Option<f64>,
    /// What tells it from another trace of the same mass: the gas, `standard` or `sample`, the detector.
    pub name: String,
    /// The abscissa is not a time: the trace is then no ion chromatogram, and its name says what it is.
    pub not_time: bool,
    pub unit: &'static str,
    /// Seconds spent on the mass at each point.
    pub dwell: Option<f64>,
    /// Minutes, or the abscissa of `not_time`.
    pub time: Vec<f64>,
    pub y: Vec<f64>,
}

/// All a format module has to say of a file.
#[derive(Default)]
pub struct TraceRun {
    pub traces: Vec<Trace>,
    /// Traces that are not whole, or parts of the file that are missing.
    pub lost: usize,
    /// ISO 8601, when the acquisition started.
    pub acquired: Option<String>,
    /// Name the analyst gave the sample.
    pub sample: Option<String>,
    /// Maker, model.
    pub instrument: (&'static str, Option<String>),
    /// PSI-MS term of the instrument.
    pub term: Option<(&'static str, &'static str)>,
    /// `source`, `analyzer`, `detector`: accession and name.
    pub components: Vec<(&'static str, &'static str, &'static str)>,
    pub fields: Vec<MethodField>,
    /// (key, place) of the `warnings` of `method/1`.
    pub warnings: Vec<(&'static str, String)>,
    pub gaps: &'static [(&'static str, &'static str)],
}

/// The bytes of the whole file, within the limits.
pub fn whole(m: &mut Member, limits: &Limits) -> Result<Vec<u8>> {
    limits.fits(m.dim)?;
    let mut b = vec![0; m.dim as usize];
    m.data.read_at(0, &mut b)?;
    Ok(b)
}

/// `t` seconds after 1970 as an ISO 8601 time in UTC.
pub fn iso(t: u32) -> String {
    let (day, s) = (i64::from(t / 86_400), t % 86_400);
    // days to a civil date, on years that start in March
    let z = day + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = yoe + era * 400 + i64::from(month <= 2);
    format!(
        "{year:04}-{month:02}-{:02}T{:02}:{:02}:{:02}Z",
        doy - (153 * mp + 2) / 5 + 1,
        s / 3_600,
        s / 60 % 60,
        s % 60
    )
}

pub struct TraceReader {
    id: &'static str,
    file: Member,
    run: TraceRun,
    /// The id of each trace: what msconvert writes for a monitored ion.
    ids: Vec<String>,
    samples: Vec<Sample>,
    sha1: Option<Option<String>>,
}

/// The id of a trace: the words msconvert gives a monitored ion (`Q1=`, `name=`), which every page of the program reads back from the mzML.
fn id_of(k: usize, t: &Trace) -> String {
    if t.not_time {
        return t.name.clone();
    }
    let ion = match t.mz {
        Some(m) => format!("Q1={m}"),
        None => format!("transition={k}"),
    };
    format!("SIM SIC {ion} name={}", t.name)
}

impl TraceReader {
    pub fn new(id: &'static str, file: Member, run: TraceRun) -> TraceReader {
        let name = file.name.rsplit(['/', '\\']).next().unwrap_or(&file.name);
        let samples = vec![Sample {
            id: 0,
            name: name.to_string(),
            scansioni: 0,
            size: None,
        }];
        let mut ids: Vec<String> = Vec::new();
        for (k, t) in run.traces.iter().enumerate() {
            let one = id_of(k, t);
            let again = (2..).map(|n| format!("{one} ({n})"));
            let free = std::iter::once(one.clone())
                .chain(again)
                .find(|i| !ids.contains(i));
            ids.push(free.unwrap_or(one));
        }
        TraceReader {
            id,
            file,
            run,
            ids,
            samples,
            sha1: None,
        }
    }

    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn files(&mut self) -> Vec<SrcFile> {
        let m = &mut self.file;
        let sum = self.sha1.get_or_insert_with(|| {
            let known = m.sha1.clone();
            known.or_else(|| method::sha1_dyn(&mut *m.data, m.dim).ok())
        });
        vec![SrcFile {
            name: m.name.clone(),
            sha1: sum.clone(),
            bytes: m.dim,
        }]
    }

    fn document(&mut self) -> String {
        let src = Source {
            format: self.id,
            files: self.files(),
            sample: None,
        };
        let r = &self.run;
        let warn = |(key, place): &(&'static str, String)| {
            obj(vec![("key", Some(V::s(*key))), ("place", text(place))])
        };
        let doc = obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            ("origin", method::origin(&src, r.acquired.as_deref())),
            (
                "sample",
                obj(vec![("name", r.sample.as_deref().and_then(text))]),
            ),
            (
                "instrument",
                obj(vec![
                    ("manufacturer", text(r.instrument.0)),
                    ("model", r.instrument.1.as_deref().and_then(text)),
                ]),
            ),
            (
                "fields",
                Some(V::Arr(
                    r.fields.iter().filter_map(MethodField::json).collect(),
                )),
            ),
            (
                "warnings",
                Some(V::Arr(r.warnings.iter().filter_map(warn).collect())),
            ),
        ]);
        doc.map_or_else(String::new, |d| d.json())
    }

    fn kind(t: &Trace) -> ChromKind {
        if t.not_time {
            ChromKind::Analog
        } else {
            ChromKind::Sic
        }
    }
}

fn no_scan(k: usize) -> Error {
    Error::new("error.badIndex").with("k", k)
}

impl Reader for TraceReader {
    fn format(&self) -> Format {
        Format::Altro(self.id)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        self.run.gaps
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    /// No spectra: a file that ends before its end, or with a damaged part, counts the traces it shortens.
    fn losses(&mut self, c: usize) -> Result<Losses> {
        self.one(c)?;
        Ok(Losses {
            cause: if self.run.lost > 0 { TRUNCATED } else { "" },
            traces: self.run.lost,
            ..Losses::complete(0)
        })
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        Ok(&[])
    }

    fn scan(&mut self, _c: usize, k: usize) -> Result<Spectrum> {
        Err(no_scan(k))
    }

    fn scan_header(&mut self, _c: usize, k: usize) -> Result<Vec<Field>> {
        Err(no_scan(k))
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.one(c)?;
        let entry = |(id, t): (&String, &Trace)| ChromatogramEntry {
            id: id.clone(),
            tipo: Self::kind(t),
            unita: t.unit.into(),
            terms: ChromTerms {
                dwell: t.dwell,
                ..ChromTerms::default()
            },
        };
        Ok(self.ids.iter().zip(&self.run.traces).map(entry).collect())
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        let k = self
            .ids
            .iter()
            .position(|i| i == id)
            .ok_or_else(|| Error::new("err.channel.unknown").with("id", id))?;
        let t = &self.run.traces[k];
        Ok(Chromatogram {
            index: k,
            id: id.into(),
            kind: Self::kind(t),
            q1: t.mz.filter(|_| !t.not_time),
            q3: None,
            unit: t.unit.into(),
            time: t.time.clone(),
            intensity: t.y.clone(),
        })
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.one(c)?;
        Ok(self.document())
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.one(c)?;
        let files = self.files();
        let document = self.document();
        let r = &self.run;
        let mut h = Header {
            run: self.samples[0].name.clone(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            instrument: r.term.map(|(a, n)| (a.into(), n.into())),
            acquired: r.acquired.clone(),
            sources: files.iter().map(|f| f.name.clone()).collect(),
            source_sha1: files.into_iter().filter_map(|f| f.sha1).collect(),
            components: (r.components.iter())
                .map(|(k, a, n)| (k.to_string(), a.to_string(), n.to_string()))
                .collect(),
            no_ms1: true,
            ..Header::default()
        };
        h.run_params.push((method::USERPARAM.to_string(), document));
        Ok(Some(h))
    }
}

#[cfg(test)]
mod tests {
    use super::iso;

    #[test]
    fn seconds_become_a_date() {
        assert_eq!(iso(0), "1970-01-01T00:00:00Z");
        assert_eq!(iso(951_782_400), "2000-02-29T00:00:00Z");
        assert_eq!(iso(1_704_067_199), "2023-12-31T23:59:59Z");
    }
}
