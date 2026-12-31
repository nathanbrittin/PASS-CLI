// The index guard of `readers_finite::Finished`: a row with a NaN RT or TIC among usable rows is kept and counted, not a refusal of the file.
use super::*;
use crate::mzml::ChromKind;

/// What a trace of `Fake` gives: its intensity, or the key of its error.
type FakeTrace = (&'static str, std::result::Result<f64, &'static str>);

struct Fake(Vec<Sample>, Vec<ScanEntry>, Vec<FakeTrace>);

impl Reader for Fake {
    fn format(&self) -> Format {
        Format::Altro("finto")
    }
    fn samples(&self) -> &[Sample] {
        &self.0
    }
    fn index(&mut self, _: usize) -> Result<&[ScanEntry]> {
        Ok(&self.1)
    }
    fn scan(&mut self, _: usize, k: usize) -> Result<Spectrum> {
        Ok(Spectrum {
            index: k,
            id: format!("scan={k}"),
            level: 1,
            rt: 0.5,
            polarity: 1,
            profile: false,
            filter: "f".into(),
            precursor: None,
            mz: vec![100.0, 200.0],
            intensity: vec![1.5, 2.5],
            wide: None,
        })
    }
    fn scan_header(&mut self, _: usize, _: usize) -> Result<Vec<Field>> {
        Ok(Vec::new())
    }
    fn chromatograms(&mut self, _: usize) -> Result<Vec<ChromatogramEntry>> {
        let entry = |t: &FakeTrace| ChromatogramEntry {
            id: t.0.into(),
            tipo: ChromKind::Tic,
            unita: "u".into(),
            terms: Default::default(),
        };
        Ok(self.2.iter().map(entry).collect())
    }
    fn chromatogram(&mut self, _: usize, id: &str) -> Result<Chromatogram> {
        let found = self.2.iter().find(|t| t.0 == id).expect("a trace").1;
        Ok(Chromatogram {
            index: 0,
            id: id.into(),
            kind: ChromKind::Tic,
            q1: None,
            q3: None,
            unit: "u".into(),
            time: vec![0.5],
            intensity: vec![found.map_err(Error::new)?],
        })
    }
    fn method(&mut self, _: usize) -> Result<String> {
        Ok("{}".into())
    }
}

fn row(k: usize, rt: f64, tic: f64) -> ScanEntry {
    ScanEntry {
        id: format!("scan={k}"),
        rt,
        livello: 1,
        polarita: 1,
        tic,
        base_peak: None,
        filtro: "f".into(),
        precursore: None,
        position: None,
    }
}

fn guard(rows: Vec<ScanEntry>) -> Finished {
    guard_with(rows, Vec::new())
}

fn guard_with(rows: Vec<ScanEntry>, traces: Vec<FakeTrace>) -> Finished {
    let n = rows.len();
    let sample = Sample {
        id: 1,
        name: "a".into(),
        scansioni: n,
        size: None,
    };
    Finished::new(Box::new(Fake(vec![sample], rows, traces)))
}

#[test]
fn one_bad_row_is_kept_without_tic_and_counted_the_others_are_read() {
    let mut g = guard(vec![
        row(0, 0.1, 5.0),
        row(1, f64::NAN, 6.0),
        row(2, 0.3, f64::INFINITY),
        row(3, 0.4, 8.0),
    ]);
    let rows = g.index(0).unwrap().to_vec();
    assert_eq!(rows.len(), 4);
    // the row of a NaN RT takes the RT before it, the infinite TIC becomes 0; the good rows are as they were
    assert_eq!((rows[1].rt, rows[1].tic), (0.1, 6.0));
    assert_eq!((rows[2].rt, rows[2].tic), (0.3, 0.0));
    assert_eq!((rows[0].rt, rows[3].tic), (0.1, 8.0));
    // their scans are not read, the others are
    assert_eq!(g.scan(0, 1).unwrap_err().key, "err.file.nonFinite");
    assert_eq!(g.scan(0, 2).unwrap_err().key, "err.file.nonFinite");
    assert!(g.scan(0, 0).is_ok() && g.scan(0, 3).is_ok());
    // and the read says so: 2 of 4 not read, cause warn.file.damaged
    let l = g.losses(0).unwrap();
    assert_eq!((l.declared, l.read, l.cause), (4, 2, SPECTRUM_DAMAGED));
    // asked again, the same rows
    assert_eq!(g.index(0).unwrap(), rows.as_slice());
}

#[test]
fn an_index_with_no_usable_row_is_still_refused() {
    let mut g = guard(vec![row(0, f64::NAN, 1.0), row(1, 0.2, f64::NAN)]);
    assert_eq!(g.index(0).unwrap_err().key, "err.file.nonFinite");
    // a clean index is untouched
    let mut ok = guard(vec![row(0, 0.1, 1.0), row(1, 0.2, 2.0)]);
    assert_eq!(ok.index(0).unwrap().len(), 2);
    assert_eq!(ok.losses(0).unwrap().read, 2);
}

const TRACES: [FakeTrace; 4] = [
    ("sound", Ok(3.0)),
    ("cut", Err("err.file.mzmlLengths")),
    ("junk", Ok(f64::NAN)),
    ("last", Ok(4.0)),
];

fn written(g: &mut Finished) -> Result<String> {
    let mut o = Vec::new();
    crate::readers_mzml::write(g, 0, &mut o, &mut |_, _| {})?;
    Ok(String::from_utf8(o).unwrap())
}

#[test]
fn a_damaged_trace_is_left_out_and_counted_once_the_rest_is_written() {
    let mut g = guard_with(vec![row(0, 0.1, 5.0), row(1, 0.2, 6.0)], TRACES.to_vec());
    assert!(!g.losses(0).unwrap().partial());
    assert_eq!(
        crate::mzidx_reader::chromatograms_written(&mut g, 0).unwrap(),
        2
    );
    let text = written(&mut g).unwrap();
    assert_eq!(text.matches("<spectrum ").count(), 2);
    assert_eq!(text.matches("<chromatogram ").count(), 2);
    assert!(text.contains("index=\"1\" id=\"last\""), "{text}");
    // read twice, counted once
    let l = g.losses(0).unwrap();
    assert_eq!((l.lost(), l.traces, l.cause), (0, 2, SPECTRUM_DAMAGED));
    assert!(l.partial());
}

#[test]
fn a_sample_with_nothing_but_damaged_traces_is_refused_with_the_first_cause() {
    let mut g = guard_with(Vec::new(), TRACES[1..3].to_vec());
    assert_eq!(written(&mut g).unwrap_err().key, "err.file.mzmlLengths");
    // one sound trace is something to write
    let mut g = guard_with(Vec::new(), TRACES[..2].to_vec());
    assert_eq!(
        written(&mut g).unwrap().matches("<chromatogram ").count(),
        1
    );
}

#[test]
fn an_error_that_is_not_of_the_file_still_stops_the_read() {
    for key in ["error.memoryBudget", "err.load.cancelled"] {
        let mut g = guard_with(
            vec![row(0, 0.1, 5.0)],
            vec![("a", Ok(1.0)), ("b", Err(key))],
        );
        assert_eq!(written(&mut g).unwrap_err().key, key);
        assert!(!g.losses(0).unwrap().partial());
    }
}
