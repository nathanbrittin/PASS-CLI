// The tests of srm.rs (a reader that is not one: `Finto`).
use super::*;
use mzlab_core::error::Error;

struct Fake {
    campioni: Vec<Sample>,
    indice: Vec<ScanEntry>,
    metodo: String,
    /// Added to the product m/z of the scans from the third on.
    shift: f64,
    /// The scan that counted nothing.
    silent: Option<usize>,
}

fn entry(k: usize, rt: f64, filter: &str, q1: f64) -> ScanEntry {
    ScanEntry {
        id: format!("scan={k}"),
        rt,
        livello: 2,
        polarita: 1,
        tic: 0.0,
        base_peak: None,
        filtro: filter.into(),
        precursore: Some(q1),
        position: None,
    }
}

impl Reader for Fake {
    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        &[("campo finto", "motivo finto")]
    }
    fn format(&self) -> Format {
        Format::Altro("finto")
    }
    fn samples(&self) -> &[Sample] {
        &self.campioni
    }
    fn index(&mut self, _: usize) -> Result<&[ScanEntry]> {
        Ok(&self.indice)
    }
    fn scan(&mut self, _: usize, k: usize) -> Result<Spectrum> {
        // Even scans: precursor 300 with products 100 and 150; odd ones: precursor 400 with product 200.
        let d = if k >= 2 { self.shift } else { 0.0 };
        let (mz, y): (Vec<f64>, Vec<f32>) = if k.is_multiple_of(2) {
            (vec![100.0 + d, 150.001 + d], vec![10.0 + k as f32, 5.0])
        } else {
            (vec![200.0], vec![7.0])
        };
        let (mz, y) = if self.silent == Some(k) {
            (vec![], vec![])
        } else {
            (mz, y)
        };
        let r = &self.indice[k];
        Ok(Spectrum {
            index: k,
            id: r.id.clone(),
            level: 2,
            rt: r.rt,
            polarity: 1,
            profile: false,
            filter: r.filtro.clone(),
            precursor: r.precursore,
            mz,
            intensity: y,
            wide: None,
        })
    }
    fn scan_header(&mut self, _: usize, _: usize) -> Result<Vec<Field>> {
        Ok(vec![])
    }
    fn chromatograms(&mut self, _: usize) -> Result<Vec<ChromatogramEntry>> {
        Ok(vec![])
    }
    fn chromatogram(&mut self, _: usize, _: &str) -> Result<Chromatogram> {
        Err(Error::new("error.badIndex"))
    }
    fn method(&mut self, _: usize) -> Result<String> {
        Ok(self.metodo.clone())
    }
    fn scan_profile(&mut self, c: usize, k: usize) -> Result<Option<Spectrum>> {
        let mut s = self.scan(c, k)?;
        s.profile = true;
        Ok(Some(s))
    }
    fn table_header(&mut self, _: usize) -> Result<Option<Header>> {
        Ok(Some(Header {
            run: "leggera".into(),
            ..Header::default()
        }))
    }
}

fn fake(filter: &str) -> SrmFromScans {
    fake_with(filter, 1, "")
}

/// Four scans with `filtro` and polarity `pol`; `metodo` is the `method/1` document the reader gives.
fn fake_with(filter: &str, pol: i8, method: &str) -> SrmFromScans {
    shifted(filter, pol, method, 0.0)
}

fn shifted(filter: &str, pol: i8, method: &str, shift: f64) -> SrmFromScans {
    SrmFromScans::new(Box::new(four_scans(filter, pol, method, shift)))
}

fn four_scans(filter: &str, pol: i8, method: &str, shift: f64) -> Fake {
    let index = (0..4)
        .map(|k| {
            let mut v = entry(
                k,
                k as f64 * 0.1,
                filter,
                if k.is_multiple_of(2) { 300.0 } else { 400.0 },
            );
            v.polarita = pol;
            v
        })
        .collect();
    Fake {
        campioni: vec![Sample {
            id: 1,
            name: "a".into(),
            scansioni: 4,
            size: None,
        }],
        indice: index,
        metodo: method.into(),
        shift,
        silent: None,
    }
}

#[test]
fn one_trace_per_transition() {
    let mut l = fake("+ c SRM ms2 300.0@cid25.0 [100.0-100.0]");
    let v = l.chromatograms(0).unwrap();
    let ids: Vec<&str> = v.iter().map(|c| c.id.as_str()).collect();
    assert_eq!(
        ids,
        [
            "SRM SIC Q1=300 Q3=100 ce=25 polarity=positive",
            "SRM SIC Q1=300 Q3=150.001 ce=25 polarity=positive",
            "SRM SIC Q1=400 Q3=200 ce=25 polarity=positive"
        ]
    );
    assert!(v.iter().all(|c| c.tipo == ChromKind::Srm));
    let t = l
        .chromatogram(0, "SRM SIC Q1=300 Q3=100 ce=25 polarity=positive")
        .unwrap();
    assert_eq!(t.time, [0.0, 0.2]);
    assert_eq!(t.intensity, [10.0, 12.0]);
    assert_eq!((t.q1, t.q3), (Some(300.0), Some(100.0)));
    let (q1, q3, ce, _) = mzlab_core::mzmlhead::srm_id(&t.id);
    assert_eq!((q1, q3, ce), (Some(300.0), Some(100.0), Some(25.0)));
}

/// Two products of one precursor 0.001 apart are two transitions of the method and stay two traces; the noise of an m/z stored as f32 does not split one.
#[test]
fn a_scan_that_counted_nothing_is_a_zero() {
    let filter = "+ c SRM ms2 300.0@cid25.0 [99.999-100.001, 149.999-150.001]";
    for silent in [0, 2] {
        let mut fake = four_scans(filter, 1, "", 0.0);
        fake.silent = Some(silent);
        let mut l = SrmFromScans::new(Box::new(fake));
        for id in l.chromatograms(0).unwrap() {
            let c = l.chromatogram(0, &id.id).unwrap();
            if c.q1 == Some(300.0) {
                assert_eq!(c.time, [0.0, 0.2], "{}", c.id);
                assert_eq!(c.intensity[silent / 2], 0.0, "{}", c.id);
                assert!(c.intensity[1 - silent / 2] > 0.0, "{}", c.id);
            } else {
                assert!(c.intensity.iter().all(|y| *y > 0.0), "{}", c.id);
            }
        }
    }
}

/// An older TSQ scans a window of 1 m/z and writes the m/z it measured, another one in each scan: the window names the trace.
#[test]
fn a_wide_window_is_one_trace_wherever_its_point_falls() {
    let filter = "- c ESI SRM ms2 300.000 [99.500-100.500, 149.500-150.500]";
    let mut l = shifted(filter, -1, "", 0.237);
    let ids: Vec<String> = l
        .chromatograms(0)
        .unwrap()
        .iter()
        .map(|c| c.id.clone())
        .collect();
    let id = "SRM SIC Q1=300 Q3=100 polarity=negative";
    assert_eq!(ids[..2], [id, "SRM SIC Q1=300 Q3=150 polarity=negative"]);
    let c = l.chromatogram(0, id).unwrap();
    assert_eq!((c.time, c.intensity), (vec![0.0, 0.2], vec![10.0, 12.0]));

    // a point outside every window is not of the transition, and a scan with none is a zero
    for shift in [0.8, 700.0] {
        let mut l = shifted(filter, -1, "", shift);
        let c = l.chromatogram(0, id).unwrap();
        assert_eq!((c.time, c.intensity), (vec![0.0, 0.2], vec![10.0, 0.0]));
    }
}

#[test]
fn products_one_thousandth_apart_are_two_traces() {
    let ids = |shift: f64| -> Vec<String> {
        let mut l = shifted("+ c SRM ms2 300.0 [100.0-100.0]", 1, "", shift);
        let v = l.chromatograms(0).unwrap();
        v.iter().map(|c| c.id.clone()).collect()
    };
    assert_eq!(
        ids(0.001),
        [
            "SRM SIC Q1=300 Q3=100 polarity=positive",
            "SRM SIC Q1=300 Q3=150.001 polarity=positive",
            "SRM SIC Q1=400 Q3=200 polarity=positive",
            "SRM SIC Q1=300 Q3=100.001 polarity=positive",
            "SRM SIC Q1=300 Q3=150.002 polarity=positive"
        ]
    );
    assert_eq!(ids(0.000_002).len(), 3);
}

/// A TSQ filter as the vendor writes it: no collision energy in it, the product window in brackets.
const TSQ_FILTER: &str = "+ c ESI SRM ms2 300.000 [100.000-100.000, 150.000-150.002]";

const TSQ_METHOD: &str = r#"{"ms":{"periods":[{"experiments":[{"transitions":[
{"q1":300,"q3":100,"ce_eV":18.5,"polarity":"negative"},
{"q1":300,"q3":150.001,"ce_eV":30,"polarity":"negative"},
{"q1":400,"q3":200,"ce_eV":22,"polarity":"negative"}]}]}]}}"#;

#[test]
fn a_tsq_filter_without_ce_takes_ce_and_polarity_from_the_method() {
    let mut l = fake_with(TSQ_FILTER, 1, TSQ_METHOD);
    let ids: Vec<String> = l
        .chromatograms(0)
        .unwrap()
        .into_iter()
        .map(|c| c.id)
        .collect();
    assert_eq!(
        ids,
        [
            "SRM SIC Q1=300 Q3=100 ce=18.5 polarity=negative",
            "SRM SIC Q1=300 Q3=150.001 ce=30 polarity=negative",
            "SRM SIC Q1=400 Q3=200 ce=22 polarity=negative"
        ]
    );
}

#[test]
fn a_tsq_filter_without_method_does_not_invent_the_ce() {
    let mut l = fake_with(TSQ_FILTER, 1, "");
    let ids: Vec<String> = l
        .chromatograms(0)
        .unwrap()
        .into_iter()
        .map(|c| c.id)
        .collect();
    assert_eq!(ids[0], "SRM SIC Q1=300 Q3=100 polarity=positive");
    let mut l = fake_with(TSQ_FILTER, -1, "not json");
    assert_eq!(
        l.chromatograms(0).unwrap()[0].id,
        "SRM SIC Q1=300 Q3=100 polarity=negative"
    );
}

#[test]
fn a_transition_duplicated_in_the_method_stays_as_the_scans() {
    let m = r#"{"ms":{"periods":[{"experiments":[{"transitions":[
{"q1":300,"q3":100,"ce_eV":10,"polarity":"positive"},
{"q1":300,"q3":100,"ce_eV":40,"polarity":"negative"}]}]}]}}"#;
    let mut l = fake_with(TSQ_FILTER, 1, m);
    assert_eq!(
        l.chromatograms(0).unwrap()[0].id,
        "SRM SIC Q1=300 Q3=100 polarity=positive"
    );
}

/// The same transition in two time windows of the method has one energy: both rows say it.
#[test]
fn a_transition_listed_twice_alike_takes_what_both_rows_say() {
    let m = r#"{"ms":{"periods":[{"experiments":[{"transitions":[
{"q1":300,"q3":100,"ce_eV":10,"polarity":"positive"},
{"q1":300,"q3":100,"ce_eV":10,"polarity":"positive"}]}]}]}}"#;
    let mut l = fake_with(TSQ_FILTER, 1, m);
    assert_eq!(
        l.chromatograms(0).unwrap()[0].id,
        "SRM SIC Q1=300 Q3=100 ce=10 polarity=positive"
    );
}

/// The compound of the method ends the id; rows of one transition that name two compounds name none, and the escapes of the document are undone.
#[test]
fn the_name_of_the_method_ends_the_id() {
    let m = r#"{"ms":{"periods":[{"experiments":[{"transitions":[
{"q1":300,"q3":100,"ce_eV":10,"name":"alpha \"A\" \u00e8\n1"},
{"q1":300,"q3":150.001,"ce_eV":10,"name":"beta"},
{"q1":300,"q3":150.001,"ce_eV":10,"name":"gamma"},
{"q1":400,"q3":200,"ce_eV":10}]}]}]}}"#;
    let ids: Vec<String> = fake_with(TSQ_FILTER, 1, m)
        .chromatograms(0)
        .unwrap()
        .into_iter()
        .map(|c| c.id)
        .collect();
    assert_eq!(
        ids,
        [
            "SRM SIC Q1=300 Q3=100 ce=10 polarity=positive name=alpha \"A\" è 1",
            "SRM SIC Q1=300 Q3=150.001 ce=10 polarity=positive",
            "SRM SIC Q1=400 Q3=200 ce=10 polarity=positive"
        ]
    );
}

/// A filter with its own energy still takes the name.
#[test]
fn a_filter_with_its_energy_takes_the_name_too() {
    let m = r#"{"ms":{"periods":[{"experiments":[{"transitions":[{"q1":300,"q3":100,"ce_eV":10,"name":"alpha"}]}]}]}}"#;
    let filter = "+ c ESI SRM ms2 300.000@cid25.00 [100.000-100.000, 150.000-150.002]";
    assert_eq!(
        fake_with(filter, 1, m).chromatograms(0).unwrap()[0].id,
        "SRM SIC Q1=300 Q3=100 ce=25 polarity=positive name=alpha"
    );
}

/// Transitions 0.001 apart, both in the method: each takes the energy of its own row.
#[test]
fn close_transitions_take_their_own_row() {
    let m = r#"{"ms":{"periods":[{"experiments":[{"transitions":[
{"q1":300,"q3":100,"ce_eV":10,"polarity":"positive"},
{"q1":300,"q3":100.001,"ce_eV":40,"polarity":"positive"}]}]}]}}"#;
    let mut l = shifted(TSQ_FILTER, 1, m, 0.001);
    let ids: Vec<String> = l
        .chromatograms(0)
        .unwrap()
        .into_iter()
        .map(|c| c.id)
        .collect();
    assert!(ids.contains(&"SRM SIC Q1=300 Q3=100 ce=10 polarity=positive".to_string()));
    assert!(ids.contains(&"SRM SIC Q1=300 Q3=100.001 ce=40 polarity=positive".to_string()));
}

#[test]
fn a_q1_held_in_single_precision_prints_as_written() {
    assert_eq!(as_written(f64::from(123.456_f32)), 123.456);
    assert_eq!(as_written(123.456), 123.456);
    assert_eq!(as_written(300.0), 300.0);
}

#[test]
fn crm_counts_as_srm() {
    let mut l = fake("+ c ESI CRM ms2 300.0@cid25.0 [100.0-100.0]");
    assert_eq!(l.chromatograms(0).unwrap().len(), 3);
}

#[test]
fn without_srm_filter_no_traces() {
    let mut l = fake("+ c Full ms2 300.0@cid25.0 [50.0-400.0]");
    assert!(l.chromatograms(0).unwrap().is_empty());
    assert!(!has_srm_scans(&mut l, 0));
}

#[test]
fn the_report_of_the_not_carried_is_that_of_the_wrapped_reader() {
    assert_eq!(fake("").not_carried(), &[("campo finto", "motivo finto")]);
}

#[test]
fn the_profile_and_the_light_header_pass_through_the_wrapped_reader() {
    // a Thermo `.raw` keeps its profile next to the centroids: `--peaks profile` must reach it through the wrapper
    let mut l = fake("+ c SRM ms2 300.000 [99.5-100.5]");
    assert!(l.scan_profile(0, 0).unwrap().is_some_and(|s| s.profile));
    assert_eq!(l.table_header(0).unwrap().unwrap().run, "leggera");
}

/// An SRM scan whose event holds no energy takes the one of the traces it measured, when they agree.
#[cfg(feature = "thermo")]
#[test]
fn the_energy_of_a_scan_is_the_one_its_traces_agree_on() {
    use super::energy::energy_of_the_table;
    let trace = |q3: f64, ce: &str| Chromatogram {
        index: 0,
        id: format!("SRM SIC Q1=300.1 Q3={q3}{ce} polarity=negative"),
        kind: ChromKind::Srm,
        q1: Some(300.1),
        q3: Some(q3),
        unit: UNITS.into(),
        time: Vec::new(),
        intensity: Vec::new(),
    };
    let filter = "- c ESI SRM ms2 300.100 [99.999-100.001, 149.999-150.001]";
    let same = [trace(100.0, " ce=20"), trace(150.0, " ce=20")];
    assert_eq!(energy_of_the_table(&same, 300.1, filter), Some(20.0));
    let differ = [trace(100.0, " ce=20"), trace(150.0, " ce=35")];
    assert_eq!(energy_of_the_table(&differ, 300.1, filter), None);
    let unknown = [trace(100.0, ""), trace(150.0, " ce=20")];
    assert_eq!(energy_of_the_table(&unknown, 300.1, filter), None);
    assert_eq!(energy_of_the_table(&same, 301.1, filter), None);
}
