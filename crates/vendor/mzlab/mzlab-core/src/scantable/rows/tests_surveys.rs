//! The parent of an MS2 of a Waters file: the survey, never the lock mass (invented scans, no peaks).
use super::super::*;

/// One scan: function, level, minutes, polarity, and the scan its precursor names.
type S<'a> = (u8, u8, f64, i8, Option<&'a str>);

/// The function and the time of the parent of each MS2 of the file, in file order.
fn parents(scans: &[S]) -> Vec<Option<(u8, f64)>> {
    let one = |(i, (f, level, rt, sign, named)): (usize, &S)| {
        let name = named.map_or(String::new(), |n| format!(" spectrumRef=\"{n}\""));
        let chosen = if *level == 1 {
            String::new()
        } else {
            format!("<precursorList count=\"1\"><precursor{name}><selectedIonList count=\"1\"><selectedIon><cvParam cvRef=\"MS\" accession=\"MS:1000744\" name=\"selected ion m/z\" value=\"321.5\"/></selectedIon></selectedIonList></precursor></precursorList>")
        };
        let (acc, text) = if *sign > 0 {
            ("MS:1000130", "positive scan")
        } else {
            ("MS:1000129", "negative scan")
        };
        format!("<spectrum index=\"{i}\" id=\"function={f} process=0 scan={}\" defaultArrayLength=\"0\"><cvParam cvRef=\"MS\" accession=\"MS:1000511\" name=\"ms level\" value=\"{level}\"/><cvParam cvRef=\"MS\" accession=\"{acc}\" name=\"{text}\" value=\"\"/><scanList count=\"1\"><scan><cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"{rt}\" unitCvRef=\"UO\" unitAccession=\"UO:0000031\" unitName=\"minute\"/></scan></scanList>{chosen}<binaryDataArrayList count=\"0\"></binaryDataArrayList></spectrum>\n", i + 1)
    };
    let body: String = scans.iter().enumerate().map(one).collect();
    let mut data = format!("<?xml version=\"1.0\" encoding=\"utf-8\"?>\n<mzML xmlns=\"http://psi.hupo.org/ms/mzml\" version=\"1.1.0\"><run id=\"r\"><spectrumList count=\"{}\">\n{body}</spectrumList></run></mzML>\n", scans.len()).into_bytes();
    let n = data.len() as u64;
    let t = read(&mut data, n).unwrap();
    assert_eq!(t.rows.len(), scans.len());
    let of = |p: usize| (scans[p].0, scans[p].2);
    let ms2 = t.rows.iter().filter(|r| r.level == 2);
    ms2.map(|r| r.parent.map(of)).collect()
}

/// Ten turns of a survey (function 1) and one MS2 (function 2), with a lock mass (function 3) before the MS2 of turns 2 and 7.
fn run(named: Option<&'static str>) -> Vec<S<'static>> {
    let mut v = Vec::new();
    for k in 0..10u8 {
        let t = f64::from(k);
        v.push((1, 1, t, 1, None));
        if k == 2 || k == 7 {
            v.push((3, 1, t + 0.25, 1, None));
        }
        v.push((2, 2, t + 0.5, 1, named));
    }
    v
}

#[test]
fn an_ms2_after_the_lock_mass_keeps_the_survey_before_it() {
    let want: Vec<_> = (0..10u8).map(|k| Some((1, f64::from(k)))).collect();
    assert_eq!(parents(&run(None)), want);
}

#[test]
fn the_scan_the_file_names_wins() {
    let got = parents(&run(Some("function=3 process=0 scan=6")));
    assert!(got.iter().all(|p| *p == Some((3, 2.25))), "{got:?}");
}

#[test]
fn surveys_of_two_stretches_or_two_polarities_are_both_parents() {
    let turn = |f: u8, t: f64, sign: i8| [(f, 1, t, sign, None), (f + 1, 2, t + 0.1, sign, None)];
    // function 3 takes over when function 1 ends
    let after: Vec<S> = [(1, 0.0), (1, 1.0), (1, 2.0), (3, 3.0), (3, 4.0)]
        .iter()
        .flat_map(|(f, t)| turn(*f, *t, 1))
        .collect();
    let got: Vec<u8> = parents(&after).iter().flatten().map(|p| p.0).collect();
    assert_eq!(got, [1, 1, 1, 3, 3]);
    // function 3 is the survey of the negative scans
    let signs: Vec<S> = (0..3u8)
        .flat_map(|k| [turn(1, f64::from(k), 1), turn(3, f64::from(k) + 0.5, -1)])
        .flatten()
        .collect();
    let got: Vec<u8> = parents(&signs).iter().flatten().map(|p| p.0).collect();
    assert_eq!(got, [1, 3, 1, 3, 1, 3]);
}
