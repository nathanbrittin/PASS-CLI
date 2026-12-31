//! The path of the MSn scans of a file without a filter string: one stage for each precursor listed, none guessed, and the same row from the text and
//! from the scan of a reader.

use super::super::*;
use super::Rows;
use crate::mzml::Spectrum;
use crate::mzmlwrite::{spectrum_head, SpectrumExtra};

const CID: &str = r#"<cvParam accession="MS:1000133" value=""/>"#;

/// A precursor: its scan ("" = not named), its m/z, its energy ("" = not stated).
fn stage(refer: &str, mz: f64, ce: &str) -> String {
    let energy = match ce {
        "" => String::new(),
        v => format!(r#"<cvParam accession="MS:1000045" value="{v}"/>"#),
    };
    format!(
        r#"<precursor spectrumRef="{refer}"><isolationWindow><cvParam accession="MS:1000827" value="{mz}"/></isolationWindow><activation>{CID}{energy}</activation></precursor>"#
    )
}

fn scan(level: u8, filter: &str, stages: &[String]) -> String {
    let filter = match filter {
        "" => String::new(),
        f => format!(r#"<cvParam accession="MS:1000512" value="{f}"/>"#),
    };
    format!(
        r#"<cvParam accession="MS:1000511" value="{level}"/>{filter}<precursorList count="{}">{}</precursorList>"#,
        stages.len(),
        stages.concat()
    )
}

/// The rows of a file with these spectra, `scan=1` first.
fn table(scans: &[String]) -> Table {
    let mut s = String::from("<mzML><run id=\"r\"><spectrumList>\n");
    for (i, b) in scans.iter().enumerate() {
        let id = i + 1;
        s.push_str(&format!(
            "<spectrum index=\"{i}\" id=\"scan={id}\" defaultArrayLength=\"0\">{b}</spectrum>\n"
        ));
    }
    s.push_str("</spectrumList></run></mzML>\n");
    let n = s.len() as u64;
    read(&mut s.into_bytes(), n).unwrap()
}

/// The path of a row as text: NaN is not equal to itself.
fn path(r: &Row) -> String {
    r.d()
        .path
        .iter()
        .flatten()
        .map(|(m, a, e)| format!("{m}@{a}{e} "))
        .collect()
}

#[test]
fn the_precursors_listed_give_the_path_in_every_order() {
    let ms2 = scan(2, "", &[stage("", 300.2, "20")]);
    let ms3 = scan(3, "", &[stage("", 300.2, "20"), stage("", 200.1, "30")]);
    let (a, b, c) = (
        stage("", 300.2, "20"),
        stage("scan=1", 200.1, "30"),
        stage("scan=2", 100.5, ""),
    );
    let mut lists = vec![[&a, &b, &c]];
    lists.extend([[&c, &b, &a], [&b, &c, &a], [&c, &a, &b]]);
    let mut scans = vec![ms2, ms3];
    scans.extend(lists.iter().map(|l| scan(4, "", &l.map(String::from))));
    let t = table(&scans);
    assert_eq!(path(&t.rows[0]), "", "an MS2: its precursor is its path");
    assert_eq!(path(&t.rows[1]), "300.2@CID20 200.1@CID30 ");
    for r in &t.rows[2..] {
        assert_eq!(path(r), "300.2@CID20 200.1@CID30 100.5@CIDNaN ");
        assert_eq!((r.d().precursor, r.parent), (Some(100.5), Some(1)));
    }
}

#[test]
fn a_stage_that_is_not_listed_is_not_guessed_and_a_filter_wins() {
    let two = [stage("", 300.2, "20"), stage("", 200.1, "30")];
    let no_mz = format!("<precursor><activation>{CID}</activation></precursor>");
    let t = table(&[
        scan(3, "", &two[1..]),
        scan(4, "", &two),
        scan(2, "", &two),
        scan(3, "", &[no_mz, two[1].clone()]),
        scan(3, "ms3 300.2000@cid21.00 200.1000@cid31.00", &two),
    ]);
    let paths: Vec<_> = t.rows.iter().map(path).collect();
    assert_eq!(paths, ["", "", "", "", "300.2@CID21 200.1@CID31 "]);
}

/// The first precursor of a QTRAP MS3 is a userParam: the row of the scan and the row of the text the writer gives have both stages.
#[test]
fn a_first_precursor_kept_apart_is_the_first_stage() {
    let sp = Spectrum {
        id: "scan=1".into(),
        level: 3,
        precursor: Some(200.1),
        mz: vec![100.0],
        intensity: vec![1.0],
        ..Default::default()
    };
    let extra = SpectrumExtra {
        params: vec![(crate::wiff::modes::PARENT_PARAM.into(), "300.2".into())],
        ce: Some(30.0),
        ..Default::default()
    };
    let rows = || Rows::from_head(b"<mzML><run id=\"r\">");
    let (mut direct, mut text) = (rows(), rows());
    assert!(direct.reader(&sp, &extra, 1.0));
    text.spectrum(0, 0, &spectrum_head(0, &sp, &extra));
    for t in [direct.finish(0, None), text.finish(0, None)] {
        assert_eq!(path(&t.rows[0]), "300.2@NaN 200.1@CID30 ");
    }
}
