//! Ids and terms as msconvert writes them from SCIEX, Agilent, Waters and Thermo files (invented ions): each form is one transition or SIM ion in the
//! channel list, for the index reader and for the parser alike.

use super::*;
use crate::channels::Channels;
use crate::mzml::ChromKind;
use crate::mzmlhead::{chrom_of, Chrom};

const SRM: &str = "<cvParam accession=\"MS:1001473\"/>";
const SIM: &str = "<cvParam accession=\"MS:1001472\"/>";

fn windows(q1: f64, q3: Option<f64>) -> String {
    let w = |tag: &str, mz: f64| {
        format!("<{tag}><isolationWindow><cvParam accession=\"MS:1000827\" value=\"{mz}\"/></isolationWindow></{tag}>")
    };
    w("precursor", q1) + &q3.map_or(String::new(), |q3| w("product", q3))
}

fn head(id: &str, index: usize, terms: &str) -> Chrom {
    let h = format!("<chromatogram index=\"{index}\" id=\"{id}\" defaultArrayLength=\"5\">{terms}");
    chrom_of(&h, index, 0, 0, &Default::default())
}

#[test]
fn every_msconvert_transition_id_gives_its_ions() {
    let two = windows(400.25, Some(150.5));
    for (id, polarity) in [
        ("SRM SIC Q1=400.25 Q3=150.5 sample=1 ce=20", None),
        ("- SRM SIC Q1=400.25 Q3=150.5 sample=1 ce=-20", Some(-1)),
        ("SRM SIC 400.25,150.5", None),
        ("- SRM SIC 400.25,150.5", Some(-1)),
        ("a trace of another program", None),
    ] {
        let c = head(id, 0, &format!("{SRM}{two}"));
        assert_eq!(
            (c.kind.as_str(), c.q1, c.q3),
            ("srm", Some(400.25), Some(150.5)),
            "{id}"
        );
        assert_eq!(id_polarity(id), polarity, "{id}");
    }
    // without isolation windows the id is the only source
    let c = head("- SRM SIC 400.25,150.5", 0, SRM);
    assert_eq!((c.q1, c.q3), (Some(400.25), Some(150.5)));
}

#[test]
fn a_negative_or_bare_sim_id_is_an_ion_with_no_q3() {
    for id in ["- SIM SIC Q1=228.5 start=1", "SIM SIC 228.5"] {
        let c = head(id, 0, &format!("{SIM}{}", windows(228.5, None)));
        assert_eq!(
            (c.kind.as_str(), c.q1, c.q3),
            ("srm", Some(228.5), None),
            "{id}"
        );
        assert_eq!(crate::source::kind(&c), ChromKind::Sic, "{id}");
    }
}

#[test]
fn the_sign_is_read_only_before_a_transition() {
    assert_eq!(bare_id("- Pump A"), "- Pump A");
    assert_eq!(id_polarity("- Pump A"), None);
    assert_eq!(
        id_polarity("SRM SIC Q1=1 Q3=2 polarity=negative x"),
        Some(-1)
    );
    assert_eq!(id_polarity("SIM SIC Q1=1 polarity=positive"), Some(1));
}

#[test]
fn a_negative_file_lists_its_channels_with_their_ions() {
    let chroms = [
        head("- SRM SIC Q1=400.25 Q3=150.5 sample=1", 0, SRM),
        head(
            "- SRM SIC 300.5,90.25",
            1,
            &format!("{SRM}{}", windows(300.5, Some(90.25))),
        ),
        head(
            "- SIM SIC 228.5",
            2,
            &format!("{SIM}{}", windows(228.5, None)),
        ),
        head("SRM without ions", 3, SRM),
    ];
    let c = Channels::da(&[], &chroms, &Default::default(), "x.mzML");
    let labels: Vec<_> = c.v.iter().map(|x| x.label.as_str()).collect();
    for want in [
        "MRM 400.25→150.5",
        "MRM 300.5→90.25",
        "SIM 228.5 (−)",
        "MRM SRM without ions",
    ] {
        assert!(labels.contains(&want), "{want} not in {labels:?}");
    }
}

#[test]
fn the_parser_and_the_index_reader_agree_on_every_id() {
    let ids = [
        "- SRM SIC Q1=400.25 Q3=150.5",
        "SRM SIC 300.5,90.25",
        "- SIM SIC 228.5",
    ];
    let ions = [
        (400.25, Some(150.5)),
        (300.5, Some(90.25)),
        (228.5, None::<f64>),
    ];
    let mut s = String::from("<mzML><run><chromatogramList count=\"3\">");
    for (i, (id, (q1, q3))) in ids.iter().zip(ions).enumerate() {
        let term = if q3.is_some() { SRM } else { SIM };
        s += &format!("<chromatogram index=\"{i}\" id=\"{id}\" defaultArrayLength=\"0\">{term}{}<binaryDataArrayList count=\"0\"></binaryDataArrayList></chromatogram>", windows(q1, q3));
    }
    s += "</chromatogramList></run></mzML>";
    let parsed = crate::mzml::read(s.as_bytes())
        .map(|f| f.chromatograms)
        .unwrap_or_default();
    let mut m = crate::mzmlhead::Mzml::new(s.clone().into_bytes(), s.len() as u64);
    let listed = m.chromatograms(0).unwrap_or_default();
    assert_eq!((parsed.len(), listed.len()), (3, 3));
    for ((p, l), (q1, q3)) in parsed.iter().zip(&listed).zip(ions) {
        assert_eq!(
            (p.kind, p.q1, p.q3),
            (crate::source::kind(l), l.q1, l.q3),
            "{}",
            p.id
        );
        assert_eq!((p.q1, p.q3), (Some(q1), q3), "{}", p.id);
    }
}
