//! Verify scientific fixtures, physical scaling and the byte offsets that
//! allow readers to load the document without repairing its cross-reference.

use super::{encode, PdfError};
use crate::figure_scene::{
    input::{encode_pdf, MAX_INPUT_BYTES},
    MAX_LABEL_BYTES, MAX_POINTS,
};
use crate::figure_scene::{Primitive, Scene, SceneError};

fn plot(text: &str, points: &[(f64, f64)], dpi: u32) -> Result<Vec<u8>, PdfError> {
    let primitives = [
        Primitive::Polyline {
            points: &[(40., 50.), (40., 290.), (685., 290.)],
            width: 2.,
            color: [0; 3],
        },
        Primitive::Polyline {
            points,
            width: 2.,
            color: [0, 114, 178],
        },
        Primitive::Label {
            anchor: crate::figure_scene::Anchor::Start,
            at: (40., 30.),
            text,
            size: 18.,
            color: [0; 3],
        },
    ];
    encode(
        &Scene {
            width: 720,
            height: 360,
            background: None,
            primitives: &primitives,
        },
        dpi,
    )
}

const SPECTRUM: &[(f64, f64)] = &[
    (40., 290.),
    (183., 290.),
    (183., 85.),
    (183., 290.),
    (470., 290.),
    (470., 315.),
    (470., 290.),
    (660., 290.),
];
const CHROM: &[(f64, f64)] = &[
    (40., 290.),
    (130., 308.),
    (240., 290.),
    (315., 70.),
    (380., 290.),
    (660., 290.),
];

#[test]
fn vector_science() {
    for (label, points, peak, below, hex) in [
        (
            "m/z 184.0733",
            SPECTRUM,
            "183.000 85.000 l",
            "470.000 315.000 l",
            "6D2F7A203138342E30373333",
        ),
        (
            "RT 3.125 min",
            CHROM,
            "315.000 70.000 l",
            "130.000 308.000 l",
            "525420332E313235206D696E",
        ),
    ] {
        let bytes = plot(label, points, 72).unwrap();
        assert_eq!(bytes, plot(label, points, 72).unwrap());
        let pdf = String::from_utf8(bytes).unwrap();
        assert!(pdf.contains("/MediaBox [0 0 720.000000 360.000000]"));
        assert!(pdf.contains(peak) && pdf.contains(below));
        assert!(pdf.contains(&format!("<{hex}> Tj")));
        assert!(!pdf.contains("/Image") && !pdf.contains("/FontFile"));
    }
}

#[test]
fn scale_and_offsets() {
    let pdf = String::from_utf8(plot("A", CHROM, 300).unwrap()).unwrap();
    assert!(pdf.contains("/MediaBox [0 0 172.800000 86.400000]"));
    assert!(pdf.contains("0.2400000000 0 0 -0.2400000000 0 86.400000 cm"));
    let xref: usize = pdf
        .split_once("startxref\n")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap()
        .parse()
        .unwrap();
    assert!(pdf[xref..].starts_with("xref\n0 7\n"));
    for (i, row) in pdf[xref..].lines().skip(3).take(6).enumerate() {
        let pos: usize = row[..10].parse().unwrap();
        assert_eq!(row.len(), 19);
        assert!(pdf[pos..].starts_with(&format!("{} 0 obj\n", i + 1)));
    }
    let stream = pdf
        .split_once("\nstream\n")
        .unwrap()
        .1
        .split_once("endstream")
        .unwrap()
        .0;
    assert!(pdf.contains(&format!("6 0 obj\n{}\nendobj", stream.len())));
}

#[test]
fn refuse_invalid_or_unrepresentable_input() {
    for dpi in [0, 1, 8641, u32::MAX] {
        assert_eq!(plot("A", CHROM, dpi), Err(PdfError::PageSize));
    }
    assert!(plot("A", CHROM, 8640).is_ok());
    assert_eq!(plot("µg", CHROM, 72), Err(PdfError::UnsupportedText));
    assert_eq!(
        plot("A", &[], 72),
        Err(PdfError::Scene(SceneError::Geometry))
    );
    let pdf = String::from_utf8(plot(") Tj ET /Launch (", CHROM, 72).unwrap()).unwrap();
    assert!(!pdf.contains("/Launch"));
    assert_eq!(pdf.matches(" Tj ET").count(), 1);
}

const PLOT: &str = r#"{"scene":{"height":360,"width":720,"background":null,"primitives":[
    {"Polyline":{"width":2,"color":[0,114,178],"points":[[40,290],[183,85],[470,315]]}},
    {"Label":{"at":[40,30],"text":"m/z 184.0733","color":[0,0,0],"size":18}}
]},"dpi":72}"#;

#[test]
fn request_matches_native_scene() {
    let items = [
        Primitive::Polyline {
            points: &[(40., 290.), (183., 85.), (470., 315.)],
            width: 2.,
            color: [0, 114, 178],
        },
        Primitive::Label {
            anchor: crate::figure_scene::Anchor::Start,
            at: (40., 30.),
            text: "m/z 184.0733",
            size: 18.,
            color: [0; 3],
        },
    ];
    let scene = Scene {
        width: 720,
        height: 360,
        background: None,
        primitives: &items,
    };
    let expected = encode(&scene, 72).unwrap();
    assert_eq!(encode_pdf(PLOT).unwrap().bytes, expected);
    assert_eq!(
        encode_pdf(&PLOT.replace("m/z", r#"m\/\u007a"#))
            .unwrap()
            .bytes,
        expected
    );
}

#[test]
fn reject_incomplete_or_ambiguous_scenes() {
    for (from, to) in [
        ("height", "width"),
        ("dpi", "unknown"),
        ("72}", "72, \"dpi\":72}"),
        ("Polyline", "Image"),
        ("114", "256"),
        ("114", "1.5"),
        ("114", "-1"),
        ("183", "1e400"),
        ("183", "0183"),
        ("183", "183."),
        ("183", "NaN"),
        ("183", "721"),
        ("width\":2", "width\":0"),
        ("m/z", r#"m\qz"#),
        ("184.0733", "µg"),
        ("72}", "0}"),
        ("72}", "72} trailing"),
    ] {
        let err = encode_pdf(&PLOT.replace(from, to)).unwrap_err();
        assert_eq!(err.key, "err.export.invalid", "{from} -> {to}");
    }
}

#[test]
fn bounds_apply_across_primitives() {
    let reason = |s: &str| encode_pdf(s).unwrap_err().params[0].1.clone();
    assert_eq!(reason(&" ".repeat(MAX_INPUT_BYTES + 1)), "input_limit");
    assert_eq!(
        reason(&PLOT.replace("m/z", &"x".repeat(MAX_LABEL_BYTES))),
        "text_limit"
    );
    let line = format!(
        r#"{{"Polyline":{{"width":1,"color":[0,0,0],"points":[{}[0,0]]}}}},"#,
        "[0,0],".repeat(MAX_POINTS - 1)
    );
    let many = PLOT.replacen("\"primitives\":[", &format!("\"primitives\":[{line}"), 1);
    assert_eq!(reason(&many), "scene_limit");
}

#[test]
fn helvetica_offsets_follow_the_same_baseline_anchors_as_svg() {
    let request = r#"{"dpi":96,"scene":{"width":320,"height":120,"background":null,"primitives":[{"Label":{"at":[120,50],"text":"1000","size":20,"color":[0,0,0],"anchor":"start"}}]}}"#;
    for (anchor, x) in [
        ("start", "120.000"),
        ("middle", "97.760"),
        ("end", "75.520"),
    ] {
        let pdf = encode_pdf(&request.replace("start", anchor)).unwrap().bytes;
        assert!(String::from_utf8_lossy(&pdf).contains(&format!("{x} 50.000 Tm")));
    }
}
