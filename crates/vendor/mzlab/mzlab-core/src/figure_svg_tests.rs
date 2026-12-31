//! Synthetic spectrum and chromatogram from the offline figure formats study.
//! Check every vertex, including endpoints and excursions below the baseline.

use super::{encode, MAX_BYTES};
use crate::figure_scene::*;

fn scene<'a>(primitives: &'a [Primitive<'a>]) -> Scene<'a> {
    Scene {
        width: 720,
        height: 360,
        background: None,
        primitives,
    }
}

fn line(points: &[Point]) -> Primitive<'_> {
    Primitive::Polyline {
        points,
        width: 2.0,
        color: [0, 114, 178],
    }
}

fn label(text: &str) -> Primitive<'_> {
    Primitive::Label {
        anchor: crate::figure_scene::Anchor::Start,
        at: (40.0, 30.0),
        text,
        size: 18.0,
        color: [0; 3],
    }
}

#[test]
fn scientific_paths_and_labels() {
    let axes = Primitive::Polyline {
        points: &[(40., 50.), (40., 290.), (685., 290.)],
        width: 2.0,
        color: [0; 3],
    };
    let spectrum = [
        (40., 290.),
        (183., 290.),
        (183., 85.),
        (183., 290.),
        (470., 290.),
        (470., 315.),
        (470., 290.),
        (660., 290.),
    ];
    let chrom = [
        (40., 290.),
        (130., 308.),
        (240., 290.),
        (315., 70.),
        (380., 290.),
        (660., 290.),
    ];
    for (text, trace) in [
        ("m/z 184.0733", &spectrum[..]),
        ("RT 3.125 min", &chrom[..]),
    ] {
        let items = [axes, line(trace), label(text)];
        let plot = scene(&items);
        let svg = encode(&plot).unwrap();
        assert_eq!(svg, encode(&plot).unwrap());
        assert!(svg.contains(r#"viewBox="0 0 720 360""#));
        assert!(svg.contains(&format!(">{text}</text>")));
        assert!(svg.contains("stroke=\"#0072b2\""));
        let paths: Vec<Vec<Point>> = svg
            .split("points=\"")
            .skip(1)
            .map(|s| {
                s.split_once('"')
                    .unwrap()
                    .0
                    .split_whitespace()
                    .map(|xy| {
                        let (x, y) = xy.split_once(',').unwrap();
                        (x.parse().unwrap(), y.parse().unwrap())
                    })
                    .collect()
            })
            .collect();
        assert_eq!(paths.len(), 2);
        assert_eq!(paths[0], [(40., 50.), (40., 290.), (685., 290.)]);
        assert_eq!(paths[1], trace);
        assert!(!svg.contains("<image"));
    }
}

#[test]
fn only_inert_character_data() {
    let attack =
        r#"</text><script>alert('&')</script><image href="https://example.invalid"/>]]> µg·L⁻¹"#;
    let svg = encode(&scene(&[label(attack)])).unwrap();
    assert!(svg.contains(&crate::cite::svg_metadata()));
    assert!(svg.contains("&lt;/text&gt;&lt;script&gt;alert(&apos;&amp;&apos;)"));
    assert!(svg.contains("&quot;/&gt;]]&gt; µg·L⁻¹"));
    assert_eq!(
        svg.matches('<').count(),
        4 + crate::cite::svg_metadata().matches('<').count()
    );
    for bad in ["", "  ", "a\0b", "x\n", "x\u{ffff}"] {
        assert_eq!(encode(&scene(&[label(bad)])), Err(SceneError::Label));
    }
}

#[test]
fn fractional_geometry_and_color() {
    let items = [line(&[(0.1254, 10.0129), (720., 360.)])];
    let mut plot = scene(&items);
    plot.background = Some([1, 16, 255]);
    let svg = encode(&plot).unwrap();
    assert!(svg.contains("0.125,10.013 720.000,360.000"));
    assert!(svg.contains("fill=\"#0110ff\""));
}

#[test]
fn refuse_invalid_geometry() {
    for bad in [-0.1, f64::NAN, f64::INFINITY, 721.] {
        let points = [(0., 0.), (bad, 0.)];
        let items = [line(&points)];
        assert_eq!(encode(&scene(&items)), Err(SceneError::Geometry));
    }
    assert_eq!(
        encode(&scene(&[line(&[(0., 0.)])])),
        Err(SceneError::Geometry)
    );
    assert_eq!(encode(&scene(&[])), Err(SceneError::Empty));
    for (width, height) in [(0, 1), (4096, 4097), (u32::MAX, u32::MAX)] {
        let items = [label("µ")];
        let plot = Scene {
            width,
            height,
            ..scene(&items)
        };
        assert_eq!(encode(&plot), Err(SceneError::Dimensions));
    }
}

#[test]
fn cumulative_limits_before_encoding() {
    let points = vec![(1., 1.); MAX_POINTS / 2 + 1];
    assert_eq!(encode(&scene(&[line(&points); 2])), Err(SceneError::Limit));
    let text = "\"".repeat(MAX_LABEL_BYTES);
    let mut labels = vec![label(&text); MAX_TEXT_BYTES / MAX_LABEL_BYTES];
    assert!(encode(&scene(&labels)).unwrap().len() < MAX_BYTES);
    labels.push(label("x"));
    assert_eq!(encode(&scene(&labels)), Err(SceneError::Limit));
    let many = vec![label("x"); MAX_PRIMITIVES + 1];
    assert_eq!(encode(&scene(&many)), Err(SceneError::Limit));
    assert_eq!(
        encode(&scene(&[label(&(text + "x"))])),
        Err(SceneError::Limit)
    );
}

#[test]
fn label_anchors_use_the_baseline_point_and_legacy_labels_start_there() {
    let request = r#"{"dpi":96,"scene":{"width":320,"height":120,"background":null,"primitives":[{"Label":{"at":[120,50],"text":"1000","size":20,"color":[0,0,0]}}]}}"#;
    let render = |s: &str| String::from_utf8(input::encode_svg(s).unwrap().bytes).unwrap();
    let with = |a: &str| request.replace("\"at\":", &format!("\"anchor\":\"{a}\",\"at\":"));
    assert_eq!(render(request), render(&with("start")));
    for anchor in ["middle", "end"] {
        let svg = render(&with(anchor));
        assert!(svg.contains(&format!(
            r#"<text x="120.000" y="50.000" text-anchor="{anchor}""#
        )));
    }
    for bad in [
        with("left"),
        with("end").replace("\"at\":", "\"anchor\":\"start\",\"at\":"),
        with("middle").replace(",\"size\":20", ""),
    ] {
        assert!(input::encode_svg(&bad).is_err());
    }
}
