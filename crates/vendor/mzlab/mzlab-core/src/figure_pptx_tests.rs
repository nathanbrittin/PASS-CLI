use super::*;

const INK: Rgb = [10, 20, 30];

fn page(scene: &Scene<'_>) -> String {
    let file = encode(scene).unwrap();
    assert_eq!(file, encode(scene).unwrap());
    let parts = crate::zip::unzip_stored(&file).unwrap();
    let slide = parts.iter().find(|(n, _)| n == "ppt/slides/slide1.xml");
    String::from_utf8(slide.unwrap().1.clone()).unwrap()
}

fn scene<'a>(primitives: &'a [Primitive<'a>], background: Option<Rgb>) -> Scene<'a> {
    Scene {
        width: 1000,
        height: 200,
        background,
        primitives,
    }
}

fn stick(points: &[Point]) -> Primitive<'_> {
    Primitive::Polyline {
        points,
        width: 2.0,
        color: INK,
    }
}

#[test]
fn sticks_of_one_pen_are_one_shape_and_a_trace_is_its_own() {
    let (a, b) = ([(10.0, 100.0), (10.0, 50.0)], [(20.0, 100.0), (20.0, 70.0)]);
    let trace = [(0.0, 90.0), (5.0, 10.0), (9.0, 90.0)];
    let other = Primitive::Polyline {
        points: &a,
        width: 2.0,
        color: [1, 2, 3],
    };
    let xml = page(&scene(&[stick(&a), stick(&b), stick(&trace), other], None));
    assert_eq!(xml.matches("<a:custGeom>").count(), 3);
    assert_eq!(xml.matches("<a:moveTo>").count(), 4);
    assert_eq!(xml.matches("<a:lnTo>").count(), 5);
    assert!(!xml.contains("Background"));
}

#[test]
fn the_plot_fills_the_width_of_the_slide_and_keeps_its_shape() {
    // 1000 px over 11277600 EMU: 11277.6 EMU a pixel, 2255520 high, in the middle
    let line = [(0.0, 0.0), (1000.0, 200.0)];
    let xml = page(&scene(&[stick(&line)], Some([255; 3])));
    assert!(
        xml.contains("<a:off x=\"457200\" y=\"2301240\"/><a:ext cx=\"11277600\" cy=\"2255520\"/>")
    );
    assert!(xml.contains("<a:pt x=\"11277600\" y=\"2255520\"/>"));
    assert!(xml.contains("<a:ln w=\"22555\" cap=\"flat\">"));
    assert!(xml.contains("name=\"Background\""));
}

#[test]
fn a_label_keeps_its_reference_point_and_every_character() {
    let label = |anchor| Primitive::Label {
        at: (500.0, 100.0),
        anchor,
        text: "MS² <Δ & µ>",
        size: 12.0,
        color: INK,
    };
    let all = [
        label(Anchor::Start),
        label(Anchor::Middle),
        label(Anchor::End),
    ];
    let xml = page(&scene(&all, None));
    assert_eq!(xml.matches("<a:t>MS² &lt;Δ &amp; µ&gt;</a:t>").count(), 3);
    // 500 px is the middle of the slide; 11 characters of 0.6 x 12 px are 893186 EMU wide
    for (x, align) in [
        (6_096_000, "l"),
        (6_096_000 - 446_593, "ctr"),
        (6_096_000 - 893_186, "r"),
    ] {
        let at = xml.find(&format!("<a:off x=\"{x}\"")).expect(align);
        assert!(xml[at..]
            .split("</p:sp>")
            .next()
            .unwrap()
            .contains(&format!("algn=\"{align}\"")));
    }
    assert!(xml.contains("sz=\"1066\""));
}

#[test]
fn the_limits_of_the_scene_and_of_the_format_hold() {
    assert_eq!(encode(&scene(&[], None)), Err(SceneError::Empty));
    let one = [(0.0, 0.0), (1.0, 1.0)];
    let huge = [
        Primitive::Polyline {
            points: &one,
            width: 256.0,
            color: INK,
        },
        Primitive::Label {
            at: (0.0, 0.0),
            anchor: Anchor::Start,
            text: "x",
            size: 1024.0,
            color: INK,
        },
    ];
    let tiny = Scene {
        width: 1,
        height: 1,
        background: None,
        primitives: &huge,
    };
    let xml = page(&tiny);
    assert!(xml.contains("w=\"20116800\"") && xml.contains("sz=\"400000\""));
    let points = vec![(16_383.0, 1023.0); super::super::MAX_POINTS];
    let full = [stick(&points)];
    let wide = Scene {
        width: 16_384,
        height: 1024,
        background: None,
        primitives: &full,
    };
    assert!(encode(&wide).unwrap().len() < MAX_BYTES);
}
