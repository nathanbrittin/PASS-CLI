use super::*;
use crate::mzmlwrite::{Encoding, Options, SpectrumExtra};
use crate::numpress;

fn added() -> Spectrum {
    Spectrum {
        id: "frame=1".into(),
        level: 1,
        mz: vec![100.5, 200.25],
        intensity: vec![30.0, 5.0],
        ..Spectrum::default()
    }
}

fn frame() -> Frame {
    Frame {
        mz: vec![100.5, 100.5, 200.25],
        intensity: vec![10.0, 20.0, 5.0].into(),
        mobility: vec![1.25, 1.5, 0.75].into(),
        array: 0,
        curve: None,
    }
}

fn written(sp: &Spectrum, frame: Frame) -> String {
    written_as(Options::default(), sp, frame)
}

fn written_as(options: Options, sp: &Spectrum, frame: Frame) -> String {
    let extra = SpectrumExtra {
        frame: Some(frame),
        ..SpectrumExtra::default()
    };
    let mut s = String::new();
    Encoding::new(options)
        .spettro(0, sp, &extra, &mut s)
        .unwrap();
    s
}

#[test]
fn the_mzml_holds_the_points_of_the_frame_and_their_mobility() {
    let text = written(&added(), frame());
    assert!(text.contains("defaultArrayLength=\"3\""), "{text}");
    assert!(text.contains("<binaryDataArrayList count=\"3\">"));
    assert!(text.contains("accession=\"MS:1003008\" name=\"raw inverse reduced ion mobility array\" value=\"\" unitCvRef=\"MS\" unitAccession=\"MS:1002814\" unitName=\"volt-second per square centimeter\""));
    // the totals are those of the spectrum the engine shows: the base peak is an m/z, not one step of the ramp
    assert!(text.contains("name=\"base peak intensity\" value=\"30\""));
    assert!(text.contains("name=\"total ion current\" value=\"35\""));
    let mut seen = (0, None);
    crate::mzml::parse_one(text.as_bytes(), |it| match it {
        crate::mzml::Item::Spectrum(s) => seen.0 = s.mz.len(),
        crate::mzml::Item::Mobility(m) => seen.1 = m.values.map(|v| (v, m.unit)),
        _ => {}
    })
    .unwrap();
    // read back, the spectrum holds each m/z once and the mobility keeps every point
    assert_eq!(seen, (2, Some((vec![1.25, 1.5, 0.75], "k0"))));
}

#[test]
fn the_smallest_choice_codes_the_mobility_too_and_keeps_the_scans_apart() {
    // two scans of a slow ramp are 3e-4 apart
    let mut f = frame();
    f.mobility = vec![1.25, 1.2503, 0.75].into();
    let options = Options {
        numpress: true,
        ..Options::default()
    };
    let text = written_as(options, &added(), f.clone());
    assert_eq!(text.matches("MS-Numpress short logged float").count(), 2);
    let last = text.rsplit("<binary>").next().unwrap();
    let coded = last.split('<').next().unwrap();
    let zlib = text.contains("MS:1002748");
    let seen = numpress::decode_text(numpress::Np::Slof, zlib, coded, 3).unwrap();
    assert_eq!(seen.len(), 3);
    for (a, b) in seen.iter().zip(f.mobility.wide()) {
        assert!((a - b).abs() < 1e-4, "{a} {b}");
    }
}

#[test]
fn a_frame_that_is_not_the_one_of_the_spectrum_is_not_written() {
    let mut filtered = added();
    filtered.mz.pop();
    filtered.intensity.pop();
    let mut scaled = added();
    scaled.intensity[0] = 29.0;
    let mut short = frame();
    short.mobility = vec![1.25, 1.5].into();
    for (sp, f) in [(filtered, frame()), (scaled, frame()), (added(), short)] {
        let text = written(&sp, f);
        assert!(text.contains(&format!("defaultArrayLength=\"{}\"", sp.mz.len())));
        assert!(!text.contains("MS:1003008"));
    }
}

#[test]
fn wide_intensities_are_compared_at_full_width() {
    let big = 16_777_217.0;
    let sp = Spectrum {
        mz: vec![100.0],
        intensity: vec![big as f32],
        wide: Some(vec![big]),
        ..Spectrum::default()
    };
    let f = Frame {
        mz: vec![100.0, 100.0],
        intensity: vec![16_777_216.0, 1.0].into(),
        mobility: vec![1.0, 0.9].into(),
        array: 0,
        curve: None,
    };
    assert!(f.belongs(&sp));
}

#[test]
fn the_points_keep_the_width_they_have_in_the_file() {
    assert_eq!(Column::of(vec![1.25, 0.5]), vec![1.25f32, 0.5].into());
    let f = Frame {
        intensity: Column::of(vec![10.1, 20.2, 5.0]),
        mobility: Column::of(vec![1.1, 1.2, 0.7]),
        ..frame()
    };
    let mut sp = added();
    sp.intensity[0] = (10.1 + 20.2) as f32;
    let text = written(&sp, f);
    assert!(text.contains("MS:1003008"), "{text}");
    assert_eq!(text.matches("64-bit float").count(), 3, "{text}");
}

#[test]
fn three_points_of_one_mz_belong_to_the_sum_the_parser_gives() {
    let y = vec![0.1, 0.2, 0.3];
    // the two orders of adding differ in the last bit
    assert_ne!((y[0] + y[1]) + y[2], y[0] + (y[1] + y[2]));
    let f = Frame {
        mz: vec![100.0; 3],
        intensity: Column::of(y.clone()),
        mobility: Column::of(vec![0.7, 1.1, 1.2]),
        ..frame()
    };
    let narrow = y.iter().map(|v| *v as f32).collect();
    let mut points = (f.mz.clone(), narrow, Some(y), Vec::new());
    crate::mzml::add_equal_mz(&mut points);
    let sp = Spectrum {
        mz: points.0,
        intensity: points.1,
        wide: points.2,
        ..added()
    };
    assert!(sp.wide.is_some() && f.belongs(&sp));
}
