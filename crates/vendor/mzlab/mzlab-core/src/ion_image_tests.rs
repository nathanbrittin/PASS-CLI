//! `/api/ionimage` on invented rasters: pixels with gaps, two scans in one pixel, a stage in mm, the total ion current and what is refused.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::csv;
use crate::idxread::Index;
use crate::json::{decode_f32, parse, Value};
use crate::mzml::Spectrum;
use crate::mzmlwrite::{Header, MzmlWriter, SpectrumExtra};
use crate::routes::{Query, Routes};
use crate::scantable::{place, PIXEL, SECTION, SIZE, STAGE};

/// Scans with two ions, 200.1 (`ion`) and 300.2 (100 each), each at its place; no place for `None`.
fn routes(names: [&str; 2], scans: &[(Option<(f64, f64)>, f32)]) -> Routes<Vec<u8>> {
    routes_of(names, scans, &[], None)
}

/// The same with the section of each scan and the size of a pixel.
fn routes_of(
    names: [&str; 2],
    scans: &[(Option<(f64, f64)>, f32)],
    sections: &[f64],
    size: Option<[f64; 2]>,
) -> Routes<Vec<u8>> {
    let sizes = SIZE.into_iter().zip(size.into_iter().flatten());
    let head = Header {
        run: "r".into(),
        run_params: sizes.map(|(n, v)| (n.into(), v.to_string())).collect(),
        ..Default::default()
    };
    let mut w = MzmlWriter::new(Vec::new(), &head).unwrap();
    w.open_spectra(scans.len()).unwrap();
    for (i, (at, ion)) in scans.iter().enumerate() {
        let s = Spectrum {
            index: i,
            id: format!("scan={}", i + 1),
            level: 1,
            rt: 0.02 * (i + 1) as f64,
            polarity: 1,
            mz: vec![200.1, 300.2],
            intensity: vec![*ion, 100.0],
            ..Default::default()
        };
        let mut params = at.map_or(Vec::new(), |(x, y)| place(names, x, y).to_vec());
        params.extend(sections.get(i).map(|z| (SECTION.into(), z.to_string())));
        let extra = SpectrumExtra {
            params,
            ..Default::default()
        };
        w.spectrum_with(&s, &extra).unwrap();
    }
    w.close_spectra().unwrap();
    let b = w.finish().unwrap();
    let p = crate::upload::prepare(&mut b.clone(), b.len() as u64, "r.mzML").unwrap();
    let idx = crate::mzidx::build_mzml_to_vec(&p.table, &b, 64 << 20)
        .unwrap()
        .0;
    let n = idx.len() as u64;
    Routes::new(Index::open(idx, n).unwrap())
}

fn text(r: &mut Routes<Vec<u8>>, q: &str) -> String {
    r.ion_image_route(&Query::parse(q)).unwrap().unwrap()
}

fn cells(v: &Value, k: &str) -> Vec<f32> {
    decode_f32(v.get(k).unwrap().str().unwrap()).unwrap()
}

fn axis(v: &Value, k: &str) -> [f64; 3] {
    ["n", "from", "step"].map(|m| v.get(k).unwrap().get(m).unwrap().f64().unwrap())
}

#[test]
fn every_scan_is_at_its_pixel_and_a_hole_is_no_value() {
    let scans = [
        (Some((3.0, 7.0)), 10.0),
        (Some((5.0, 7.0)), 20.0),
        (None, 999.0),
        // two scans of one pixel: their mean
        (Some((3.0, 8.0)), 30.0),
        (Some((3.0, 8.0)), 50.0),
    ];
    let mut r = routes(PIXEL, &scans);
    let t = text(&mut r, "mz=200.1&ppm=20");
    let v = parse(t.as_bytes()).unwrap();
    // every second pixel along x: the step is 2, no empty columns
    assert_eq!(axis(&v, "x"), [2.0, 3.0, 2.0]);
    assert_eq!(axis(&v, "y"), [2.0, 7.0, 1.0]);
    let d = cells(&v, "data");
    assert_eq!(d[..3], [10.0, 20.0, 40.0]);
    assert!(d[3].is_nan());
    assert_eq!(cells(&v, "scan"), [0.0, 1.0, 3.0, -1.0]);
    let n = |k: &str| v.get(k).unwrap().f64().unwrap();
    assert_eq!((n("scans"), n("pixels"), n("max")), (4.0, 3.0, 40.0));
    assert_eq!(
        csv(&t).unwrap(),
        "x,y,intensity,scan\n3,7,10,0\n5,7,20,1\n3,8,40,3\n"
    );
}

#[test]
fn without_an_ion_it_is_the_total_and_with_the_norm_a_share_of_it() {
    let mut r = routes(
        PIXEL,
        &[(Some((1.0, 1.0)), 100.0), (Some((2.0, 1.0)), 300.0)],
    );
    let tic = parse(text(&mut r, "").as_bytes()).unwrap();
    assert_eq!(cells(&tic, "data"), [200.0, 400.0]);
    assert!(matches!(tic.get("mz"), Some(Value::Null)));
    let share = parse(text(&mut r, "mz=200.1&norm=tic").as_bytes()).unwrap();
    assert_eq!(cells(&share, "data"), [0.5, 0.75]);
    let nothing = parse(text(&mut r, "mz=250&tol=0.1").as_bytes()).unwrap();
    assert_eq!(cells(&nothing, "data"), [0.0, 0.0]);
}

/// A stage moves in mm: the pixel is the usual move along a line, the pitch of the lines is the other one.
#[test]
fn the_step_of_a_stage_is_its_usual_move() {
    let mut scans = Vec::new();
    for line in 0..3 {
        for i in 0..5 {
            let at = (10.0 + 0.05 * f64::from(i), 2.0 + 0.1 * f64::from(line));
            scans.push((Some(at), (line * 5 + i) as f32));
        }
    }
    let mut r = routes(STAGE, &scans);
    let v = parse(text(&mut r, "mz=200.1").as_bytes()).unwrap();
    assert_eq!(v.get("unit").unwrap().str(), Some("mm"));
    let (x, y) = (axis(&v, "x"), axis(&v, "y"));
    assert_eq!((x[0], y[0]), (5.0, 3.0));
    assert!((x[2] - 0.05).abs() < 1e-5 && (y[2] - 0.1).abs() < 1e-5);
    let want: Vec<f32> = (0..15).map(|i| i as f32).collect();
    assert_eq!(cells(&v, "data"), want);
}

#[test]
fn a_file_without_places_and_a_bad_request_are_refused() {
    let mut plain = routes(PIXEL, &[(None, 1.0)]);
    let key =
        |r: &mut Routes<Vec<u8>>, q: &str| r.ion_image_route(&Query::parse(q)).unwrap_err().key;
    assert_eq!(key(&mut plain, "mz=200.1"), "err.image.none");
    let mut r = routes(PIXEL, &[(Some((1.0, 1.0)), 1.0)]);
    for q in ["mz=0", "mz=200&tol=-1", "norm=x"] {
        assert_eq!(key(&mut r, q), "err.request.badValue", "{q}");
    }
    assert_eq!(key(&mut r, "level=2"), "err.dad.msNoLevel");
}

/// A phantom no turn or mirror leaves as it is: 5 columns by 3 rows, an L of holes, every value different. Each pixel comes back at its place, and the
/// sums of a region are those of the phantom, raw and divided.
#[test]
fn an_asymmetric_phantom_keeps_its_places_and_the_sums_of_its_regions() {
    let hole = |x: u32, y: u32| (x == 0 && y > 0) || (x == 1 && y == 2);
    let value = |x: u32, y: u32| (1 + x + 10 * y) as f32;
    let mut scans = Vec::new();
    // rows written from the last one, every other one backwards: the order of the scans is not that of the image
    for y in (0..3).rev() {
        for i in 0..5 {
            let x = if y == 1 { 4 - i } else { i };
            if !hole(x, y) {
                let at = (f64::from(x + 21), f64::from(y + 6));
                scans.push((Some(at), value(x, y)));
            }
        }
    }
    let mut r = routes(PIXEL, &scans);
    let t = text(&mut r, "mz=200.1&norm=tic");
    let v = parse(t.as_bytes()).unwrap();
    assert_eq!(axis(&v, "x"), [5.0, 21.0, 1.0]);
    assert_eq!(axis(&v, "y"), [3.0, 6.0, 1.0]);
    let (share, raw, scan) = (cells(&v, "data"), cells(&v, "raw"), cells(&v, "scan"));
    for y in 0..3 {
        for x in 0..5 {
            let c = (y * 5 + x) as usize;
            if hole(x, y) {
                assert!(share[c].is_nan() && raw[c].is_nan() && scan[c] == -1.0);
                continue;
            }
            let own = value(x, y);
            assert_eq!((raw[c], share[c]), (own, own / (own + 100.0)), "{x} {y}");
            assert_eq!(
                scans[scan[c] as usize].0,
                Some((f64::from(x + 21), f64::from(y + 6)))
            );
        }
    }
    // the raw image is the one asked for without the norm
    let plain = parse(text(&mut r, "mz=200.1").as_bytes()).unwrap();
    let bits = |v: &[f32]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    assert_eq!(bits(&raw), bits(&cells(&plain, "data")));
    assert!(plain.get("raw").is_none() && plain.get("merged").is_none());
    // the region of columns 21 to 23 and rows 7 and 8, from the CSV: a hole adds nothing
    let table = csv(&t).unwrap();
    assert!(table.starts_with("x,y,intensity,scan,raw\n"));
    let mut sum = 0.0;
    for line in table.lines().skip(1) {
        let n: Vec<f64> = line.split(',').map(|v| v.parse().unwrap()).collect();
        if n[0] <= 23.0 && n[1] >= 7.0 {
            sum += n[4];
        }
    }
    let mut want = 0.0;
    for (x, y) in [(1, 1), (2, 1), (2, 2)] {
        want += f64::from(value(x, y));
    }
    assert_eq!(sum, want);
}

#[test]
fn the_size_of_a_pixel_is_in_the_answer_and_a_flat_image_has_no_section() {
    let scans = [(Some((1.0, 1.0)), 1.0), (Some((2.0, 1.0)), 2.0)];
    let mut r = routes_of(PIXEL, &scans, &[1.0, 1.0], Some([50.0, 12.5]));
    let t = text(&mut r, "");
    assert!(
        t.contains(",\"unit\":\"px\",\"pixel\":{\"x\":50,\"y\":12.5},\"x\":"),
        "{t}"
    );
    assert!(!t.contains("sections"), "{t}");
    assert!(!text(&mut routes(PIXEL, &scans), "").contains("\"pixel\""));
}

/// The sections of a 3D image lie one over the other: their pixels are never averaged together.
#[test]
fn each_section_is_an_image_of_its_own() {
    let at = |x: f64| Some((x, 4.0));
    let scans = [
        (at(1.0), 1.0),
        (at(1.0), 5.0),
        (at(2.0), 7.0),
        (at(2.0), 3.0),
    ];
    let mut r = routes_of(PIXEL, &scans, &[8.0, 2.0, 8.0, 2.0], None);
    let first = parse(text(&mut r, "mz=200.1").as_bytes()).unwrap();
    assert_eq!(cells(&first, "data"), [5.0, 3.0]);
    assert_eq!(first.get("z").unwrap().f64(), Some(2.0));
    let all = first.get("sections").unwrap().arr();
    assert_eq!(
        all.iter().filter_map(Value::f64).collect::<Vec<_>>(),
        [2.0, 8.0]
    );
    let other = parse(text(&mut r, "mz=200.1&z=8").as_bytes()).unwrap();
    assert_eq!(cells(&other, "data"), [1.0, 7.0]);
    assert_eq!(cells(&other, "scan"), [0.0, 2.0]);
    let e = r.ion_image_route(&Query::parse("z=3")).unwrap_err();
    assert_eq!(e.key, "err.request.badValue");
}

/// Three pixels far apart: the raster stays under its limit, and the answer says the step of the file.
#[test]
fn a_sparse_image_is_bounded_and_says_that_pixels_are_put_together() {
    let scans = [
        (Some((1.0, 1.0)), 4.0),
        (Some((2.0, 1.0)), 8.0),
        (Some((1_000_001.0, 2.0)), 6.0),
    ];
    let t = text(&mut routes(PIXEL, &scans), "mz=200.1");
    let v = parse(t.as_bytes()).unwrap();
    assert_eq!((axis(&v, "x")[0], axis(&v, "y")[0]), (2500.0, 2.0));
    assert!(t.contains("\"merged\":{\"x\":1,\"y\":1}"), "{}", &t[..300]);
    assert_eq!(v.get("pixels").unwrap().f64(), Some(2.0));
    assert_eq!(cells(&v, "data")[0], 6.0);
}
