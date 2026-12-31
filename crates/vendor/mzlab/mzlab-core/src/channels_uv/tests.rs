use super::*;
use crate::channels::Channels;
use crate::iteminfo::facts_from;
use base64::Engine;

fn b64(vals: &[f64], f64s: bool, zlib: bool) -> String {
    let raw: Vec<u8> = vals
        .iter()
        .flat_map(|&v| {
            if f64s {
                v.to_le_bytes().to_vec()
            } else {
                (v as f32).to_le_bytes().to_vec()
            }
        })
        .collect();
    let raw = if zlib {
        use std::io::Write;
        let mut z = flate2::write::ZlibEncoder::new(vec![], flate2::Compression::default());
        z.write_all(&raw).unwrap();
        z.finish().unwrap()
    } else {
        raw
    };
    base64::engine::general_purpose::STANDARD.encode(raw)
}

fn arr(acc: &str, unit: &str, v: &[f64]) -> String {
    format!("<binaryDataArray encodedLength=\"1\"><cvParam accession=\"MS:1000523\" name=\"64-bit float\"/><cvParam accession=\"{acc}\" name=\"x\"{unit}/><binary>{}</binary></binaryDataArray>", b64(v, true, false))
}

/// An mzML with no scans: the TWC (with a 4 × 3 `dad_matrix`) and, when `analog`, a pump pressure trace in bar.
fn file(pda: bool, analog: bool) -> Mzml<Vec<u8>> {
    let matrix: Vec<f64> = (0..12).map(f64::from).collect();
    let matrix = format!("<binaryDataArray encodedLength=\"1\"><cvParam cvRef=\"MS\" accession=\"MS:1000521\" name=\"32-bit float\"/><cvParam cvRef=\"MS\" accession=\"MS:1000574\" name=\"zlib compression\"/><cvParam cvRef=\"MS\" accession=\"MS:1000786\" name=\"non-standard data array\" value=\"dad_matrix\"/><userParam name=\"wl_start\" value=\"200\"/><userParam name=\"wl_stop\" value=\"202\"/><userParam name=\"wl_step\" value=\"1\"/><userParam name=\"n_rt\" value=\"4\"/><userParam name=\"n_wl\" value=\"3\"/><userParam name=\"rt_start\" value=\"0\"/><userParam name=\"rt_stop\" value=\"0.03\"/><binary>{}</binary></binaryDataArray>", b64(&matrix, false, true));
    let chrom = |i: usize, id: &str, acc: &str, extra: &str, y_unit: &str| {
        format!("<chromatogram index=\"{i}\" id=\"{id}\" defaultArrayLength=\"2\"><cvParam accession=\"{acc}\" name=\"x\"/><binaryDataArrayList count=\"3\">{}{}{extra}</binaryDataArrayList></chromatogram>", arr("MS:1000595", "", &[0.0, 0.03]), arr("MS:1000515", y_unit, &[1.0, 2.0]))
    };
    let mut l = String::new();
    if pda {
        l += &chrom(0, "TWC", "MS:1000813", &matrix, "");
    }
    if analog {
        l += &chrom(
            usize::from(pda),
            "Pump Pressure",
            "MS:1003019",
            "",
            " unitName=\"bar\"",
        );
    }
    let s = format!("<mzML><run><chromatogramList count=\"2\">{l}</chromatogramList></run></mzML>")
        .into_bytes();
    let n = s.len() as u64;
    Mzml::new(s, n)
}

fn channels(m: &mut Mzml<Vec<u8>>) -> (Channels, Vec<Chrom>) {
    let chroms = m.chromatograms(0).unwrap();
    let facts = facts_from(m, 0, chroms.len() as i64, false).unwrap();
    (Channels::da(&[], &chroms, &facts, "a.mzML"), chroms)
}

#[test]
fn ids_are_read_back() {
    assert_eq!(read_id("uv:twc"), Some(Reading::Twc));
    assert_eq!(read_id("uv:254±4"), Some(Reading::Nm(254.0, 4.0)));
    assert_eq!(read_id("uv:254+-4.5"), Some(Reading::Nm(254.0, 4.5)));
    assert_eq!(read_id("uv:280"), Some(Reading::Nm(280.0, 0.0)));
    assert_eq!(read_id("an:3"), Some(Reading::Analog(3)));
    for no in ["tic", "uv:", "uv:x±1", "uv:254±-1", "an:x", "srm:1>2"] {
        assert_eq!(read_id(no), None, "{no}");
    }
}

#[test]
fn a_file_with_uv_lists_roots_and_one_without_has_none() {
    let (c, _) = channels(&mut file(true, true));
    let uv = &c.v[c.find("uv:twc").unwrap()];
    assert_eq!(
        (uv.parent, uv.famiglia, uv.spettri, uv.n),
        (None, Famiglia::Uv, true, 2)
    );
    let an = &c.v[c.find("an:1").unwrap()];
    assert_eq!(
        (an.parent, an.famiglia, an.spettri),
        (None, Famiglia::Analog, false)
    );
    assert_eq!(an.label, "Pump Pressure (bar)");
    assert_eq!(c.experiment.proposed, "uv-only");
    // the derived channel is never listed
    assert!(c.v.iter().all(|x| !x.id.starts_with("uv:2")));
    let (empty, _) = channels(&mut file(false, false));
    assert!(empty
        .v
        .iter()
        .all(|x| !x.id.starts_with("uv:") && !x.id.starts_with("an:")));
}

#[test]
fn channels_answer_what_the_old_routes_answer() {
    let mut m = file(true, true);
    let (_, chroms) = channels(&mut m);
    assert_eq!(
        trace(&mut m, &chroms, "uv:twc", 2000).unwrap(),
        pda_trace(&mut m, &chroms).unwrap()
    );
    assert_eq!(
        trace(&mut m, &chroms, "uv:201±1", 2000).unwrap(),
        pda_wavelength(&mut m, 200.0, 202.0).unwrap()
    );
    assert_eq!(
        trace(&mut m, &chroms, "an:1", 50).unwrap(),
        crate::itemroutes::analog(&mut m, &chroms, 1, 50).unwrap()
    );
    assert_eq!(
        spettro(&mut m, "uv:twc", 0.0, 0.01).unwrap(),
        pda_spectrum(&mut m, 0.0, 0.01).unwrap()
    );
    assert_eq!(
        trace(&mut m, &chroms, "tic", 10).unwrap_err().key,
        "err.channel.unknown"
    );
    assert_eq!(
        spettro(&mut m, "an:1", 0.0, 0.0).unwrap_err().key,
        "err.channel.unknown"
    );
}

#[test]
fn a_file_without_uv_answers_no_pda() {
    let mut m = file(false, true);
    let (_, chroms) = channels(&mut m);
    assert_eq!(
        trace(&mut m, &chroms, "uv:twc", 10).unwrap(),
        "{\"rt\":[],\"y\":[]}"
    );
    assert_eq!(
        trace(&mut m, &chroms, "uv:254±4", 10).unwrap_err().key,
        "err.pda.none"
    );
}

#[test]
fn multi_uv_multi_pressure_and_analog_only_routes_are_exposed() {
    let chrom = |i: usize, id: &str, acc: &str, unit: &str, vals: &[f64]| {
        format!(
            "<chromatogram index=\"{i}\" id=\"{id}\" defaultArrayLength=\"2\"><cvParam accession=\"{acc}\" name=\"x\"/><binaryDataArrayList count=\"2\">{}{}</binaryDataArrayList></chromatogram>",
            arr("MS:1000595", "", &[0.1, 1.2]),
            arr("MS:1000515", unit, vals),
        )
    };
    let multi = format!(
        "<mzML><run><chromatogramList count=\"4\">{}{}{}{}</chromatogramList></run></mzML>",
        chrom(0, "UV_VIS_1", "MS:1000813", "", &[10.0, 20.0]),
        chrom(1, "UV_VIS_2", "MS:1000813", "", &[30.0, 40.0]),
        chrom(
            2,
            "Pump_A",
            "MS:1003019",
            " unitName=\"bar\"",
            &[100.0, 120.0]
        ),
        chrom(
            3,
            "Pump_B",
            "MS:1003019",
            " unitName=\"bar\"",
            &[200.0, 210.0]
        ),
    )
    .into_bytes();
    let mut m = Mzml::new(multi.clone(), multi.len() as u64);
    let (c, chroms) = channels(&mut m);
    assert!(c.find("uv:twc").is_none());
    let first = &c.v[c.find("an:0").unwrap()];
    assert_eq!(first.label, "UV_VIS_1");
    assert_eq!(first.famiglia, Famiglia::Uv);
    assert!(!first.spettri);
    assert!(trace(&mut m, &chroms, "an:0", 50)
        .unwrap()
        .contains("[10,20]"));
    let uv2 = &c.v[c.find("an:1").expect("UV_VIS_2 channel")];
    assert_eq!(
        (uv2.famiglia, uv2.sigla, uv2.label.as_str()),
        (Famiglia::Uv, Some("UV"), "UV_VIS_2")
    );
    assert_eq!(c.v[c.find("an:2").unwrap()].label, "Pump_A (bar)");
    assert_eq!(c.v[c.find("an:3").unwrap()].label, "Pump_B (bar)");
    assert_eq!(c.experiment.proposed, "uv-only");
    assert!(trace(&mut m, &chroms, "an:1", 50)
        .unwrap()
        .contains("[30,40]"));
    assert!(trace(&mut m, &chroms, "an:3", 50)
        .unwrap()
        .contains("[200,210]"));

    let analog_only = format!(
        "<mzML><run><chromatogramList count=\"2\">{}{}</chromatogramList></run></mzML>",
        chrom(
            0,
            "Pump_A",
            "MS:1003019",
            " unitName=\"bar\"",
            &[100.0, 120.0]
        ),
        chrom(
            1,
            "Pump_B",
            "MS:1003019",
            " unitName=\"bar\"",
            &[200.0, 210.0]
        ),
    )
    .into_bytes();
    let mut m_an = Mzml::new(analog_only.clone(), analog_only.len() as u64);
    let (ca, _) = channels(&mut m_an);
    assert!(ca.find("an:0").is_some() && ca.find("an:1").is_some());
    assert_eq!(
        (ca.experiment.proposed, ca.experiment.reason),
        ("mixed", "analog_only")
    );
}

#[test]
fn damaged_additional_pda_dropped_and_unsorted_rt_bounds_used() {
    let chrom = |i: usize, id: &str, acc: &str, u: &str, t: &[f64], y: &[f64]| {
        format!("<chromatogram index=\"{i}\" id=\"{id}\" defaultArrayLength=\"{}\"><cvParam accession=\"{acc}\" name=\"x\"/><binaryDataArrayList count=\"2\">{}{}</binaryDataArrayList></chromatogram>", t.len(), arr("MS:1000595", "", t), arr("MS:1000515", u, y))
    };
    let s = format!(
        "<?xml version=\"1.0\"?><mzML><run id=\"r\"><chromatogramList count=\"3\">{}{}{}</chromatogramList></run></mzML>",
        chrom(0, "UV_VIS_1", "MS:1000813", "", &[0.1, 1.2], &[10.0, 20.0]),
        chrom(1, "UV_VIS_2", "MS:1000813", "", &[0.2, 0.8], &[30.0]),
        chrom(2, "Pump_A", "MS:1003019", " unitName=\"bar\"", &[1.0, 4.0, 2.0], &[100.0, 120.0, 110.0]),
    ).into_bytes();
    let mut m = Mzml::new(s.clone(), s.len() as u64);
    let chroms = m.chromatograms(0).unwrap();
    let facts = facts_from(&mut m, 0, chroms.len() as i64, false).unwrap();
    assert_eq!(facts.pda_rt, Some((0.1, 1.2, 2)));
    assert_eq!(facts.analog_skipped, 1);
    assert_eq!(facts.analog.len(), 1);
    assert_eq!((facts.analog[0].t0, facts.analog[0].t1), (1.0, 4.0));
    let prep = crate::upload::prepare(&mut s.clone(), s.len() as u64, "a.mzML").unwrap();
    let (ib, _) = crate::mzidx::build_mzml_to_vec(&prep.table, &s, 1_000_000).unwrap();
    let mut idx = crate::idxread::Index::open(ib.clone(), ib.len() as u64).unwrap();
    let info =
        crate::iteminfo::item_info(&mut idx, &facts, &crate::iteminfo::Meta::default(), None)
            .unwrap();
    assert!(info.contains("\"analog_skipped\":1"), "{info}");
    let meth = crate::itemroutes::item_method(&idx, &mut m, "a.mzML").unwrap();
    assert!(meth.contains("\"rt_min\":0.1,\"rt_max\":4"), "{meth}");
    let intact = crate::iteminfo::Facts::default();
    assert!(!crate::iteminfo::item_info(
        &mut idx,
        &intact,
        &crate::iteminfo::Meta::default(),
        None
    )
    .unwrap()
    .contains("analog_skipped"));
}

/// A `.wiff` left without its scans, or an mzML of a total trace alone, has nothing else to draw: the total is a trace of the list.
#[test]
fn a_total_trace_alone_is_listed_and_one_beside_scans_transitions_or_all_zero_is_not() {
    let chrom = |i: usize, id: &str, acc: &str, y: &[f64]| {
        let t: Vec<f64> = (1..=y.len()).map(|k| k as f64).collect();
        format!("<chromatogram index=\"{i}\" id=\"{id}\" defaultArrayLength=\"{}\"><cvParam accession=\"{acc}\" name=\"x\"/><binaryDataArrayList count=\"2\">{}{}</binaryDataArrayList></chromatogram>", y.len(), arr("MS:1000595", "", &t), arr("MS:1000515", "", y))
    };
    let listed = |rows: &[String]| {
        let s = format!(
            "<?xml version=\"1.0\"?><mzML><run id=\"r\"><chromatogramList count=\"{}\">{}</chromatogramList></run></mzML>",
            rows.len(),
            rows.concat()
        )
        .into_bytes();
        let mut m = Mzml::new(s.clone(), s.len() as u64);
        let f = facts_from(&mut m, 0, rows.len() as i64, false).unwrap();
        let prep = crate::upload::prepare(&mut s.clone(), s.len() as u64, "a.mzML").unwrap();
        let (ib, _) = crate::mzidx::build_mzml_to_vec(&prep.table, &s, 1_000_000).unwrap();
        let idx = crate::idxread::Index::open(ib.clone(), ib.len() as u64).unwrap();
        let meth = crate::itemroutes::item_method(&idx, &mut m, "a.mzML").unwrap();
        let ids: Vec<_> = f
            .analog
            .iter()
            .map(|a| (a.kind.clone(), a.id.clone()))
            .collect();
        (
            ids,
            meth.contains("\"kind\":\"analog\",") && meth.contains("\"rt_min\":1,\"rt_max\":3,"),
        )
    };
    let tic = |y: &[f64]| chrom(0, "TIC", "MS:1000235", y);
    let (ids, drawn) = listed(&[tic(&[5.0, 9.0, 7.0])]);
    assert_eq!((ids, drawn), (vec![("analog".into(), "TIC".into())], true));
    let (ids, drawn) = listed(&[tic(&[0.0, 0.0, 0.0])]);
    assert_eq!((ids.len(), drawn), (0, false));
    let srm = chrom(
        1,
        "SRM SIC Q1=200.5 Q3=100.5",
        "MS:1001473",
        &[1.0, 2.0, 3.0],
    );
    assert_eq!(listed(&[tic(&[5.0, 9.0, 7.0]), srm]).0.len(), 0);
}
