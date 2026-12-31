//! Tests of the `spillover` entry of `raw isotopes`: a +1 channel of a known share of M inside and outside the band, the band and the floor as parameters,
//! the thresholds echoed and a refused empty band.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::tests::mzidx;
use super::*;
use crate::idxread::Index;
use crate::json::{parse, Value};

const Q: &str = "mz=181.07&rt=2.0,2.4";

fn answer(idx: Vec<u8>, query: &str) -> Result<Value> {
    let n = idx.len() as u64;
    let mut r = Routes::new(Index::open(idx, n).unwrap());
    let t = crate::rawinfo::handle(&mut r, "/api/rawiso", &Query::parse(query))?.unwrap();
    Ok(parse(t.as_bytes()).unwrap())
}

fn spill(v: &Value) -> Value {
    v.get("result").unwrap().get("spillover").unwrap().clone()
}

fn word(s: &Value) -> &str {
    s.get("verdict").unwrap().str().unwrap()
}

#[test]
fn a_plus_1_channel_at_65_percent_that_follows_m_is_spillover() {
    // 20 ions per scan at M, 13 at M+1: R1 = 0.65, the two traces are the same box
    let s = spill(&answer(mzidx(20, 13, 0, false), Q).unwrap());
    assert_eq!(word(&s), "spillover");
    assert_eq!(s.get("ratio").unwrap().f64(), Some(0.65));
    assert!(s.get("sigma").unwrap().f64().unwrap() > 0.0);
    assert!(s.get("r").unwrap().f64().unwrap() > 0.99);
    assert_eq!(s.get("spill_min").unwrap().f64(), Some(0.5));
    assert_eq!(s.get("spill_max").unwrap().f64(), Some(0.8));
    assert_eq!(s.get("min_corr").unwrap().f64(), Some(0.5));
}

#[test]
fn an_isotope_sized_plus_1_channel_is_outside_the_band() {
    // 20 and 2 ions: R1 = 0.1
    let s = spill(&answer(mzidx(20, 2, 0, false), Q).unwrap());
    assert_eq!(word(&s), "outside_band");
    assert_eq!(s.get("ratio").unwrap().f64(), Some(0.1));
}

#[test]
fn the_band_and_the_floor_are_parameters() {
    let idx = || mzidx(20, 2, 0, false);
    let s = spill(&answer(idx(), &format!("{Q}&spill_min=0.05&spill_max=0.15")).unwrap());
    assert_eq!(word(&s), "spillover");
    assert_eq!(s.get("spill_min").unwrap().f64(), Some(0.05));
    // the two traces are the same box, so a floor just under 1 still lets the channel through and the echo shows it
    let s = spill(
        &answer(
            idx(),
            &format!("{Q}&spill_min=0.05&spill_max=0.15&iso_min_corr=0.99"),
        )
        .unwrap(),
    );
    assert_eq!(word(&s), "spillover");
    assert_eq!(s.get("min_corr").unwrap().f64(), Some(0.99));
    let t = answer(idx(), Q).unwrap();
    let th = t.get("thresholds").unwrap();
    assert_eq!(th.get("spill_min").unwrap().f64(), Some(0.5));
    assert_eq!(th.get("spill_max").unwrap().f64(), Some(0.8));
    assert_eq!(th.get("iso_min_corr").unwrap().f64(), Some(0.5));
}

#[test]
fn a_plus_1_bin_that_does_not_vary_cannot_be_tested() {
    // M+1 holds one steady ion per scan: no variance over the peak, so no r
    let s = spill(&answer(mzidx(20, 0, 0, true), Q).unwrap());
    assert_eq!(word(&s), "untested");
    assert!(s.get("r").unwrap().is_null());
}

#[test]
fn an_empty_band_or_a_floor_out_of_range_is_refused() {
    for q in [
        "spill_min=0.9&spill_max=0.5",
        "iso_min_corr=2",
        "spill_max=-1",
    ] {
        let e = answer(mzidx(20, 13, 0, false), &format!("{Q}&{q}")).unwrap_err();
        assert_eq!(e.key, "err.raw.isotopes.param", "{q}");
    }
}

#[test]
fn a_sample_without_data_has_no_spillover_entry_value() {
    let v = answer(mzidx(20, 13, 0, false), &format!("{Q}&ms_level=2")).unwrap();
    assert!(v.get("result").unwrap().get("spillover").unwrap().is_null());
}
