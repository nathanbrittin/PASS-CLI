//! The head of `early_scan/1`: what the panels of the open file show, said before the index.
use super::{bytes_of, ScanEntry};
use crate::json::{parse, Value};

fn head(level: u8, filter: &str, id: &str) -> Value {
    let e = ScanEntry {
        livello: level,
        filtro: filter.into(),
        id: id.into(),
        rt: 1.5,
        polarita: 1,
        tic: 0.0,
        base_peak: None,
        precursore: None,
        position: None,
    };
    let b = bytes_of(&e, 4, 9, &crate::mzml::Spectrum::default());
    parse(&b[4..]).unwrap()
}

#[test]
fn the_head_says_what_the_panels_of_the_open_file_show() {
    let h = head(
        1,
        "FTMS + p ESI Full ms [120.0000-980.5000]",
        "controllerType=0 controllerNumber=1 scan=17",
    );
    assert_eq!(h.get("no").and_then(|v| v.f64()), Some(17.0));
    let w: Vec<f64> = h
        .get("window")
        .unwrap()
        .arr()
        .iter()
        .filter_map(|v| v.f64())
        .collect();
    assert_eq!(w, [120.0, 980.5]);
    let p = h.get("prof").unwrap();
    assert_eq!(
        (
            p.get("hr").and_then(|v| v.bool()),
            p.get("dec").and_then(|v| v.f64())
        ),
        (Some(true), Some(4.0))
    );
    assert!(h.get("act").is_none());

    let h = head(
        2,
        "ITMS + c NSI d Full ms2 321.1234@hcd27.50 [50.0000-335.0000]",
        "",
    );
    assert_eq!(h.get("no").and_then(|v| v.f64()), Some(5.0));
    assert_eq!(h.get("act").and_then(|v| v.str()), Some("HCD"));
    assert_eq!(h.get("ce").and_then(|v| v.f64()), Some(27.5));
    assert_eq!(h.get("nce").and_then(|v| v.bool()), Some(true));
    assert_eq!(
        h.get("prof")
            .and_then(|p| p.get("unit"))
            .and_then(|v| v.str()),
        Some("Da")
    );

    // a file of another maker: nothing is guessed
    let h = head(2, "+ product ion", "");
    for k in ["window", "prof", "act", "ce"] {
        assert!(matches!(h.get(k), Some(Value::Null)), "{k}");
    }
    assert_eq!(h.get("nce").and_then(|v| v.bool()), Some(false));
}
