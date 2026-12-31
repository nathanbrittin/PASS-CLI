//! `dad_delay`: the values a caller may give and the evidence written in the run of the mzML.
use super::*;

#[test]
fn off_auto_and_signed_minutes_parse_anything_else_is_refused() {
    assert_eq!(DadDelay::parse("off"), Some(DadDelay::Off));
    assert_eq!(DadDelay::parse(" auto "), Some(DadDelay::Auto));
    assert_eq!(DadDelay::parse("-0.05"), Some(DadDelay::Min(-0.05)));
    for bad in ["", "soon", "NaN", "inf", "0.1min"] {
        assert_eq!(DadDelay::parse(bad), None, "{bad}");
    }
    assert_eq!(parse_param("x").unwrap_err().key, "err.conv.dadDelay");
    assert_eq!(DadDelay::default(), DadDelay::Off);
}

#[test]
fn the_evidence_has_stable_keys_and_one_warning_at_most() {
    let a = Applied {
        min: 0.15,
        source: "auto",
        peaks: 2,
        corr: 0.9,
        warning: None,
    };
    assert_eq!(
        a.json(),
        r#"{"min":0.15,"source":"auto","peaks":2,"corr":0.9,"warnings":[]}"#
    );
    let n = Applied {
        min: 0.0,
        source: "none",
        peaks: 0,
        corr: 0.4,
        warning: Some("delay_unmatched"),
    };
    assert_eq!(
        n.json(),
        r#"{"min":0,"source":"none","peaks":0,"corr":0.4,"warnings":["delay_unmatched"]}"#
    );
    assert_eq!(Applied::shift(Some(&a)), 0.15);
    assert_eq!(Applied::shift(None), 0.0);
}
