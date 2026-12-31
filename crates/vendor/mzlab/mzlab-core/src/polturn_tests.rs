use super::*;

fn of(text: &str) -> bool {
    takes_turns(text.chars().map(|c| match c {
        '+' => 1,
        '-' => -1,
        _ => 0,
    }))
}

#[test]
fn scans_that_alternate_take_turns_and_segments_do_not() {
    assert!(of("+-+-+-+-"));
    // two scan events for each polarity, a scan that says none
    assert!(of(&"++--".repeat(50)));
    assert!(of(&"+0-".repeat(50)));
    // a few scans of the other polarity along the run
    assert!(of(&format!("{0}-{0}-{0}", "+".repeat(80))));
    assert!(!of(&"+".repeat(100)));
    assert!(!of(&"0".repeat(100)));
    assert!(!of(""));
    // one stray scan, and time segments
    assert!(!of(&format!("{0}-{0}", "+".repeat(80))));
    assert!(!of(&format!("{}{}", "+".repeat(80), "-".repeat(80))));
    assert!(!of(&format!("{0}{1}{0}", "+".repeat(80), "-".repeat(80))));
}

#[test]
fn the_taller_signal_names_the_polarity() {
    assert_eq!(
        [taller(5.0, 4.0), taller(4.0, 5.0), taller(0.0, 0.0)],
        [1, -1, 1]
    );
    assert_eq!([sign(1), sign(-1)], ["+", "-"]);
}
