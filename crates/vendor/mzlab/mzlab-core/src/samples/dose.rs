//! A concentration alone suggests a standard. A reaction time or a named
//! reagent suggests a dose unless the file explicitly says standard.

use super::{guess_conc, guess_type, has_standard_word, minutes_per, without_tie};

use super::super::{
    letter_times::double_zero,
    time_token::{self, Time},
};

pub(super) fn time_of(low: &[char]) -> Option<Time> {
    time_token::time_of(low).or_else(|| double_zero(low))
}

fn reagent(name: &str) -> bool {
    // Match whole tokens, including the established fused dark conditions.
    // Arbitrary words beside a concentration may be names of analytes.
    const WORDS: &[&str] = &[
        "s2o8",
        "feso4",
        "h2o2",
        "h2o2d",
        "pms",
        "pmsd",
        "tio2",
        "pds",
        "peroxide",
        "persulfate",
        "peroxymonosulfate",
        "ozone",
        "o3",
        "naocl",
        "hypochlorite",
        "chlorine",
        "reagent",
        "oxidant",
        "catalyst",
    ];
    name.split(|c: char| !c.is_alphanumeric())
        .any(|w| WORDS.iter().any(|r| w.eq_ignore_ascii_case(r)))
}

/// Evidence for a dose in the file or its folders, even if a stronger role wins.
pub fn dose_signals(name: &str) -> Option<&'static str> {
    let bare = without_tie(name);
    if !bare
        .split(['/', '\\'])
        .any(|part| matches!(guess_conc(part), Some((_, Some(_)))))
    {
        return None;
    }
    let stem = guess_type(&bare).0;
    let timed = time_of(&stem.to_lowercase().chars().collect::<Vec<_>>()).is_some();
    match (reagent(&bare), timed) {
        (true, true) => Some("concentration, reagent and reaction time"),
        (true, false) => Some("concentration and reagent"),
        (false, true) => Some("concentration and reaction time"),
        _ => None,
    }
}

pub(super) fn adjust(
    name: &str,
    stem: &str,
    guess: &'static str,
    time: Option<f64>,
) -> (&'static str, Option<f64>) {
    if guess == "sample" && time.is_none() && stem.contains("__") {
        let low = stem.to_lowercase().chars().collect::<Vec<_>>();
        return (guess, double_zero(&low).map(|t| t.value));
    }
    if guess != "standard" || has_standard_word(name) {
        return (guess, time);
    }
    let low = stem.to_lowercase().chars().collect::<Vec<_>>();
    let reaction = time_of(&low);
    if reaction.is_some() || reagent(name) {
        return ("sample", reaction.map(|t| t.value * minutes_per(t.unit)));
    }
    (guess, time)
}

#[cfg(test)]
mod tests {
    use super::super::{propose, role_and_minutes, table_kind_of_name};
    use super::dose_signals;

    #[test]
    fn concentration_with_reaction_evidence() {
        for (name, role, minutes) in [
            ("40ppm_30min", "sample", Some(30.0)),
            ("C0__run_40ppm", "t0", Some(0.0)),
            ("40ppm_0h", "t0", Some(0.0)),
            ("40ppm/t=2h", "sample", Some(120.0)),
            ("PMS_40ppm", "sample", None),
            ("H2O2/run_40ppm", "sample", None),
            (r"40ppm\TiO2_run", "sample", None),
            ("std_PMS_40ppm", "std", None),
            ("cal_40ppm_30min", "calibration", None),
            ("QC_40ppm_30min", "qc", None),
            ("blank_40ppm_30min", "blank", None),
        ] {
            assert_eq!(role_and_minutes(name), (role, minutes), "{name}");
            assert_eq!(table_kind_of_name(name), role, "{name}");
            assert!(dose_signals(name).is_some(), "{name}");
        }
    }

    #[test]
    fn letter_series_with_a_dose_keeps_its_zero_anchor() {
        let files = ["C0__40ppm", "C2__40ppm", "C5__40ppm"]
            .map(|n| (n.to_string(), String::new(), String::new()));
        let rows = propose(&files);
        for (row, minutes) in rows.iter().zip([0.0, 2.0, 5.0]) {
            assert_eq!(row.time_min, Some(minutes));
            assert_eq!(row.conc, None);
        }
    }

    #[test]
    fn concentration_series_keeps_levels_and_doses_have_none() {
        let files = ["1ppm", "2ppm", "4ppm", "PMS_40ppm", "40ppm_30min"]
            .map(|n| (n.to_string(), String::new(), String::new()));
        let rows = propose(&files);
        for (row, level) in rows.iter().zip([1.0, 2.0, 4.0]) {
            assert_eq!(row.kind, "std");
            assert_eq!(row.conc, Some(level));
            assert_eq!(dose_signals(&row.file), None);
        }
        for row in &rows[3..] {
            assert_eq!(row.kind, "sample");
            assert_eq!(row.conc, None);
        }
        assert_eq!(dose_signals("notPMS_40ppm"), None);
        assert_eq!(dose_signals("PMS_30min"), None);
    }
}
