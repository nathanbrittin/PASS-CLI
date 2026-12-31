//! Which text of spectra a file is. The name helps only where the content cannot tell: a line of two numbers starts a DTA and is a peak of two columns.

use super::line::{decode, number, numbers, words};
use crate::exchange::looks_profile;

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Kind {
    /// `BEGIN IONS` ... `END IONS`.
    Mgf,
    /// Lines that start with `H`, `S`, `I`, `Z` or `D`, then the peaks: an `.ms1` or an `.ms2`.
    Ms,
    /// Mass of the protonated ion and charge, then the peaks.
    Dta,
    /// Many of them in one file, each after a line `=== "name.dta" ===`.
    Joined,
    /// m/z, intensity and charge of the precursor, then the peaks.
    Pkl,
    /// m/z and intensity, one spectrum.
    Columns,
    /// Two columns that do not say what they are and do not look like a mass spectrum.
    Unknown,
}

/// The most lines of text before the first point of two columns.
const TITLE_LINES: usize = 60;
/// Fewer points than these do not make two columns a spectrum.
const FEWEST: usize = 5;

/// The lines of `head` without the last one, which may be cut, unless it is the whole file.
fn lines(head: &[u8], whole: bool) -> impl Iterator<Item = &[u8]> {
    let head = head.strip_prefix(b"\xEF\xBB\xBF").unwrap_or(head);
    let last = |b: &u8| matches!(b, b'\n' | b'\r');
    let end = if whole {
        head.len()
    } else {
        head.iter().rposition(last).unwrap_or(0)
    };
    let all = head[..end].split(|b| matches!(b, b'\n' | b'\r'));
    all.map(<[u8]>::trim_ascii).filter(|l| !l.is_empty())
}

/// The kind of a file with this ending (small letters, with the dot) and this start; `whole`: the start is all of it.
pub(super) fn of(ending: &str, head: &[u8], whole: bool) -> Option<Kind> {
    // an MGF with zero bytes (an interrupted copy) still opens: what can be read is kept
    let begins = |l: &[u8]| {
        let from = l.iter().position(|&b| b != 0).unwrap_or(l.len());
        l[from..].trim_ascii().eq_ignore_ascii_case(b"BEGIN IONS")
    };
    let mgf = lines(head, whole).any(begins);
    if head.contains(&0) && !(mgf && ending == ".mgf") {
        return None;
    }
    if mgf {
        return Some(Kind::Mgf);
    }
    let first = lines(head, whole).next()?;
    match ending {
        ".mgf" => None,
        ".ms1" | ".ms2" => {
            let tag = |l: &[u8]| matches!(l, [b'H' | b'S', b'\t' | b' ', ..]);
            tag(first).then_some(Kind::Ms)
        }
        _ if first.starts_with(b"===") && decode(first).contains(".dta") => Some(Kind::Joined),
        ".dta" | ".pkl" => {
            let n = numbers(first)?;
            let charge = n
                .last()
                .is_some_and(|z| z.fract() == 0.0 && z.abs() < 100.0);
            let peaks = lines(head, whole).nth(1).and_then(numbers);
            let (wide, kind) = if ending == ".dta" {
                (2, Kind::Dta)
            } else {
                (3, Kind::Pkl)
            };
            (n.len() == wide && charge && peaks.is_none_or(|p| p.len() >= 2)).then_some(kind)
        }
        _ => columns(lines(head, whole)),
    }
}

// A numeric title can include a year. Only treat arbitrary text next to a
// number as damage when the previous line explicitly named the columns.
fn damaged_pair(line: &str, previous: &str) -> bool {
    let fields = words(line);
    let [x, y] = fields.as_slice() else {
        return false;
    };
    let header = previous.contains("intens")
        && ["m/z", "mz", "mass"]
            .iter()
            .any(|name| previous.contains(name));
    let invalid = |s: &str| s.parse::<f64>().is_ok_and(|v| !v.is_finite());
    (number(x).is_some() && (header || invalid(y)))
        || (number(y).is_some() && (header || invalid(x)))
        || (invalid(x) && invalid(y))
}

/// Two columns of numbers after a few lines of text.
fn columns<'a>(all: impl Iterator<Item = &'a [u8]>) -> Option<Kind> {
    let (mut title, mut last, mut text) = (String::new(), String::new(), 0);
    let (mut x, mut y) = (Vec::new(), Vec::new());
    for l in all {
        match numbers(l).as_deref() {
            Some([a, b]) => {
                x.push(*a);
                y.push(*b as f32);
            }
            // a table of more columns, or text again after the points
            _ if !x.is_empty() => return None,
            Some(_) => return None,
            None => {
                text += 1;
                if text > TITLE_LINES {
                    return None;
                }
                let line = decode(l);
                if damaged_pair(&line, &last) {
                    return None;
                }
                last = line.to_ascii_lowercase();
                title.push_str(&last);
                title.push('\n');
            }
        }
    }
    let rising = x.windows(2).all(|w| w[0] <= w[1]);
    if x.len() < FEWEST || !rising || x[0] < 0.0 {
        return None;
    }
    let says = |t: &str, all: &[&str]| all.iter().any(|w| t.contains(w));
    // the line above the points names the columns: the trace of an ion has its mass in the title
    let other = says(
        &last,
        &["time", "min", "sec", "(s)", "wavelength", "nm", "theta"],
    );
    let mass = says(&title, &["m/z", "mass", "mz"]);
    Some(if !other && (mass || spectrum(&x, &y)) {
        Kind::Columns
    } else {
        Kind::Unknown
    })
}

/// Do two columns with no word about them look like a mass spectrum? A trace over time starts near zero and has equal steps, as the spectrum of a diode array or a diffraction pattern has:
/// the points of a profile come at steps that grow with the mass, and the peaks of a list at steps that follow no rule.
fn spectrum(x: &[f64], y: &[f32]) -> bool {
    let steps = || x.windows(2).map(|w| w[1] - w[0]).filter(|d| *d > 0.0);
    let (low, high) = steps().fold((f64::MAX, 0.0f64), |(l, h), d| (l.min(d), h.max(d)));
    let n = x.len();
    let ends = |k: usize| (x[k] - x[0], x[n - 1] - x[n - 1 - k]);
    let grows = n > 50 && looks_profile(x, y) && {
        let (first, last) = ends(n / 4);
        x[1] - x[0] < 0.2 && last > 1.02 * first
    };
    x[0] >= 10.0 && (high > 3.0 * low || grows)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_columns_are_a_spectrum_when_they_say_it_or_look_it() {
        let list = two([101.2, 150.7, 151.7, 230.1, 480.9, 481.9].into_iter());
        assert_eq!(of(".txt", list.as_bytes(), true), Some(Kind::Columns));
        // equal steps: a diode array, a trace, a diffraction pattern
        let steps = two((0..90).map(|i| 200.0 + 2.0 * f64::from(i)));
        assert_eq!(of(".txt", steps.as_bytes(), true), Some(Kind::Unknown));
        let said = format!("m/z\tIntensity\n{steps}");
        assert_eq!(of(".xy", said.as_bytes(), true), Some(Kind::Columns));
        let ion = format!("ion of mass 285\nTime (s) Intensity\n{list}");
        assert_eq!(of(".txt", ion.as_bytes(), true), Some(Kind::Unknown));
        let tof = two((0..90).map(|i| (24.0 + 0.002 * f64::from(i)).powi(2)));
        let tof = tof.replace(" 10\n", " 9\n");
        assert_eq!(
            of(".txt", tof.as_bytes(), true),
            Some(Kind::Unknown),
            "flat"
        );
        let trace = two((0..90).map(|i| 0.01 * f64::from(i * i % 7 + 7 * i)));
        assert_eq!(of(".txt", trace.as_bytes(), true), Some(Kind::Unknown));
    }

    #[test]
    fn a_table_or_a_note_is_not_a_spectrum() {
        for t in [
            "read me\nsome words\n",
            "a 1 2 3\n1 2 3\n4 5 6\n",
            "m/z 100\n",
            "",
            "m/z intensity\n100.1 5\n101.2 6\n",
        ] {
            assert_eq!(of(".txt", t.as_bytes(), true), None, "{t}");
        }
    }

    #[test]
    fn the_name_parts_a_dta_from_two_columns() {
        let t = "1001.5 2\n101.2 5\n150.7 6\n230.1 7\n300.4 5\n480.9 5\n";
        assert_eq!(of(".dta", t.as_bytes(), true), Some(Kind::Dta));
        assert_eq!(of(".pkl", t.as_bytes(), true), None);
        assert_eq!(of(".txt", t.as_bytes(), true), None, "it goes back");
        let j = format!("=== \"run.5.5.2.dta\" ===\n{t}");
        assert_eq!(of(".txt", j.as_bytes(), true), Some(Kind::Joined));
    }

    #[test]
    fn an_mgf_is_known_after_its_parameters() {
        let t = "COM=x\n# note\nCHARGE=2+ and 3+\n\nBEGIN IONS\nPEPMASS=300\n";
        assert_eq!(of(".mgf", t.as_bytes(), true), Some(Kind::Mgf));
        assert_eq!(of(".txt", t.as_bytes(), true), Some(Kind::Mgf));
        assert_eq!(of(".mgf", b"100 1\n", true), None);
    }
}

#[cfg(test)]
fn two(x: impl Iterator<Item = f64>) -> String {
    x.enumerate()
        .map(|(i, x)| format!("{x:.4} {}\n", 10 + i % 7))
        .collect()
}

#[test]
fn damaged_first_pair_is_not_a_title() {
    let data = two((1..12).map(f64::from));
    let title = "2025 acquisition\nExample spectrum\nm/z intensity\n";
    let read = |prefix: &str| of(".xy", format!("{prefix}{data}").as_bytes(), true);
    assert_eq!(read(title), Some(Kind::Columns));
    for invalid in ["NaN", "Inf", "1e999"] {
        assert_eq!(read(&format!("{title}0 {invalid}\n")), None);
        assert_eq!(read(&format!("{invalid} 10\n{title}")), None);
    }
    assert_eq!(read(&format!("{title}0 bad\n")), None);
}
