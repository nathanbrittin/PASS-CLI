//! The lines of an MGF. Each program names things its own way: the key of the Mascot guide wins, the others fill what it left out.

use super::{keep, point_line, Book, Open};
use crate::peaktext::line::{charge, decode, number, peak, words};

/// What a block says in a key that is not the usual one.
#[derive(Default)]
pub(super) struct Other {
    /// `PRECURSOR_MZ`: cleaned libraries write it instead of `PEPMASS`.
    precursor: Option<f64>,
    /// `PRECURSOR_INTENSITY`.
    height: Option<f64>,
    /// `RTINMINUTES`, as MS-DIAL writes it.
    minutes: Option<f64>,
    /// The sign of the adduct.
    sign: i8,
}

impl Open {
    /// Takes the other keys where the usual ones said nothing.
    pub(super) fn fill(&mut self) {
        self.scan.precursor = self.scan.precursor.or(self.other.precursor);
        self.scan.isolated.height = self.scan.isolated.height.or(self.other.height);
        self.scan.time = self.scan.time.or(self.other.minutes);
        if self.scan.polarity == 0 {
            self.scan.polarity = self.other.sign;
        }
    }
}

impl Book {
    pub(super) fn mgf(&mut self, open: &mut Option<Open>, at: u64, line: &[u8], last: bool) {
        // zero bytes are what an interrupted copy leaves: nothing on their line can be trusted but a marker
        let zeros = line.contains(&0);
        let line = line.trim_ascii();
        let line = match zeros {
            true => {
                let from = line.iter().position(|&b| b != 0).unwrap_or(line.len());
                line[from..].trim_ascii()
            }
            false => line,
        };
        if line.eq_ignore_ascii_case(b"BEGIN IONS") {
            self.lost |= zeros;
            self.skip = false;
            // a block that did not end was cut by what wrote the file
            open.iter_mut().for_each(|o| o.cut |= o.block);
            self.close(open, at);
            *open = Some(Open {
                block: true,
                ..Open::new(2)
            });
        } else if line.eq_ignore_ascii_case(b"END IONS") {
            self.lost |= zeros;
            self.close(open, at);
        } else if zeros {
            self.lost = true;
            // what comes after may be of another block: this one ends here
            if let Some(o) = open.as_mut() {
                o.cut = true;
                self.skip = true;
            }
            self.close(open, at);
        } else if self.skip || matches!(line.first(), None | Some(b'#' | b';' | b'!' | b'/')) {
        } else if last && open.as_ref().is_some_and(|o| o.block) {
            // no `END IONS` and no line end: the last number may be cut short
            open.iter_mut().for_each(|o| o.cut = true);
            self.close(open, at);
        } else if point_line(line) {
            if let Some(o) = open {
                o.line(at, line);
            } else if peak(line).is_some() {
                // before the first block: the masses of the MS1 (GPS Explorer); after a block: one that lost its first line
                if self.scans.is_empty() {
                    open.get_or_insert_with(|| Open::new(1)).line(at, line);
                } else {
                    self.lost = true;
                }
            }
        } else {
            let t = decode(line);
            let (name, value) = t.split_once('=').unwrap_or((&t, ""));
            match open {
                Some(o) => field(o, name.trim(), value.trim()),
                None => keep(&mut self.fields, name, value),
            }
        }
    }
}

/// The first number of a value, also with a decimal comma.
fn first(value: &str) -> Option<f64> {
    let positive = |w: &str| number(w).filter(|v| *v > 0.0);
    match value.split_whitespace().next() {
        Some(w) => positive(w).or_else(|| words(w).first().and_then(|w| positive(w))),
        None => None,
    }
}

/// The start of a time or of a range, `6e-1-1.2` or `60,5-61`; a list is parted by commas.
fn start(value: &str) -> Option<f64> {
    let range = value
        .match_indices('-')
        .map(|(at, _)| value.split_at(at).0)
        .find(|prefix| !prefix.is_empty() && !prefix.ends_with(['e', 'E']));
    let one = range.unwrap_or(value).trim();
    number(one).or_else(|| number(one.split(',').next()?.trim()))
}

/// What a line `NAME=value` says of its spectrum.
fn field(o: &mut Open, name: &str, value: &str) {
    let key = name.to_ascii_uppercase();
    match key.as_str() {
        // more than one: a mixed isolation, the first is the chosen ion
        "PEPMASS" if o.scan.precursor.is_some() => o.field(name, value),
        "PEPMASS" => {
            let w: Vec<&str> = value.split_whitespace().collect();
            let w = if w.len() > 1 || number(value).is_some() {
                w
            } else {
                words(value)
            };
            let n = |k: usize| w.get(k).and_then(|v| first(v));
            o.scan.precursor = n(0);
            o.scan.isolated.height = n(1);
            if let (Some(z), []) = (w.get(2), &o.charges[..]) {
                o.charges.extend(charge(z).0);
            }
        }
        "PRECURSOR_MZ" | "PRECURSORMZ" => o.other.precursor = first(value),
        "PRECURSOR_INTENSITY" => o.other.height = first(value),
        "CHARGE" => {
            let (z, sign) = charge(value);
            o.charges = z.into_iter().collect();
            if o.scan.polarity == 0 {
                o.scan.polarity = sign;
            }
            if z.is_none() {
                o.field(name, value);
            }
        }
        "RTINSECONDS" => o.scan.time = start(value).map(|s| s / 60.0),
        "RTINMINUTES" => o.other.minutes = start(value),
        "MSLEVEL" | "MS_LEVEL" => {
            let v = value.to_ascii_uppercase();
            let level = match v.as_str() {
                "MSMS" | "MS/MS" => Ok(2),
                v => v.strip_prefix("MS").unwrap_or(v).parse(),
            };
            match level {
                Ok(n @ 1..=20) => o.scan.level = n,
                _ => o.field(name, value),
            }
        }
        "IONMODE" | "ION_MODE" | "POLARITY" => {
            let low = value.to_ascii_lowercase();
            let of = |t: &str| i8::from(low.starts_with(t));
            o.scan.polarity = of("pos") + of("+") - of("neg") - of("-");
        }
        "ADDUCT" | "ION" | "PRECURSORTYPE" | "PRECURSOR_TYPE" => {
            // `[M+H]+`, `[M]+.`, `[M-2H]2-`: the sign after the bracket
            let tail = value.rsplit_once(']').map_or("", |(_, t)| t);
            o.other.sign = i8::from(tail.contains('+')) - i8::from(tail.contains('-'));
            o.field(name, value);
        }
        "TITLE" => o.field("title", value),
        "SCANS" => o.field("scan", value),
        _ => o.field(name, value),
    }
}
