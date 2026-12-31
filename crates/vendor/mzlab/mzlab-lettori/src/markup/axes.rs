//! What the axes of an XML file measure, and the spectra, the traces and the diode array that follow from them.

use super::xml::{Document, Node};
use crate::exchange::by_mz;
use crate::exchange::run::{detector, Layout, One, Points, Scan};
use mzlab_core::error::Result;
use mzlab_core::idxread::ReadAt;
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::readers::Limits;

/// The elements that hold the m/z values and the intensities of each scan.
pub(super) type Place = (usize, usize);

/// The numbers under an element, as its format writes them.
pub(super) type Values = fn(Node) -> Vec<f64>;

pub(super) struct Found {
    pub(super) samples: Vec<(One, Vec<Place>)>,
    /// The first axis or technique that is none of ours: what the refusal of a file without anything else says.
    pub(super) other: String,
    pub(super) values: Values,
}

pub(super) struct Places {
    pub(super) document: Document,
    pub(super) places: Vec<Vec<Place>>,
    pub(super) values: Values,
}

impl Layout for Places {
    fn points(&mut self, _data: &mut dyn ReadAt, c: usize, k: usize) -> Result<Points> {
        let (x, y) = self.places[c][k];
        let of = |i| (self.values)(self.document.node(i));
        Ok(points(of(x), of(y)))
    }
}

/// The points both arrays hold.
pub(super) fn points(mut x: Vec<f64>, y: Vec<f64>) -> Points {
    x.truncate(y.len());
    let y = y.iter().take(x.len()).map(|v| *v as f32).collect();
    by_mz((x, y))
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Axis {
    Mz,
    /// Its unit in minutes.
    Time(f64),
    Nanometers,
    Other,
}

impl Axis {
    /// `unit` as either format writes it.
    pub(super) fn of(unit: &str) -> Axis {
        match unit.to_ascii_lowercase().as_str() {
            "masschargeratio" | "atomicmassunits" | "m/z" | "da" | "u" | "amu" | "th" => Axis::Mz,
            "minutes" | "min" => Axis::Time(1.0),
            "seconds" | "s" | "sec" => Axis::Time(1.0 / 60.0),
            "milliseconds" | "ms" => Axis::Time(1.0 / 60_000.0),
            "hours" | "h" => Axis::Time(60.0),
            "nanometers" | "nm" => Axis::Nanometers,
            _ => Axis::Other,
        }
    }
}

/// The scale and the unit of the values of a detector; a unit we do not know is written as the file has it.
pub(super) fn measured(unit: &str) -> (f64, &str) {
    match unit {
        "ABSORBANCE" | "AU" => (1000.0, "mAU"),
        "MILLIABSORBANCE" | "mAU" => (1.0, "mAU"),
        "MILLIVOLTS" => (1.0, "mV"),
        "VOLTS" => (1.0, "V"),
        "MILLIAMPS" => (1.0, "mA"),
        "UNKNOWN" => (1.0, ""),
        other => (1.0, other),
    }
}

/// A trace called `name`, or `name (2)` when the sample has one already; the points both arrays hold.
pub(super) fn trace(
    s: &mut One,
    name: &str,
    mut time: Vec<f64>,
    mut y: Vec<f64>,
    unit: (f64, &str),
) {
    let n = time.len().min(y.len());
    time.truncate(n);
    y.truncate(n);
    y.iter_mut().for_each(|v| *v *= unit.0);
    let name = if name.is_empty() { "Trace" } else { name };
    let taken = |id: &str| s.traces.iter().any(|t| t.id == id);
    let mut id = name.to_string();
    let mut k = 2;
    while taken(&id) {
        id = format!("{name} ({k})");
        k += 1;
    }
    s.traces.push(Chromatogram {
        index: 0,
        id,
        kind: ChromKind::Analog,
        q1: None,
        q3: None,
        unit: unit.1.into(),
        time,
        intensity: y,
    });
}

/// The diode array of a sample: a row shorter than the wavelengths is lost.
pub(super) fn array(
    s: &mut One,
    waves: Vec<f64>,
    mut rows: Vec<(f64, Vec<f64>)>,
    values: (f64, &str),
    limits: &Limits,
) -> Result<()> {
    limits.fits((waves.len() * rows.len() * 8) as u64)?;
    let declared = rows.len();
    rows.retain(|(_, row)| row.len() == waves.len());
    s.lost += declared - rows.len();
    // one sample holds one diode array: the values of a second one stay out
    if s.dad.is_some() {
        s.lost += rows.len();
    } else if let Some((total, dad)) = detector(waves, rows, values) {
        s.traces.push(total);
        s.dad = Some(dad);
    }
    Ok(())
}

/// What the name of an experiment says of its scans, as the programs of Thermo (`+ c Full ms2 310.20@cid35.00 [..]`) and of Waters (`Function 1 MS (ES+)`) write it.
pub(super) fn named_as(scan: &mut Scan, name: &str) {
    let words: Vec<&str> = name.split_whitespace().collect();
    if let Some(sign) = words.iter().find_map(|w| {
        let w = w.strip_suffix(')').unwrap_or(w);
        match w.as_bytes().last() {
            Some(b'+') if w.len() == 1 || w.starts_with('(') => Some(1),
            Some(b'-') if w.len() == 1 || w.starts_with('(') => Some(-1),
            _ => None,
        }
    }) {
        scan.polarity = sign;
    }
    let level = |w: &&str| w.strip_prefix("ms")?.parse::<u8>().ok().filter(|&n| n > 1);
    let Some((i, n)) = words
        .iter()
        .enumerate()
        .find_map(|(i, w)| Some((i, level(w)?)))
    else {
        return;
    };
    scan.level = n;
    // the last ion before the brackets is the one broken in this stage
    let ions = words[i + 1..].iter().take_while(|w| !w.starts_with('['));
    let ion = |w: &&str| w.split('@').next()?.parse::<f64>().ok();
    scan.precursor = ions.filter_map(ion).last();
}

/// A date without a year of its own is the zero of a clock, not a date.
pub(super) fn date(s: String) -> Option<String> {
    let year = s.get(..4)?.parse::<u32>().ok()?;
    (year > 1970).then_some(s)
}

/// Does the name of a field say that its value names a person or a place?
pub(super) fn personal(name: &str) -> bool {
    const WHO: [&str; 9] = [
        "user",
        "operator",
        "creator",
        "submitter",
        "laboratory",
        "analyst",
        "path",
        "input source",
        "output file",
    ];
    let name = name.to_ascii_lowercase();
    WHO.iter().any(|w| name.contains(w))
}
