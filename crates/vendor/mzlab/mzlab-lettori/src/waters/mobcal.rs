//! The CCS calibration of an ion-mobility run, `mob_cal.csv` (`docs/agenti/waters.md`): the curve that MassLynx or DriftScope fitted on standards, copied in the
//! folder at the acquisition. Lines `* Name: value`, then a table `tc,OmegaC,m/z` of the standards, on which the curve is checked before it is used.

use std::fmt;

use super::folder::{text, Folder};
use mzlab_core::ccs::Curve;

const FILE: &str = "mob_cal.csv";
/// How far a standard may lie from the curve; the fits seen have less than 0.02.
const FAR: f64 = 0.1;

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Calibration {
    pub(super) curve: Curve,
    /// `RMS % CCS` of the fit, as the file says it.
    rms: Option<f64>,
}

impl fmt::Display for Calibration {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let c = &self.curve;
        write!(
            f,
            "coefficient {}, exponent {}, t0 {} ms",
            c.coefficient, c.exponent, c.t0
        )?;
        self.rms.map_or(Ok(()), |r| write!(f, ", RMS {r} %"))
    }
}

/// The calibration of the folder: `None` when it has no file, or why the file is not used.
pub(super) fn of(c: &mut Folder) -> Result<Option<Calibration>, String> {
    match c.read(FILE) {
        Ok(None) => Ok(None),
        Ok(Some(b)) => read(&text(&b)).map(Some),
        Err(_) => Err(format!("{FILE} is not readable")),
    }
}

fn read(t: &str) -> Result<Calibration, String> {
    // a copy cut inside the head could end in the middle of a number: the title of the table says that the head is whole
    let (head, table) = t
        .split_once("tc,OmegaC,m/z")
        .ok_or_else(|| format!("{FILE} is cut short or of an unknown layout"))?;
    let value = |name: &str| {
        let line = head.lines().filter_map(|l| l.strip_prefix('*'));
        let mut v = line.filter_map(|l| l.trim().strip_prefix(name)?.strip_prefix(':'));
        // a spreadsheet that saved the file again ends each line with the commas of the table
        let v = v.next()?.trim_end().trim_end_matches(',');
        v.trim().parse().ok().filter(|v: &f64| v.is_finite())
    };
    let need = |name: &str| value(name).ok_or_else(|| format!("{FILE} without {name}"));
    let curve = Curve {
        coefficient: need("Coefficient")?,
        exponent: need("Exponent")?,
        t0: need("t0")?,
    };
    let near = |(t, omega): (f64, f64)| {
        let v = curve.adjusted(t);
        v.is_some_and(|v| (v - omega).abs() <= FAR * omega)
    };
    let standards = table.lines().skip(1).map_while(|l| {
        let mut n = l.split(',').map(|x| x.trim().parse::<f64>());
        Some((n.next()?.ok()?, n.next()?.ok()?))
    });
    let (mut all, mut good) = (0, 0);
    for s in standards {
        all += 1;
        good += usize::from(near(s));
    }
    // the last row of a cut copy may be wrong, the curve is not
    if curve.coefficient <= 0.0 || curve.exponent <= 0.0 || 2 * good < all {
        return Err(format!(
            "the curve of {FILE} is not the one of its standards"
        ));
    }
    Ok(Calibration {
        curve,
        rms: value("RMS % CCS"),
    })
}

#[cfg(test)]
#[path = "mobcal_tests.rs"]
mod tests;
