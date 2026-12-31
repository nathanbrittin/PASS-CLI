//! The PDA/UV detector delay applied at conversion, opt-in (`convert.mzml` parameter `dad_delay`, `file convert --dad-delay`): the optical traces (PDA
//! chromatograms and the rows of the optical matrix) move onto the clock of the mass spectrometer, MS time = UV time + delay (`analog::detector_delay`).
//! Off by default, and then nothing here runs and no byte of the file changes. The choice is written in the run of the mzML (`mzLab dad delay`).

use crate::analog::detector_delay;
use crate::error::{Error, Result};
use crate::json::Out;
use crate::mzml::ChromKind;
use crate::readers::{tic_ms1, Reader};

/// What the caller asked for: nothing (default), the engine's estimate, or minutes given.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum DadDelay {
    #[default]
    Off,
    Auto,
    Min(f64),
}

impl DadDelay {
    /// `off`, `auto` or signed minutes (finite); anything else is `None` (a usage error of the caller).
    pub fn parse(text: &str) -> Option<DadDelay> {
        match text.trim() {
            "off" => Some(DadDelay::Off),
            "auto" => Some(DadDelay::Auto),
            t => t
                .parse::<f64>()
                .ok()
                .filter(|x| x.is_finite())
                .map(DadDelay::Min),
        }
    }
}

/// The delay a conversion applied and the evidence behind it: `min` added to every optical time, `source` given|auto|none, the `peaks` and `corr` of
/// the estimate (0 when given), and one warning: `no_uv_trace` (nothing to move), `delay_unmatched` (no UV peak matches the TIC: 0 applied),
/// `delay_short` (traces too short to compare: 0 applied).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Applied {
    pub min: f64,
    pub source: &'static str,
    pub peaks: usize,
    pub corr: f64,
    pub warning: Option<&'static str>,
}

impl Applied {
    /// `{"min","source","peaks","corr","warnings"}`: the userParam `mzLab dad delay` of the run, the `dad_delay` of `convert/1` and of `prov.json`.
    pub fn json(&self) -> String {
        let mut o = Out::default();
        o.raw("{\"min\":")
            .num(self.min)
            .raw(",\"source\":")
            .str(self.source);
        o.raw(",\"peaks\":")
            .int(self.peaks as i64)
            .raw(",\"corr\":")
            .num(self.corr);
        o.raw(",\"warnings\":[");
        if let Some(w) = self.warning {
            o.str(w);
        }
        o.raw("]}");
        o.0
    }

    /// The minutes to add to an optical time: 0 when nothing was applied.
    pub fn shift(this: Option<&Applied>) -> f64 {
        this.map_or(0.0, |a| a.min)
    }
}

/// The delay for sample `c` of `l`: `None` when off. `auto` compares the first PDA trace with the MS1 TIC (or the TIC chromatogram of a file without
/// scans), as `/api/delay` does, and keeps the estimate only when a UV peak matches (`uvfeat::delay_from_answer`'s rule).
pub fn decide(how: DadDelay, l: &mut dyn Reader, c: usize) -> Result<Option<Applied>> {
    let given = match how {
        DadDelay::Off => return Ok(None),
        DadDelay::Min(m) => Some(m),
        DadDelay::Auto => None,
    };
    let list = l.chromatograms(c)?;
    let no_uv = || {
        Ok(Some(Applied {
            min: given.unwrap_or(0.0),
            source: if given.is_some() { "given" } else { "none" },
            peaks: 0,
            corr: 0.0,
            warning: Some("no_uv_trace"),
        }))
    };
    let Some(pda) = list.iter().find(|e| e.tipo == ChromKind::Pda) else {
        return no_uv();
    };
    if let Some(min) = given {
        return Ok(Some(Applied {
            min,
            source: "given",
            peaks: 0,
            corr: 0.0,
            warning: None,
        }));
    }
    // a UV trace whose data do not decode is left out of the file, so nothing can be compared with it
    let uv = match l.chromatogram(c, &pda.id) {
        Err(e) if crate::readers::damages_one(&e) => return no_uv(),
        t => t?,
    };
    let (tb, yb) = if l.index(c)?.is_empty() {
        match list.iter().find(|e| e.tipo == ChromKind::Tic) {
            Some(e) => {
                let t = l.chromatogram(c, &e.id)?;
                (t.time, t.intensity)
            }
            None => (vec![], vec![]),
        }
    } else {
        tic_ms1(l.index(c)?)
    };
    let none = |corr, warning| Applied {
        min: 0.0,
        source: "none",
        peaks: 0,
        corr,
        warning: Some(warning),
    };
    Ok(Some(
        match detector_delay(&uv.time, &uv.intensity, &tb, &yb) {
            Some(d) if d.peaks >= 1 => Applied {
                min: d.delay,
                source: "auto",
                peaks: d.peaks,
                corr: d.corr,
                warning: None,
            },
            Some(d) => none(d.corr, "delay_unmatched"),
            None => none(0.0, "delay_short"),
        },
    ))
}

/// The value of the parameter as the plan carries it, or `err.conv.dadDelay` (with the value) when it is not off, auto or minutes.
pub fn parse_param(text: &str) -> Result<DadDelay> {
    DadDelay::parse(text).ok_or_else(|| Error::new("err.conv.dadDelay").with("value", text))
}

#[cfg(test)]
#[path = "dad_delay_tests.rs"]
mod tests;
