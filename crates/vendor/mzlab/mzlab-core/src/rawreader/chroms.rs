//! The traces of a `.raw`: the TIC, the total of the diode array, the analog channels and the series of the instrument log.

use super::{pda, RawReader};
use crate::error::{Error, Result};
use crate::mzml::{ChromKind, Chromatogram};
use crate::readers::ChromatogramEntry;

/// The kind of an analog channel: the UV channels of a detector (`UV_VIS_1`, `UV channel A`) are PDA traces, a channel with a pressure unit or a pump pressure is a pressure,
/// the rest (temperatures) are analog. The spectra of the diode array are the matrix of `dad_data` (`pda.rs`), never a trace of this list.
pub(super) fn analog_kind(t: &opentfraw::AnalogTrace) -> ChromKind {
    let n = t.name.to_ascii_lowercase();
    if ["uv_vis", "uv channel", "pda"]
        .iter()
        .any(|p| n.starts_with(p))
    {
        ChromKind::Pda
    } else if crate::pressure_unit::is_pressure(&t.name, &t.unit) {
        ChromKind::Pressure
    } else {
        ChromKind::Analog
    }
}

/// A pressure channel in pascal, as msconvert writes it (and the mzML says so with `UO:0000110`); a UV channel whose label names no unit is in mAU, as its detector
/// writes it; a conductivity channel without one is in µS; any other channel as the file gives it.
pub(super) fn in_known_unit(
    kind: ChromKind,
    mut t: opentfraw::AnalogTrace,
) -> opentfraw::AnalogTrace {
    if let (ChromKind::Pressure, Some(k)) = (kind, crate::pressure_unit::pascal_per(&t.unit)) {
        t.values.iter_mut().for_each(|v| *v *= k);
        t.unit = "pascal".into();
    } else if kind == ChromKind::Pda && t.unit.is_empty() {
        t.unit = "mAU".into();
    } else if t.unit.is_empty() && is_conductivity(&t) {
        t.unit = "µS".into();
    }
    t
}

/// A conductivity channel of a Dionex ion chromatograph (`CD_1`, `CD_1_Total` of a `CD-6000`). Chromeleon 6 labels it `µS`; the ICS-6000 driver leaves the unit of the
/// label blank, with values on the same scale.
fn is_conductivity(t: &opentfraw::AnalogTrace) -> bool {
    t.name.starts_with("CD_") && t.model.starts_with("CD-")
}

/// Id, kind and samples of every analog channel; two channels with the same name get the number of their controller after it.
fn analogiche(l: &mut RawReader) -> &[(String, ChromKind, opentfraw::AnalogTrace)] {
    if l.analogiche.is_none() {
        // a controller that cannot be read is left out: `losses` counts it, `method/1.warnings` names it (`method_raw::from_raw`)
        let (traces, unread) = l.raw.analog_traces_counted(&mut l.src);
        l.lost_detectors += unread.len();
        let mut out: Vec<(String, ChromKind, opentfraw::AnalogTrace)> = Vec::new();
        for t in traces {
            let double = out.iter().any(|(id, ..)| *id == t.name);
            let id = if double {
                format!("{} #{}", t.name, t.controller)
            } else {
                t.name.clone()
            };
            let kind = analog_kind(&t);
            out.push((id, kind, in_known_unit(kind, t)));
        }
        l.analogiche = Some(out);
    }
    l.analogiche.as_deref().unwrap_or_default()
}

/// Detectors the file declares and does not give (`Losses::detectors`): the ones the open could not read, then the ones whose traces or field cannot be read.
pub(super) fn lost_detectors(l: &mut RawReader) -> usize {
    pda::field(l);
    analogiche(l);
    l.raw.unread_controllers() + l.lost_detectors
}

/// The TIC, the total absorbance of the diode array (first of the UV traces: it is the `uv:twc` of the file), then the analog channels.
pub(super) fn list(l: &mut RawReader) -> Vec<ChromatogramEntry> {
    let mut v = Vec::new();
    if !l.indice.is_empty() {
        v.push(ChromatogramEntry {
            id: "TIC".into(),
            tipo: ChromKind::Tic,
            unita: "number of detector counts".into(),
            terms: Default::default(),
        });
    }
    v.extend(pda::field(l).map(|_| ChromatogramEntry {
        id: pda::TWC.into(),
        tipo: ChromKind::Pda,
        unita: "mAU".into(),
        terms: Default::default(),
    }));
    v.extend(analogiche(l).iter().map(|(id, tipo, t)| ChromatogramEntry {
        id: id.clone(),
        tipo: *tipo,
        unita: t.unit.clone(),
        terms: Default::default(),
    }));
    v
}

/// A series of the instrument log (status log or trailer, `method_raw/series.rs`): not in the list above, so neither the mzML nor the `.mzidx` carry it; computed here when asked for.
fn log_of(l: &mut RawReader, id: &str) -> Option<Chromatogram> {
    let s = crate::method_raw::series::series(&l.raw, &mut l.src, id)?;
    Some(Chromatogram {
        index: 0,
        id: id.into(),
        kind: ChromKind::Analog,
        q1: None,
        q3: None,
        unit: s.unita,
        time: s.t,
        intensity: s.y,
    })
}

pub(super) fn one(l: &mut RawReader, id: &str) -> Result<Chromatogram> {
    if let Some(c) = log_of(l, id) {
        return Ok(c);
    }
    let first = 1 + usize::from(pda::field(l).is_some());
    if let Some(c) = (id == pda::TWC).then(|| pda::total(l)).flatten() {
        return Ok(c);
    }
    if id != "TIC" {
        let (index, (id, kind, t)) = analogiche(l)
            .iter()
            .enumerate()
            .find(|(_, (n, ..))| n == id)
            .ok_or_else(|| Error::new("err.channel.unknown").with("id", id))?;
        return Ok(Chromatogram {
            index: first + index,
            id: id.clone(),
            kind: *kind,
            q1: None,
            q3: None,
            unit: t.unit.clone(),
            time: t.time_min.clone(),
            intensity: t.values.clone(),
        });
    }
    let (time, intensity): (Vec<f64>, Vec<f64>) = l.raw.tic_chromatogram().into_iter().unzip();
    Ok(Chromatogram {
        index: 0,
        id: "TIC".into(),
        kind: ChromKind::Tic,
        q1: None,
        q3: None,
        unit: "number of detector counts".into(),
        time,
        intensity,
    })
}
