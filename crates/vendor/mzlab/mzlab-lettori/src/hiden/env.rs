//! `.env`: the instrument, the unit of each of its devices and the settings of the run.

use super::bytes::{after, object, Cursor};
use std::collections::BTreeMap;

pub(super) const MAGIC: &[u8] = b"\x3a\x01\x01\0\0ENV";

#[derive(Debug, Default, PartialEq)]
pub(super) struct Env {
    pub(super) model: Option<String>,
    pub(super) serial: Option<String>,
    /// The unit of each device.
    pub(super) units: BTreeMap<String, String>,
    /// The ways the source works, such as `RGA`.
    pub(super) modes: Vec<String>,
    /// (setting, value with its unit).
    pub(super) settings: Vec<(String, String)>,
}

pub(super) fn read(b: &[u8]) -> Env {
    let mut out = Env::default();
    let instrument = after(b, &object("TInstrument")).next();
    let named = instrument.and_then(|at| {
        let mut c = Cursor::new(b, at + 4);
        c.text()
    });
    if let Some(name) = named {
        let (model, serial) = match name.split_once('#') {
            Some((m, s)) => (m, Some(s.trim().to_string())),
            None => (name.as_str(), None),
        };
        out.model = Some(model.trim().to_string()).filter(|m| !m.is_empty());
        out.serial = serial.filter(|s| !s.is_empty());
    }
    for at in after(b, &object("DevP")) {
        let mut c = Cursor::new(b, at + 4);
        if let (Some(name), Some(unit)) = (c.text(), c.text()) {
            out.units.insert(name, unit);
        }
    }
    settings(b, &mut out);
    out
}

/// The settings of each way of working. The one without a name holds what the program starts from.
fn settings(b: &[u8], out: &mut Env) {
    let starts: Vec<usize> = after(b, &object("TEnvironmentMode")).collect();
    let mut found = Vec::new();
    for (k, &at) in starts.iter().enumerate() {
        let end = starts.get(k + 1).copied().unwrap_or(b.len());
        let mode = Cursor::new(b, at + 4).text().filter(|n| !n.is_empty());
        let Some(mode) = mode else { continue };
        for at in after(&b[..end], &object("EnvV")).filter(|v| *v > at) {
            if let Some((name, value)) = setting(b, at) {
                let row = (mode.clone(), name, value);
                // the same way of working is listed for each part of the instrument
                if !found.contains(&row) {
                    found.push(row);
                }
            }
        }
        if !out.modes.contains(&mode) {
            out.modes.push(mode);
        }
    }
    let one = out.modes.len() == 1;
    for (mode, name, value) in found {
        // a unit in brackets explains the numbers of a switch
        let unit = out.units.get(&name).filter(|u| !u.starts_with('('));
        let value = match unit {
            Some(u) if !u.is_empty() => format!("{value} {u}"),
            _ => value,
        };
        let name = if one { name } else { format!("{mode}, {name}") };
        out.settings.push((name, value));
    }
}

fn setting(b: &[u8], at: usize) -> Option<(String, String)> {
    let mut c = Cursor::new(b, at + 4);
    let name = c.text()?;
    if !c.skip(&object("DevV")) {
        return None;
    }
    c.u32()?;
    let value = match c.u32()? {
        0 => c.u32()?.cast_signed().to_string(),
        1 | 2 => c.f64().filter(|v| v.is_finite())?.to_string(),
        _ => return None,
    };
    Some((name, value))
}
