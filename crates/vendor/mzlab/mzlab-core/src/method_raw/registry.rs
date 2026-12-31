//! The error log of a `.raw` (`RawFileReader::error_log`): what the instrument reported while it acquired (an unstable spray, a failed calibration, a warning of the electronics, the
//! configuration of the ETD reagent), as the entries of `method/1.log`: `t_min` (minutes), `text` as the file says it and `level` when the text begins with it.

use crate::method::{num, obj, text, V};
use opentfraw::error_log::ErrorEntry;

const LEVELS: [&str; 4] = ["Warning", "Info", "Error", "Abort"];

/// The level a text announces at its start (`Warning: …`, `[Abort] …`), as written in the list above.
fn level(text: &str) -> Option<&'static str> {
    let t = text.trim_start_matches(|c: char| c == '[' || c.is_whitespace());
    LEVELS.into_iter().find(|l| {
        t.get(..l.len()).is_some_and(|p| p.eq_ignore_ascii_case(l))
            && !t[l.len()..].starts_with(|c: char| c.is_alphanumeric())
    })
}

/// The entries of the mass spectrometer, then the ones of each other controller (pump, sampler) with its position in the file as `controller`. The
/// controllers of one system repeat the same message: it is given once.
pub fn section(ms: &[ErrorEntry], devices: &[(usize, Vec<ErrorEntry>)]) -> Option<V> {
    let mut out = entries(ms, None);
    let mut seen: Vec<(u32, &str)> = Vec::new();
    for (k, log) in devices {
        for e in log {
            let key = (e.time.to_bits(), e.message.as_str());
            if !seen.contains(&key) {
                seen.push(key);
                out.extend(entries(std::slice::from_ref(e), Some(*k)));
            }
        }
    }
    Some(V::Arr(out))
}

fn entries(log: &[ErrorEntry], controller: Option<usize>) -> Vec<V> {
    log.iter()
        .filter_map(|e| {
            obj(vec![
                ("t_min", num(Some(f64::from(e.time)))),
                ("text", text(&e.message)),
                ("level", level(&e.message).map(V::s)),
                ("controller", controller.and_then(|k| num(Some(k as f64)))),
            ])
        })
        .collect()
}

#[cfg(test)]
mod tests;
