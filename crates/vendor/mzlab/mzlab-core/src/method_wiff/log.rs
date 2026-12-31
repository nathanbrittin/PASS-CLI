//! The entries of `SampleN/Log` that say something happened, for `method/1.log`: the start and end states of the mass spectrometer and of the LC modules, and plain
//! sentences («Aborting acquisition.»). The descriptions of the modules (firmware, driver settings) stay in `raw`. Layout, the same in every sample log seen:
//! a u32 count at 36, then per record u32 number from 1, u32 milliseconds, u32 8, u16 byte length, UTF-16 text; a text of 2048 bytes goes on in the next.
//! The milliseconds run on the clock of the log, which starts before the scans do (seconds to minutes, other in each file): `clock_min`, never `t_min`.

use crate::method::{num, obj, text, V};

const FIRST: usize = 40;
const FULL: usize = 2048;
const MARKS: [(&str, &str); 4] = [
    ("Start of Run", "start"),
    ("Start of Acquisition", "start"),
    ("End of Run", "end"),
    ("End of Acquisition", "end"),
];

fn u32_at(b: &[u8], p: usize) -> Option<u32> {
    let s = b.get(p..p.checked_add(4)?)?;
    Some(u32::from_le_bytes([s[0], s[1], s[2], s[3]]))
}

/// The records as (milliseconds, text); `None` when a byte is not where the layout puts it.
fn records(b: &[u8]) -> Option<Vec<(u32, String)>> {
    let n = u32_at(b, FIRST - 4)?;
    let (mut p, mut out, mut open) = (FIRST, Vec::<(u32, String)>::new(), false);
    for k in 1..=n {
        if u32_at(b, p)? != k {
            return None;
        }
        let ms = u32_at(b, p + 4)?;
        let len = usize::from(b.get(p + 12).copied()?) | usize::from(b.get(p + 13).copied()?) << 8;
        let units: Vec<u16> = b
            .get(p + 14..p + 14 + len)?
            .chunks_exact(2)
            .map(|c| u16::from_le_bytes([c[0], c[1]]))
            .collect();
        let t = String::from_utf16_lossy(&units);
        match out.last_mut() {
            Some(l) if open => l.1.push_str(&t),
            _ => out.push((ms, t)),
        }
        open = len == FULL;
        p += 14 + len;
    }
    (p == b.len()).then_some(out)
}

fn entry(clock: Option<f64>, t: &str) -> Option<V> {
    let t = t.trim();
    let mark = MARKS
        .iter()
        .find_map(|(m, when)| t.find(m).map(|at| (at, *when)));
    let (when, source, said) = match mark {
        // «Module:Model:0:,Start of Run - …»: the module apart, unless the mark is inside a sentence («Pump A - Start of Acquisition: …»)
        Some((at, w)) => match t[..at].strip_suffix(',') {
            Some(m) => (Some(w), text(m.trim_end_matches([':', ' '])), &t[at..]),
            None => (Some(w), None, t),
        },
        None if t.contains([':', '\t']) || !t.contains(char::is_alphabetic) => return None,
        None => (None, None, t),
    };
    obj(vec![
        ("when", when.map(V::s)),
        ("source", source),
        ("clock_min", num(clock)),
        ("text", text(said)),
    ])
}

/// The entries of the stream; `texts` (the text runs of the same stream, without times) when its layout is another one.
pub(super) fn entries(stream: &[u8], texts: &[String]) -> Vec<V> {
    let Some(r) = records(stream) else {
        return texts.iter().filter_map(|t| entry(None, t)).collect();
    };
    let mut last = 0;
    r.iter()
        .filter_map(|(ms, t)| {
            // SCIEX OS writes 0 in records it adds after the run: no time, not the start
            let timed = *ms >= last;
            last = last.max(*ms);
            entry(timed.then(|| (f64::from(*ms) / 0.06).round() / 1e6), t)
        })
        .collect()
}

#[cfg(test)]
mod tests;
