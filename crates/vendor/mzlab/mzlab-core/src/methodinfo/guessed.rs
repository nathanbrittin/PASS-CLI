//! A `MassRangeEx` whose header announces no count: its transitions, or its scan range and energies, are found by their layout.

use super::mass_range::mass;
use super::{ascii, f32_at, find, round, Kind, Transition};

/// Searches `from..to` for the UTF-16LE parameter tag `tag` (e.g. `b"\x04\x00C\x00E\x00"`) and returns the `f32` value immediately after it.
fn param_after(d: &[u8], from: usize, to: usize, tag: &[u8]) -> Option<f64> {
    find(d, from, to, tag)
        .and_then(|i| f32_at(d, i + tag.len()))
        .filter(|v| v.is_finite())
}

struct MrmHit {
    start: usize,
    end: usize,
    q1: f64,
    q3: f64,
    dwell: f64,
    len: u8,
    name: Vec<u8>,
}

/// One MRM transition: Q1, 0, Q3, dwell (ms), 0, length byte, 0, UTF-16 name, then the compound parameters (DP first).
fn mrm_at(d: &[u8], i: usize) -> Option<MrmHit> {
    if i + 22 > d.len()
        || d[i + 4..i + 8] != [0; 4]
        || d[i + 16..i + 20] != [0; 4]
        || d[i + 21] != 0
    {
        return None;
    }
    let mut p = i + 22;
    while p + 1 < d.len() && (0x20..=0x7e).contains(&d[p]) && d[p + 1] == 0 {
        p += 2;
    }
    if !d[p..].starts_with(&[4, 0, b'D', 0, b'P', 0]) {
        return None;
    }
    Some(MrmHit {
        start: i,
        end: p + 6,
        q1: f32_at(d, i)?,
        q3: f32_at(d, i + 8)?,
        dwell: f32_at(d, i + 12)?,
        len: d[i + 20],
        name: d[i + 22..p].to_vec(),
    })
}

fn transition_from_hit(d: &[u8], h: &MrmHit, end: usize) -> Transition {
    let p = |tag: &[u8]| param_after(d, h.start + 22, end, tag).map(|v| round(v, 2));
    Transition {
        q1: mass(h.q1),
        q3: mass(h.q3),
        dwell: h.dwell,
        name: ascii(&h.name),
        ce: p(&[4, 0, b'C', 0, b'E', 0]),
        dp: p(&[4, 0, b'D', 0, b'P', 0]),
        ep: p(&[4, 0, b'E', 0, b'P', 0]),
        cep: p(&[6, 0, b'C', 0, b'E', 0, b'P', 0]),
        cxp: p(&[6, 0, b'C', 0, b'X', 0, b'P', 0]),
        window_s: None,
    }
}

/// The table of a header that announces no count: the transitions found by their layout (Q1, 0, Q3, dwell, 0, name, `DP` tag), else a scan range and energies.
pub(super) fn guessed(d: &[u8], is_mrm: bool) -> Kind {
    let mut hits = Vec::new();
    let mut at = 0;
    while at < d.len() {
        match mrm_at(d, at) {
            Some(h) => {
                at = h.end;
                hits.push(h);
            }
            None => at += 1,
        }
    }
    hits.retain(|h| h.name.len() == h.len as usize && (is_mrm || !h.name.is_empty()));
    if !hits.is_empty() {
        let tr = hits
            .iter()
            .enumerate()
            .map(|(j, h)| transition_from_hit(d, h, hits.get(j + 1).map_or(d.len(), |n| n.start)))
            .collect();
        return Kind::Mrm(tr);
    }
    let mut ce: Vec<f64> = Vec::new();
    let mut at = 0;
    while at + 10 <= d.len() {
        if d[at..].starts_with(&[4, 0, b'C', 0, b'E', 0]) {
            let v = round(f32_at(d, at + 6).unwrap_or(0.0), 2);
            if !ce.contains(&v) {
                ce.push(v);
            }
            at += 10;
        } else {
            at += 1;
        }
    }
    crate::sortc::by(&mut ce, |a, b| a.total_cmp(b));
    let mut range = None;
    if d.len() >= 244 {
        let a = f32_at(d, 40).unwrap_or(f64::NAN);
        let b = if d.len() == 432 {
            f32_at(d, 240)
        } else {
            f32_at(d, 44)
        };
        if let Some(b) = b
            && 10.0 <= a
            && a < b
            && b <= 3000.0
        {
            range = Some([round(a, 2), round(b, 2)]);
        }
    }
    Kind::Scan {
        range,
        ce,
        ces: Vec::new(),
        dp: Vec::new(),
        precursor: None,
        code: None,
    }
}
