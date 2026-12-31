//! The words of the header of a `.peg` or `.smp`: the version of ChromaTOF, the model, the times and the period of the modulator.

use super::{f64_at, find, u16_at, u32_at};
use mzlab_core::method_wiff::timestamp;

/// Seconds from 1899-12-30 (day 0 of the dates in the file) to 1970-01-01.
const EPOCH_1899: f64 = 25_569.0 * 86_400.0;
/// Seconds from 1601-01-01 to 1970-01-01.
const EPOCH_1601: i64 = 11_644_473_600;
/// The start of a text of 16-bit characters: its length follows.
const WIDE: [u8; 3] = [0xFF, 0xFE, 0xFF];
/// The longest period of a modulator that is taken as one, s.
const PERIOD_MAX: f64 = 60.0;

/// A date in days, on the clock of the computer; `None` out of the years 1990 to 2100.
pub fn days(d: f64) -> Option<String> {
    (32_874.0..73_051.0)
        .contains(&d)
        .then(|| timestamp((d * 86_400.0 - EPOCH_1899).round() as i64))
}

/// A time in units of 100 ns since 1601, UTC; `None` out of the same years.
pub fn filetime(ft: u64) -> Option<String> {
    let secs = (ft / 10_000_000) as i64 - EPOCH_1601;
    (631_152_000..4_102_444_800)
        .contains(&secs)
        .then(|| timestamp(secs) + "Z")
}

fn is_version(t: &str) -> bool {
    let parts: Vec<&str> = t.split('.').collect();
    (3..=4).contains(&parts.len())
        && parts
            .iter()
            .all(|p| !p.is_empty() && p.len() < 6 && p.bytes().all(|b| b.is_ascii_digit()))
}

/// The version after the word `Version` of a `.peg`.
pub fn version(head: &[u8]) -> Option<String> {
    const WORD: &[u8] = b"Version ";
    let mut from = 0;
    while let Some(i) = find(head.get(from..)?, WORD) {
        from += i + WORD.len();
        let rest = &head[from..];
        let end = rest
            .iter()
            .position(|&b| b != b'.' && !b.is_ascii_digit())?;
        let t = std::str::from_utf8(&rest[..end]).unwrap_or_default();
        if is_version(t) {
            return Some(t.to_string());
        }
    }
    None
}

/// The first text of 16-bit characters of a newer `.smp` that is a version.
pub fn wide_version(head: &[u8]) -> Option<String> {
    let starts = head.windows(4).enumerate().filter(|(_, w)| w[..3] == WIDE);
    starts
        .filter_map(|(i, w)| {
            let units = head.get(i + 4..i + 4 + 2 * usize::from(w[3]))?;
            let ascii = units.chunks_exact(2).all(|c| c[1] == 0);
            let t: String = units.chunks_exact(2).map(|c| char::from(c[0])).collect();
            (ascii && is_version(&t)).then_some(t)
        })
        .next()
}

/// The period of the modulator, s: `1` when it is on (32 bits) and `0`, `1`, `100` (16 bits each), the period, `-1`, then the hot and the cold time of the two stages in ms, which last half of it.
pub fn modulation(head: &[u8]) -> Option<f64> {
    let lone = (-1.0f64).to_le_bytes();
    let at = |i: usize| {
        let period = f64_at(head, i - 8);
        let half = u64::from(u32_at(head, i + 8)) + u64::from(u32_at(head, i + 12));
        let same = u64::from(u32_at(head, i + 16)) + u64::from(u32_at(head, i + 20));
        let on = u32_at(head, i - 18) == 1;
        let marks = on && u16_at(head, i - 12) == 1 && u16_at(head, i - 10) == 100;
        let fits = period > 0.0
            && period <= PERIOD_MAX
            && half == same
            && half > 0
            && half as f64 <= period * 1000.0;
        (marks && fits).then_some(period)
    };
    let hits = head.windows(8).enumerate().filter(|(_, w)| **w == lone);
    hits.filter(|(i, _)| *i >= 18).find_map(|(i, _)| at(i))
}
