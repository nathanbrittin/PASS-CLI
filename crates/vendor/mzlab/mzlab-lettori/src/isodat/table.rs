//! What the program of the maker computed: the peak table of a continuous flow run, the results of each cycle of a dual inlet one.

use super::parts::{class, f64_at, find, text_at, texts, u32_at, words, EMPTY};
use mzlab_core::method_fields::Field;

/// The class of the first cell of a row.
const FIRST: &str = "CEvalDataIntTransferPart";
const IS_REFERENCE: &str = "Is Ref.?";

/// A cell: its label, value and unit.
struct Cell {
    gas: String,
    label: String,
    value: String,
    unit: String,
    at: usize,
    end: usize,
}

/// `[per mil]` without its brackets.
fn bare(unit: &str) -> String {
    let u = unit.trim();
    let inner = u.strip_prefix('[').and_then(|u| u.strip_suffix(']'));
    inner.unwrap_or(u).to_string()
}

/// The cell whose empty comment is at `p`: seven texts (name, label, format, gas, one with no use, unit, reference), then the bytes of the value.
fn cell_at(b: &[u8], p: usize) -> Option<Cell> {
    let [zero, version] = words(b, p + 4)?;
    if zero != 0 || !(6..=8).contains(&version) {
        return None;
    }
    let mut at = p + 12;
    let mut t: Vec<String> = Vec::with_capacity(7);
    for _ in 0..7 {
        let (one, end) = text_at(b, at)?;
        t.push(one);
        at = end;
    }
    let (_, end) = text_at(b, at + 4)?;
    // each version of the class has a number more
    let mut at = end + 4 * (version as usize - 6);
    let [one, mut size] = words(b, at)?;
    at += 8;
    if !(1..=2).contains(&one) || !t[2].starts_with('%') {
        return None;
    }
    let value = match (t[2].chars().last()?, size) {
        ('u', 4) => u32_at(b, at)?.to_string(),
        ('f', 8) => f64_at(b, at).filter(|v| v.is_finite())?.to_string(),
        ('s', 0) => {
            // a text comes with its own size
            size = u32_at(b, at + 4).filter(|n| *n < 2_000)?;
            at += 8;
            let raw = b.get(at..at + size as usize)?;
            let units: Vec<u16> = (raw.chunks_exact(2))
                .map(|c| u16::from_le_bytes([c[0], c[1]]))
                .collect();
            String::from_utf16_lossy(&units)
        }
        _ => return None,
    };
    let reference = t[6].trim();
    let unit = match (bare(&t[5]), reference) {
        (u, "") => u,
        (u, r) if u.is_empty() => format!("vs {r}"),
        (u, r) => format!("{u} vs {r}"),
    };
    Some(Cell {
        gas: std::mem::take(&mut t[3]),
        label: std::mem::take(&mut t[1]),
        value,
        unit,
        at: p,
        end: at + size as usize,
    })
}

/// The times and heights of one ion of a peak, from the numbers before its cells.
fn ions(b: &[u8], from: usize, to: usize) -> Vec<[f64; 6]> {
    let (mut v, mut at): (Vec<[f64; 6]>, usize) = (Vec::new(), from + 4);
    while at + 128 <= to.min(b.len()) {
        let ion = || {
            let [flags, mass, version, _] = words(b, at - 4)?;
            if !(1..0x1_0000).contains(&flags)
                || !(1..=3).contains(&version)
                || !(1..1_000).contains(&mass)
            {
                return None;
            }
            // start and background, top and height, end
            let n = [16, 24, 36, 44, 56].map(|k| f64_at(b, at + k).unwrap_or(f64::NAN));
            let [start, _, top, _, end] = n;
            let sound = n.iter().all(|x| x.is_finite() && x.abs() < 1e9);
            let new = v.iter().all(|i| i[0] != f64::from(mass));
            (new && sound && start > 1e-3 && start <= top && top <= end).then_some([
                f64::from(mass),
                n[0],
                n[1],
                n[2],
                n[3],
                n[4],
            ])
        };
        match ion() {
            Some(i) => {
                v.push(i);
                at += 64;
            }
            None => at += 1,
        }
    }
    v
}

/// The rows of the table from `from` on: where the numbers before each can start, and its cells.
fn groups(b: &[u8], from: usize) -> Vec<(usize, Vec<Cell>)> {
    let mut groups: Vec<(usize, Vec<Cell>)> = Vec::new();
    // a peak the analyst added has this cell before its number
    let mut early: Option<Cell> = None;
    let (mut at, mut last, mut open) = (from, from, false);
    while let Some(p) = find(b, &EMPTY, at) {
        at = p + 1;
        let Some(c) = cell_at(b, p) else {
            continue;
        };
        at = c.end;
        if c.label == IS_REFERENCE && !c.gas.is_empty() {
            early = Some(c);
            continue;
        }
        // the cells of a peak start with its number; after the last peak come the ones of the standards
        if c.label == "Nr." {
            groups.push((last, std::iter::once(c).chain(early.take()).collect()));
            (last, open) = (at, true);
        } else if let Some((_, g)) = groups.last_mut().filter(|_| open) {
            let new = g.iter().all(|x| x.label != c.label);
            open = new || c.label == IS_REFERENCE;
            if new {
                g.push(c);
            }
        }
    }
    groups
}

/// Whether an older dual inlet run is whole: its results are the last thing in the file, and after their last cell only the names of the standards, up to the last byte.
pub fn whole(b: &[u8]) -> bool {
    let rows = class(b, FIRST, 0).map_or(Vec::new(), |from| groups(b, from));
    let last = rows.last().and_then(|r| r.1.last());
    let names_end = |c: &Cell| texts(b, c.end, b.len()).last().map(|t| t.2);
    // much more after the cells is another part of the file, not the start of a cell
    last.is_some_and(|c| names_end(c) == Some(b.len()) || b.len() - c.end > 5_000)
}

/// The peak table of the maker, as fields of `method/1`: the peaks of a continuous flow run, or the reads of the standard and of the sample in an older dual inlet one.
pub fn peaks(b: &[u8]) -> Vec<Field> {
    let flow = class(b, "CGCPeakList", 0);
    let Some(from) = flow.or_else(|| class(b, FIRST, 0)) else {
        return Vec::new();
    };
    let mut out: Vec<Field> = Vec::new();
    // how many rows of the standard and of the sample, in this table
    let (mut seen, mut last) = ([0, 0], 0);
    for (before, cells) in &groups(b, from) {
        let Some(first) = cells.first() else {
            continue;
        };
        let number: usize = first.value.parse().unwrap_or(0);
        if number <= last {
            seen = [0, 0];
        }
        last = number;
        let is_standard = |c: &Cell| c.label == IS_REFERENCE && c.value != "0";
        let role = usize::from(cells.iter().any(is_standard));
        seen[role] += 1;
        let what = match flow {
            Some(_) => format!("peak {} {}", first.gas, first.value),
            None => format!("{} {}", ["cycle", "standard"][role], seen[role]),
        };
        let place = format!("isodat:{what}");
        // the second table of a dual inlet run repeats the first with other assumptions: only what it adds
        let known: Vec<String> = match flow {
            Some(_) => Vec::new(),
            None => (out.iter().filter(|f| f.origine == place))
                .map(|f| f.key.clone())
                .collect(),
        };
        let mut put = |key: &str, value: f64, unit: &str| {
            out.push(Field::new(&place, key, value).unit(unit));
        };
        let all = ions(b, *before, first.at);
        if let Some(i) = all.first() {
            put("start", i[1], "s");
            put("apex", i[3], "s");
            put("end", i[5], "s");
        }
        for i in &all {
            put(&format!("amplitude {}", i[0]), i[4], "mV");
            put(&format!("background {}", i[0]), i[2], "mV");
        }
        let new = |c: &&Cell| !known.contains(&c.label);
        for c in cells.iter().skip(1).filter(new) {
            out.push(Field::new(&place, &c.label, &c.value).unit(&c.unit));
        }
    }
    out
}

/// The results of each cycle of a dual inlet run (`d 45CO2/44CO2`, `AT% 13C/12C`).
pub fn cycles(b: &[u8]) -> Vec<Field> {
    let Some(from) = class(b, "CDualInletEvaluatedDataCollect", 0) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    let mut names: [String; 2] = Default::default();
    for (t, _, end) in texts(b, from, b.len()) {
        if t == "Gas Indices" {
            break;
        }
        if let Some([0, 1, 1, n]) = words(b, end) {
            let pair =
                |k: usize| Some((f64_at(b, end + 16 + 16 * k)?, f64_at(b, end + 24 + 16 * k)?));
            let label = names[0].trim();
            for (cycle, v) in (0..n.min(100_000) as usize).map_while(pair) {
                let sound = cycle.is_finite() && v.is_finite() && !label.is_empty();
                if !sound {
                    break;
                }
                let place = format!("isodat:cycle {}", cycle + 1.0);
                let unit = if label.starts_with("AT%") {
                    "%"
                } else {
                    "per mil"
                };
                out.push(Field::new(&place, label, v).unit(unit));
            }
        }
        names = [std::mem::take(&mut names[1]), t];
    }
    out
}
