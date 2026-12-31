//! The collectors: the mass each one was set to, its resistor and its number on the instrument.

use super::parts::{class, f64_at, find, text_at, u32_at, words, EMPTY};

/// The most collectors an instrument is taken to have.
pub const MOST: usize = 32;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cup {
    pub mz: f64,
    /// Its number on the instrument, from 1; 0 when the file does not say it.
    pub number: u32,
    /// Ohm.
    pub resistor: Option<f64>,
}

fn plausible(mz: f64) -> bool {
    (0.5..1_000.0).contains(&mz)
}

/// The collectors of each gas configuration, in the order of the configurations: a mass, a place in the list, a resistor and the number of the cup.
pub fn configurations(b: &[u8]) -> Vec<Vec<Cup>> {
    let mut all: Vec<Vec<Cup>> = Vec::new();
    let Some(mut at) = class(b, "CEvalIntegrationUnitHWInfoStore", 0) else {
        return all;
    };
    // one collector follows the other: a long way without any is the end of the lists
    let mut end = at + 400;
    while let Some(p) = find(&b[..end.min(b.len())], &EMPTY, at) {
        at = p + 1;
        let cup = || {
            let [zero, one] = words(b, p + 4)?;
            let mz = f64_at(b, p + 12)?;
            let place = u32_at(b, p + 20)? as usize;
            let ohm = f64_at(b, p + 24)?;
            let number = u32_at(b, p + 32)?;
            let sound = (zero, one) == (0, 1)
                && plausible(mz)
                && ohm > 1.0
                && ohm.is_finite()
                && place < MOST;
            let cup = Cup {
                mz,
                number: if number <= MOST as u32 { number } else { 0 },
                resistor: Some(ohm),
            };
            sound.then_some((place, cup))
        };
        let Some((place, cup)) = cup() else {
            continue;
        };
        end = p + 400;
        match all.last_mut() {
            Some(l) if place == l.len() => l.push(cup),
            _ if place == 0 => all.push(vec![cup]),
            _ => break,
        }
    }
    all
}

/// The collectors written after the points of a gas (newer files): a number and a mass.
pub fn after_points(b: &[u8], from: usize, to: usize) -> Vec<Cup> {
    let (mut v, mut at) = (Vec::new(), from);
    let to = to.min(b.len());
    while let Some(p) = find(&b[..to], &EMPTY, at) {
        at = p + 1;
        let (Some([0, 4, number]), Some(mz), Some(1.0)) =
            (words(b, p + 4), f64_at(b, p + 16), f64_at(b, p + 24))
        else {
            continue;
        };
        if plausible(mz) && number as usize <= MOST {
            v.push(Cup {
                mz,
                number,
                resistor: None,
            });
        }
    }
    v
}

/// What the label of a trace says: `Mass 44`, `Mass  44.00 [C1]` or `Cup 2`.
pub enum Label {
    Mass(Cup),
    Number(u32),
}

pub fn label(t: &str) -> Option<Label> {
    if let Some(n) = t.strip_prefix("Cup ") {
        return n.trim().parse().ok().map(Label::Number);
    }
    let rest = t.strip_prefix("Mass ")?.trim();
    let (mass, cup) = rest.split_once('[').unwrap_or((rest, ""));
    let mz = mass.trim().parse().ok().filter(|&m| plausible(m))?;
    let number = cup.trim_start_matches('C').trim_end_matches(']').parse();
    Some(Label::Mass(Cup {
        mz,
        number: number.unwrap_or(0),
        resistor: None,
    }))
}

/// The `n` labels in a row from `from` on, before `to`; none when there are fewer.
pub fn labels(b: &[u8], from: usize, to: usize, n: usize) -> Option<Vec<Label>> {
    let mut v = Vec::new();
    let mut at = from;
    while v.len() < n {
        at = find(&b[..to.min(b.len())], &EMPTY[..3], at)?;
        let Some((t, end)) = text_at(b, at) else {
            at += 1;
            continue;
        };
        at = end;
        match label(&t) {
            Some(l) => v.push(l),
            None if !v.is_empty() => return None,
            None => {}
        }
    }
    Some(v)
}

/// The collectors of a table of `n` columns: `own` when there is one for each column, else the configuration `k` of the instrument, else the only one with that many.
pub fn of_table(own: Vec<Cup>, all: &[Vec<Cup>], k: usize, n: usize) -> Vec<Option<Cup>> {
    let fits = |c: &&Vec<Cup>| c.len() == n;
    let near = all.get(k).filter(fits);
    if own.len() == n {
        let full = |c: Cup| {
            let same = |x: &&Cup| x.mz == c.mz;
            let known = near.and_then(|l| l.iter().find(same));
            Some(Cup {
                number: if c.number > 0 {
                    c.number
                } else {
                    known.map_or(0, |x| x.number)
                },
                resistor: known.and_then(|x| x.resistor),
                ..c
            })
        };
        return own.into_iter().map(full).collect();
    }
    let mut same = all.iter().filter(fits);
    let only = match (same.next(), same.next()) {
        (one, None) => one,
        _ => None,
    };
    match near.or(only) {
        Some(l) => l.iter().copied().map(Some).collect(),
        None => vec![None; n],
    }
}
