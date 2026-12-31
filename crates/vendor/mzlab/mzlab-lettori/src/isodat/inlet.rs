//! Dual inlet (`.did`, `.caf`): the standard and the sample enter in turn, and each read is one number per collector with the clock of the computer.

use super::cups::{labels, of_table, Cup, Label, MOST};
use super::parts::{as_text, class, f64_at, find, texts, u32_at, words, EMPTY};

#[derive(Clone, Debug)]
pub struct Read {
    pub standard: bool,
    /// The file gives the read a name, which says what it is.
    named: bool,
    /// Milliseconds of the clock of the computer.
    pub tick: u32,
    pub y: Vec<f64>,
}

pub struct Inlet {
    pub reads: Vec<Read>,
    pub cups: Vec<Option<Cup>>,
    /// Reads the file announces.
    pub declared: usize,
    /// The reads have names (`.did`).
    pub named: bool,
}

fn read_at(b: &[u8], p: usize) -> Option<(Read, usize)> {
    let [zero, two, tick, none, version, n] = words(b, p + 4)?;
    let n = n as usize;
    // the part before each read has the same start and 2, 1 in the last places
    if (zero, two, none) != (0, 2, 0) || !(3..20).contains(&version) || !(1..=MOST).contains(&n) {
        return None;
    }
    let at = p + 28;
    let y: Vec<f64> = (0..n).map_while(|k| f64_at(b, at + 8 * k)).collect();
    let sound = y.len() == n && y.iter().all(|v| v.is_finite() && v.abs() < 1e9);
    let read = Read {
        standard: false,
        named: false,
        tick,
        y,
    };
    sound.then_some((read, at + 8 * n))
}

/// The reads of one block, from the end of its name to `to`.
fn block(b: &[u8], from: usize, to: usize, standard: bool) -> Vec<Read> {
    let (mut v, mut at, mut last) = (Vec::new(), from, from);
    while let Some(p) = find(&b[..to], &EMPTY, at) {
        at = p + 1;
        let Some((mut r, end)) = read_at(&b[..to], p) else {
            continue;
        };
        // `Standard Pre`, the first read of the standard, is in the block of the sample
        let named = texts(b, last, p).filter(|(t, ..)| !t.is_empty()).last();
        r.named = named.is_some();
        r.standard = standard || named.is_some_and(|(t, ..)| t.starts_with("Standard"));
        v.push(r);
        (at, last) = (end, end);
    }
    v
}

pub fn read(b: &[u8], all: &[Vec<Cup>]) -> Inlet {
    let from = class(b, "CDualInletRawData", 0).unwrap_or(0);
    let place = |t: &str| {
        let mark = as_text(t);
        let at = find(b, &mark, from)?;
        let end = find(b, &mark, at + 1).unwrap_or(at) + mark.len();
        let n = u32_at(b, end + 8).filter(|&n| n < 100_000).unwrap_or(0);
        Some((at, end, n as usize))
    };
    let standard = place("DualInlet RawData Standard Block");
    let sample = place("DualInlet RawData Sample Block");
    // the results that follow name themselves
    let after = sample.or(standard).map_or(from, |p| p.1);
    let stops = ["Index to Mass", "Pre Calculated", "Result Data List Block"];
    let stop = stops
        .iter()
        .filter_map(|t| find(b, &as_text(t), after))
        .min();
    let stop = stop.unwrap_or(b.len());
    let mut reads = Vec::new();
    if let Some((_, end, _)) = standard {
        reads.extend(block(b, end, sample.map_or(stop, |s| s.0), true));
    }
    if let Some((_, end, _)) = sample {
        reads.extend(block(b, end, stop, false));
    }
    let declared = [standard, sample].iter().flatten().map(|p| p.2).sum();
    // every read of a file has the same collectors
    let n = reads.first().map_or(0, |r: &Read| r.y.len());
    reads.retain(|r| r.y.len() == n);
    let own = labels(b, stop, (stop + 4_000).min(b.len()), n);
    let own = own.unwrap_or_default().into_iter();
    let own = own.filter_map(|l| match l {
        Label::Mass(c) => Some(c),
        Label::Number(_) => None,
    });
    let cups = of_table(own.collect(), all, 0, n);
    in_order(&mut reads);
    let named = reads.iter().any(|r| r.named);
    Inlet {
        named,
        reads,
        cups,
        declared,
    }
}

/// Puts the reads in the order of the clock, which starts again from zero after 49 days. The standard comes first: a file that does not name its reads has the first
/// of the standard among those of the sample.
fn in_order(reads: &mut [Read]) {
    let ticks = || reads.iter().map(|r| r.tick);
    let (lo, hi) = (ticks().min().unwrap_or(0), ticks().max().unwrap_or(0));
    let turned = hi - lo > u32::MAX / 2;
    let start = if turned {
        ticks().filter(|&t| t > u32::MAX / 2).min().unwrap_or(0)
    } else {
        lo
    };
    for r in reads.iter_mut() {
        r.tick = r.tick.wrapping_sub(start);
    }
    mzlab_core::sortc::slice_by_key(reads, |r| r.tick);
    if let Some(r) = reads.first_mut().filter(|r| !r.named) {
        r.standard = true;
    }
}
