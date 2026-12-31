//! The spectra of the run, their times, and how each one decodes. `find` says where they are.

use super::props::Props;
use super::tree::Tree;
use super::{broken, f64_at, u32_at};
use crate::tof_frames::Point;
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;

/// The channels of a block of `SIMSData`.
const MACRO: u32 = 256;
/// The channels of 50 ps in a flight time of 0.8 ms, longer than any.
const CHANNELS: usize = 1 << 24;
/// The phases a run can have.
const PHASES: u32 = 64;
/// Before the masses of an Orbitrap spectrum of the raw run.
const PACKET: usize = 20;
/// `SIMSData` up to this size is kept in memory: a spectrum takes a piece of each of its blocks.
const HELD: u64 = 128 << 20;

/// m/z = ((bin * step - k0) / sf) squared.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Law {
    pub sf: f64,
    pub k0: f64,
    pub step: f64,
}

impl Law {
    pub fn mz(&self, bin: u32) -> Option<f64> {
        let t = f64::from(bin) * self.step - self.k0;
        let r = t / self.sf;
        (t > 0.0).then_some(r * r)
    }
}

/// The ions of one scan in one block of `SIMSData`.
pub(super) struct Piece {
    pub scan: u32,
    pub block: u32,
    pub at: u64,
    pub len: u32,
}

/// A value read piece by piece, or held when it is small or packed.
pub(super) enum Stored {
    Held(Vec<u8>),
    Place(u64, u64),
}

impl Stored {
    pub fn open(tree: &mut Tree, at: u64, limits: &Limits) -> Result<Stored> {
        match tree.place(at) {
            Ok((at, len)) if len > HELD.min(limits.byte / 8) => Ok(Stored::Place(at, len)),
            _ => tree.value(at).map(Stored::Held),
        }
    }
    fn len(&self) -> u64 {
        match self {
            Stored::Held(b) => b.len() as u64,
            Stored::Place(_, len) => *len,
        }
    }
    pub fn part(&self, tree: &mut Tree, from: u64, len: u64) -> Result<Vec<u8>> {
        if from.checked_add(len).is_none_or(|end| end > self.len()) {
            return Err(broken("data shorter than its index"));
        }
        match self {
            Stored::Held(b) => Ok(b[from as usize..(from + len) as usize].to_vec()),
            Stored::Place(at, _) => tree.bytes(at + from, len),
        }
    }
}

pub(super) enum Points {
    /// The list of the ions of each scan, in packed parts, with the shift of the flight time in each column of the image.
    Ions(Vec<Vec<u64>>, Vec<i32>),
    /// Counts in every bin, `u32` or `f32`.
    Bins(Vec<(u64, bool)>),
    Events {
        data: Stored,
        pieces: Vec<Piece>,
        event: usize,
    },
    /// The spectra of an Orbitrap: the raw ones, or all in two lists with the place where each one ends.
    Packets(Vec<u64>),
    Lists {
        mass: Stored,
        height: Stored,
        ends: Vec<u32>,
    },
}

/// The points of one spectrum.
pub enum Decoded {
    Bins(Vec<Point>),
    Lines(Vec<f64>, Vec<f64>),
}

/// The ion chosen before the Orbitrap, for a run that has only one method.
#[derive(Debug, Clone, Copy)]
pub struct Chosen {
    pub mz: f64,
    pub width: Option<f64>,
    pub energy: Option<f64>,
}

pub struct Run {
    pub(super) points: Points,
    /// One for all the spectra, or one for each.
    pub(super) laws: Vec<Law>,
    /// Minutes from the start of the run; empty when the file does not say them.
    pub times: Vec<f64>,
    pub spectra: usize,
    /// How many scans over the surface, and the shots of each spectrum, for a data set.
    pub(super) scans: u32,
    pub(super) shots: Vec<u32>,
    /// The place on the surface of each spectrum, column and row, when each one has its own.
    pub pixels: Vec<(u32, u32)>,
    pub polarity: i8,
    pub orbitrap: bool,
    pub level: u8,
    pub chosen: Option<Chosen>,
    /// The settings at the start and at the end of the run; a file can have one of the two.
    pub start: Props,
    pub end: Props,
}

impl Run {
    pub(super) fn new(points: Points, spectra: usize, start: Props, end: Props) -> Run {
        let mut run = Run {
            points,
            laws: Vec::new(),
            times: Vec::new(),
            spectra,
            scans: 0,
            shots: Vec::new(),
            pixels: Vec::new(),
            polarity: 0,
            orbitrap: false,
            level: 1,
            chosen: None,
            start,
            end,
        };
        let sign = run.number("Context.MassScale.Polarity");
        run.polarity = sign.map_or(0, |s| s.clamp(-1.0, 1.0) as i8);
        run
    }

    /// A setting, from the end of the run first: there the totals are known.
    pub fn number(&self, name: &str) -> Option<f64> {
        self.end.number(name).or_else(|| self.start.number(name))
    }

    pub fn text(&self, name: &str) -> Option<&str> {
        self.end.text(name).or_else(|| self.start.text(name))
    }

    /// The times of spectra that follow each other, from the shots of each one.
    pub(super) fn times_of(&mut self, shots: &[u32]) {
        let Some(cycle) = self.number("Measurement.CycleTime").filter(|c| *c > 0.0) else {
            return;
        };
        if shots.len() < self.spectra {
            return;
        }
        let mut done = 0u64;
        self.times = shots[..self.spectra]
            .iter()
            .map(|&n| {
                let t = done as f64 * cycle / 60.0;
                done += u64::from(n);
                t
            })
            .collect();
    }

    /// The method of the Orbitrap. A run can go through several phases, each with its analyser and its method: `phase` counts them from 0.
    pub(super) fn orbitrap_method(&mut self, phase: Option<u32>) {
        self.orbitrap = true;
        let phases = self.number("Acquisition.NumPhases").unwrap_or(1.0) as u32;
        let is = |n: &u32| self.text(&format!("Acquisition.#{n}.Type")) == Some("Orbitrap");
        let mut list = (1..=phases.min(PHASES)).filter(is);
        let only = match (list.next(), list.next()) {
            (Some(n), None) => Some(n),
            _ => (phases == 1).then_some(1),
        };
        let Some(n) = phase.map(|p| p + 1).or(only) else {
            // which phase a spectrum belongs to is not known
            self.level = 0;
            return;
        };
        let of = |name: &str| self.number(&format!("Acquisition.#{n}.{name}"));
        let level = of("ScanParameters.MSOrder").unwrap_or(1.0).clamp(1.0, 10.0) as u8;
        let mz = of("ScanParameters.MSMS.IsolationRange.Center");
        let chosen = mz.filter(|m| level > 1 && *m > 0.0).map(|mz| Chosen {
            mz,
            width: of("ScanParameters.MSMS.IsolationRange.Width").filter(|w| *w > 0.0),
            energy: of("ScanParameters.MSMS.CollisionEnergy").filter(|e| *e > 0.0),
        });
        if let Some(p) = of("Polarity") {
            self.polarity = p.clamp(-1.0, 1.0) as i8;
        }
        (self.level, self.chosen) = (level, chosen);
    }

    /// The m/z of a bin of spectrum `k`.
    pub fn law(&self, k: usize) -> Option<Law> {
        self.laws.get(k).or(self.laws.first()).copied()
    }

    /// The channels added to the flight time of the first and of the last column of the image.
    pub fn shift(&self) -> Option<(i32, i32)> {
        match &self.points {
            Points::Ions(_, shift) => Some((*shift.first()?, *shift.last()?)),
            _ => None,
        }
    }

    pub fn decode(&self, tree: &mut Tree, k: usize) -> Result<Decoded> {
        let lost = || broken("no such spectrum");
        match &self.points {
            Points::Ions(scans, shift) => {
                let parts = scans.get(k).ok_or_else(lost)?;
                ions(tree, parts, shift).map(Decoded::Bins)
            }
            Points::Bins(list) => {
                let &(at, real) = list.get(k).ok_or_else(lost)?;
                let b = tree.value(at)?;
                let one = |c: &[u8]| {
                    let w = u32_at(c, 0).unwrap_or(0);
                    match real {
                        true => f32::from_bits(w) as i32,
                        false => i32::try_from(w).unwrap_or(i32::MAX),
                    }
                };
                let counts = b.chunks_exact(4).map(one).enumerate();
                Ok(Decoded::Bins(
                    counts
                        .filter(|c| c.1 > 0)
                        .map(|(i, y)| (i as u32, 0, y))
                        .collect(),
                ))
            }
            Points::Events {
                data,
                pieces,
                event,
            } => events(tree, data, pieces, *event, k as u32).map(Decoded::Bins),
            Points::Packets(list) => {
                let b = tree.value(*list.get(k).ok_or_else(lost)?)?;
                let values = b.get(PACKET..).unwrap_or_default();
                let n = values.len() / 16;
                let real = |i: usize| f64_at(values, 8 * i).unwrap_or(0.0);
                Ok(Decoded::Lines(
                    (0..n).map(real).collect(),
                    (n..2 * n).map(real).collect(),
                ))
            }
            Points::Lists { mass, height, ends } => {
                let end = u64::from(*ends.get(k).ok_or_else(lost)?);
                let first = k.checked_sub(1).map_or(0, |p| u64::from(ends[p]));
                let n = end.checked_sub(first).ok_or_else(lost)?;
                let law = self.law(k).ok_or_else(lost)?;
                let m = mass.part(tree, first * 4, n * 4)?;
                let y = height.part(tree, first * 8, n * 8)?;
                let bins = m.chunks_exact(4).map(|c| u32_at(c, 0).unwrap_or(0));
                Ok(Decoded::Lines(
                    // here the time is the frequency: the law is upside down
                    bins.map(|b| law.sf / (law.k0 - f64::from(b)).powi(2))
                        .collect(),
                    y.chunks_exact(8)
                        .map(|c| f64_at(c, 0).unwrap_or(0.0))
                        .collect(),
                ))
            }
        }
    }
}

/// The ions of a scan by channel. A word starting with C0 is the column of the ions that follow, the other marked ones are the row and the pixel.
fn ions(tree: &mut Tree, parts: &[u64], shift: &[i32]) -> Result<Vec<Point>> {
    // how many ions each channel has: a scan of an image can have hundreds of millions
    let mut counts: Vec<i32> = Vec::new();
    let mut now = 0i32;
    for &at in parts {
        for c in tree.value(at)?.chunks_exact(4) {
            let w = u32_at(c, 0).unwrap_or(0);
            if w >> 24 == 0xC0 {
                now = shift.get((w & 0xFFFF) as usize).copied().unwrap_or(0);
            } else if w >> 30 == 0 {
                let channel = w.saturating_add_signed(now) as usize;
                if channel >= counts.len() {
                    if channel >= CHANNELS {
                        return Err(broken("a flight time out of range"));
                    }
                    counts.resize((channel + 1).next_power_of_two(), 0);
                }
                counts[channel] = counts[channel].saturating_add(1);
            }
        }
    }
    let ions = counts.into_iter().enumerate().filter(|c| c.1 > 0);
    Ok(ions.map(|(i, y)| (i as u32, 0, y)).collect())
}

/// The ions of scan `k`: in each piece, a word with the channel and the number of ions less one, then the column and the row of each.
fn events(
    tree: &mut Tree,
    data: &Stored,
    pieces: &[Piece],
    event: usize,
    k: u32,
) -> Result<Vec<Point>> {
    let first = pieces.partition_point(|p| p.scan < k);
    let mut out: Vec<Point> = Vec::new();
    for p in pieces[first..].iter().take_while(|p| p.scan == k) {
        let b = data.part(tree, p.at, u64::from(p.len))?;
        let mut at = 0;
        while at < b.len() {
            let w = u32_at(&b, at).ok_or_else(|| broken("SIMSData"))?;
            let n = (w >> 8) + 1;
            at = at.saturating_add(4 + event.saturating_mul(n as usize));
            if at > b.len() {
                return Err(broken("SIMSData"));
            }
            let bin = p.block.saturating_mul(MACRO) + w % MACRO;
            let n = n as i32;
            match out.last_mut().filter(|l| l.0 == bin) {
                Some(l) => l.2 = l.2.saturating_add(n),
                None => out.push((bin, 0, n)),
            }
        }
    }
    Ok(out)
}
