//! Writes `.peg` and `.smp` files (docs/agenti/leco.md) for the tests: a matrix of integer masses, the same inside a `.smp`, and the profiles of the newer
//! files with a packer of their vectors. Invented numbers only.
#![allow(dead_code)]

/// A run of integer masses.
#[derive(Clone)]
pub struct Peg {
    pub magic: &'static [u8; 4],
    pub masses: usize,
    pub first: u16,
    pub spectra: usize,
    pub rate: f64,
    pub delay: f64,
    /// Bytes of the status of each spectrum: 4, 2 in the older files, 14 in one.
    pub status: usize,
    /// The period and whether the modulator is on.
    pub modulation: Option<(f64, bool)>,
    pub version: &'static str,
    /// Days from 1899-12-30.
    pub date: f64,
    pub segments: u16,
}

/// A run of one dimension: 40 spectra of 12 masses.
pub fn peg() -> Peg {
    Peg {
        magic: b"Hs&S",
        masses: 12,
        first: 50,
        spectra: 40,
        rate: 20.0,
        delay: 120.0,
        status: 4,
        modulation: None,
        version: "4.44.0.0",
        date: 41_000.25,
        segments: 1,
    }
}

/// A run of an older instrument, and a GCxGC run of ChromaTOF 4.60.
pub fn old() -> Peg {
    Peg {
        status: 2,
        version: "",
        spectra: 33,
        ..peg()
    }
}

pub fn gcxgc() -> Peg {
    Peg {
        magic: b"Is&S",
        rate: 100.0,
        spectra: 600,
        modulation: Some((3.0, true)),
        ..peg()
    }
}

impl Peg {
    /// The value of row `m` in spectrum `k` as the file keeps it: a peak at spectrum 15 whose scale grows with the mass, and some zeros.
    pub fn value(&self, m: usize, k: usize) -> u16 {
        if (m + k).is_multiple_of(7) {
            return 0;
        }
        let far = k.abs_diff(15) as u16;
        let scale = (m % 4) as u16;
        (scale << 13) | (1 + m as u16 * 10 + 500 / (1 + far))
    }

    pub fn counts(&self, m: usize, k: usize) -> f64 {
        let v = self.value(m, k);
        f64::from(v & 0x1FFF) * 8f64.powi(i32::from(v >> 13))
    }

    pub fn bytes(&self) -> Vec<u8> {
        let mut b = self.magic.to_vec();
        b.extend(1u32.to_le_bytes());
        b.extend(28u32.to_le_bytes());
        b.extend([0; 16]); // the places of the parts, below
        if !self.version.is_empty() {
            let t = format!("Version {} optimized for Pegasus", self.version);
            b.extend(t.as_bytes());
        }
        if let Some((p, on)) = self.modulation {
            b.extend([u8::from(on), 0, 0, 0, 0, 0, 1, 0, 0x64, 0]);
            b.extend(p.to_le_bytes());
            b.extend((-1.0f64).to_le_bytes());
            let ms = (p * 1000.0) as u32;
            for n in [ms * 3 / 8, ms / 8, ms * 3 / 8, ms / 8] {
                b.extend(n.to_le_bytes());
            }
        }
        b.extend((self.spectra as u32).to_le_bytes());
        b.extend(self.delay.to_le_bytes());
        b.extend([0; 32]);
        b.extend(1.8f64.to_le_bytes());
        b.extend(17.0f64.to_le_bytes());
        b.extend([0; 6]);
        b.extend(self.segments.to_le_bytes());
        b.extend([0xFF, 0xFF, 1, 0, 11, 0]);
        b.extend(b"CItrSegment");
        b.extend(0x66u16.to_le_bytes());
        b.extend(0.0f64.to_le_bytes());
        b.extend((self.spectra as f64 / self.rate).to_le_bytes());
        b.extend(self.first.to_le_bytes());
        b.extend((self.masses as u16).to_le_bytes());
        b.extend(self.rate.to_le_bytes());
        b.extend(1500.0f64.to_le_bytes());
        b.extend([7; 21]);
        let data = b.len();
        b.extend([0; 4]);
        for m in 0..self.masses {
            for k in 0..self.spectra {
                b.extend(self.value(m, k).to_le_bytes());
            }
        }
        b.resize(b.len() + self.status * self.spectra, b'\n');
        let end = b.len();
        b.resize(end + 40, 0);
        b.extend(self.date.to_le_bytes());
        for (i, n) in [data, end, end + 32, b.len()].into_iter().enumerate() {
            b[12 + 4 * i..16 + 4 * i].copy_from_slice(&(n as u32).to_le_bytes());
        }
        b
    }

    /// The same run inside a `.smp`.
    pub fn smp(&self) -> Vec<u8> {
        let mut b = vec![0xCE, 0xC0, 0xC0, 0x1E, 2, 0];
        b.extend(90u32.to_le_bytes());
        b.resize(90, 3);
        b.extend(b".Peg");
        b.extend(self.bytes());
        b.extend([9; 30]);
        b
    }
}

/// Packs the vectors of a tile: the lowest bit of each 32-bit word first.
#[derive(Default)]
pub struct Packer {
    bits: Vec<bool>,
    width: i64,
    /// The last group had fewer values than places: no code follows.
    done: bool,
}

impl Packer {
    pub fn new() -> Packer {
        Packer {
            bits: Vec::new(),
            width: 8,
            done: false,
        }
    }

    pub fn put(&mut self, v: u64, n: usize) {
        self.bits.extend((0..n).map(|i| v >> i & 1 == 1));
    }

    fn widen(&mut self, width: i64) {
        let by = width - self.width;
        self.width = width;
        // how much more than four, and in steps of nine
        let far = by.unsigned_abs() as i64 - 5;
        match by {
            -4..=4 => self.put((by + 4) as u64, 4),
            _ if by > 0 => {
                for _ in 0..=far / 9 {
                    self.put(10, 4);
                }
                self.put((far % 9) as u64, 4);
            }
            _ => {
                for _ in 0..=far / 9 {
                    self.put(9, 4);
                }
                self.put((8 - far % 9) as u64, 4);
            }
        }
    }

    fn group(&mut self, values: &[i64], places: usize) {
        let bits = |v: &i64| 64 - v.unsigned_abs().leading_zeros() as i64;
        let most = values.iter().map(bits).max().unwrap_or(0);
        self.widen(if most == 0 && places == values.len() {
            0
        } else {
            most.max(1) + 1
        });
        let width = self.width as usize;
        for v in values {
            self.put(v.unsigned_abs() << 1 | u64::from(*v < 0), width);
        }
        // the end of a last group is marked where the words have room for a value
        let room = self.bits.len().next_multiple_of(32) - self.bits.len();
        if values.len() < places && room >= width {
            self.put(1, width);
            self.done = true;
        } else if values.len() < places {
            self.done = true;
        }
    }

    fn gap(&mut self, n: usize) {
        match n {
            0 => {}
            1 => self.put(11, 4),
            2..=16 => {
                self.put(12, 4);
                self.put(n as u64 - 1, 4);
            }
            _ => {
                self.put(15, 4);
                self.put(0, 4);
                self.put(n as u64 - 1, 16);
            }
        }
    }

    pub fn words(mut self) -> Vec<u8> {
        self.bits
            .resize(self.bits.len().next_multiple_of(32), false);
        let byte = |b: &[bool]| b.iter().rev().fold(0u8, |a, &x| a << 1 | u8::from(x));
        self.bits.chunks(8).map(byte).collect()
    }
}

/// `v` packed as the files have it: differences, with the zeros between two groups as gaps and those inside a group as values.
pub fn pack(v: &[i64]) -> Vec<u8> {
    let mut p = Packer::new();
    let end = v.iter().rposition(|&x| x != 0).map_or(0, |i| i + 1);
    let (mut last, mut at, mut room) = (0, 0, 1);
    while at < end {
        let skip = v[at..].iter().take_while(|&&x| x == 0).count();
        p.gap(skip);
        at += skip;
        let group = &v[at..end.min(at + room)];
        let steps: Vec<i64> = group
            .iter()
            .map(|&x| x - std::mem::replace(&mut last, x))
            .collect();
        p.group(&steps, room);
        (at, room) = (at + group.len(), 4);
    }
    if !p.done {
        p.put(0xEF, 8);
    }
    p.words()
}

/// A run of profiles: `spectra` by `bins`, in tiles of 100 by 133.
#[derive(Clone)]
pub struct Smp {
    pub spectra: usize,
    pub bins: usize,
    pub version: &'static str,
}

pub fn profiles() -> Smp {
    Smp {
        spectra: 230,
        bins: 420,
        version: "5.20.1.0",
    }
}

const STEP: (usize, usize) = (100, 133);
const LAW: [f64; 3] = [0.1, -0.0005, 6e-7];
const FIRST: u32 = 5000;

impl Smp {
    pub fn time(k: usize) -> f64 {
        (240.0 + k as f64 * 0.05) / 60.0
    }

    pub fn mz(i: usize) -> f64 {
        let t = (f64::from(FIRST) + i as f64) * 2.0;
        LAW[0] + t * (LAW[1] + t * LAW[2])
    }

    fn cuts(len: usize, step: usize) -> Vec<std::ops::Range<usize>> {
        let n = (len / step).max(1);
        (0..n)
            .map(|t| t * step..if t + 1 == n { len } else { (t + 1) * step })
            .collect()
    }

    /// The products of the tile over `t` and `m`: a background, then a peak whose vectors are zero where they add nothing.
    fn products(t: &std::ops::Range<usize>, m: &std::ops::Range<usize>) -> Vec<[Vec<i64>; 2]> {
        let peak = |r: &std::ops::Range<usize>, top: usize, high: i64| {
            let y = |i: usize| high / (1 + (i.abs_diff(top) as i64).pow(2)) - 3;
            r.clone().map(|i| y(i).max(0)).collect::<Vec<_>>()
        };
        let flat = |r: &std::ops::Range<usize>| r.clone().map(|i| 20 + (i % 5) as i64).collect();
        vec![
            [flat(t), flat(m)],
            [peak(t, t.start + 40, 90_000), peak(m, m.start + 60, 5_000)],
        ]
    }

    /// Points, one spectrum after the other.
    pub fn points(&self) -> Vec<Vec<f64>> {
        let mut out = vec![vec![0.0; self.bins]; self.spectra];
        for t in Self::cuts(self.spectra, STEP.0) {
            for m in Self::cuts(self.bins, STEP.1) {
                for [a, b] in Self::products(&t, &m) {
                    for (k, a) in t.clone().zip(&a) {
                        for (i, b) in m.clone().zip(&b) {
                            out[k][i] += 0.25 * *a as f64 * *b as f64;
                        }
                    }
                }
            }
        }
        out
    }

    /// The header of the profiles, with the total and the highest point of each spectrum.
    fn header(&self, index: usize, data: usize, count: usize) -> Vec<u8> {
        let mut h = b"SATRFACT".to_vec();
        h.resize(192, 0);
        let mut put = |at: usize, v: &[u8]| h[at..at + v.len()].copy_from_slice(v);
        for (at, v) in [
            (28, 400),
            (36, index),
            (44, data),
            (56, self.spectra),
            (64, self.spectra),
            (152, STEP.1),
            (160, STEP.0),
            (168, count),
            (176, 50),
        ] {
            put(at, &(v as u64).to_le_bytes());
        }
        // 20 spectra a second: 1000 pulses of 25,000 bins of 2 ns
        for (at, v) in [
            (8, 2),
            (72, 500_000_000),
            (76, FIRST),
            (80, self.bins as u32),
            (84, 25_000),
            (88, 1000),
            (92, 1000),
            (144, 2),
        ] {
            put(at, &v.to_le_bytes());
        }
        for (i, c) in LAW.iter().enumerate() {
            put(96 + 8 * i, &c.to_le_bytes());
        }
        // 2021-01-02T03:04:05Z
        put(120, &132_540_302_450_000_000u64.to_le_bytes());
        put(136, &240.0f64.to_le_bytes());
        h.resize(400, 0);
        for p in self.points() {
            h.extend(p.iter().sum::<f64>().to_le_bytes());
            h.extend(p.iter().copied().fold(0.0, f64::max).to_le_bytes());
        }
        h
    }

    /// The file, and where the tiles start and end in it.
    pub fn parts(&self) -> (Vec<u8>, usize, usize) {
        let mut b = vec![0xCE, 0xC0, 0xC0, 0x1E, 2, 0, 0, 0, 0, 0, 0x31, 0x25];
        b.resize(60, 0);
        for text in ["Invented", self.version] {
            b.extend([0xFF, 0xFE, 0xFF, text.len() as u8]);
            b.extend(text.bytes().flat_map(|c| [c, 0]));
        }
        b.resize(200, 0);
        let base = b.len();
        let (time, bins) = (
            Self::cuts(self.spectra, STEP.0),
            Self::cuts(self.bins, STEP.1),
        );
        let count = time.len() * bins.len();
        let index = 400 + 16 * self.spectra;
        let data = index + 12 * (count + 1);
        let mut h = self.header(index, data, count);
        // the tiles of the same bins follow each other, the index goes along the bins first
        let mut entries = vec![(0u32, 0u64); count + 1];
        let mut body = Vec::new();
        for (j, m) in bins.iter().enumerate() {
            for (i, t) in time.iter().enumerate() {
                let products = Self::products(t, m);
                entries[i * bins.len() + j] = (products.len() as u32, (data + body.len()) as u64);
                let packed: Vec<[Vec<u8>; 2]> = products
                    .iter()
                    .map(|p| [pack(&p[0]), pack(&p[1])])
                    .collect();
                for [a, b] in &packed {
                    body.extend((a.len() as u32 / 4).to_le_bytes());
                    body.extend((b.len() as u32 / 4).to_le_bytes());
                    body.extend(0.5f32.to_le_bytes());
                }
                body.extend(packed.concat().concat());
            }
        }
        entries[count] = (0, (data + body.len()) as u64);
        for (n, at) in entries {
            h.extend(n.to_le_bytes());
            h.extend(at.to_le_bytes());
        }
        b.extend(h);
        let end = b.len() + body.len();
        b.extend(body);
        b.extend([5; 100]);
        (b, base + data, end)
    }

    pub fn bytes(&self) -> Vec<u8> {
        self.parts().0
    }
}
