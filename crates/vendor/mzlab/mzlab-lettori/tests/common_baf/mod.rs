//! A Bruker `analysis.baf` made in the test, with invented numbers: the chain of records, the variables, the calibrations and the codings of the points (docs/agenti/bruker-baf.md).
//! The masses are easy to say: with `tof(10)` sample `i` is at `((10000 + i) / 1000)²`.
#![allow(dead_code)]

use std::io::Write;

pub const POSITIVE_MS1: [u8; 4] = [0, 0, 0, 0];
pub const POSITIVE_MS2: [u8; 4] = [0, 0, 2, 0];
pub const POSITIVE_BBCID: [u8; 4] = [0, 0, 5, 0];

fn put(b: &mut Vec<u8>, at: usize, v: &[u8]) {
    if b.len() < at + v.len() {
        b.resize(at + v.len(), 0);
    }
    b[at..at + v.len()].copy_from_slice(v);
}

fn u(b: &mut Vec<u8>, at: usize, v: u32) {
    put(b, at, &v.to_le_bytes());
}

fn d(b: &mut Vec<u8>, at: usize, v: f64) {
    put(b, at, &v.to_le_bytes());
}

/// A record from its bytes, the first eight still to fill.
fn close(mut b: Vec<u8>, tag: u32) -> Vec<u8> {
    let n = b.len() as u32;
    u(&mut b, 0, n);
    u(&mut b, 4, 0xBFA0_0000 | tag);
    b
}

/// The variables of the file: id, name, kind (2: a number, 0: an integer), words, unit.
const VARIABLES: [(u16, &str, u8, &str, &str); 10] = [
    (1, "Quadrupole_IsolationResolution_Act", 2, "", "m/z"),
    (2, "Collision_Energy_Act", 2, "", "eV"),
    (3, "MSMS_PreCursorChargeState", 0, "", ""),
    (4, "MSMS_FragmentationMode_Act", 0, "0:CID;1:ETD", ""),
    (5, "Mode_ScanBegin", 2, "", "m/z"),
    (6, "Mode_ScanEnd", 2, "", "m/z"),
    (7, "Source_Type", 0, "1:ESI", ""),
    (8, "TOF_SwitchTempCompensation", 0, "0:Off;1:On", ""),
    (9, "TOF_UseOnlyOneTemperature", 0, "0:Off;1:On", ""),
    (10, "Capillary_Voltage", 2, "", "V"),
];

/// A value of a variable, coded as its kind asks.
fn value(id: u16, v: f64) -> [u8; 8] {
    match VARIABLES.iter().find(|x| x.0 == id).unwrap().2 {
        2 => v.to_le_bytes(),
        _ => (v as i64).to_le_bytes(),
    }
}

fn pairs(b: &mut Vec<u8>, values: &[(u16, f64)]) {
    for (id, v) in values {
        b.extend(id.to_le_bytes());
        b.extend(value(*id, *v));
    }
}

/// A list of variables: the header size, the count, for a segment the scan type too.
fn list(tag: u32, kind: Option<[u8; 4]>, values: &[(u16, f64)]) -> Vec<u8> {
    let mut b = vec![0u8; 16];
    b.extend(kind.unwrap_or_default());
    let h = b.len() as u32;
    u(&mut b, 8, h);
    u(&mut b, 12, values.len() as u32);
    pairs(&mut b, values);
    close(b, tag)
}

fn definitions() -> Vec<u8> {
    let mut b = vec![0u8; 12];
    b[8] = 12;
    for (id, name, kind, words, unit) in VARIABLES {
        let mut e = vec![0u8; 20];
        put(&mut e, 2, &id.to_le_bytes());
        e[4] = kind;
        for (k, s) in [(1usize, name), (4, words), (6, unit)] {
            if !s.is_empty() {
                let at = e.len() as u16;
                put(&mut e, 6 + 2 * k, &at.to_le_bytes());
                e.extend(s.as_bytes());
                e.push(0);
            }
        }
        let n = e.len() as u16;
        put(&mut e, 0, &n.to_le_bytes());
        b.extend(e);
    }
    close(b, 0x3002)
}

fn strings(all: &[&str]) -> Vec<u8> {
    let first = 12 + 4 * (all.len() - 1);
    let mut b = vec![0u8; first];
    u(&mut b, 8, first as u32);
    for (k, s) in all.iter().enumerate() {
        if k > 0 && !s.is_empty() {
            let at = b.len() as u32;
            u(&mut b, 8 + 4 * k, at);
        }
        if k == 0 || !s.is_empty() {
            b.extend(s.as_bytes());
            b.push(0);
        }
    }
    close(b, 0x3003)
}

fn calibration(payload: &[u8]) -> Vec<u8> {
    let mut b = vec![0u8; 12];
    b.extend(payload);
    close(b, 0x0006)
}

/// The constants of a time-of-flight calibration: delay, step, t0, k, q.
pub type Constants = [f64; 5];
pub const EASY: Constants = [10_000.0, 1.0, 0.0, 1e6, 0.0];

/// Kind 10, with what is subtracted and the two temperatures.
pub fn tof10(c: Constants, shift: f64, temperatures: Option<(f64, f64)>) -> Vec<u8> {
    let mut b = vec![10, 0, 0, 0];
    c.iter().for_each(|v| b.extend(v.to_le_bytes()));
    d(&mut b, 44, 0.0);
    d(&mut b, 52, shift);
    b.resize(80, 0);
    if let Some((a, z)) = temperatures {
        b.extend(a.to_le_bytes());
        b.extend(z.to_le_bytes());
        b.extend(0xBFACu32.to_le_bytes());
    }
    b.extend([0; 4]);
    b
}

/// The file `Calibrator.ami` around its calibrations: 2, 0 and the length of the rest.
pub fn ami(calibrations: &[u8]) -> Vec<u8> {
    let head = [2, 0, calibrations.len() as u32];
    let mut b = head.map(u32::to_le_bytes).concat();
    b.extend(calibrations);
    b
}

/// Kind 3: the residual polynomial inside `range`, and the temperatures.
pub fn tof3(c: Constants, range: (f64, f64), poly: &[f64], temperatures: (f64, f64)) -> Vec<u8> {
    let mut b = vec![3, 0, 0, 0];
    c.iter().for_each(|v| b.extend(v.to_le_bytes()));
    d(&mut b, 72, range.0);
    d(&mut b, 80, range.1);
    put(&mut b, 90, &(poly.len() as u16).to_le_bytes());
    b.resize(96, 0);
    poly.iter().for_each(|v| b.extend(v.to_le_bytes()));
    let tail = b.len();
    put(&mut b, tail + 24, &[0xA0, 0xCF]);
    d(&mut b, tail + 44, temperatures.0);
    d(&mut b, tail + 52, temperatures.1);
    b
}

/// FT-ICR: `c3 / (high · (1 − i / n) + c2)`.
pub fn ft(c2: f64, c3: f64, n: u32, high: f64) -> Vec<u8> {
    let mut b = vec![1, 1, 0, 0];
    u(&mut b, 4, 4);
    d(&mut b, 16, c2);
    d(&mut b, 24, c3);
    u(&mut b, 36, n);
    d(&mut b, 52, high);
    b.resize(84, 0);
    b
}

/// A reference calibration of the acquisition header: constants, temperatures and drifts (ppm per degree).
pub fn reference(c: Constants, at: (f64, f64), drift: (f64, f64)) -> Vec<u8> {
    let mut b = vec![2, 0, 0, 0];
    c.iter().for_each(|v| b.extend(v.to_le_bytes()));
    put(&mut b, 60, &[2, 0, 2, 0]);
    for (k, v) in [at.0, at.1, 0.0].into_iter().enumerate() {
        d(&mut b, 64 + 8 * k, v);
    }
    d(&mut b, 80, drift.0);
    d(&mut b, 88, drift.1);
    b
}

/// How the samples of a profile are written.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Coding {
    Plain,
    Zlib,
    Classes,
    Golomb,
}

/// Bits, most significant first.
#[derive(Default)]
struct Bits(Vec<u8>, usize);

impl Bits {
    fn put(&mut self, v: u64, n: usize) {
        for k in (0..n).rev() {
            if self.1.is_multiple_of(8) {
                self.0.push(0);
            }
            *self.0.last_mut().unwrap() |= ((v >> k & 1) as u8) << (7 - self.1 % 8);
            self.1 += 1;
        }
    }
}

fn golomb(y: &[u32]) -> Vec<u8> {
    golomb_as(0xBCA2, y)
}

/// The same code under another mark: `0xBCA3` in a `.mcf` container.
pub fn golomb_as(mark: u32, y: &[u32]) -> Vec<u8> {
    let mut s = Bits::default();
    s.put(1, 8);
    s.put(y.first().map_or(0, |&v| v.into()), 32);
    for w in y.windows(2) {
        let step = i64::from(w[1]) - i64::from(w[0]);
        let code = (step.unsigned_abs() << 1 | u64::from(step < 0)) + 32;
        let bits = 63 - code.leading_zeros() as usize;
        if bits < 12 {
            s.put(1, bits - 5 + 1);
            s.put(code - (1 << bits), bits);
        } else {
            s.put(1, 8);
            s.put(u64::from(w[1]), 32);
        }
    }
    s.put(1, 16);
    let mut b = Vec::new();
    u(&mut b, 0, mark);
    u(&mut b, 4, y.len() as u32);
    b.extend(s.0);
    b
}

/// Classes of 4 and 12 bits, then the 32-bit delta and the run.
fn classes(y: &[u32]) -> Vec<u8> {
    let table = [0u8, 4, 12, 32, 1, 2, 3, 4];
    let mut b = Vec::new();
    u(&mut b, 0, 0xEE77);
    u(&mut b, 4, y.len() as u32);
    put(&mut b, 8, &(table.len() as u32 + 8).to_be_bytes());
    b.extend(table);
    b.extend([0; 8]);
    let (mut s, mut cur, mut i) = (Bits::default(), 0i64, 0);
    while i < y.len() {
        let run = y[i..].iter().take_while(|&&v| i64::from(v) == cur).count();
        if run > 3 {
            s.put(1, 5);
            s.put(run as u64, 32);
            i += run;
            continue;
        }
        let step = i64::from(y[i]) - cur;
        let (size, sign) = (step.unsigned_abs(), u64::from(step < 0));
        match size {
            0 => s.put(1, 1),
            1..=16 => {
                s.put(1, 2);
                s.put((size - 1) << 1 | sign, 5);
            }
            17..=4112 => {
                s.put(1, 3);
                s.put((size - 17) << 1 | sign, 13);
            }
            _ => {
                s.put(1, 4);
                s.put(u64::from(step as i32 as u32), 32);
            }
        }
        cur += step;
        i += 1;
    }
    b.extend(s.0);
    b
}

/// The profile record of spectrum `id`.
pub fn profile(id: u32, y: &[u32], coding: Coding) -> Vec<u8> {
    let plain: Vec<u8> = y.iter().flat_map(|&v| (v as f32).to_le_bytes()).collect();
    let (how, body, size) = match coding {
        Coding::Plain => ([2, 4, 0, 0], plain, y.len()),
        Coding::Zlib => {
            let mut z = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::new(6));
            z.write_all(&plain).unwrap();
            let z = z.finish().unwrap();
            let n = z.len();
            ([2, 1, 9, 0], z, n)
        }
        Coding::Classes => ([2, 1, 6, 0], classes(y), y.len()),
        Coding::Golomb => ([2, 1, 6, 0], golomb(y), y.len()),
    };
    let mut b = vec![0u8; 28];
    u(&mut b, 8, 28);
    u(&mut b, 12, id);
    put(&mut b, 20, &how);
    u(&mut b, 24, size as u32);
    b.extend(body);
    close(b, 0x1001)
}

/// The line record of spectrum `id`: positions (sample indices), intensities and widths.
pub fn lines(id: u32, points: &[(f64, f32)]) -> Vec<u8> {
    let n = points.len();
    let mut b = vec![0u8; 52];
    u(&mut b, 8, 52);
    u(&mut b, 12, id);
    u(&mut b, 24, n as u32);
    let (max, sum) = sums(points);
    put(&mut b, 44, &max.to_le_bytes());
    put(&mut b, 48, &sum.to_le_bytes());
    let mut p = vec![0u8; 36];
    u(&mut p, 0, n as u32);
    if n > 0 {
        for (k, at) in [36, 36 + 8 * n, 36 + 12 * n].into_iter().enumerate() {
            u(&mut p, 4 + 4 * k, at as u32);
        }
        points.iter().for_each(|x| p.extend(x.0.to_le_bytes()));
        points.iter().for_each(|x| p.extend(x.1.to_le_bytes()));
        points.iter().for_each(|_| p.extend(1.5f32.to_le_bytes()));
    }
    b.extend(p);
    close(b, 0x1002)
}

fn sums(points: &[(f64, f32)]) -> (f32, f32) {
    let max = points.iter().map(|p| p.1).fold(0.0, f32::max);
    (max, points.iter().map(|p| p.1).sum())
}

/// A spectrum to write.
#[derive(Clone)]
pub struct Spec {
    pub kind: [u8; 4],
    pub rt_ms: u32,
    pub values: Vec<(u16, f64)>,
    pub precursors: Vec<f32>,
    pub calibration: Vec<u8>,
    pub profile: Option<(Vec<u32>, Coding)>,
    pub lines: Option<Vec<(f64, f32)>>,
}

impl Spec {
    pub fn new(kind: [u8; 4], rt_ms: u32) -> Spec {
        Spec {
            kind,
            rt_ms,
            values: vec![(10, 4500.0)],
            precursors: Vec::new(),
            calibration: tof10(EASY, 0.0, None),
            profile: None,
            lines: None,
        }
    }
}

/// A run to write.
#[derive(Clone)]
pub struct Run {
    pub instrument: &'static str,
    pub compensation: Option<f64>,
    pub references: Vec<Vec<u8>>,
    pub spectra: Vec<Spec>,
}

impl Run {
    pub fn new(spectra: Vec<Spec>) -> Run {
        Run {
            instrument: "maXis impact",
            compensation: Some(0.0),
            references: Vec::new(),
            spectra,
        }
    }

    /// The records before the first segment, and the content of the segment.
    fn leading(&self) -> (Vec<u8>, Vec<u8>) {
        let mut writer = vec![0u8; 8];
        writer.extend(b"BCC-invented\0");
        let mut serial = vec![0u8; 40];
        serial.extend(b"1234567\0invented\0\x00");
        let mut head = vec![0u8; 60];
        // 5 March 2015, 09:30:15 UTC, one hour ahead
        head[48..59].copy_from_slice(&[5, 3, 0xDF, 0x07, 60, 0, 0, 0, 15, 30, 9]);
        head.extend(strings(&[
            "D:\\invented",
            self.instrument,
            "",
            "otofControl",
            "3.4",
            "invented.m",
            "3.4.0",
            "",
            "invented sample",
        ]));
        head.extend(definitions());
        self.references
            .iter()
            .for_each(|r| head.extend(calibration(r)));
        let mut seg = vec![0u8; 20];
        u(&mut seg, 8, 20);
        u(&mut seg, 16, 1);
        for kind in [POSITIVE_MS1, POSITIVE_MS2, POSITIVE_BBCID] {
            let mut v = vec![(5, 100.0), (6, 400.0), (7, 1.0)];
            v.extend(self.compensation.map(|c| (8, c)));
            seg.extend(list(0x000D, Some(kind), &v));
        }
        let mut out = close(vec![0u8; 44], 0x0009);
        for (tag, b) in [(0x4001, writer), (0x0024, serial), (0x3001, head)] {
            out.extend(close(b, tag));
        }
        (out, seg)
    }

    /// The bytes of `analysis.baf`.
    pub fn bytes(&self) -> Vec<u8> {
        let (mut out, seg) = self.leading();
        let mut index = vec![(1u32, out.len() as u64)];
        out.extend(close(seg, 0x2001));
        let mut table = vec![0u8; 20];
        table[8] = 20;
        u(&mut table, 16, self.spectra.len() as u32);
        for (k, s) in self.spectra.iter().enumerate() {
            let id = k as u32 + 1;
            let mut b = vec![0u8; 36];
            let blocks = u32::from(s.profile.is_some()) | u32::from(s.lines.is_some()) << 1;
            for (at, v) in [(8, 36), (12, 1), (16, id), (20, blocks), (24, s.rt_ms)] {
                u(&mut b, at, v);
            }
            put(&mut b, 32, &s.kind);
            b.extend(list(0x0001, None, &s.values));
            if !s.precursors.is_empty() {
                let mut p = vec![0u8; 16];
                u(&mut p, 12, s.precursors.len() as u32);
                s.precursors.iter().for_each(|m| p.extend(m.to_le_bytes()));
                b.extend(close(p, 0x0005));
            }
            b.extend(calibration(&s.calibration));
            index.push((id, out.len() as u64));
            out.extend(close(b, 0x2002));
            if let Some((y, coding)) = &s.profile {
                index.push((id, out.len() as u64));
                out.extend(profile(id, y, *coding));
            }
            if let Some(l) = &s.lines {
                index.push((id, out.len() as u64));
                out.extend(lines(id, l));
            }
            let (max, sum) = sums(s.lines.as_deref().unwrap_or(&[]));
            let mut e = vec![52u8, 0];
            u(&mut e, 20, id);
            put(&mut e, 40, &max.to_le_bytes());
            put(&mut e, 44, &sum.to_le_bytes());
            e.resize(52, 0);
            table.extend(e);
        }
        let summary = out.len() as u64;
        out.extend(close(table, 0x0008));
        let trailer = out.len() as u64;
        let mut t = vec![0u8; 64];
        u(&mut t, 12, 64);
        for (id, at) in index {
            t.extend(id.to_le_bytes());
            t.extend(at.to_le_bytes());
        }
        out.extend(close(t, 0x000A));
        put(&mut out, 20, &summary.to_le_bytes());
        put(&mut out, 28, &trailer.to_le_bytes());
        out
    }
}

/// The samples of a peak at each of `at`, 2200 in all.
pub fn samples(at: &[(usize, u32)]) -> Vec<u32> {
    let mut y = vec![0u32; 2200];
    for &(i, top) in at {
        for (k, f) in [(0, 1), (1, 4), (2, 8), (3, 4), (4, 1)] {
            y[i - 2 + k] = top * f / 8;
        }
    }
    y
}

/// A run with one spectrum of each kind: a profile in each coding (the first with lines too), lines, MS2, broad-band CID, empty.
pub fn every_kind() -> Run {
    let mut all = Vec::new();
    for (k, c) in [Coding::Golomb, Coding::Classes, Coding::Zlib, Coding::Plain]
        .into_iter()
        .enumerate()
    {
        let mut s = Spec::new(POSITIVE_MS1, 1000 * (k as u32 + 1));
        s.profile = Some((samples(&[(500, 8000), (2000, 160_000)]), c));
        s.lines = Some(vec![(500.0, 8000.0), (2000.0, 160_000.0)]);
        all.push(s);
    }
    let mut s = Spec::new(POSITIVE_MS1, 5000);
    s.lines = Some(vec![(500.25, 900.0), (2000.5, 1200.0)]);
    all.push(s);
    let mut s = Spec::new(POSITIVE_MS2, 5500);
    s.values = vec![(1, 3.0), (2, 25.0), (3, 2.0), (4, 0.0)];
    s.precursors = vec![144.0];
    s.lines = Some(vec![(100.0, 50.0), (1000.0, 75.0)]);
    all.push(s);
    let mut s = Spec::new(POSITIVE_BBCID, 6000);
    s.values = vec![(2, -30.0), (4, 0.0)];
    s.lines = Some(vec![(250.0, 40.0)]);
    all.push(s);
    let mut s = Spec::new(POSITIVE_MS1, 6500);
    s.lines = Some(Vec::new());
    all.push(s);
    Run::new(all)
}
