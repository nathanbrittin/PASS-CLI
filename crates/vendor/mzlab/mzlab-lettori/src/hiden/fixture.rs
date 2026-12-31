//! An invented MASsoft experiment, written file by file.

pub const MARK: &[u8] = b"\x3a\x01\x01\0\0";
/// 2 January 2020, 03:04:05 UTC, in seconds since 1901.
pub const CLOCK: u32 = 3_755_387_045;

pub struct Scan {
    pub name: &'static str,
    pub over: &'static str,
    pub input: &'static str,
    /// Start, stop and step.
    pub range: [f64; 3],
}

pub const fn parked(name: &'static str, mass: f64) -> Scan {
    Scan {
        name,
        over: "mass",
        input: "SEM",
        range: [mass, mass, 0.01],
    }
}

fn text(v: &mut Vec<u8>, t: &str) {
    v.extend((t.len() as u32).to_le_bytes());
    v.extend(t.as_bytes());
}

fn numbers(v: &mut Vec<u8>, n: &[u32]) {
    v.extend(n.iter().flat_map(|n| n.to_le_bytes()));
}

fn reals(v: &mut Vec<u8>, n: &[f64]) {
    v.extend(n.iter().flat_map(|n| n.to_le_bytes()));
}

fn object(v: &mut Vec<u8>, class: &str) {
    v.push(b'[');
    text(v, class);
}

/// The list of scans, in the form of class version `version` (6 or 7).
pub fn scn(version: u32, scans: &[Scan]) -> Vec<u8> {
    let mut v = MARK.to_vec();
    v.extend(b"SCAN1");
    for (k, s) in scans.iter().enumerate() {
        object(&mut v, if k == 0 { "TApexScan" } else { "TScan" });
        if k == 0 {
            numbers(&mut v, &[version + 9]);
        }
        numbers(&mut v, &[version]);
        text(&mut v, "SaveScanDev:,");
        text(&mut v, "");
        numbers(&mut v, &[100 + k as u32]);
        reals(&mut v, &s.range);
        // factors, dwell and settle, ranges
        reals(&mut v, &[1.5, 1.0, 250.0, 200.0, -7.0, -7.0, -13.0]);
        numbers(&mut v, &[0, 1, 0, 1, 1, 1, 4, 1]);
        text(&mut v, s.over);
        numbers(&mut v, &[1, 4001]);
        text(&mut v, s.input);
        numbers(&mut v, &[u32::from(k + 1 < scans.len())]);
    }
    for s in scans.iter().rev() {
        text(&mut v, s.name);
        numbers(&mut v, &[8, 0]);
        reals(&mut v, &[-7.0]);
        numbers(&mut v, &[4, 1, 1, 1]);
        if version > 6 {
            numbers(&mut v, &[3]);
        }
        v.push(b']');
    }
    v
}

/// The `.dat` and the `.exp` of these cycles: (elapsed milliseconds, values) for each scan.
#[derive(Default)]
pub struct Data {
    pub dat: Vec<u8>,
    pub exp: Vec<u8>,
}

impl Data {
    /// The run starts, or is resumed.
    pub fn mark(mut self) -> Self {
        self.dat.extend(MARK);
        self
    }

    pub fn cycle(mut self, blocks: &[(f64, &[f64])]) -> Self {
        let row = [105, 5, self.dat.len(), 5, 5, 1, 50];
        self.exp
            .extend(row.iter().flat_map(|n| format!("{n:<15}").into_bytes()));
        for (elapsed, values) in blocks {
            self.dat.extend(b"V1");
            numbers(&mut self.dat, &[1, 4]);
            reals(&mut self.dat, &[0.0]);
            let clock = CLOCK + (elapsed / 1000.0) as u32;
            numbers(&mut self.dat, &[clock, 2_458_851]);
            reals(&mut self.dat, &[*elapsed]);
            numbers(&mut self.dat, &[values.len() as u32]);
            reals(&mut self.dat, values);
        }
        self
    }
}

pub fn env() -> Vec<u8> {
    let mut v = MARK.to_vec();
    v.extend(b"ENV3MSENV2\0");
    object(&mut v, "TInstrument");
    numbers(&mut v, &[1]);
    text(&mut v, "HAL invented #77");
    for (name, unit) in [("SEM", "torr"), ("vacuum", "torr"), ("emission", "uA")] {
        object(&mut v, "DevP");
        numbers(&mut v, &[3]);
        text(&mut v, name);
        text(&mut v, unit);
        v.push(b']');
    }
    for (mode, emission) in [("", 0.0), ("RGA", 25.0), ("RGA", 25.0)] {
        object(&mut v, "TEnvironmentMode");
        numbers(&mut v, &[1]);
        text(&mut v, mode);
        numbers(&mut v, &[1, 1, 2]);
        for (name, kind, value) in [
            ("focus", 0u32, (-90i32).to_le_bytes().to_vec()),
            ("emission", 1, f64::to_le_bytes(emission).to_vec()),
        ] {
            object(&mut v, "EnvV");
            numbers(&mut v, &[1]);
            text(&mut v, name);
            object(&mut v, "DevV");
            numbers(&mut v, &[1, kind]);
            v.extend(value);
            v.extend(b"]\x01\0\0\0]");
        }
        v.push(b']');
    }
    v
}

/// The four files of a run with two masses and a sweep, three cycles, started again after the second.
pub fn experiment(stem: &str) -> [(String, Vec<u8>); 4] {
    let sweep = Scan {
        name: "",
        over: "mass",
        input: "SEM",
        range: [10.0, 11.0, 0.25],
    };
    let mut d = Data::default().mark();
    for k in 0..3 {
        if k == 2 {
            d = d.mark();
        }
        let (t, y) = (f64::from(k) * 6000.0, f64::from(k));
        d = d.cycle(&[
            (t + 600.0, &[y + 0.125]),
            (t + 1200.0, &[y + 0.25]),
            (t + 3000.0, &[0.0, 1.0, y + 4.0, 1.0, 0.0]),
        ]);
    }
    let list = scn(7, &[parked("Neon", 20.0), parked("21", 21.0), sweep]);
    [
        ("dat", d.dat),
        ("scn", list),
        ("exp", d.exp),
        ("env", env()),
    ]
    .map(|(e, b)| (format!("{stem}.{e}"), b))
}
