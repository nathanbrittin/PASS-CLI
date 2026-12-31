//! A Bruker flex sample made in the test, with invented numbers: `fid` and `acqus` of MS and LIFT spectra (docs/agenti/bruker-flex.md).
#![allow(dead_code)]

/// `ML1`, `ML2`, `ML3`: with a step of 2 ns, sqrt(m/z) is 40 at the time 100 + 500 * 40 = 20 100 ns when the quadratic term is 0.
pub const ML: [f64; 3] = [4e6, 100.0, 0.0];

#[derive(Clone)]
pub struct Shot {
    /// Below the sample folder: `0_B1/1/1SRef`.
    pub place: String,
    pub counts: Vec<i32>,
    pub date: String,
    pub delay: f64,
    pub step: f64,
    pub ml: [f64; 3],
    pub calibrator: String,
    /// Lines added to the parameters, or put in the place of the line of the same name.
    pub more: Vec<(&'static str, String)>,
    pub big_endian: bool,
    /// The name of the parameter file.
    pub file: &'static str,
}

pub fn no_fine() -> String {
    "V1.0CHPCData Order 0 vCoeff V1.0VectorDouble 0  c2 0 c0 0 minMass 0 maxMass 0 bUse 0 endCHPCData".into()
}

impl Shot {
    /// An MS spectrum of 1500 samples from 20 000 ns with one peak on sample 50 (m/z 1600).
    pub fn ms(place: &str, second: u32) -> Shot {
        let mut counts = vec![0; 1500];
        counts[48..53].copy_from_slice(&[10, 200, 900, 210, 12]);
        counts[1400] = 40;
        Shot {
            place: place.into(),
            counts,
            date: format!("2031-02-03T04:05:{second:02}.500+01:00"),
            delay: 20_000.0,
            step: 2.0,
            ml: ML,
            calibrator: format!("V3.0CCalibrator 1 1 0 0 -1 1  {}", no_fine()),
            more: vec![],
            big_endian: false,
            file: "acqus",
        }
    }

    /// The MS/MS of `parent`: t - 5000 = 10 + 500 x + 0.5 x^2 for x = sqrt(m/z) from 10 to 30.
    pub fn lift(place: &str, second: u32, parent: f64) -> Shot {
        let poly = |c: &str, m: f64, lo: f64, hi: f64| {
            format!("V1.0CCalibPolynomial V1.0VectorDouble 3 {c}  {m} {lo} {hi} ")
        };
        let calibrator = format!(
            "V3.0CCalibrator 10 1 0 0 -1 1  {} V1.0CLift2CalibrationConstants V3.0CTOFCalibrationConstants 9000 1 0 0 0 2 1 {}{}V1.0VectorDouble 3 0 -16 0.25  0 0 4984 5000 {parent} {}{} 0 0 1",
            no_fine(),
            poly("0 400 0.25", 700.0, 8.0, 26.0),
            poly("0 1 0", 700.0, 50.0, 700.0),
            poly("10 500 0.5", parent, 10.0, 30.0),
            poly("0 1 0", parent, 30.0, parent),
        );
        Shot {
            delay: 9000.0,
            step: 1.0,
            ml: [0.0; 3],
            calibrator,
            // 15 200 ns after t0: sqrt(m/z) = 20
            counts: (0..13_000)
                .map(|i| if i == 6210 { 700 } else { 1 })
                .collect(),
            more: vec![("SPType", "2".into()), ("Parent", format!("{parent}"))],
            ..Shot::ms(place, second)
        }
    }

    pub fn with(mut self, name: &'static str, value: &str) -> Shot {
        self.more.push((name, value.into()));
        self
    }

    pub fn parameters(&self) -> String {
        let mut lines: Vec<(&str, String)> = vec![
            ("BYTORDA", u8::from(self.big_endian).to_string()),
            ("DELAY", self.delay.to_string()),
            ("DTYPA", "0".into()),
            ("DW", self.step.to_string()),
            ("HPClUse", "yes".into()),
            ("InstTyp", "2".into()),
            ("ML1", self.ml[0].to_string()),
            ("ML2", self.ml[1].to_string()),
            ("ML3", self.ml[2].to_string()),
            ("NoSHOTS", "250".into()),
            ("POLARI", "1".into()),
            ("Parent", "1000".into()),
            ("SPType", "0".into()),
            ("TD", self.counts.len().to_string()),
            ("AQOP_m", "1".into()),
            ("ACQMETH", "<D:\\Methods\\invented.par>".into()),
            ("AQ_DATE", format!("<{}>", self.date)),
            ("CMT1", "<caf\u{e9}>".into()),
            ("CMT2", "<>".into()),
            ("D", "(0..3) \n0 0 0 0".into()),
            ("FCVer", "<flexControl 9.8.7>".into()),
            ("InstrID", "<INVENTED.1>".into()),
            ("NTBCal", format!("<{} >", self.calibrator)),
            ("OpId", "<someone>".into()),
            ("SPOTNO", "<B1>".into()),
        ];
        for (n, v) in &self.more {
            match lines.iter_mut().find(|l| l.0 == *n) {
                Some(l) => l.1 = v.clone(),
                None => lines.push((n, v.clone())),
            }
        }
        let body: String = lines
            .iter()
            .map(|(n, v)| format!("##${n}= {v} \n"))
            .collect();
        format!(
            "##TITLE=  invented\n##SPECTROMETER/DATASYSTEM=  Bruker Flex Series\n{body}##END= \n"
        )
    }

    /// `fid` and its parameters, below the folder `sample`.
    pub fn files(&self, sample: &str) -> Vec<(String, Vec<u8>)> {
        let counts = self.counts.iter().flat_map(|v| match self.big_endian {
            true => v.to_be_bytes(),
            false => v.to_le_bytes(),
        });
        // Latin-1, one byte for each character
        let text = self.parameters().chars().map(|c| c as u8).collect();
        vec![
            (format!("{sample}/{}/fid", self.place), counts.collect()),
            (format!("{sample}/{}/{}", self.place, self.file), text),
        ]
    }
}

/// The high-precision correction 0.5 - 0.0001 m from m/z 1500 to 1700.
pub fn fine() -> String {
    "V3.0CCalibrator 1 1 0 0 -1 1  V1.0CHPCData Order 1 vCoeff V1.0VectorDouble 2 0.5 -0.0001  c2 0 c0 0 minMass 1500 maxMass 1700 bUse 1 endCHPCData".into()
}

/// Three MS spectra (the second big endian, the third with the high-precision correction) and a LIFT spectrum, listed out of order.
pub fn plate() -> Vec<Shot> {
    let mut second = Shot::ms("0_B2/1/1SRef", 20);
    second.big_endian = true;
    let mut third = Shot::ms("0_A10/1/1SLin", 30).with("AQOP_m", "0");
    third.calibrator = fine();
    vec![
        Shot::lift("0_B2/1/650.5.LIFT/1SRef", 40, 650.5),
        third,
        second,
        Shot::ms("0_B1/1/1SRef", 10),
    ]
}

pub fn sample(name: &str, shots: &[Shot]) -> Vec<(String, Vec<u8>)> {
    shots.iter().flat_map(|s| s.files(name)).collect()
}
