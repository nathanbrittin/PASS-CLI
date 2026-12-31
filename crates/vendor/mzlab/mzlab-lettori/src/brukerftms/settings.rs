//! `apexAcquisition.method`, the settings of an apex or solariX run, and `scan.xml` or `ImagingInfo.xml`, one line for each signal.

use crate::exchange::broken;
use crate::markup::xml::{Document, Node};
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;
use std::collections::HashMap;

/// The weight of each point of the signal before the transform, by the number the maker gives it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Window {
    None,
    /// Broadening in Hz.
    Exponential(f64),
    /// Broadening in Hz and the place of the highest weight, as a share of the signal.
    Gauss(f64, f64),
    /// The phase the bell starts at, as a share of half a turn.
    Sine(f64),
    SineSquared(f64),
}

impl Window {
    fn of(code: f64, broadening: f64, top: f64, phase: f64) -> Option<Window> {
        let start = if phase >= 2.0 { 1.0 / phase } else { 0.0 };
        Some(match code as i64 {
            0 => Window::None,
            1 => Window::Exponential(broadening),
            2 if broadening < 0.0 && top > 0.0 => Window::Gauss(broadening, top),
            3 => Window::Sine(start),
            4 => Window::SineSquared(start),
            _ => return None,
        })
    }

    /// The weight at `u`, a share of a signal of `seconds`.
    pub fn at(self, u: f64, seconds: f64) -> f64 {
        use std::f64::consts::PI;
        let bell = |start: f64| libm::sin(PI * (start + (1.0 - start) * u));
        match self {
            Window::None => 1.0,
            Window::Exponential(b) => libm::exp(-PI * b * u * seconds),
            Window::Gauss(b, top) => {
                let away = u - top;
                libm::exp(PI * b * seconds * away * away / (2.0 * top))
            }
            Window::Sine(s) => bell(s),
            Window::SineSquared(s) => bell(s) * bell(s),
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Window::None => "none",
            Window::Exponential(_) => "exponential",
            Window::Gauss(..) => "Gauss",
            Window::Sine(_) => "sine bell",
            Window::SineSquared(_) => "squared sine bell",
        }
    }
}

/// f = a/m + c/m² - b, with f in Hz. The maker has two forms (`Calmet`): 4 without c, 5 with it and with the shift written with the other sign.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Masses {
    pub a: f64,
    pub b: f64,
    pub c: f64,
}

impl Masses {
    fn of(form: Option<f64>, a: f64, b: f64, c: f64) -> Result<Masses> {
        let form = form.unwrap_or(if c == 0.0 { 4.0 } else { 5.0 });
        match form as i64 {
            4 => Ok(Masses { a, b, c: 0.0 }),
            5 => Ok(Masses { a, b: -b, c }),
            _ => Err(broken(format!("calibration of form {form}"))),
        }
    }

    pub fn mz(&self, hertz: f64) -> f64 {
        let f = hertz + self.b;
        if self.c == 0.0 {
            self.a / f
        } else {
            (self.a + (self.a * self.a + 4.0 * self.c * f).sqrt()) / (2.0 * f)
        }
    }
}

/// How the ions were chosen and broken, for a run with an isolation.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Isolation {
    pub mz: f64,
    pub width: Option<f64>,
    pub energy: Option<f64>,
    pub method: Option<&'static str>,
}

#[derive(Debug, Clone)]
pub struct Settings {
    /// The points of a signal, and the highest frequency they can hold (half of the points in a second).
    pub points: usize,
    pub bandwidth: f64,
    /// The points of the spectrum the maker's program computes.
    pub size: Option<usize>,
    pub window: Window,
    pub masses: Masses,
    pub range: (f64, f64),
    pub polarity: i8,
    pub isolation: Option<Isolation>,
    /// When the settings were saved: at the start of a run made by hand or by the MALDI source, days before for a line of a sequence.
    pub saved: Option<String>,
    pub model: Option<&'static str>,
    pub source: Option<String>,
    /// The sections the maker's program prints: (section / name, value).
    pub printed: Vec<(String, String)>,
}

/// More than any signal of these instruments.
const LONGEST: usize = 1 << 26;

/// `Feb_5_2019 13:44:41.642` as ISO 8601.
fn date(s: &str) -> Option<String> {
    const MONTHS: &str = "JanFebMarAprMayJunJulAugSepOctNovDec";
    let (day, time) = s.trim().split_once(' ')?;
    let mut parts = day.split('_');
    let name = parts.next().filter(|m| m.len() == 3)?;
    let month = MONTHS.find(name)? / 3 + 1;
    let day: u8 = parts.next()?.parse().ok()?;
    let year: u16 = parts.next()?.parse().ok()?;
    let time = time.split('.').next().filter(|t| t.len() == 8)?;
    Some(format!("{year:04}-{month:02}-{day:02}T{time}"))
}

/// The lines of `<reportinfo>`, with the section each is in.
fn printed(n: Node, inside: &str, out: &mut Vec<(String, String)>) {
    for c in n.children() {
        if c.is("section") {
            printed(c, &c.get("title"), out);
        } else if c.is("param") {
            let value = format!("{} {}", c.get("value"), c.get("unit"));
            let name = format!("{inside} / {}", c.get("title"));
            out.push((name, value.trim().to_string()));
        }
    }
}

fn first_number(s: &str) -> Option<f64> {
    let v: f64 = s.split_whitespace().next()?.parse().ok()?;
    v.is_finite().then_some(v)
}

/// `used` says if a switch of the settings is on. An isolation with nothing that breaks the ions is a spectrum of the ions as they come.
fn isolation(printed: &[(String, String)], used: impl Fn(&str) -> bool) -> Option<Isolation> {
    let of = |name: &str| {
        let found = printed.iter().find(|(n, _)| n == name);
        found.map(|(_, v)| v.as_str())
    };
    let on = |name: &str| of(name) == Some("on");
    let number = |name: &str| of(name).and_then(first_number).filter(|v| *v > 0.0);
    let (method, energy) = if on("Quadrupole MS/MS / Q1 CID") {
        (Some("CID"), number("Quadrupole MS/MS / Q1 CID Energy"))
    } else if used("ECD") {
        (Some("ECD"), None)
    } else if used("IRMPD") {
        (Some("IRMPD"), None)
    } else if on("ETD / ETD Switch") {
        (Some("ETD"), None)
    } else {
        return None;
    };
    if !on("Quadrupole MS/MS / Q1 Isolate") {
        return None;
    }
    Some(Isolation {
        mz: number("Quadrupole MS/MS / Q1 Mass")?,
        width: number("Quadrupole MS/MS / Q1 Isolation Window"),
        energy,
        method,
    })
}

impl Settings {
    pub fn read(bytes: Vec<u8>, limits: &Limits) -> Result<Settings> {
        let d = Document::read(bytes, limits.entries, limits.profondita);
        let root = d.root().filter(|r| r.is("method"));
        let root = root.ok_or_else(|| broken("no method in apexAcquisition.method"))?;
        let mut values: HashMap<String, String> = HashMap::new();
        for p in root.all("paramlist").flat_map(|l| l.all("param")) {
            values.insert(p.get("name"), p.text_of("value"));
        }
        let number = |name: &str| values.get(name).and_then(|v| first_number(v));
        let need = |name: &str| {
            let v = number(name).filter(|v| *v > 0.0);
            v.ok_or_else(|| broken(format!("no {name} in apexAcquisition.method")))
        };
        let mut lines = Vec::new();
        if let Some(r) = root.first("reportinfo") {
            printed(r, "", &mut lines);
        }
        let of = |name: &str| {
            let found = lines.iter().find(|(n, _)| n == name);
            found.map(|(_, v)| v.clone())
        };
        let mode = of("Acquisition Mass Control / Detection Mode");
        if let Some(m) = mode.filter(|m| !m.eq_ignore_ascii_case("Broadband")) {
            // its signal is mixed with a carrier: the frequencies are not those of the ions
            return Err(broken(format!("detection mode {m}")));
        }
        let points = need("TD")? as usize;
        if !(4..=LONGEST).contains(&points) {
            return Err(broken(format!("signals of {points} points")));
        }
        let shape = |name| number(name).unwrap_or(0.0);
        let window = Window::of(shape("WDW"), shape("LB"), shape("GB"), shape("SSB"));
        let meta = root.first("methodmetadata");
        let started = meta.and_then(|m| Some(m.first("primarykey")?.text_of("date")));
        let version = root.get("version").to_lowercase();
        let model = [("solarix", "solariX"), ("apex", "apex")];
        let size = of("Acquisition Mass Control / Data Processing Size (SI)");
        // the settings keep a source for liquids also when the plate is used
        let plate = |(n, v): &&(String, String)| {
            n.ends_with("/ LC Mode") && v.to_lowercase().contains("maldi")
        };
        let source = lines.iter().find(plate).map(|(_, v)| v.clone());
        let source = source.or_else(|| of("API Source / Source"));
        Ok(Settings {
            points,
            bandwidth: need("SW_h")?,
            size: size.and_then(|s| first_number(&s)).map(|v| v as usize),
            window: window.unwrap_or(Window::Sine(0.0)),
            masses: Masses::of(number("Calmet"), need("ML1")?, shape("ML2"), shape("ML3"))?,
            range: (shape("MW_low"), number("MW_high").unwrap_or(f64::MAX)),
            polarity: match of("Polarity / Polarity").as_deref() {
                Some("Positive") => 1,
                Some("Negative") => -1,
                _ => 0,
            },
            isolation: isolation(&lines, |name| number(name).is_some_and(|v| v > 0.0)),
            saved: started.and_then(|s| date(&s)),
            model: model.iter().find(|(k, _)| version.contains(k)).map(|m| m.1),
            source,
            printed: lines,
        })
    }
}

/// The start of the acquisition in `SampleInfo.xml`, the line of the sequence the run was made from.
pub fn acquired(bytes: Vec<u8>, limits: &Limits) -> Option<String> {
    let d = Document::read(bytes, limits.entries, limits.profondita);
    let mut samples = d.root()?.all("Sample");
    let first = samples.next().filter(|_| samples.next().is_none())?;
    let analysis = first.first("AnalysisHeader")?;
    Some(analysis.get("CreationDateTime")).filter(|t| t.len() >= 19 && t.as_bytes()[10] == b'T')
}

/// What the run says of a signal: minutes, total, highest point, the name of the spot.
#[derive(Debug, Clone, Default)]
pub struct Line {
    pub minutes: Option<f64>,
    pub total: f64,
    pub top: f64,
    pub spot: Option<String>,
}

/// The lines of `scan.xml` or `ImagingInfo.xml`, in the order of their numbers.
pub fn lines(bytes: Vec<u8>, limits: &Limits) -> Vec<Line> {
    let d = Document::read(bytes, limits.entries, limits.profondita);
    let Some(root) = d.root() else {
        return Vec::new();
    };
    let scans = root.all("scan").map(|s| {
        let number = |name| s.first(name).and_then(Node::number);
        let line = Line {
            minutes: number("minutes"),
            total: number("tic").unwrap_or(0.0),
            top: number("maxpeak").unwrap_or(0.0),
            spot: Some(s.text_of("spotName")).filter(|n| !n.is_empty()),
        };
        (number("count").unwrap_or(0.0), line)
    });
    let mut all: Vec<(f64, Line)> = scans.collect();
    mzlab_core::sortc::slice_by(&mut all, |a, b| a.0.total_cmp(&b.0));
    all.into_iter().map(|(_, l)| l).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_date_of_the_method_is_iso() {
        let d = date("Feb_5_2019 13:44:41.642");
        assert_eq!(d.as_deref(), Some("2019-02-05T13:44:41"));
        assert_eq!(date("yesterday"), None);
    }

    #[test]
    fn the_weights_are_highest_where_the_window_says() {
        assert_eq!(Window::of(2.0, -4.0, 0.5, 0.0).unwrap().at(0.5, 2.0), 1.0);
        assert_eq!(Window::of(3.0, 0.0, 0.0, 0.0).unwrap().at(0.5, 1.0), 1.0);
        assert_eq!(Window::of(4.0, 0.0, 0.0, 2.0).unwrap().at(0.0, 1.0), 1.0);
        assert_eq!(Window::of(9.0, 0.0, 0.0, 0.0), None);
    }

    #[test]
    fn a_mass_gives_back_its_frequency() {
        let m = Masses {
            a: 2.0e8,
            b: -3.0,
            c: 9000.0,
        };
        let mz = m.mz(500_000.0);
        assert!((m.a / mz + m.c / (mz * mz) - m.b - 500_000.0).abs() < 1e-6);
    }
}
