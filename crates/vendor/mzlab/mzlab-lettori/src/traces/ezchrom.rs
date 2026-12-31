//! EZChrom Elite, the chromatography program of Agilent, Hitachi, VWR and others (docs/agenti/traces.md): `.dat`, an OLE container with a stream for each
//! detector, and `.asc`, the text the program exports, with the counts of the detectors one after the other. The names of the streams come from the
//! documentation of yadg; the layout from the files.
use crate::traces::{iso_day, kind_of, stem, About, One, Run, TraceReader};
use mzlab_core::error::{Error, Result};
use mzlab_core::method::{sha1_hex_bytes, SrcFile};
use mzlab_core::mzml::Chromatogram;
use mzlab_core::ole::Ole;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};
use mzlab_core::sortc::SortC as _;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "ezchrom",
    contratto: CONTRATTO,
    estensioni: &[".dat", ".asc"],
    riconosci: recognize,
    open,
};

const OLE: [u8; 8] = [0xd0, 0xcf, 0x11, 0xe0, 0xa1, 0xb1, 0x1a, 0xe1];
/// The stream that names the traces, and the folder and the ends of the name of the stream of each.
const HANDLER: &str = "Detector Trace Handler";
const DATA: (&str, &str) = ("Detector Data/Detector ", " Trace");
const HEAD: &str = "Chrom Header";
/// The stream of the spectra of a diode array, and its size without any.
const SPECTRA: (&str, usize) = ("3D Data", 56);
/// The bytes before the values of a trace.
const VALUES: usize = 20;

/// The lines of the text before the counts.
const VERSION: &str = "Version:";
const CHANNELS: &str = "Maxchannels:";

fn find(fs: &mut FileSet) -> Option<usize> {
    (0..fs.members.len()).find(|&i| {
        let name = fs.members[i].name.to_ascii_lowercase();
        if name.ends_with(".dat") {
            return fs.testa(i, OLE.len()) == OLE;
        }
        name.ends_with(".asc") && is_text(&text(&fs.testa(i, 256)))
    })
}

fn is_text(t: &str) -> bool {
    t.starts_with(VERSION) && t.lines().nth(1).is_some_and(|l| l.starts_with(CHANNELS))
}

fn recognize(fs: &mut FileSet) -> Fiducia {
    match find(fs) {
        // other programs write an OLE container with this extension: the streams tell
        Some(i) if fs.members[i].name.to_ascii_lowercase().ends_with(".dat") => Fiducia::Forse,
        Some(_) => Fiducia::Si,
        None => Fiducia::No,
    }
}

fn refusal(detail: &str) -> Error {
    Error::new("err.file.traces").with("detail", detail)
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = find(&mut fs).ok_or_else(|| fs.not_accepted())?;
    let mut m = fs.members.remove(i);
    limits.fits(m.dim.saturating_mul(3))?;
    let mut b = vec![0; m.dim as usize];
    m.data.read_at(0, &mut b)?;
    let sha1 = Some(sha1_hex_bytes(&b));
    let mut name = stem(&m.name);
    let (run, about) = if b.starts_with(&OLE) {
        container(&Ole::open(b, &m.name, limits)?)
    } else {
        // the program adds its ending to the one of the file: `run.dat.asc`
        if name.to_ascii_lowercase().ends_with(".dat") {
            name = stem(&name);
        }
        exported(&text(&b))
    };
    if run.traces.is_empty() {
        return Err(refusal("the file holds no trace of a detector"));
    }
    let source = One {
        name,
        run: Some(run),
        about: About {
            term: ("MS:1000031", "instrument model"),
            ..about
        },
    };
    let files = vec![SrcFile {
        name: m.name,
        sha1,
        bytes: m.dim,
    }];
    Ok(Box::new(TraceReader::new(
        ENTRY.id,
        Box::new(source),
        files,
    )))
}

/// UTF-8, or one byte for each character.
fn text(b: &[u8]) -> String {
    let b = b.strip_prefix(b"\xef\xbb\xbf").unwrap_or(b);
    let latin = || b.iter().map(|&c| char::from(c)).collect();
    std::str::from_utf8(b).map_or_else(|_| latin(), String::from)
}

fn at<const N: usize>(b: &[u8], p: usize) -> Option<[u8; N]> {
    b.get(p..)?.first_chunk::<N>().copied()
}

/// The text at `p`, after its length, and where it ends.
fn pascal(b: &[u8], p: usize) -> Option<(String, usize)> {
    let (n, from) = match *b.get(p)? {
        u8::MAX => (usize::from(u16::from_le_bytes(at(b, p + 1)?)), p + 3),
        n => (usize::from(n), p + 1),
    };
    Some((text(b.get(from..from + n)?), from + n))
}

/// What the file says of a trace: its name, the seconds between two points, its unit and what a count is worth.
struct Told {
    name: String,
    step: f64,
    unit: String,
    factor: f64,
}

fn positive(b: &[u8], p: usize) -> Option<f64> {
    let v = f64::from(f32::from_le_bytes(at(b, p)?));
    (v.is_finite() && v > 0.0).then_some(v)
}

/// The trace `key` in the stream of the names: the key, the number 1, its name, the step, the unit, the factor.
fn told(b: &[u8], key: &str) -> Option<Told> {
    let mut head = vec![key.len() as u8];
    head.extend(key.bytes());
    head.extend([1, 0, 0, 0]);
    let mut starts = (0..b.len()).filter(|&p| b[p..].starts_with(&head));
    starts.find_map(|p| {
        let (name, p) = pascal(b, p + head.len())?;
        let step = positive(b, p)?;
        let (unit, p) = pascal(b, p + 4)?;
        Some(Told {
            name,
            step,
            unit,
            factor: positive(b, p)?,
        })
    })
}

/// The same from what follows the `n` values of a trace: a copy cut short may have lost the stream of the names.
fn after(b: &[u8], n: usize, key: &str) -> Option<Told> {
    let p = VALUES + n * 4 + 20;
    Some(Told {
        name: format!("Detector {key}"),
        step: positive(b, p)?,
        unit: String::new(),
        factor: positive(b, p + 4)?,
    })
}

fn trace(t: Told, counts: impl Iterator<Item = f64>) -> Chromatogram {
    let (kind, unit, to) = kind_of(t.unit.trim());
    let intensity: Vec<f64> = counts.map(|v| v * t.factor * to).collect();
    let minutes = |k: usize| k as f64 * t.step / 60.0;
    Chromatogram {
        index: 0,
        id: t.name,
        kind,
        q1: None,
        q3: None,
        unit,
        time: (0..intensity.len()).map(minutes).collect(),
        intensity,
    }
}

fn container(ole: &Ole) -> (Run, About) {
    let mut run = Run::default();
    let names = ole.read(HANDLER).unwrap_or_default();
    let key = |p: &str| {
        let key = p.strip_prefix(DATA.0)?.strip_suffix(DATA.1)?;
        Some((key.to_string(), p.to_string()))
    };
    let mut keys: Vec<_> = ole.paths_list().filter_map(key).collect();
    keys.sortc_by_key(|k| k.0.parse::<u32>().unwrap_or(u32::MAX));
    for (key, path) in keys {
        let b = ole.read(&path).unwrap_or_default();
        let said = at(&b, 4).map_or(0, |n| u32::from_le_bytes(n) as usize);
        let values = b.get(VALUES..).unwrap_or_default().as_chunks::<4>().0;
        let n = said.min(values.len());
        let Some(t) = told(&names, &key).or_else(|| after(&b, n, &key)) else {
            run.lost += 1;
            continue;
        };
        run.lost += usize::from(n < said || n == 0 || ole.is_lost(&path));
        let counts = values[..n].iter();
        let counts = counts.map(|v| f64::from(i32::from_le_bytes(*v)));
        run.traces.push(trace(t, counts));
    }
    let spectra = ole.read(SPECTRA.0).unwrap_or_default();
    run.lost += usize::from(spectra.len() > SPECTRA.1);
    (run, described(&ole.read(HEAD).unwrap_or_default()))
}

/// The start of the run (local time), then the method, the sample, the version of the program and the user.
fn described(b: &[u8]) -> About {
    let day = at(b, 8).map(f64::from_le_bytes);
    let mut p = 16;
    let mut next = || {
        let (t, end) = pascal(b, p)?;
        p = end;
        Some(t).filter(|t| !t.is_empty())
    };
    let (method, sample, version, user) = (next(), next(), next(), next());
    let said = [
        ("method", method),
        ("sample", sample.clone()),
        ("software", version),
    ];
    About {
        acquired: day.and_then(iso_day),
        sample,
        operator: user,
        fields: said.into_iter().filter_map(field).collect(),
        ..About::default()
    }
}

fn field((k, v): (&str, Option<String>)) -> Option<(&'static str, String, String, String)> {
    Some(("ezchrom", k.into(), v?, String::new()))
}

/// The lines of names (`name:`, a value for each trace, some with a unit), then the counts of each trace.
fn exported(t: &str) -> (Run, About) {
    let mut lines: Vec<&str> = t.lines().map(str::trim_end).collect();
    let mut run = Run::default();
    // the number a cut file ends with may lack digits
    if !t.ends_with('\n') {
        lines.pop();
    }
    let split = |l: &str| if l.contains('\t') { '\t' } else { ',' };
    let head: Vec<Vec<&str>> = (lines.iter())
        .take_while(|l| !l.is_empty() && number(l).is_none())
        .map(|l| l.split(split(l)).map(str::trim).collect())
        .collect();
    let get = |name: &str| head.iter().find(|h| h[0] == name).map(|h| &h[1..]);
    let one = |name: &str| {
        let v = get(name)?.join(",");
        Some(v).filter(|v| !v.is_empty())
    };
    let numbers = |name: &str| -> Vec<f64> {
        let cells = get(name).unwrap_or_default().iter();
        cells.map_while(|c| number(c)).collect()
    };
    let (rates, points) = (numbers("Sampling Rate:"), numbers("Total Data Points:"));
    let factors = numbers("Y Axis Multiplier:");
    let units = get("Y Axis Title:").unwrap_or_default();
    let mut counts = lines[head.len()..].iter().map_while(|l| number(l));
    let channels = numbers(CHANNELS)
        .first()
        .map_or(points.len(), |n| *n as usize);
    run.lost += channels.saturating_sub(points.len());
    for (k, &n) in points.iter().enumerate() {
        let rate = rates.get(k).copied().filter(|r| *r > 0.0);
        let (Some(rate), Some(&factor)) = (rate, factors.get(k)) else {
            run.lost += 1;
            continue;
        };
        let read: Vec<f64> = counts.by_ref().take(n.max(0.0) as usize).collect();
        run.lost += usize::from(read.is_empty() || (read.len() as f64) < n);
        if read.is_empty() {
            continue;
        }
        let told = Told {
            name: format!("Channel {}", k + 1),
            step: 1.0 / rate,
            unit: units.get(k).copied().unwrap_or("").into(),
            factor,
        };
        run.traces.push(trace(told, read.into_iter()));
    }
    let said = [
        ("acquired", one("Acquisition Date and Time:")),
        ("method", one("Method:")),
        ("sample", one("Sample ID:")),
        ("data file", one("Data File:")),
    ];
    let about = About {
        acquired: one("Acquisition Date and Time:").and_then(|t| american(&t)),
        sample: one("Sample ID:"),
        operator: one("User Name:"),
        fields: said.into_iter().filter_map(field).collect(),
        ..About::default()
    };
    (run, about)
}

/// A number, with a decimal point or a decimal comma.
fn number(t: &str) -> Option<f64> {
    let v = t.trim().replace(',', ".").parse::<f64>().ok()?;
    v.is_finite().then_some(v)
}

/// `3/24/2023 5:01:47 PM` in ISO 8601. A date without AM or PM may have the day before the month: it stays a text.
fn american(t: &str) -> Option<String> {
    let (date, time) = t.split_once(' ')?;
    let (time, half) = time.trim().split_once(' ')?;
    let of = |t: &str, by: char| -> Option<[u32; 3]> {
        let v: Vec<u32> = t.split(by).filter_map(|n| n.parse().ok()).collect();
        v.try_into().ok()
    };
    let ([month, day, year], [h, min, s]) = (of(date, '/')?, of(time, ':')?);
    let h = match half {
        "AM" => h % 12,
        "PM" => h % 12 + 12,
        _ => return None,
    };
    let sound = (1..=12).contains(&month) && (1..=31).contains(&day) && min < 60 && s < 60;
    sound.then(|| format!("{year:04}-{month:02}-{day:02}T{h:02}:{min:02}:{s:02}"))
}
