//! `.raw` of TotalChrom (PerkinElmer), the signal of one detector of a gas chromatograph (docs/agenti/small-formats.md). It has only its ending in common with the
//! `.raw` of Thermo: it starts with `PENX`, and every number is big-endian, every text has its length before it.

use crate::exchange::run::{About, Layout, One, Points, Run};
use crate::exchange::{broken, named};
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

pub(crate) const MAGIC: &[u8] = b"PENX";
const EXTENSION: &str = ".raw";
/// The ending the page gives to such a file, so that it does not choose the module of Thermo (`openFormats` of `upload-helpers.js`).
const ON_THE_PAGE: &str = ".penx";
/// The head has a dozen paths, what follows the points has the description of the method.
const HEAD: usize = 1 << 16;
const LONGEST_TEXT: usize = 1 << 14;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "totalchrom",
    contratto: CONTRATTO,
    estensioni: &[EXTENSION],
    riconosci: |fs| match member(fs) {
        Some(i) if fs.testa(i, MAGIC.len()) == MAGIC => Fiducia::Si,
        _ => Fiducia::No,
    },
    open,
};

fn member(fs: &FileSet) -> Option<usize> {
    fs.find(EXTENSION).or_else(|| fs.find(ON_THE_PAGE))
}

/// The values one after the other; `None` past the end of the bytes.
struct Cursor<'a> {
    b: &'a [u8],
    at: usize,
}

impl<'a> Cursor<'a> {
    fn take(&mut self, n: usize) -> Option<&'a [u8]> {
        let v = self.b.get(self.at..self.at.checked_add(n)?)?;
        self.at += n;
        Some(v)
    }

    fn u32(&mut self) -> Option<u32> {
        let v = self.take(4)?;
        Some(u32::from_be_bytes([v[0], v[1], v[2], v[3]]))
    }

    fn f64(&mut self) -> Option<f64> {
        let v: [u8; 8] = self.take(8)?.try_into().ok()?;
        Some(f64::from_be_bytes(v))
    }

    /// `n` numbers with no use here.
    fn skip(&mut self, n: usize) -> Option<()> {
        self.take(4 * n).map(|_| ())
    }

    /// A text, filled with zeros to a multiple of four.
    fn text(&mut self) -> Option<String> {
        let n = self.u32()? as usize;
        if n > LONGEST_TEXT {
            return None;
        }
        let v = &self.take(n.next_multiple_of(4))?[..n];
        // the encoding is the one of Windows: Latin-1 for the letters
        let text: String = v.iter().map(|&c| char::from(c)).collect();
        Some(text.trim_matches(['\0', ' ']).to_string())
    }

    /// A moment: seconds since 1970, then day and month from zero, year, a number, second, minute and hour on the clock of the computer.
    fn time(&mut self) -> Option<Option<String>> {
        self.u32()?;
        let v = self.take(8)?;
        let (day, month) = (u32::from(v[0]) + 1, u32::from(v[1]) + 1);
        let year = u16::from_be_bytes([v[2], v[3]]);
        let (s, m, h) = (v[5], v[6], v[7]);
        let real = day < 32 && month < 13 && year > 1970 && h < 24 && m < 60 && s < 61;
        Some(real.then(|| format!("{year:04}-{month:02}-{day:02}T{h:02}:{m:02}:{s:02}")))
    }

    fn user(&mut self) -> Option<Option<String>> {
        self.text()?;
        self.text()?;
        self.time()
    }
}

/// What comes before the points.
struct Head {
    started: Option<String>,
    /// Minutes from the first point to the end of the last.
    minutes: f64,
    points: usize,
    /// Where they start.
    data: usize,
    channel: String,
    about: Vec<(&'static str, String, bool)>,
}

fn head(b: &[u8]) -> Option<Head> {
    let c = &mut Cursor { b, at: MAGIC.len() };
    c.skip(6)?;
    // two sums, who made the run and where, who wrote the file
    c.text()?;
    c.text()?;
    let started = c.user()?;
    c.user()?;
    c.skip(7)?;
    c.time()?;
    c.skip(1)?;
    let operator = c.text()?;
    let sequence = c.text()?;
    c.skip(1)?;
    let sampler = c.text()?;
    c.skip(3)?;
    let minutes = c.f64()?;
    c.skip(1)?;
    c.text()?;
    c.skip(1)?;
    c.f64()?;
    c.skip(1)?;
    let points = c.u32()?;
    c.skip(2)?;
    let channel = c.text()?;
    c.skip(5)?;
    let run = c.text()?;
    let written = c.text()?;
    c.text()?;
    c.skip(2)?;
    let method = c.text()?;
    for _ in 0..5 {
        c.text()?;
    }
    // some numbers, then the count again and the points
    while c.u32()? != points {}
    Some(Head {
        started,
        minutes,
        points: points as usize,
        data: c.at,
        channel: channel.clone(),
        about: vec![
            ("Operator", operator, true),
            ("Sequence", sequence, true),
            ("Autosampler", sampler, false),
            ("Channel", channel, false),
            ("Run in the sequence", run, false),
            ("Written as", written, true),
            ("Method", method, true),
        ],
    })
}

/// What comes after the points: the method. A part that is missing or laid out in another way is left out.
fn tail(b: &[u8]) -> (Option<String>, Vec<(&'static str, String, bool)>) {
    let mut about = Vec::new();
    let c = &mut Cursor { b, at: 0 };
    let mut read = || {
        c.user()?;
        c.user()?;
        c.skip(1)?;
        c.text()?;
        about.push(("Description of the method", c.text()?, false));
        c.skip(2)?;
        about.push(("Notes of the method", c.text()?, false));
        c.skip(3)?;
        for _ in 0..3 {
            c.f64()?;
        }
        c.skip(5)?;
        c.text().filter(|t| !t.is_empty())
    };
    let model = read();
    (model, about)
}

/// There is no spectrum: the instrument measures no mass.
struct NoScan;

impl Layout for NoScan {
    fn points(&mut self, _data: &mut dyn ReadAt, _c: usize, k: usize) -> Result<Points> {
        Err(Error::new("error.badIndex").with("k", k))
    }
}

/// Minutes between two points. The file rounds the length of the run to 32 bits and the rate is a whole number of points per second, or a simple part of it.
fn step(minutes: f64, points: usize) -> f64 {
    let rate = points as f64 / (minutes * 60.0);
    let near = (rate * 1000.0).round() / 1000.0;
    let rate = if (near / rate - 1.0).abs() < 1e-6 {
        near
    } else {
        rate
    };
    1.0 / (rate * 60.0)
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = member(&fs).ok_or_else(|| fs.not_accepted())?;
    let mut file = fs.members.remove(i);
    if let Some(stem) = file.name.strip_suffix(ON_THE_PAGE) {
        file.name = format!("{stem}{EXTENSION}");
    }
    let name = file.name.clone();
    let one = run(&mut *file.data, file.dim, limits).map_err(|e| named(e, &name))?;
    Ok(Run {
        id: ENTRY.id,
        not_carried: crate::not_carried::TOTALCHROM,
        file,
        samples: vec![one],
        layout: Box::new(NoScan),
    }
    .boxed())
}

/// How many of the points of `raw` were written, with `last` the bytes that follow them. A method of zeros means that a download stopped and left the rest of
/// the file blank: the zeros before it are no signal.
fn written(raw: &[u8], last: &[u8]) -> usize {
    let blank = !last.is_empty() && last.iter().all(|b| *b == 0);
    let held = raw.len() / 4;
    if !blank {
        return held;
    }
    held - raw.rchunks_exact(4).take_while(|v| *v == [0; 4]).count()
}

fn run(data: &mut dyn ReadAt, dim: u64, limits: &Limits) -> Result<One> {
    let mut first = vec![0; dim.min(HEAD as u64) as usize];
    data.read_at(0, &mut first)?;
    let h = head(&first).ok_or_else(|| broken("the head is cut or laid out in another way"))?;
    if !(h.minutes.is_finite() && h.minutes > 0.0) || h.points == 0 {
        return Err(broken("no point"));
    }
    let start = h.data as u64;
    let held = ((dim - start) / 4).min(h.points as u64) as usize;
    if held == 0 {
        return Err(broken("cut before the first point"));
    }
    limits.fits(4 * held as u64)?;
    let mut raw = vec![0; 4 * held];
    data.read_at(start, &mut raw)?;
    let end = start + 4 * held as u64;
    let mut last = vec![0; (dim - end).min(HEAD as u64) as usize];
    data.read_at(end, &mut last)?;
    let held = written(&raw, &last);
    if held == 0 {
        return Err(broken("the points are blank"));
    }
    raw.truncate(4 * held);
    let (model, more) = tail(&last);
    let step = step(h.minutes, h.points);
    let points = raw.chunks_exact(4);
    let trace = Chromatogram {
        index: 0,
        id: match h.channel.as_str() {
            "" => "Detector".into(),
            c => format!("Detector {c}"),
        },
        kind: ChromKind::Analog,
        q1: None,
        q3: None,
        // the file does not say it
        unit: String::new(),
        time: (0..held).map(|k| k as f64 * step).collect(),
        intensity: points
            .map(|v| f64::from(i32::from_be_bytes([v[0], v[1], v[2], v[3]])))
            .collect(),
    };
    let fields = h.about.into_iter().chain(more);
    let told = fields.filter(|(_, v, _)| !v.is_empty());
    Ok(One {
        traces: vec![trace],
        lost: usize::from(held < h.points),
        about: About {
            acquired: h.started,
            maker: Some("PerkinElmer".into()),
            model,
            // by its ending it would be a file of Thermo
            source: vec![("MS:1000824".into(), "no nativeID format".into())],
            fields: told.map(|(n, v, p)| (n.into(), v, p)).collect(),
            ..About::default()
        },
        ..One::default()
    })
}
