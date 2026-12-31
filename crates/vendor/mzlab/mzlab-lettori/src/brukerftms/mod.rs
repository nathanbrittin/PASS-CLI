//! A `.d` folder of an apex or solariX with the signal of each spectrum (`ser`, or `fid` for one alone) and no `analysis.baf`: the spectra are computed here
//! (docs/agenti/bruker-ftms.md). `settings`: the method and the list of the signals; `fft`: the transform.
mod fft;
mod settings;

use crate::bruker::lc::Lc;
use crate::exchange::broken;
use crate::exchange::run::{base, About, Isolated, Layout, One, Points, Run, Scan};
use mzlab_core::error::Result;
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::{
    text_end, Fiducia, FileSet, Limits, Member, Reader, ReaderEntry, CONTRATTO,
};
use mzlab_core::runfolder::CONTAINERS;
use settings::{Line, Settings};

const METHOD: &str = ".m/apexacquisition.method";
/// Runs of the same maker with the spectra already computed, which `brukerbaf` and `bruker` read.
const COMPUTED: [&str; 3] = ["analysis.baf", "analysis.tdf", "analysis.tsf"];
const SAMPLE: &str = "sampleinfo.xml";
const LISTS: [&str; 2] = ["scan.xml", "imaginginfo.xml"];
/// A run of more signals than these keeps the peaks alone: whole spectra of millions of points each would make a mzML of hundreds of gigabytes.
const WHOLE: usize = 16;
/// How far above the median of its part of the spectrum a point is kept, and how many of its neighbours with it.
const ABOVE: f64 = 4.0;
const BESIDE: usize = 4;
/// Parts of the spectrum with a median of their own: the noise changes with the frequency.
const PARTS: usize = 64;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "bruker-ftms",
    contratto: CONTRATTO,
    estensioni: &[".d"],
    riconosci: |fs| {
        let computed = COMPUTED.iter().any(|n| fs.find(n).is_some());
        // an imaging run that keeps the spectra in `.mcf` containers leaves an empty `ser`: `brukerflex::icr` reads it
        let empty = |i: &usize| fs.members[*i].dim == 0 && called(fs, CONTAINERS).is_some();
        let signal = signals(fs).filter(|i| !empty(i));
        match (computed, signal, method(fs)) {
            (false, Some(_), Some(_)) => Fiducia::Si,
            _ => Fiducia::No,
        }
    },
    open,
};

/// The member with this name, whatever its folder and its case.
fn called(fs: &FileSet, name: &str) -> Option<usize> {
    let mut members = fs.members.iter();
    members.position(|m| base(&m.name).eq_ignore_ascii_case(name))
}

fn signals(fs: &FileSet) -> Option<usize> {
    called(fs, "ser").or_else(|| called(fs, "fid"))
}

fn method(fs: &FileSet) -> Option<usize> {
    let names = fs.members.iter().enumerate();
    let names = names.map(|(i, m)| (m.name.replace('\\', "/").to_ascii_lowercase(), i));
    // the first by name when there are more, as the page takes it
    names
        .filter(|(n, _)| n.ends_with(METHOD))
        .min()
        .map(|(_, i)| i)
}

fn whole(fs: &mut FileSet, i: usize, limits: &Limits) -> Result<Vec<u8>> {
    let m = &mut fs.members[i];
    limits.fits(m.dim)?;
    let mut b = vec![0; m.dim as usize];
    m.data.read_at(0, &mut b)?;
    Ok(b)
}

/// Bytes of a value of the signal.
const WORD: u64 = 4;

/// A signal is never 0 for as many values as these: the longest run in a real one is of tens.
const SILENT: u64 = 128;

/// The bytes of the file of the signals up to the last that is not 0, when what follows is longer than a signal can be silent: a copy that stopped can
/// have the right length and zeros at its end.
fn written(file: &mut Member) -> Result<u64> {
    let mut end = file.dim;
    let mut b = vec![0u8; 1 << 16];
    while end > 0 {
        let part = &mut b[..end.min(1 << 16) as usize];
        let from = end - part.len() as u64;
        file.data.read_at(from, part)?;
        if let Some(i) = part.iter().rposition(|v| *v != 0) {
            end = (from + i as u64 + 1).next_multiple_of(WORD).min(file.dim);
            break;
        }
        end = from;
    }
    Ok(if file.dim - end >= SILENT * WORD {
        end
    } else {
        file.dim
    })
}

struct Signals {
    settings: Settings,
    /// The bytes of the file.
    length: u64,
    /// The spectra keep their peaks alone.
    reduced: bool,
    /// The spectrum computed last: the lists of the page ask for the same one more than once.
    last: Option<(usize, Points)>,
}

impl Signals {
    fn bytes(&self) -> u64 {
        self.settings.points as u64 * WORD
    }

    /// The points of the signal followed by zeros: twice the size of the spectrum the maker computes, or four times those of the signal.
    fn padded(&self) -> usize {
        let n = self.settings.points;
        let size = self.settings.size.filter(|s| (n / 2..=4 * n).contains(s));
        size.map_or(4 * n, |s| 2 * s).next_power_of_two()
    }

    fn compute(&self, data: &mut dyn ReadAt, k: usize) -> Result<Points> {
        let (s, at) = (&self.settings, k as u64 * self.bytes());
        let held = self.length.saturating_sub(at).min(self.bytes());
        let mut raw = vec![0u8; held as usize];
        data.read_at(at, &mut raw)?;
        let (n, seconds) = (s.points as f64, s.points as f64 / (2.0 * s.bandwidth));
        let values = raw.as_chunks::<4>().0.iter().enumerate();
        let weighed = values
            .map(|(j, v)| f64::from(i32::from_le_bytes(*v)) * s.window.at(j as f64 / n, seconds));
        let length = self.padded();
        let spectrum = fft::Spectrum::of(weighed, length)?;
        drop(raw);
        let step = 2.0 * s.bandwidth / length as f64;
        let (low, high) = s.range;
        let (mut mz, mut y) = (Vec::new(), Vec::new());
        // from the highest frequency down: the order of m/z
        for k in (1..=length / 2).rev() {
            let m = s.masses.mz(k as f64 * step);
            if m > high || !m.is_finite() || m <= 0.0 {
                break;
            }
            // the limit in the settings is the mass of the last point, rounded
            if m >= low * (1.0 - 1e-8) {
                mz.push(m);
                y.push(spectrum.magnitude(k) as f32);
            }
        }
        Ok(if self.reduced {
            peaks((mz, y))
        } else {
            (mz, y)
        })
    }
}

/// The points well above the noise, with their neighbours.
fn peaks((mz, y): Points) -> Points {
    let mut keep = vec![false; y.len()];
    let part = y.len().div_ceil(PARTS).max(1);
    for (p, values) in y.chunks(part).enumerate() {
        let mut sorted = values.to_vec();
        let middle = sorted.len() / 2;
        let (_, median, _) = sorted.select_nth_unstable_by(middle, f32::total_cmp);
        let limit = f64::from(*median) * ABOVE;
        for (j, v) in values.iter().enumerate() {
            if f64::from(*v) > limit {
                let at = p * part + j;
                let end = (at + BESIDE + 1).min(y.len());
                keep[at.saturating_sub(BESIDE)..end].fill(true);
            }
        }
    }
    let kept = || (0..y.len()).filter(|&i| keep[i]);
    (
        kept().map(|i| mz[i]).collect(),
        kept().map(|i| y[i]).collect(),
    )
}

impl Layout for Signals {
    fn points(&mut self, data: &mut dyn ReadAt, _c: usize, k: usize) -> Result<Points> {
        if let Some((_, points)) = self.last.as_ref().filter(|(i, _)| *i == k) {
            return Ok(points.clone());
        }
        let points = self.compute(data, k)?;
        self.last = Some((k, points.clone()));
        Ok(points)
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = method(&fs).ok_or_else(|| fs.not_accepted())?;
    let method = whole(&mut fs, i, limits)?;
    let mut stops = text_end::stops(&method);
    let settings = Settings::read(method, limits)?;
    let acquired = match called(&fs, SAMPLE) {
        Some(i) => settings::acquired(whole(&mut fs, i, limits)?, limits),
        None => settings.saved.clone(),
    };
    let list = LISTS.iter().find_map(|n| called(&fs, n));
    let list = list.map(|i| whole(&mut fs, i, limits)).transpose()?;
    stops |= list.as_ref().is_some_and(|b| text_end::stops(b));
    let list = list.map_or_else(Vec::new, |b| settings::lines(b, limits));
    let lc = Lc::take(&mut fs, limits);
    let i = signals(&fs).ok_or_else(|| fs.not_accepted())?;
    let mut file = fs.members.swap_remove(i);
    let mut signals = Signals {
        length: written(&mut file)?,
        settings,
        reduced: false,
        last: None,
    };
    let (full, rest) = (
        signals.length / signals.bytes(),
        signals.length % signals.bytes(),
    );
    let declared = usize::try_from(file.dim.div_ceil(signals.bytes())).unwrap_or(usize::MAX);
    // of a signal cut short a quarter still makes a spectrum
    let cut = rest >= signals.bytes() / 4;
    let count = usize::try_from(full).unwrap_or(usize::MAX);
    let count = count.min(limits.entries) + usize::from(cut);
    if count == 0 {
        return Err(broken("no whole signal"));
    }
    signals.reduced = count > WHOLE;
    let mut scans = Vec::with_capacity(count);
    for k in 0..count {
        let line = list.get(k).cloned().unwrap_or_default();
        let mut scan = scan(&signals.settings, line);
        scan.partial = cut && k + 1 == count;
        scans.push(scan);
    }
    if list.is_empty() && count <= WHOLE {
        // nothing says the totals: they come from the spectra
        for (k, scan) in scans.iter_mut().enumerate() {
            let points = signals.points(&mut *file.data, 0, k)?;
            let of = Scan::of(&points);
            (scan.total, scan.top) = (of.total, of.top);
        }
    }
    let one = One {
        name: None,
        scans,
        traces: lc.all(),
        dad: lc.dad(),
        lost: list.len().max(declared).saturating_sub(count),
        about: About {
            cut: stops,
            ..about(&signals, acquired)
        },
    };
    Ok(Run {
        id: ENTRY.id,
        not_carried: crate::not_carried::BRUKER_FTMS,
        file,
        samples: vec![one],
        layout: Box::new(signals),
    }
    .boxed())
}

fn scan(s: &Settings, line: Line) -> Scan {
    let mut scan = Scan {
        time: line.minutes,
        filter: "FTICR MS".into(),
        level: 1,
        polarity: s.polarity,
        profile: true,
        total: line.total,
        top: line.top,
        ..Scan::default()
    };
    if let Some(i) = &s.isolation {
        scan.level = 2;
        scan.precursor = Some(i.mz);
        scan.filter = format!("FTICR MS2 {:.4}@{}", i.mz, i.energy.unwrap_or(0.0));
        scan.isolated = Isolated {
            width: i.width,
            energy: i.energy,
            method: i.method,
            ..Isolated::default()
        };
    }
    if let Some(spot) = line.spot {
        scan.fields.push(("spot".into(), spot));
    }
    scan
}

/// The source the maker names, as the term of the vocabulary.
const SOURCES: [(&str, &str, &str); 4] = [
    (
        "maldi",
        "MS:1000075",
        "matrix-assisted laser desorption ionization",
    ),
    ("esi", "MS:1000073", "electrospray ionization"),
    (
        "apci",
        "MS:1000070",
        "atmospheric pressure chemical ionization",
    ),
    ("appi", "MS:1000382", "atmospheric pressure photoionization"),
];

fn about(signals: &Signals, acquired: Option<String>) -> About {
    let s = &signals.settings;
    let source = s.source.as_deref().unwrap_or_default().to_lowercase();
    let source = SOURCES.iter().find(|(k, ..)| source.contains(k));
    let part = |(kind, id, name): (&str, &str, &str)| (kind.into(), id.into(), name.into());
    let mut components: Vec<(String, String, String)> = Vec::new();
    components.extend(source.map(|(_, id, name)| part(("source", id, name))));
    components.push(part((
        "analyzer",
        "MS:1000079",
        "fourier transform ion cyclotron resonance",
    )));
    components.push(part(("detector", "MS:1000624", "inductive detector")));
    let m = s.masses;
    let kept = if signals.reduced {
        format!("{ABOVE} times the median and above, with {BESIDE} points on each side")
    } else {
        "all".into()
    };
    let computed = [
        ("computed / window", s.window.name().to_string()),
        ("computed / points of the signal", s.points.to_string()),
        ("computed / points with zeros", signals.padded().to_string()),
        (
            "computed / m/z",
            format!("ML1 {}, ML2 {}, ML3 {}", m.a, m.b, m.c),
        ),
        ("computed / points kept", kept),
    ];
    let computed = computed.map(|(n, v)| (n.to_string(), v));
    let fields = computed.into_iter().chain(s.printed.iter().cloned());
    About {
        acquired,
        maker: Some("Bruker".into()),
        model: s.model.map(Into::into),
        components,
        fields: fields.map(|(n, v)| (n, v, false)).collect(),
        ..About::default()
    }
}
