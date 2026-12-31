//! `.datx` of the Advion expression CMS, small quadrupoles for LC and TLC: a zip with the settings in XML, one m/z axis for the run and the packed profile of each scan (`advion_scan`).

use super::advion_scan::decode;
use super::broken;
use super::plain::{About, File, Part, Peaks, PlainReader, Points};
use crate::markup::xml::{Document, Node};
use mzlab_core::error::Result;
use mzlab_core::method_fields::Field;
use mzlab_core::readers::{
    Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO, SPECTRUM_DAMAGED,
};
use mzlab_core::zipread::{entries, Entry, Seek};

pub(super) const FORMAT: &str = "Advion";
const EXTENSIONS: [&str; 1] = [".datx"];
/// The files of a run by their endings: each has the name of the run before it.
const SCANS: &str = ".scans";
const PARTS: [&str; 5] = [SCANS, ".spectra", ".masses", ".ion", ".method"];
/// Settings that name a computer or an instrument.
const IDENTITY_FIELDS: [&str; 2] = ["originalLocation", "hardwareID"];
/// Settings kept in `method/1`.
const FIELDS_MAX: usize = 500;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "advion-datx",
    contratto: CONTRATTO,
    estensioni: &EXTENSIONS,
    riconosci: recognize,
    open,
};

/// Other programs give this ending to their files: only a zip with the parts of a run is one.
fn recognize(fs: &mut FileSet) -> Fiducia {
    let Some(i) = fs.find(EXTENSIONS[0]) else {
        return Fiducia::No;
    };
    if fs.testa(i, 4) != *b"PK\x03\x04" {
        return Fiducia::No;
    }
    let m = &mut fs.members[i];
    let list = entries(&mut *m.data, m.dim, &Limits::sito());
    let ours = |e: &Entry| PARTS.iter().any(|p| e.name.ends_with(p));
    match list.is_ok_and(|l| l.0.iter().any(ours)) {
        true => Fiducia::Si,
        false => Fiducia::No,
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(EXTENSIONS[0]).ok_or_else(|| fs.not_accepted())?;
    let m = fs.members.remove(i);
    let reader = PlainReader::open(ENTRY.id, crate::not_carried::ADVION, m, |file, name| {
        let mut zip = Zip::open(file, limits)?;
        let lists: Vec<String> = (zip.list.iter())
            .filter(|e| !e.name.starts_with("__MACOSX/"))
            .filter_map(|e| e.name.strip_suffix(SCANS).map(String::from))
            .collect();
        let (mut parts, mut runs) = (Vec::new(), Vec::new());
        for stem in &lists {
            let name = match lists.len() {
                1 => name,
                _ => super::plain::short(stem),
            };
            let (part, run) = find(&mut zip, stem, name, limits)?;
            parts.push(part);
            runs.push(run);
        }
        if parts.iter().all(|p| p.rows.is_empty()) {
            return Err(broken(FORMAT, "no whole scan in the file"));
        }
        Ok((parts, Box::new(Runs(runs)) as Box<dyn Points>))
    })?;
    Ok(Box::new(reader))
}

/// The archive and the list of its files.
struct Zip<'a> {
    file: &'a mut File,
    list: Vec<Entry>,
    /// Its list was at the end: without it the copy is cut.
    whole: bool,
    limits: &'a Limits,
}

impl Zip<'_> {
    fn open<'a>(file: &'a mut File, limits: &'a Limits) -> Result<Zip<'a>> {
        let len = file.len;
        let (list, whole) = entries(file, len, limits)?;
        Ok(Zip {
            file,
            list,
            whole,
            limits,
        })
    }

    fn seek(&mut self, name: &str) -> Result<Option<(Seek, u64)>> {
        let Some(e) = self.list.iter().find(|e| e.name == name) else {
            return Ok(None);
        };
        let len = self.file.len;
        let seek = Seek::new(self.file, len, e)?;
        Ok(seek.map(|s| (s, e.size)))
    }

    /// The bytes of a small file, as far as they go.
    fn bytes(&mut self, name: &str) -> Result<Vec<u8>> {
        let Some((mut s, size)) = self.seek(name)? else {
            return Ok(Vec::new());
        };
        self.limits.fits(size)?;
        let n = match s.read(self.file, 0, size as usize)? {
            Some(all) => return Ok(all),
            None => s.held(self.file)?,
        };
        Ok(s.read(self.file, 0, n as usize)?.unwrap_or_default())
    }

    fn xml(&mut self, name: &str) -> Result<Document> {
        let bytes = self.bytes(name)?;
        let limits = self.limits;
        Ok(Document::read(bytes, limits.entries, limits.profondita))
    }
}

/// One list of scans with the axis and the packed profiles they share.
struct Profiles {
    masses: Vec<f64>,
    /// The masses do not go up: the points are put in order.
    mixed: bool,
    seek: Seek,
    /// Where each scan starts and its bytes.
    places: Vec<(u64, u64)>,
    profile: bool,
}

struct Runs(Vec<Profiles>);

impl Points for Runs {
    fn points(&mut self, file: &mut File, c: usize, k: usize) -> Result<Peaks> {
        let cut = || broken(FORMAT, "a scan that is not whole");
        let r = self.0.get_mut(c).ok_or_else(cut)?;
        let (at, n) = *r.places.get(k).ok_or_else(cut)?;
        let b = r.seek.read(file, at, n as usize)?.ok_or_else(cut)?;
        let (mz, y) = decode(&b, &r.masses, r.profile)?;
        if !r.mixed {
            return Ok((mz, y));
        }
        let mut all: Vec<(f64, f64)> = mz.into_iter().zip(y).collect();
        mzlab_core::sortc::by_first(&mut all);
        Ok(all.into_iter().unzip())
    }
}

/// `2024.10.22 14:39:50`, the clock of the computer, as ISO 8601.
fn date(s: &str) -> Option<String> {
    let (day, time) = s.split_once(' ')?;
    let mut n = day.split('.').chain(time.split(':'));
    let mut next = |lo: u32, hi: u32| {
        let v = n.next()?.parse::<u32>().ok()?;
        (lo..=hi).contains(&v).then_some(v)
    };
    let (y, m, d) = (next(1990, 9999)?, next(1, 12)?, next(1, 31)?);
    let (h, i, s) = (next(0, 23)?, next(0, 59)?, next(0, 60)?);
    Some(format!("{y:04}-{m:02}-{d:02}T{h:02}:{i:02}:{s:02}"))
}

/// The term of a type of source written as `ApciSource`.
fn source(kind: &str) -> Option<(&'static str, &'static str, &'static str)> {
    let kind = kind.to_ascii_lowercase();
    if kind.contains("apci") {
        Some((
            "source",
            "MS:1000070",
            "atmospheric pressure chemical ionization",
        ))
    } else if kind.contains("esi") {
        Some(("source", "MS:1000073", "electrospray ionization"))
    } else {
        None
    }
}

/// The setting `last` under its whole name `key`; none when it is empty.
fn setting(origin: &str, key: &str, last: &str, value: String) -> Option<Field> {
    let f = (!value.is_empty()).then(|| Field::new(origin, key, value))?;
    Some(match IDENTITY_FIELDS.contains(&last) {
        true => f.id(),
        false => f,
    })
}

/// The settings below `n`, one for each value; what is switched off is left out.
fn settings(n: Node, origin: &str, key: &str, out: &mut Vec<Field>) {
    let off = |c: Node| c.text_of("enabled") == "false";
    if out.len() >= FIELDS_MAX {
        return;
    }
    let list: Vec<Node> = n.children().take(FIELDS_MAX).filter(|c| !off(*c)).collect();
    for (i, c) in list.iter().enumerate() {
        let same = |o: &&Node| o.name() == c.name();
        let before = list[..i].iter().filter(same).count();
        let alone = list.iter().filter(same).count() == 1;
        let mut inner = match key {
            "" => c.name(),
            _ => format!("{key}.{}", c.name()),
        };
        if !alone {
            inner += &format!(".{}", before + 1);
        }
        let kind = c.get("xsi:type");
        let value = match kind.is_empty() {
            true => c.text(),
            false => kind,
        };
        out.extend(setting(origin, &inner, &c.name(), value));
        settings(*c, origin, &inner, out);
    }
}

/// Where the scans are, without those that are not in the file.
struct Places {
    /// How many the list has.
    declared: usize,
    /// The last ones are past the end of the copy.
    cut: bool,
    times: Vec<f64>,
    places: Vec<(u64, u64)>,
}

/// The list of the scans against the `held` bytes of the spectra.
fn places(head: Node, held: u64) -> Places {
    let row = |s: Node| {
        let of = |key: &str| s.first(key).and_then(Node::number).unwrap_or(0.0);
        (of("time"), (of("index") as u64, of("size") as u64))
    };
    let mut scans: Vec<(f64, (u64, u64))> = head.all("scan").map(row).collect();
    let declared = scans.len();
    // a scan the program could not write is in the list, and the next one is in its place
    let next: Vec<u64> = scans.iter().skip(1).map(|s| s.1 .0).collect();
    let mut k = 0;
    scans.retain(|(_, (at, n))| {
        k += 1;
        next.get(k - 1).is_none_or(|b| b < at || b - at >= *n)
    });
    let listed = scans.len();
    let there = |s: &&(f64, (u64, u64))| {
        let (at, n) = s.1;
        n > 0 && at.checked_add(n).is_some_and(|e| e <= held)
    };
    scans.truncate(scans.iter().take_while(there).count());
    let cut = scans.len() < listed;
    let (times, places) = scans.into_iter().unzip();
    Places {
        declared,
        cut,
        times,
        places,
    }
}

/// Adds the settings of the source and of the tune, which may change during the run: each stretch of `meta` names its files. Returns the polarity from each start in seconds.
fn sources(zip: &mut Zip, stem: &str, meta: Option<Node>, a: &mut About) -> Result<Vec<(f64, i8)>> {
    let folder = &stem[..stem.len() - super::plain::short(stem).len()];
    let stretch = |s: Node| {
        let start = s.first("startTime").and_then(Node::number).unwrap_or(0.0);
        let named = |key: &str| Some(s.text_of(key)).filter(|n| !n.is_empty());
        (start, named("ionSourceFile"), named("tuneParamsFile"))
    };
    let mut stretches: Vec<_> = (meta.into_iter())
        .flat_map(|m| m.all("segment"))
        .map(stretch)
        .collect();
    if stretches.is_empty() {
        stretches.push((0.0, None, None));
    }
    let own = |named: Option<String>, end: &str| match named {
        Some(n) => format!("{folder}{n}"),
        None => format!("{stem}{end}"),
    };
    let several = stretches.len() > 1;
    let mut polarity = Vec::new();
    for (i, (start, ion, tune)) in stretches.into_iter().enumerate() {
        let origin = |kind: &str| match several {
            true => format!("advion:{kind} {}", i + 1),
            false => format!("advion:{kind}"),
        };
        let ion = zip.xml(&own(ion, ".ion"))?;
        if let Some(n) = ion.root() {
            polarity.push((
                start,
                match n.text_of("negative").as_str() {
                    "true" => -1,
                    "false" => 1,
                    _ => 0,
                },
            ));
            let kind = n.first("ionSource").map(|s| s.get("xsi:type"));
            let term = kind.and_then(|k| source(&k));
            a.components
                .extend(term.filter(|t| !a.components.contains(t)));
            settings(n, &origin("ion"), "", &mut a.fields);
        }
        if let Some(n) = zip.xml(&own(tune, ".tune"))?.root() {
            settings(n, &origin("tune"), "", &mut a.fields);
        }
    }
    Ok(polarity)
}

fn find(zip: &mut Zip, stem: &str, name: &str, limits: &Limits) -> Result<(Part, Profiles)> {
    let list = zip.xml(&format!("{stem}{SCANS}"))?;
    let head = list
        .root()
        .ok_or_else(|| broken(FORMAT, "no list of scans"))?;
    let number = |key: &str| head.first(key).and_then(Node::number);
    if head.text_of("storeAsFloat") == "true" {
        let detail = "intensities stored as decimal numbers (storeAsFloat), a form never met";
        return Err(broken(FORMAT, detail));
    }
    let points = number("samplesPerScan").filter(|n| *n >= 1.0);
    let points = points.ok_or_else(|| broken(FORMAT, "no number of points"))? as usize;
    let axis = zip.bytes(&format!("{stem}.masses"))?;
    let four = |c: &[u8]| f64::from(f32::from_le_bytes([c[0], c[1], c[2], c[3]]));
    let masses: Vec<f64> = axis.chunks_exact(4).take(points).map(four).collect();
    if masses.len() < points || masses.iter().any(|m| !m.is_finite()) {
        return Err(broken(FORMAT, "the m/z axis is not whole"));
    }
    let spectra = zip.seek(&format!("{stem}.spectra"))?;
    let (mut seek, size) = spectra.ok_or_else(|| broken(FORMAT, "no spectra"))?;
    let held = match zip.whole {
        true => size,
        false => seek.held(zip.file)?,
    };
    let Places {
        declared,
        cut,
        times,
        places,
    } = places(head, held);
    let widest = places.iter().map(|p| p.1).max();
    limits.fits(widest.unwrap_or(0))?;

    let mut p = Part::new(name.to_string(), places.len(), limits)?;
    p.declared = declared;
    if !cut {
        p.cause = SPECTRUM_DAMAGED;
    }
    p.profile = head.text_of("dataType") == "continuum";
    p.times(|k| times[k] / 60.0);
    let meta = zip.xml(&format!("{stem}.meta"))?;
    let method = zip.xml(&format!("{stem}.method"))?;
    let mode = meta.root().and_then(|m| m.first("scanModeIndex")?.number());
    let mode = method
        .root()
        .and_then(|m| m.all("scanMode").nth(mode.unwrap_or(0.0) as usize));
    p.window = mode.and_then(|m| Some((m.first("start")?.number()?, m.first("end")?.number()?)));

    let a = &mut p.about;
    a.maker = "Advion";
    a.model = "expression CMS".into();
    if let Some(kind) = meta.root().map(|m| m.text_of("hardwareType")) {
        a.model = format!("expression {kind}");
    }
    a.software = format!("Mass Express {}", head.text_of("softwareVersion"));
    a.acquired = date(&head.text_of("date"));
    a.serial = head.text_of("hardwareID");
    for key in ["softwareVersion", "firmwareVersion", "hardwareID"] {
        a.fields
            .extend(setting("advion:scans", key, key, head.text_of(key)));
    }
    let polarity = sources(zip, stem, meta.root(), a)?;
    a.components.push(("analyzer", "MS:1000081", "quadrupole"));
    if let Some(n) = method.root() {
        settings(n, "advion:method", "", &mut a.fields);
    }
    for (r, seconds) in p.rows.iter_mut().zip(&times) {
        let now = polarity.iter().rev().find(|s| s.0 <= *seconds);
        r.polarita = now.or(polarity.first()).map_or(0, |s| s.1);
    }
    let profiles = Profiles {
        mixed: masses.windows(2).any(|w| w[0] > w[1]),
        masses,
        seek,
        places,
        profile: p.profile,
    };
    Ok((p, profiles))
}
