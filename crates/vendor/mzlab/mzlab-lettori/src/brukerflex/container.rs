//! The `.mcf` containers of flexControl, flexImaging and ftmsControl (docs/agenti/bruker-flex.md, docs/agenti/bruker-mcf.md): `Storage.mcf_idx` names the containers and the program, `<guid>_N.mcf_idx` the place of the blobs
//! of `<guid>_N.mcf`. A spectrum is two blobs with one GUID, its parameters and its counts, and a third in another container, its calibration.

use super::blob::{Blob, Value};
use super::broken;
use super::calib::Law;
use super::index::{facts, storage, tables, Facts, Guid, Index, Names, STORAGE};
use super::params::Params;
use crate::brukerbaf::blocks::packed;
use mzlab_core::error::{Error, Result};
use mzlab_core::readers::{FileSet, Limits, Member};
use std::collections::{BTreeMap, HashMap};

/// Kinds of a blob in `ContainerIndex`.
const LINES: i64 = 257;
const COUNTS: i64 = 258;
const PARAMETERS: i64 = 259;
/// The largest blob read that is not of counts: a real one is under 20 kB.
const MAX_BLOB: u64 = 4 << 20;
/// A parameter only the flex series has: a rapifleX run names its acquisition engine as the program, not flexControl.
const OWN_PARAMETER: &str = "NTBCal";

/// A blob: the member that holds it, its offset and its size.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Place {
    pub member: usize,
    pub at: u64,
    pub size: u64,
}

/// The blobs of one spectrum.
#[derive(Debug, Clone, PartialEq)]
pub struct Spectrum {
    guid: Guid,
    pub(super) parameters: Option<Place>,
    pub(super) counts: Option<Place>,
    pub(super) calibration: Option<Place>,
    pub(super) lines: Option<Place>,
    /// What the index says of it, in an FT-ICR run.
    pub facts: Facts,
}

pub struct Container {
    pub names: Names,
    /// In the order of the file.
    pub spectra: Vec<Spectrum>,
    /// The members read: the indexes and the containers.
    pub members: Vec<usize>,
    /// What an FT-ICR run says of itself, by the name of the maker (`pInstrDesc`); empty in any other.
    pub about: Vec<(String, String)>,
    pub serial: Option<String>,
}

/// The index and the data of container `n`; `main` is the index of the run.
fn pair(fs: &FileSet, main: usize, n: i64) -> Result<(usize, usize)> {
    let file = |end: &str| {
        let end = format!("_{n}.{end}");
        fs.find(&end).ok_or_else(|| {
            let name = fs.members[main].name.rsplit_once(['/', '\\']);
            Error::new("err.file.brukerNoBin")
                .with("name", name.map_or("", |x| x.0))
                .with("file", format!("*{end}"))
        })
    };
    Ok((file("mcf_idx")?, file("mcf")?))
}

/// Adds the names of the parameters that the blob `b` declares.
fn declared(b: &[u8], names: &mut Names) -> Result<()> {
    let (r, v) = Blob::read(b)?;
    for d in r.list(&v, "Declarations") {
        if let (Some(Value::Int(key)), Some(Value::Text(name))) =
            (r.field(d, "Key"), r.field(d, "PermanentName"))
        {
            names.insert(*key, name.clone());
        }
    }
    Ok(())
}

/// The serial number of the instrument, in its blob `b`.
fn serial(b: &[u8]) -> Result<Option<String>> {
    let (r, v) = Blob::read(b)?;
    Ok(match r.field(&v, "SerialNumber") {
        Some(Value::Text(n)) if !n.is_empty() => Some(n.clone()),
        _ => None,
    })
}

impl Spectrum {
    /// One with nothing yet.
    fn empty(guid: Guid) -> Spectrum {
        Spectrum {
            guid,
            parameters: None,
            counts: None,
            calibration: None,
            lines: None,
            facts: Facts::default(),
        }
    }
}

impl Container {
    pub fn open(fs: &mut FileSet, limits: &Limits) -> Result<Container> {
        let main = fs.find(STORAGE).ok_or_else(|| fs.not_accepted())?;
        let run = tables(&mut fs.members, main, limits, storage)?;
        let icr = run.icr();
        let mut c = Container {
            names: Names::new(),
            spectra: Vec::new(),
            members: vec![main],
            about: if icr { run.about } else { Vec::new() },
            serial: None,
        };
        let mut spectra: BTreeMap<Guid, usize> = BTreeMap::new();
        let mut calibrations: HashMap<Guid, Guid> = HashMap::new();
        let mut blobs: HashMap<Guid, Place> = HashMap::new();
        let mut lines: HashMap<Guid, Place> = HashMap::new();
        let mut known: HashMap<Guid, Facts> = HashMap::new();
        let (mut names, mut instrument) = (Vec::new(), Vec::new());
        for n in run.streams {
            let (index, data) = pair(fs, main, n)?;
            c.members.extend([index, data]);
            let x = tables(&mut fs.members, index, limits, |db| Index::read(db, data))?;
            if icr {
                known.extend(tables(&mut fs.members, index, limits, |db| {
                    facts(db, &run.facts)
                })?);
            }
            limits.ok_entries((x.blobs.len() + blobs.len()) as u64)?;
            for (g, kind, place) in x.blobs {
                let k = match kind {
                    COUNTS | PARAMETERS => *spectra.entry(g).or_insert_with(|| {
                        c.spectra.push(Spectrum::empty(g));
                        c.spectra.len() - 1
                    }),
                    LINES => {
                        lines.insert(g, place);
                        continue;
                    }
                    _ => {
                        blobs.insert(g, place);
                        continue;
                    }
                };
                match kind {
                    COUNTS => c.spectra[k].counts = Some(place),
                    _ => c.spectra[k].parameters = Some(place),
                }
            }
            names.extend(x.names);
            instrument.extend(x.instrument);
            calibrations.extend(x.calibrations);
        }
        for s in &mut c.spectra {
            s.calibration = calibrations
                .get(&s.guid)
                .and_then(|g| blobs.get(g))
                .copied();
            s.lines = lines.get(&s.guid).copied();
            s.facts = known.remove(&s.guid).unwrap_or_default();
        }
        for place in names.iter().filter_map(|g| blobs.get(g)) {
            declared(&place.bytes(&mut fs.members, limits)?, &mut c.names)?;
        }
        if icr {
            for place in instrument.iter().filter_map(|g| blobs.get(g)) {
                let b = place.small()?.bytes(&mut fs.members, limits)?;
                c.serial = serial(&b)?;
            }
            return Ok(c);
        }
        if !run.flex && !c.names.values().any(|n| n == OWN_PARAMETER) {
            return Err(fs.not_accepted());
        }
        Ok(c)
    }
}

impl Place {
    pub(super) fn whole(&self, members: &[Member]) -> bool {
        let end = self.at.checked_add(self.size);
        end.is_some_and(|end| end <= members[self.member].dim)
    }

    pub(super) fn bytes(&self, members: &mut [Member], limits: &Limits) -> Result<Vec<u8>> {
        if !self.whole(members) {
            let name = &members[self.member].name;
            return Err(broken(format!("{name} is cut short")));
        }
        let m = &mut members[self.member];
        limits.fits(self.size)?;
        let mut b = vec![0; self.size as usize];
        m.data.read_at(self.at, &mut b)?;
        Ok(b)
    }

    pub(super) fn small(self) -> Result<Place> {
        (self.size <= MAX_BLOB)
            .then_some(self)
            .ok_or_else(|| broken("a blob is too large"))
    }
}

impl Spectrum {
    /// The GUID as Windows writes it, which `ID_raw` has too.
    pub fn id(&self) -> String {
        let mut b = [0u8; 16];
        b[..8].copy_from_slice(&self.guid.0.to_le_bytes());
        b[8..].copy_from_slice(&self.guid.1.to_le_bytes());
        // the first three groups are little-endian numbers
        const ORDER: [usize; 16] = [3, 2, 1, 0, 5, 4, 7, 6, 8, 9, 10, 11, 12, 13, 14, 15];
        let mut s = String::new();
        for (i, k) in ORDER.into_iter().enumerate() {
            if matches!(i, 4 | 6 | 8 | 10) {
                s.push('-');
            }
            s.push_str(&format!("{:02x}", b[k]));
        }
        s
    }

    /// The parameters under the names of `acqus`.
    pub fn params(&self, members: &mut [Member], names: &Names, limits: &Limits) -> Result<Params> {
        let place = self
            .parameters
            .ok_or_else(|| broken("a spectrum with no parameters"))?;
        let b = place.small()?.bytes(members, limits)?;
        let (r, v) = Blob::read(&b)?;
        let mut list = Vec::new();
        for group in ["IntValues", "DoubleValues", "StringValues"] {
            for one in r.list(&v, group) {
                let Some(Value::Int(key)) = r.field(one, "Key") else {
                    continue;
                };
                let text = match r.field(one, "Value") {
                    Some(Value::Int(i)) => i.to_string(),
                    Some(Value::Real(x)) => x.to_string(),
                    // the state of the calibration is a whole document, which the calibration blob repeats
                    Some(Value::Text(t)) if !t.starts_with("<?xml") => t.trim().to_string(),
                    _ => continue,
                };
                list.extend(names.get(key).map(|n| (n.clone(), text)));
            }
        }
        Ok(Params::of(list))
    }

    /// The constants of the calibration; `None` when the run has none for this spectrum.
    pub fn law(&self, members: &mut [Member], limits: &Limits) -> Result<Option<Law>> {
        let Some(place) = self.calibration else {
            return Ok(None);
        };
        let b = place.small()?.bytes(members, limits)?;
        let (r, v) = Blob::read(&b)?;
        let t = r
            .field(&v, "Transformator")
            .ok_or_else(|| broken("a calibration with no constants"))?;
        let names = ["TimeDelay", "TimeBase", "C0", "C1", "C2", "C3", "DM"];
        let mut n = names.map(|n| r.number(t, n));
        // a law without the cubic term has no such fields
        for last in &mut n[5..] {
            last.get_or_insert(0.0);
        }
        let mut all = [0.0; 7];
        for (to, from) in all.iter_mut().zip(n) {
            *to = from
                .filter(|v| v.is_finite())
                .ok_or_else(|| broken("the constants of a calibration"))?;
        }
        Ok(Some(Law(all)))
    }

    pub fn counts(&self, members: &mut [Member], limits: &Limits) -> Result<Vec<i32>> {
        let y = self.samples(members, limits, |b, _| packed(b, limits))?;
        if y.iter().any(|v| *v > f64::from(i32::MAX)) {
            return Err(broken("the counts are not those the file declares"));
        }
        Ok(y.into_iter().map(|v| v as i32).collect())
    }
    /// The samples of the profile, unpacked by `unpack` from their bytes and their number.
    pub(super) fn samples(
        &self,
        members: &mut [Member],
        limits: &Limits,
        unpack: impl Fn(&[u8], u64) -> Result<Vec<f64>>,
    ) -> Result<Vec<f64>> {
        let place = self
            .counts
            .ok_or_else(|| broken("a spectrum with no counts"))?;
        let b = place.bytes(members, limits)?;
        let (r, v) = Blob::read(&b)?;
        let Some(Value::Bytes(at)) = r.field(&v, "Intensities") else {
            return Err(broken("the counts are not packed"));
        };
        let n = r.number(&v, "UncompressedPoints").unwrap_or(0.0).max(0.0) as u64;
        let y = unpack(&b[at.clone()], n)?;
        // the blob says how many the counts are and the largest one, or -1 when nobody looked for it
        let most = y.iter().copied().fold(0.0, f64::max);
        let says =
            |name: &str, found: f64| r.number(&v, name).is_none_or(|n| n < 0.0 || n == found);
        if !says("UncompressedPoints", y.len() as f64) || !says("MaxIntensity", most) {
            return Err(broken("the counts are not those the file declares"));
        }
        Ok(y)
    }
}
