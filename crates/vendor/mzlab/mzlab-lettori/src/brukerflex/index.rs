//! The indexes of the `.mcf` containers, SQLite databases (docs/agenti/bruker-flex.md, docs/agenti/bruker-mcf.md): `Storage.mcf_idx` for the run, `<guid>_N.mcf_idx` for the blobs of a
//! container.

use super::container::Place;
use crate::bruker::sqlite_min::{Sqlite, Val};
use mzlab_core::error::Result;
use mzlab_core::readers::{FileSet, Limits, Member};
use mzlab_core::sortc::SortC as _;
use std::collections::HashMap;

pub const STORAGE: &str = "Storage.mcf_idx";

/// Kind of an object in `SandboxMember`: the names of the parameters.
const NAMES: i64 = 520;
/// The instrument: its serial number.
const INSTRUMENT: i64 = 513;
/// `Relations`: from a calibration to the spectrum it is of.
const CALIBRATES: i64 = 4;
/// `SandboxInfo`: what the instrument wrote, not a result made from it.
const RAW: i64 = 1;

pub(super) type Guid = (i64, i64);

/// The names of the parameters by their number.
pub type Names = HashMap<i64, String>;

/// What the index of a container says of a spectrum (`MetaDataInt`, `MetaDataDouble`, `MetaDataString`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Facts {
    /// The sum and the largest of its lines.
    pub total: Option<f64>,
    pub top: Option<f64>,
    pub seconds: Option<f64>,
    /// The ion that was broken, 0 in an MS spectrum.
    pub ion: Option<f64>,
    /// 0 positive, 1 negative.
    pub polarity: Option<i64>,
    /// 0 for MS, 1 for MS/MS.
    pub level: Option<i64>,
    pub spot: Option<String>,
}

/// Is `fs` a run whose spectra are in containers? Other Bruker runs have such files beside their `analysis.*` for the results alone.
pub fn is_one(fs: &FileSet) -> bool {
    let others = [
        "analysis.tdf",
        "analysis.tsf",
        "analysis.baf",
        "analysis.yep",
    ];
    fs.find(STORAGE).is_some() && others.iter().all(|n| fs.find(n).is_none())
}

/// Is `fs` such a run of an FT-ICR? Its program says so.
pub fn is_icr(fs: &mut FileSet, limits: &Limits) -> bool {
    let main = fs.find(STORAGE).filter(|_| is_one(fs));
    let read = main.map(|i| tables(&mut fs.members, i, limits, storage));
    matches!(read, Some(Ok(s)) if s.icr())
}

/// Reads the tables of the database `members[i]` with `f`; the member stays as it was.
pub(super) fn tables<T>(
    members: &mut [Member],
    i: usize,
    limits: &Limits,
    f: impl FnOnce(&mut Sqlite) -> Result<T>,
) -> Result<T> {
    let m = &mut members[i];
    let data = std::mem::replace(&mut m.data, Box::new(Vec::<u8>::new()));
    let mut db = Sqlite::open(data, m.dim, None, limits)?;
    let out = f(&mut db);
    m.data = db.into_main();
    out
}

/// Gives `f` the columns `want` of each row of `table`; a table that is not there has no rows.
fn rows<const N: usize>(
    db: &mut Sqlite,
    table: &str,
    want: [&str; N],
    mut f: impl FnMut([&Val; N]),
) -> Result<()> {
    let Some(t) = db.table(table).cloned() else {
        return Ok(());
    };
    let at = want.map(|n| t.col(n));
    db.rows(&t, |r| {
        f(at.map(|c| c.and_then(|c| r.get(c)).unwrap_or(&Val::Null)));
        Ok(true)
    })
}

fn guid(a: &Val, b: &Val) -> Option<Guid> {
    a.i64().zip(b.i64())
}

/// What `Storage.mcf_idx` says.
pub(super) struct Storage {
    /// The program that wrote the run is of the flex series.
    pub flex: bool,
    /// The numbers of the containers with raw data.
    pub streams: Vec<i64>,
    /// The names of the facts by their number.
    pub facts: Names,
    pub about: Vec<(String, String)>,
}

impl Storage {
    pub fn icr(&self) -> bool {
        let own = |v: &str| v.to_ascii_lowercase().contains("ftms");
        let mut about = self.about.iter();
        about.any(|(n, v)| n == "pAcqProgName" && own(v))
    }
}

pub(super) fn storage(db: &mut Sqlite) -> Result<Storage> {
    let mut flex = false;
    rows(db, "DataSources", ["ProgramName"], |[name]| {
        flex |= name
            .text()
            .is_some_and(|n| n.to_ascii_lowercase().contains("flex"));
    })?;
    let mut raw = Vec::new();
    let columns = ["sandboxGuidA", "sandboxGuidB", "sandboxType"];
    rows(db, "SandboxInfo", columns, |[a, b, kind]| {
        raw.extend(guid(a, b).filter(|_| kind.i64() == Some(RAW)));
    })?;
    let mut streams = Vec::new();
    let columns = ["Stream", "SandboxGuidA", "SandboxGuidB"];
    rows(db, "ListStreams", columns, |[n, a, b]| {
        streams.extend(
            n.i64()
                .filter(|_| guid(a, b).is_some_and(|g| raw.contains(&g))),
        );
    })?;
    streams.sortc();
    let mut facts = Names::new();
    rows(
        db,
        "MetadataId",
        ["metadataId", "permanentName"],
        |[k, n]| {
            facts.extend(k.i64().zip(n.text().map(str::to_string)));
        },
    )?;
    let mut about = Vec::new();
    rows(db, "MetaDataString", ["MetaDataId", "Value"], |[k, v]| {
        let name = k.i64().and_then(|k| facts.get(&k));
        let value = v.text().map(str::trim).filter(|v| !v.is_empty());
        about.extend(name.cloned().zip(value.map(str::to_string)));
    })?;
    Ok(Storage {
        flex,
        streams,
        facts,
        about,
    })
}

/// What the index of one container says.
#[derive(Default)]
pub(super) struct Index {
    /// Kind, place and GUID of each blob.
    pub blobs: Vec<(Guid, i64, Place)>,
    pub names: Vec<Guid>,
    pub instrument: Vec<Guid>,
    /// The calibration of each spectrum.
    pub calibrations: Vec<(Guid, Guid)>,
}

impl Index {
    pub fn read(db: &mut Sqlite, member: usize) -> Result<Index> {
        let mut x = Index::default();
        let columns = ["GuidA", "GuidB", "BlobResType", "Offset", "BlobSize"];
        rows(db, "ContainerIndex", columns, |[a, b, kind, at, size]| {
            let n = |v: &Val| v.i64().and_then(|n| u64::try_from(n).ok());
            let place = n(at)
                .zip(n(size))
                .map(|(at, size)| Place { member, at, size });
            if let (Some(g), Some(k), Some(p)) = (guid(a, b), kind.i64(), place) {
                x.blobs.push((g, k, p));
            }
        })?;
        let columns = ["ObjectGuidA", "ObjectGuidB", "ObjectResType"];
        rows(db, "SandboxMember", columns, |[a, b, kind]| {
            match kind.i64() {
                Some(NAMES) => x.names.extend(guid(a, b)),
                Some(INSTRUMENT) => x.instrument.extend(guid(a, b)),
                _ => {}
            }
        })?;
        let columns = [
            "FromGuidA",
            "FromGuidB",
            "ToGuidA",
            "ToGuidB",
            "RelationType",
        ];
        rows(db, "Relations", columns, |[a, b, c, d, kind]| {
            let pair = guid(c, d).zip(guid(a, b));
            x.calibrations
                .extend(pair.filter(|_| kind.i64() == Some(CALIBRATES)));
        })?;
        Ok(x)
    }
}

/// The facts of each spectrum of a container; `names` gives their numbers a meaning.
pub(super) fn facts(db: &mut Sqlite, names: &Names) -> Result<HashMap<Guid, Facts>> {
    let mut all: HashMap<Guid, Facts> = HashMap::new();
    let columns = ["GuidA", "GuidB", "MetaDataId", "Value"];
    for table in ["MetaDataInt", "MetaDataDouble", "MetaDataString"] {
        rows(db, table, columns, |[a, b, kind, v]| {
            let name = kind.i64().and_then(|k| names.get(&k));
            let (Some(g), Some(name)) = (guid(a, b), name) else {
                return;
            };
            let f = all.entry(g).or_default();
            // a real number that is whole may be stored as an integer
            let real = || v.f64().filter(|x| x.is_finite());
            match name.as_str() {
                "pTic" => f.total = real(),
                "pIntMax" => f.top = real(),
                "pRT" => f.seconds = real(),
                "pHighResMass" => f.ion = real(),
                "pPolarity" => f.polarity = v.i64(),
                "pMSLevel" => f.level = v.i64(),
                "pSpotNo" => f.spot = v.text().map(str::to_string),
                _ => {}
            }
        })?;
    }
    Ok(all)
}
