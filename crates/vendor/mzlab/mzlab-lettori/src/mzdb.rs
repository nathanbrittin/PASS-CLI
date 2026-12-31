//! `.mzDB` (docs/agenti/small-formats.md): a run in an SQLite database. The points lie in `bounding_box`, one block per slice of m/z (5 wide for MS1) of a few spectra in a row; `spectrum` has one row per spectrum, with fragments of mzML for the rest.

use crate::bruker::sqlite_min::{Range, Sqlite, Val};
use crate::exchange::run::{base, About, Layout, One, Points, Run, Scan};
use crate::exchange::{broken, by_mz, named};
use crate::markup::xml::{numbers_of, Document, Kind, Node};
use crate::term_today::current_name;
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Member, Reader, ReaderEntry, CONTRATTO};
use mzlab_core::sortc::SortC as _;
use std::collections::{BTreeMap, HashMap};

const EXTENSION: &str = ".mzdb";
const MAGIC: &[u8] = b"SQLite format 3\0";
/// The number of the spectrum and that of its points, before the points of each spectrum of a block.
const START: usize = 8;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "mzdb",
    contratto: CONTRATTO,
    estensioni: &[EXTENSION],
    riconosci: |fs| match fs.find(EXTENSION) {
        Some(i) if fs.testa(i, MAGIC.len()) == MAGIC => Fiducia::Si,
        _ => Fiducia::No,
    },
    open,
};

/// How the points of a spectrum are written (`data_encoding`).
#[derive(Debug, Clone, Copy)]
struct Encoding {
    mz: Kind,
    intensity: Kind,
    /// Bytes of a point: a fitted peak has its half widths after the intensity.
    point: usize,
    profile: bool,
    little: bool,
}

impl Encoding {
    fn points(&self, b: &[u8]) -> Points {
        let wide = self.mz.size();
        let point = |p: &[u8]| {
            let y = numbers_of(
                &p[wide..wide + self.intensity.size()],
                self.intensity,
                self.little,
            );
            let x = numbers_of(&p[..wide], self.mz, self.little);
            x.zip(y).next().map(|(x, y)| (x, y as f32))
        };
        b.chunks_exact(self.point).filter_map(point).unzip()
    }
}

/// A spectrum of the file: its level and number, the points it declares, how they are written.
struct Place {
    level: u8,
    id: i64,
    declared: usize,
    encoding: Encoding,
}

/// Points by the number of their spectrum.
type Held = HashMap<i64, Points>;
/// The level and the number of the first spectrum of a block.
type Key = (u8, i64);

/// How many keys back the blocks of a spectrum are looked for: a program may leave the first spectra out of a block when they have no point there.
const BACK: usize = 32;

struct Blocks {
    db: Sqlite,
    root: u32,
    data: usize,
    places: Vec<Place>,
    /// The rows of the blocks by their first spectrum.
    rows: BTreeMap<Key, Vec<Range>>,
    /// Pages are missing or damaged: a block that cannot be read is left out, not an error.
    damaged: bool,
    /// The points of the blocks read last.
    last: Option<(Key, Held)>,
    /// The spectrum read last has fewer points than it declares.
    short: bool,
}

fn own(e: Error) -> Error {
    match e.key {
        // the SQLite reader is that of Bruker, and so is its refusal
        "err.file.brukerDamaged" => {
            let detail = e.params.iter().find(|p| p.0 == "detail");
            broken(detail.map_or("", |p| p.1.as_str()))
        }
        _ => e,
    }
}

fn u32_at(b: &[u8], at: usize) -> Option<i64> {
    let b = b.get(at..at + 4)?.try_into().ok()?;
    Some(i64::from(u32::from_le_bytes(b)))
}

impl Blocks {
    /// The points in the blocks of `key`, for every spectrum they hold.
    fn blocks(&mut self, key: Key) -> Result<Held> {
        let mut out = Held::new();
        for range in self.rows.get(&key).cloned().unwrap_or_default() {
            let (column, places, damaged) = (self.data, &self.places, self.damaged);
            let read = self.db.rows_in(self.root, range, |_, v| {
                let Some(Val::Blob(b)) = v.get(column) else {
                    return Ok(());
                };
                let mut at = 0;
                let mut block = || {
                    while let (Some(id), Some(n)) = (u32_at(b, at), u32_at(b, at + 4)) {
                        let place = places.binary_search_by_key(&id, |p| p.id);
                        let way = place.map_err(|_| broken("points of an unknown spectrum"))?;
                        let way = places[way].encoding;
                        let end = at + START + n as usize * way.point;
                        let Some(points) = b.get(at + START..end) else {
                            return Err(broken("a block shorter than its points"));
                        };
                        let (x, y) = way.points(points);
                        if x.iter().any(|m| *m <= 0.0) {
                            return Err(broken("points that were never written"));
                        }
                        let all = out.entry(id).or_default();
                        all.0.extend(x);
                        all.1.extend(y);
                        at = end;
                    }
                    Ok(())
                };
                // in a damaged file a bad block costs that block alone, not the ones after it
                match block() {
                    Err(e) if !damaged => Err(e),
                    _ => Ok(()),
                }
            });
            if !self.damaged {
                read.map_err(own)?;
            }
        }
        Ok(out)
    }

    fn spectrum(&mut self, k: usize) -> Result<Points> {
        let p = &self.places[k];
        let (level, id, declared) = (p.level, p.id, p.declared);
        let keys: Vec<Key> = {
            let before = self.rows.range((level, i64::MIN)..=(level, id));
            before.rev().take(BACK).map(|(key, _)| *key).collect()
        };
        let mut out = Points::default();
        for (n, key) in keys.into_iter().enumerate() {
            if n > 0 && out.0.len() >= declared {
                break;
            }
            if self.last.as_ref().is_none_or(|l| l.0 != key) {
                self.last = Some((key, self.blocks(key)?));
            }
            if let Some((x, y)) = self.last.as_ref().and_then(|l| l.1.get(&id)) {
                out.0.extend(x);
                out.1.extend(y);
            }
        }
        self.short = out.0.len() < declared;
        Ok(by_mz(out))
    }
}

impl Layout for Blocks {
    fn points(&mut self, _data: &mut dyn ReadAt, _c: usize, k: usize) -> Result<Points> {
        self.spectrum(k)
    }

    fn short(&self) -> bool {
        self.short
    }

    fn sha1(&mut self) -> Option<String> {
        self.db.sha1()
    }
}

/// The columns `names` of every row of a table, `Null` for one it does not have.
fn table(db: &mut Sqlite, name: &str, names: &[&str]) -> Result<Vec<Vec<Val>>> {
    let Some(t) = db.table(name).cloned() else {
        return Ok(Vec::new());
    };
    let columns: Vec<Option<usize>> = names.iter().map(|n| t.col(n)).collect();
    let mut out = Vec::new();
    db.rows_cols(&t, &columns, |v| {
        out.push(v.to_vec());
        Ok(true)
    })
    .map_err(own)?;
    Ok(out)
}

fn encodings(db: &mut Sqlite) -> Result<HashMap<i64, Encoding>> {
    let names = [
        "id",
        "mode",
        "compression",
        "byte_order",
        "mz_precision",
        "intensity_precision",
    ];
    let mut out = HashMap::new();
    for v in table(db, "data_encoding", &names)? {
        let word = |i: usize| v[i].text().unwrap_or_default().to_ascii_lowercase();
        let packed = word(2);
        if !packed.is_empty() && packed != "none" {
            return Err(broken(format!("points packed with {packed} are not read")));
        }
        let kind = |i: usize| match v[i].i64() {
            Some(32) => Kind::F32,
            _ => Kind::F64,
        };
        let (mz, intensity) = (kind(4), kind(5));
        let fitted = word(1) == "fitted";
        let e = Encoding {
            mz,
            intensity,
            point: mz.size() + intensity.size() + if fitted { 8 } else { 0 },
            profile: word(1) == "profile",
            little: word(3) != "big_endian",
        };
        out.insert(v[0].i64().unwrap_or(0), e);
    }
    Ok(out)
}

/// The value of the term `accession` in a fragment of mzML.
fn term(n: Option<Node>, accession: &str) -> Option<String> {
    let mut all = n?.below("cvParam");
    let found = all.find(|p| p.get("accession") == accession)?;
    Some(found.get("value"))
}

fn fragment(v: &Val) -> Document {
    let text = v.text().unwrap_or_default();
    Document::read(text.as_bytes().to_vec(), 10_000, 64)
}

const POSITIVE: &str = "MS:1000130";
const NEGATIVE: &str = "MS:1000129";
const FILTER: &str = "MS:1000512";
const START_TIME: &str = "MS:1000016";
const MINUTE: &str = "UO:0000031";

fn scan(v: &[Val]) -> Scan {
    let (terms, list) = (fragment(&v[3]), fragment(&v[4]));
    let polarity = match terms.root() {
        r if term(r, POSITIVE).is_some() => 1,
        r if term(r, NEGATIVE).is_some() => -1,
        _ => 0,
    };
    // the column of the time has 32 bits, the fragment all the digits
    let written = list.root().and_then(|r| {
        let t = r
            .below("cvParam")
            .find(|p| p.get("accession") == START_TIME)?;
        let minutes = t.get("unitAccession") == MINUTE;
        t.get("value").parse::<f64>().ok().filter(|_| minutes)
    });
    let activation = v[9].text().filter(|a| !a.is_empty());
    let named = activation.map(|a| ("activation".to_string(), a.to_string()));
    Scan {
        time: written.or(v[1].f64().map(|s| s / 60.0)),
        filter: term(list.root(), FILTER).unwrap_or_default(),
        level: v[2].i64().map_or(1, |l| l.clamp(1, 255) as u8),
        polarity,
        precursor: v[5].f64().filter(|&m| m > 0.0),
        total: v[6].f64().unwrap_or(0.0),
        top: v[7].f64().unwrap_or(0.0),
        fields: named.into_iter().collect(),
        ..Scan::default()
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(EXTENSION).ok_or_else(|| fs.not_accepted())?;
    let file = fs.members.remove(i);
    let name = base(&file.name).to_string();
    read(file, limits).map_err(|e| named(own(e), &name))
}

/// The spectra in the order of their numbers, where the points of each are, and how many are left out.
fn spectra(db: &mut Sqlite) -> Result<(Vec<Scan>, Vec<Place>, usize)> {
    let ways = encodings(db)?;
    let columns = [
        "id",
        "time",
        "ms_level",
        "param_tree",
        "scan_list",
        "main_precursor_mz",
        "tic",
        "base_peak_intensity",
        "data_encoding_id",
        "activation_type",
        "data_points_count",
    ];
    let mut all = table(db, "spectrum", &columns)?;
    all.sortc_by_key(|v| v[0].i64());
    let (mut scans, mut places, mut lost) = (Vec::new(), Vec::new(), 0);
    for v in &all {
        let (Some(id), Some(way)) = (v[0].i64(), v[8].i64().and_then(|w| ways.get(&w))) else {
            // no number, or no encoding to read its points with
            lost += 1;
            continue;
        };
        let mut s = scan(v);
        s.profile = way.profile;
        places.push(Place {
            level: s.level,
            id,
            declared: v[10].i64().map_or(0, |n| n.max(0) as usize),
            encoding: *way,
        });
        scans.push(s);
    }
    Ok((scans, places, lost))
}

fn read(file: Member, limits: &Limits) -> Result<Box<dyn Reader>> {
    let Member {
        name,
        dim,
        data,
        sha1,
    } = file;
    let mut db = Sqlite::open(data, dim, None, limits)?;
    db.tolerant = true;
    let (mut scans, places, unread) = spectra(&mut db)?;
    let t = db.table("bounding_box").cloned();
    let t = t.ok_or_else(|| broken("no table of points"))?;
    let column = t.col("data").ok_or_else(|| broken("no column of points"))?;
    // a block starts with the number of its first spectrum
    let of: HashMap<i64, u8> = places.iter().map(|p| (p.id, p.level)).collect();
    let mut rows: BTreeMap<Key, Vec<Range>> = BTreeMap::new();
    let mut stray = false;
    let gaps = db.starts(t.radice, (column, 4), |row, b| {
        if let Some((id, &level)) = u32_at(b, 0).and_then(|id| Some((id, of.get(&id)?))) {
            let ranges = rows.entry((level, id)).or_default();
            match ranges.last_mut() {
                Some(r) if r.1.checked_add(1) == Some(row) => r.1 = row,
                _ => ranges.push((row, row)),
            }
        } else {
            // the block of a spectrum the file does not list, or one that was never written
            stray = true;
        }
        Ok(())
    })?;
    let about = about(&mut db)?;
    let skipped = usize::from(db.take_skips() != (0, 0));
    let mut blocks = Blocks {
        damaged: stray || unread > 0 || skipped > 0 || !gaps.is_empty() || db.short(),
        db,
        root: t.radice,
        data: column,
        places,
        rows,
        last: None,
        short: false,
    };
    // a damaged database: every spectrum is read now, to know which ones are short of points. A block can also be missing from a sound one: that is found when the spectrum is read, with no pass of its own
    if blocks.damaged {
        for (k, s) in scans.iter_mut().enumerate() {
            s.partial = blocks.spectrum(k)?.0.len() < blocks.places[k].declared;
        }
    }
    if scans.is_empty() {
        return Err(broken("no spectrum"));
    }
    let one = One {
        name: None,
        scans,
        lost: unread + skipped,
        about,
        ..One::default()
    };
    let nothing: Vec<u8> = Vec::new();
    Ok(Run {
        id: ENTRY.id,
        not_carried: crate::not_carried::MZDB,
        file: Member {
            name,
            dim,
            data: Box::new(nothing),
            sha1,
        },
        samples: vec![one],
        layout: Box::new(blocks),
    }
    .boxed())
}

/// The accession of the first term of a fragment that is a model or a component, and its name of today: the check of a conversion refuses an older one.
fn first_term(n: Node) -> Option<(String, String)> {
    let p = n.below("cvParam").next()?;
    let (id, name) = (p.get("accession"), p.get("name"));
    let name = current_name(&id, &name).to_string();
    Some((id, name))
}

const SERIAL: &str = "MS:1000529";

fn about(db: &mut Sqlite) -> Result<About> {
    let mut a = About::default();
    let first = |db: &mut Sqlite, t: &str, c: &[&str]| Ok(table(db, t, c)?.into_iter().next());
    let run: Option<Vec<Val>> = first(db, "run", &["start_timestamp"])?;
    a.acquired = run.and_then(|v| v[0].text().map(str::to_string));
    let sample: Option<Vec<Val>> = first(db, "sample", &["name"])?;
    a.sample = sample.and_then(|v| v[0].text().map(str::to_string));
    for v in table(db, "shared_param_tree", &["data"])? {
        let d = fragment(&v[0]);
        let Some(root) = d.root() else { continue };
        if a.model.is_none() {
            a.model = first_term(root).map(|t| t.1);
        }
        if let Some(serial) = term(Some(root), SERIAL) {
            a.fields
                .push(("instrument serial number".into(), serial, false));
        }
    }
    let parts: Option<Vec<Val>> = first(db, "instrument_configuration", &["component_list"])?;
    let d = parts.map(|v| fragment(&v[0]));
    let Some(root) = d.as_ref().and_then(Document::root) else {
        return Ok(a);
    };
    for part in ["source", "analyzer", "detector"] {
        let found = root.all(part).filter_map(first_term);
        a.components
            .extend(found.map(|(id, name)| (part.to_string(), id, name)));
    }
    Ok(a)
}
