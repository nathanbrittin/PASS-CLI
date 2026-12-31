//! The family `shimadzu`: LabSolutions / GCMSsolution files, OLE2 containers read with `mzlab_core::ole`. `.qgd` (GC/MS, `GCMS Raw Data`) and `.lcd` of a single quadrupole (`Mass Raw Data`:
//! scans and SIM) and of a triple quadrupole (`TLM Raw Data`: MRM as SRM chromatograms, product-ion scans as MS2 spectra), and of a Q-TOF (`QTFL RawData`, `qtof`) and of an ion trap TOF (`TTFL Raw Data`, `ittof`).
//! Written from the files themselves (stream layout in docs/agenti/shimadzu.md); the Apache-2.0 crate `openszraw` was read to learn where the streams are, not copied.

mod dir;
mod ittof;
mod lc_program;
mod load;
mod lss;
mod meta;
mod mrm;
mod pda;
mod product;
mod profile;
mod prop;
mod qtof;
mod reader;
mod rec;

use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::method_fields::Field;
use mzlab_core::ole::{written, Ole};
use mzlab_core::readers::{
    Fiducia, FileSet, Limits, Losses, Member, Reader, ReaderEntry, Sample, CONTRATTO, TRUNCATED,
};

use load::{Data, Fam};
use lss::Lss;
use meta::Meta;

/// The counts as `f64`, only when an `f32` cannot hold one of them: the site decides by the same rule (`transport::decode_scansione`), so its mzML has the same bytes.
fn wide(y: impl Iterator<Item = u64> + Clone) -> Option<Vec<f64>> {
    y.clone()
        .any(|v| f64::from(v as f32) != v as f64)
        .then(|| y.map(|v| v as f64).collect())
}

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "shimadzu",
    contratto: CONTRATTO,
    estensioni: &[".qgd", ".lcd", ".gcd"],
    riconosci: recognize,
    open,
};

/// What a container holds, from the names of its directory (a storage can be there and empty: the data are told by `carica::scegli`). `Ignoto` and `Rotto`: a `.qgd`/`.lcd`
/// that is an OLE2 container of other storages (another instrument's data), or whose directory lies beyond its end: refused with what was found, or as `err.file.cutShort` when its header points past the end (a cut copy).
enum Content {
    Data,
    QTof,
    ItTof,
    LcOnly,
    Ignoto(String),
    Broken,
}

fn content(names: &[String]) -> Option<Content> {
    let ha = |n: &str| names.iter().any(|x| x == n);
    if load::families().iter().any(|f| ha(f.storage())) {
        Some(Content::Data)
    } else if ha("QTFL RawData") {
        Some(Content::QTof)
    } else if ha(ittof::STORAGE) {
        Some(Content::ItTof)
    } else if ha(lss::STORAGE) {
        Some(Content::LcOnly)
    } else {
        None
    }
}

/// The member of `fs` that is a Shimadzu container, and what it holds; failing that, a `.qgd`/`.lcd` OLE2 container it cannot read the data of.
fn find(fs: &mut FileSet) -> Option<(usize, Content)> {
    (0..fs.members.len())
        .find_map(|i| {
            let c = content(&dir::names(&mut fs.members[i])?)?;
            Some((i, c))
        })
        .or_else(|| (0..fs.members.len()).find_map(|i| Some((i, other(&mut fs.members[i])?))))
}

/// A member named `.qgd`/`.lcd` that starts as an OLE2 container: the storages of its root (`Ignoto`), or `Rotto` when its directory cannot be followed.
fn other(m: &mut Member) -> Option<Content> {
    let n = m.name.to_ascii_lowercase();
    if !ENTRY.estensioni.iter().any(|e| n.ends_with(e)) || !dir::ole(m) {
        return None;
    }
    Some(match dir::names(m) {
        Some(v) => Content::Ignoto(
            v.iter()
                .skip(1)
                .take(8)
                .cloned()
                .collect::<Vec<_>>()
                .join(", "),
        ),
        None => Content::Broken,
    })
}

fn recognize(fs: &mut FileSet) -> Fiducia {
    match find(fs) {
        Some((_, Content::Data | Content::QTof | Content::ItTof | Content::LcOnly)) => Fiducia::Si,
        Some((_, Content::Ignoto(_) | Content::Broken)) => Fiducia::Forse,
        None => Fiducia::No,
    }
}

fn refusal(detail: &str) -> Error {
    Error::new("err.file.shimadzu").with("detail", detail)
}

/// A copy cut before its directory or inside it (its header or its FAT point past the end): the same notice as a cut found after `open`.
fn cut_before(m: &mut Member) -> Option<Error> {
    let held = written(&mut m.data, m.dim);
    let need = Ole::header_cut_at(&mut m.data, held)
        .into_iter()
        .chain(dir::listed(m).map(|l| l.1))
        .max()?;
    (need > held).then(|| cut_short(&m.name, (m.dim, m.dim - held), need))
}

/// The refusal of a copy cut short that holds nothing to open: its bytes, and how many at its end are zeros that were never written.
fn cut_short(name: &str, (size, blank): (u64, u64), needed: u64) -> Error {
    if blank > 0 {
        return refusal(&format!(
            "the copy is not whole: its last {blank} bytes of {size} are zeros; copy the whole file again"
        ));
    }
    Error::new("err.file.cutShort")
        .with("name", name)
        .with("size", size)
        .with("needed", needed)
}

/// The streams of `ole` past the end of a copy cut short, and all its streams.
fn lost_streams(ole: &Ole) -> (usize, usize) {
    (ole.lost_streams(), ole.paths_list().count())
}

/// `l` of the scans, or the streams the copy lost when every scan is there: an instrument name or a method is told as a cut too.
fn with_streams(l: Losses, (lost, total): (usize, usize)) -> Losses {
    if l.partial() || lost == 0 {
        l
    } else {
        Losses::of(total, total - lost, TRUNCATED).in_streams()
    }
}

/// The file name without its folder, as the other readers keep it.
fn base_name(n: &str) -> String {
    n.rsplit(['/', '\\']).next().unwrap_or(n).to_string()
}

/// The Q-TOF storage holds spectra (`Profile Data` or `Centroid Data` with bytes), whatever the other storages say.
fn holds_qtof(ole: &Ole) -> bool {
    ["Profile Data", "Centroid Data"].iter().any(|n| {
        ole.read(&format!("QTFL RawData/{n}"))
            .is_some_and(|b| !b.is_empty())
    })
}

/// What the method says of the records: how the axis of the profile scans was confirmed, and the records not read.
fn records_told(d: &Data, meta: &mut Meta) {
    if let Some(a) = &d.axis {
        // the axis is worked out, not written in the file: the method says from what
        meta.fields.push(Field::new(
            "shimadzu:Mass Raw Data/Status",
            "profileAxis",
            format!(
                "m/z {} to {}, confirmed by {} of {} ions of the centroid scans",
                a.low, a.high, a.agree, a.ions
            ),
        ));
    }
    if d.profiles > 0 {
        meta.warnings.push(format!(
            "{} profile scans not read: no centroid scan of the file confirms the m/z of their samples",
            d.profiles
        ));
    }
    if d.unreadable > d.profiles {
        meta.warnings.push(format!(
            "{} of {} records not decoded",
            d.unreadable - d.profiles,
            d.records
        ));
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let refused = fs.not_accepted();
    let (i, c) = find(&mut fs).ok_or(refused)?;
    if let (Content::Ignoto(_) | Content::Broken, Some(e)) = (&c, cut_before(&mut fs.members[i])) {
        return Err(e);
    }
    match &c {
        Content::Ignoto(v) => {
            return Err(refusal(&format!(
                "not a LabSolutions/GCMSsolution data file (storages: {v})"
            )))
        }
        Content::Broken => {
            let d = fs.members[i].dim;
            return Err(refusal(&format!("the file is cut short or damaged: its directory lies beyond its {d} bytes; copy the whole file again")));
        }
        _ => {}
    }
    let mut m = fs.members.swap_remove(i);
    // the container and the raw stream are both in memory
    limits.fits(m.dim.saturating_mul(2))?;
    let mut data = Vec::new();
    data.try_reserve_exact(m.dim as usize)
        .map_err(|_| Error::memory_budget())?;
    data.resize(m.dim as usize, 0);
    m.data.read_at(0, &mut data)?;
    let ole = Ole::open_cut(data, &m.name, limits)?;
    let cut = ole.cut_short();
    let fam = load::choose(&ole);
    if fam.is_none() && ittof::holds(&ole) {
        let r = ittof::open(ole, (base_name(&m.name), m.dim), cut, limits)?;
        return Ok(Box::new(r));
    }
    // a Q-TOF `.lcd` has the empty `Mass Raw Data`/`TLM Raw Data` storages of every `.lcd` next to a full `QTFL RawData`
    if fam.is_none() && (matches!(c, Content::QTof) || holds_qtof(&ole)) {
        let r = qtof::open(ole, (base_name(&m.name), m.dim), cut, limits)?;
        return Ok(Box::new(r));
    }
    let Some(fam) = fam else {
        return without_masses(ole, &m, limits);
    };
    let mut d = match (load::load(&ole, fam, cut.is_some(), limits), cut) {
        // the times, the TIC or the places of the records are past the cut, or no record is before it
        (Err(e), Some(need)) if e.key == "err.file.shimadzu" => {
            return Err(cut_short(&m.name, (m.dim, ole.blank_end()), need));
        }
        (d, _) => d?,
    };
    let mut meta = meta::collect(&ole, fam);
    let lss = Lss::read(&ole, &mut meta, limits)?;
    d.cromat.extend(lss.traces(d.cromat.len()));
    records_told(&d, &mut meta);
    Ok(reader(&ole, &m, fam, d, lss, meta))
}

/// A run without mass spectra: a `.gcd`, or a `.lcd` of an LC alone.
fn without_masses(ole: Ole, m: &Member, limits: &Limits) -> Result<Box<dyn Reader>> {
    let mut meta = meta::collect(&ole, Fam::Lss);
    let lss = Lss::read(&ole, &mut meta, limits)?;
    if lss.is_empty() {
        return Err(match ole.cut_short() {
            Some(need) => cut_short(&m.name, (m.dim, ole.blank_end()), need),
            None => refusal("the file holds no mass spectra and no trace of a detector"),
        });
    }
    let d = Data {
        cromat: lss.traces(0),
        ..Data::default()
    };
    Ok(reader(&ole, m, Fam::Lss, d, lss, meta))
}

fn reader(ole: &Ole, m: &Member, fam: Fam, d: Data, lss: Lss, meta: Meta) -> Box<dyn Reader> {
    let name = base_name(&m.name);
    Box::new(ShimadzuReader {
        samples: vec![Sample {
            id: 0,
            name: name.clone(),
            scansioni: d.indice.len(),
            size: None,
        }],
        sha1: ole.sha1_hex(),
        name,
        dim: m.dim,
        fam,
        d,
        lss,
        meta,
        cut: ole.cut_short().is_some(),
        streams: lost_streams(ole),
    })
}

pub struct ShimadzuReader {
    name: String,
    dim: u64,
    sha1: String,
    fam: Fam,
    samples: Vec<Sample>,
    d: Data,
    lss: Lss,
    meta: Meta,
    /// The copy is cut short: the records that do not decode are the ones past the end of the file, not damaged ones.
    cut: bool,
    /// Streams of the container past the cut and all its streams: a lost one that is not a record (an instrument name, a method) is told as a cut.
    streams: (usize, usize),
}

impl ShimadzuReader {
    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn id(&self) -> (&str, u64, &str) {
        (&self.name, self.dim, &self.sha1)
    }
}
