//! mzPeak (HUPO-PSI, draft 0.9): a ZIP (or folder) of Parquet files and `mzpeak_index.json`. Read only. The reader turns the metadata tables into an mzML text and
//! hands the arrays to `fill::Fill`, which reads them from the signal files one spectrum at a time, so the mzML reader of `open` does the rest and the file is never expanded.
//! A member that is missing or fails its checksum leaves the archive open with what can be read, counted in `Reader::losses` and named in the same note (`damage.rs`).
//! The draft is pinned in `DRAFT`: another version is opened with what can be read and the problem is written in the file content (`mzPeak note`).
//! Written from the specification (hupo-psi.github.io/mzPeak-specification); the Parquet side is the crate `mzlab-parquet`.
mod auxiliary;
mod child;
mod chroms;
mod container;
mod damage;
mod fill;
mod grid;
mod head;
mod names;
mod nulls;
mod optical;
mod second;
mod signal;
mod spectra;
mod table;

use mzlab_core::error::{Error, Result};
use mzlab_core::json::{self, Value};
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};
use mzlab_parquet::ParquetFile;

use crate::open::mzml_numpress::open_data;
use auxiliary::Aux;
use child::{Precursors, Products};
use container::{Archive, Part};
use damage::Damage;
use signal::Signal;
use spectra::{Inputs, Mapped};
use table::Table;

/// The version of the specification this reader is written for.
pub const DRAFT: &str = "0.9";
/// The term that marks an array placeholder in the mzML text.
pub(crate) const MARK: &str = "accession=\"MS:1002841\"";
const NOT_THIS_FORMAT: &str = "err.file.notThisFormat";
const ZIP_MAGIC: [u8; 4] = [0x50, 0x4B, 3, 4];

pub(crate) fn bad(detail: impl ToString) -> Error {
    Error::new(NOT_THIS_FORMAT).with("detail", detail)
}

/// A Parquet error as an engine error: a zstd page without a decoder is the mark that sends the page to load the module `zstd` (`zstd_hook`), the rest is a damaged archive.
pub(crate) fn pq(e: mzlab_parquet::Error) -> Error {
    pq_with(e, "")
}

pub(crate) fn pq_with(e: mzlab_parquet::Error, ctx: impl std::fmt::Display) -> Error {
    match e {
        mzlab_parquet::Error::NeedZstd => Error::new("error.zstdModule"),
        e if ctx.to_string().is_empty() => bad(e),
        e => bad(format!("{ctx}: {e}")),
    }
}

/// Without `ruzstd` the zstd pages are unpacked by what the bridge installed in `zstd_hook` (the module `zstd` of the page).
#[cfg(not(feature = "zstd"))]
fn install_zstd() {
    use std::sync::Once;
    static ONCE: Once = Once::new();
    ONCE.call_once(|| {
        mzlab_parquet::set_zstd(|b, size| {
            crate::zstd_hook::unpack(b, size as u64).map_err(|e| {
                if e.key == "error.zstdModule" {
                    mzlab_parquet::Error::NeedZstd
                } else {
                    mzlab_parquet::Error::damaged(e.key.to_string())
                }
            })
        })
    });
}
#[cfg(feature = "zstd")]
fn install_zstd() {}

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "mzpeak",
    contratto: CONTRATTO,
    estensioni: &[".mzpeak"],
    riconosci: recognize,
    open,
};

fn recognize(fs: &mut FileSet) -> Fiducia {
    if fs.find("mzpeak_index.json").is_some() {
        return Fiducia::Si;
    }
    match fs.find(".mzpeak") {
        Some(i) if fs.testa(i, 4) == ZIP_MAGIC => Fiducia::Si,
        _ => Fiducia::No,
    }
}

fn open(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    install_zstd();
    let (name, size) = fs
        .members
        .first()
        .map(|m| (m.name.clone(), m.dim))
        .unwrap_or_default();
    read(fs, limits).map_err(|e| {
        if e.key == NOT_THIS_FORMAT {
            e.with("name", name.as_str())
                .with("size", size)
                .with("ext", "mzPeak")
        } else {
            e
        }
    })
}

fn archive(mut fs: FileSet) -> Result<Archive> {
    if fs.find("mzpeak_index.json").is_some() {
        return Ok(Archive::from_set(fs));
    }
    let i = fs.find(".mzpeak").ok_or_else(|| fs.not_accepted())?;
    let m = fs.members.swap_remove(i);
    Archive::from_zip(m.data, m.dim)
}

/// `(major, minor)` of the version text (`0.9.0`); `None` when it is not a version.
fn version(v: &str) -> Option<(u32, u32)> {
    let mut p = v.split('.').map(|x| x.parse::<u32>().ok());
    Some((p.next()??, p.next()??))
}

/// What the file says about itself and what the reader cannot do with it, for the `mzPeak note`.
fn note_of(meta: &Value) -> Option<String> {
    let v = meta.get("version").and_then(Value::str).unwrap_or("");
    match version(v) {
        Some((0, 9)) => None,
        Some(_) => Some(format!("version {v}: this reader is written for the draft {DRAFT}; what it could read is shown, and some of it may be wrong")),
        None => Some(format!("no version in the index of the archive: read as the draft {DRAFT}")),
    }
}

/// The file of the archive with this entity and kind, whatever it is called; `default` when the index does not list it.
fn member(index: &Value, entity: &str, kind: &str, default: &str) -> String {
    index
        .get("files")
        .map_or(&[][..], Value::arr)
        .iter()
        .find(|f| {
            f.get("entity_type").and_then(Value::str) == Some(entity)
                && f.get("data_kind").and_then(Value::str) == Some(kind)
        })
        .and_then(|f| f.get("name").and_then(Value::str))
        .unwrap_or(default)
        .to_string()
}

/// The column mappings the index lists for a file, minus the columns that are not one term (nested ones, `opt_` columns kept).
fn mappings(index: &Value, file: &str, standard: Vec<Mapped>) -> Vec<Mapped> {
    // columns that are not a cvParam of their row
    let own = ["scan_polarity", "spectra_combination"];
    let mut out = standard;
    let list = index
        .get("files")
        .map_or(&[][..], Value::arr)
        .iter()
        .find(|f| f.get("name").and_then(Value::str) == Some(file));
    for c in list
        .and_then(|f| f.get("column_mapping"))
        .map_or(&[][..], Value::arr)
    {
        let (Some(path), Some(acc)) = (
            c.get("path").and_then(Value::str),
            c.get("accession").and_then(Value::str),
        ) else {
            continue;
        };
        if path.contains('.') || out.iter().any(|m| m.path == path) || own.contains(&path) {
            continue;
        }
        out.push(Mapped {
            path: path.into(),
            accession: acc.into(),
            name: c.get("name").and_then(Value::str).unwrap_or(acc).into(),
            unit: c.get("unit").and_then(Value::str).map(String::from),
            term: c.get("term_marker").and_then(Value::bool).unwrap_or(false),
        });
    }
    out
}

fn parquet(a: &Archive, name: &str) -> Result<Option<ParquetFile<Part>>> {
    let Some(p) = a.part(name) else {
        return Ok(None);
    };
    ParquetFile::open(p, mzlab_parquet::Limits::default())
        .map(Some)
        .map_err(|e| pq_with(e, name))
}

fn table(a: &Archive, name: &str, rows: u64) -> Result<Option<Table>> {
    parquet(a, name)?
        .map(|mut f| Table::load(&mut f, rows))
        .transpose()
}

fn signal(a: &Archive, name: &str, entity: &str) -> Result<Option<Signal>> {
    parquet(a, name)?
        .map(|f| Signal::open(f, entity))
        .transpose()
}

/// The archive with its index: finds the member of each entity and kind and opens it.
struct Ctx {
    a: Archive,
    index: Value,
    rows: u64,
    damage: Damage,
}

impl Ctx {
    fn table(&self, entity: &str, kind: &str, default: &str) -> Result<Option<Table>> {
        let name = member(&self.index, entity, kind, default);
        self.damage
            .tolerate(&name, table(&self.a, &name, self.rows))
    }

    fn signal(&self, entity: &str, kind: &str, default: &str) -> Result<Option<Signal>> {
        let name = member(&self.index, entity, kind, default);
        self.damage.tolerate(&name, signal(&self.a, &name, entity))
    }

    /// Adds the spectra to the mzML text and gives the spacing model of each (null marking).
    fn spectra(
        &self,
        data: Option<&Signal>,
        peaks: Option<&Signal>,
        aux: &mut Aux,
        xml: &mut String,
    ) -> Result<Vec<Vec<f64>>> {
        let sm = member(
            &self.index,
            "spectrum",
            "metadata",
            "spectra_metadata.parquet",
        );
        let Some(mut m) = self.damage.tolerate(&sm, table(&self.a, &sm, self.rows))? else {
            return Ok(Vec::new());
        };
        *aux = Aux::take(&mut m);
        let scan_name = member(
            &self.index,
            "spectrum",
            "scans",
            "spectra_metadata_scans.parquet",
        );
        let scans = self
            .damage
            .tolerate(&scan_name, table(&self.a, &scan_name, self.rows))?;
        let prec = self.table(
            "spectrum",
            "precursors",
            "spectra_metadata_precursors.parquet",
        )?;
        let ions = self.table(
            "spectrum",
            "selected_ions",
            "spectra_metadata_selected_ions.parquet",
        )?;
        let products = self.table("spectrum", "products", "spectra_metadata_products.parquet")?;
        let inputs = Inputs {
            meta: &m,
            scans: scans.as_ref(),
            prec: prec.as_ref(),
            ions: ions.as_ref(),
            products: products.as_ref(),
            meta_cols: mappings(&self.index, &sm, spectra::standard_meta()),
            scan_cols: mappings(&self.index, &scan_name, spectra::standard_scans()),
            data_arrays: data.map(kinds),
            peak_arrays: peaks.map(kinds),
        };
        Ok(spectra::build(&inputs, aux, xml))
    }

    /// The optical spectra as mzML text, after the `first` scans, with their count; none when the archive has no arrays for them.
    fn optical(&self, uv: Option<&Signal>, first: usize, aux: &mut Aux) -> Result<(String, usize)> {
        let kind = "wavelength_spectrum";
        let meta = self.table(kind, "metadata", "wavelength_spectra_metadata.parquet")?;
        let (Some(mut m), Some(_)) = (meta, uv) else {
            return Ok((String::new(), 0));
        };
        *aux = Aux::take(&mut m);
        aux.leave("of an optical spectrum");
        let scans = self.table(kind, "scans", "wavelength_spectra_metadata_scans.parquet")?;
        Ok((optical::build(&m, scans.as_ref(), first), m.rows))
    }

    fn chromatograms(&self, chrom: Option<&Signal>, aux: &mut Aux) -> Result<String> {
        let Some(mut m) =
            self.table("chromatogram", "metadata", "chromatograms_metadata.parquet")?
        else {
            return Ok(String::new());
        };
        *aux = Aux::take(&mut m);
        let part = |kind: &str| {
            let name = format!("chromatograms_metadata_{kind}.parquet");
            self.table("chromatogram", kind, &name)
        };
        let (prec, ions, products) = (
            part("precursors")?,
            part("selected_ions")?,
            part("products")?,
        );
        let prec = prec.map(|p| Precursors::new(&p, ions.as_ref()));
        Ok(chroms::build(
            &m,
            prec.as_ref(),
            products.as_ref().map(Products::new).as_ref(),
            chrom.map(kinds).as_deref(),
            aux,
        ))
    }
}

/// The types of the arrays of a signal file.
fn kinds(s: &Signal) -> Vec<&str> {
    s.kinds().iter().map(|d| &*d.array_type).collect()
}

/// How many entities the rows of a signal file belong to; none when it cannot be read.
fn entities(s: Option<&mut Signal>) -> usize {
    s.and_then(|s| s.entities().ok()).unwrap_or(0)
}

fn file_name(fs: &FileSet) -> String {
    let first = fs.members.first().map(|m| m.name.as_str());
    first
        .and_then(|n| n.rsplit(['/', '\\']).next())
        .unwrap_or("x.mzPeak")
        .to_string()
}

fn read(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let name = file_name(&fs);
    let a = archive(fs)?;
    let mut idx = a
        .part("mzpeak_index.json")
        .ok_or_else(|| bad("no mzpeak_index.json: this is not an mzPeak archive"))?;
    let index =
        json::parse(&idx.bytes(64 << 20)?).map_err(|_| bad("mzpeak_index.json is not JSON"))?;
    let meta = index.get("metadata").cloned().unwrap_or(Value::Null);
    let damage = Damage::of(&a, &index);
    let mut xml = head::head(&meta);
    let cx = Ctx {
        a,
        index,
        rows: limits.entries as u64,
        damage,
    };
    let mut data = cx.signal("spectrum", "data_arrays", "spectra_data.parquet")?;
    let mut peaks = cx.signal("spectrum", "peaks", "spectra_peaks.parquet")?;
    let run = xml.len();
    let [mut aux, mut uv_aux, mut chrom_aux] = <[Aux; 3]>::default();
    let models = cx.spectra(data.as_ref(), peaks.as_ref(), &mut aux, &mut xml)?;
    let uv = cx.signal(
        "wavelength_spectrum",
        "data_arrays",
        "wavelength_spectra_data.parquet",
    )?;
    let (uv_xml, n_uv) = cx.optical(uv.as_ref(), models.len(), &mut uv_aux)?;
    // the table of the spectra is gone: the arrays say how many there were
    let lost = if models.is_empty() && cx.damage.any() {
        entities(data.as_mut()).max(entities(peaks.as_mut()))
    } else {
        0
    };
    let n = models.len() + n_uv + lost;
    if n > 0 {
        xml.push_str(&uv_xml);
        xml.push_str("</spectrumList>");
    }
    let chrom = cx.signal("chromatogram", "data_arrays", "chromatograms_data.parquet")?;
    let traces = cx.chromatograms(chrom.as_ref(), &mut chrom_aux)?;
    if n == 0 && traces.is_empty() {
        cx.damage.nothing_read()?;
    }
    let left = Aux::note([&aux, &uv_aux, &chrom_aux]);
    let note = [note_of(&meta), cx.damage.note(), left];
    let note = note.into_iter().flatten().collect::<Vec<_>>().join("; ");
    let mut open = head::run_open(&meta, (!note.is_empty()).then_some(note.as_str()));
    if n > 0 {
        open.push_str(&format!("<spectrumList count=\"{n}\">"));
    }
    // the text of a long run is tens of MB: it is written once, in place
    xml.insert_str(run, &open);
    xml.push_str(&traces);
    xml.push_str("</run></mzML>\n");
    let dim = xml.len() as u64;
    let fill = fill::Fill {
        data,
        peaks,
        chrom,
        uv,
        models,
        aux: (aux, chrom_aux),
        damaged: cx.damage.count(),
    };
    open_data(
        name,
        Box::new(xml.into_bytes()),
        dim,
        limits,
        Some((Box::new(fill), "mzpeak", false)),
    )
}
