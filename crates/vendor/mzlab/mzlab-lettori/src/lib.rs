//! Vendor readers compile into one WASM module per format family, separate from the web engine (docs/agenti/readers-module.md).
//! Each family feature enables its `src/<family>/` implementations of `mzlab_core::readers::Lettore`. Core variants use `estesi`, off in the engine.
use mzlab_core::error::Result;
use mzlab_core::readers::{self, FileSet, Limits, Reader, ReaderEntry};

#[cfg(any(feature = "andi", feature = "tutte"))]
pub mod andi;
#[cfg(any(feature = "axima", feature = "tutte"))]
pub mod axima;
#[cfg(any(feature = "axima", feature = "thermo", feature = "tutte"))]
mod axima_alone;
#[cfg(any(
    feature = "bruker",
    feature = "brukerbaf",
    feature = "mzdb",
    feature = "uimf",
    feature = "tutte"
))]
pub mod bruker;
#[cfg(any(feature = "brukerbaf", feature = "tutte"))]
pub mod brukerbaf;
#[cfg(any(feature = "brukerflex", feature = "tutte"))]
pub mod brukerflex;
#[cfg(any(feature = "brukerftms", feature = "tutte"))]
pub mod brukerftms;
#[cfg(any(feature = "brukeryep", feature = "tutte"))]
pub mod brukeryep;
#[cfg(any(feature = "element", feature = "tutte"))]
pub mod element;
#[cfg(any(
    feature = "jcamp",
    feature = "rare",
    feature = "totalchrom",
    feature = "tutte"
))]
pub mod exchange;
#[cfg(any(feature = "misc", feature = "tutte"))]
pub mod fastflight;
pub mod folder;
#[cfg(any(feature = "hdf5", feature = "tutte"))]
pub mod hdf5;
#[cfg(any(feature = "misc", feature = "tutte"))]
pub mod hiden;
#[cfg(any(feature = "hdf5", feature = "tutte"))]
pub mod mbi;
#[cfg(any(feature = "mea", feature = "tutte"))]
pub mod mea;
#[cfg(any(feature = "mzdb", feature = "tutte"))]
pub mod mzdb;
#[cfg(any(feature = "mzpeak", feature = "tutte"))]
pub mod mzpeak;
#[cfg(any(feature = "mzpeak-write", feature = "tutte"))]
pub mod mzpeak_write;
#[cfg(any(feature = "misc", feature = "tutte"))]
pub mod qmp;
mod refusal;
pub use mzlab_core::readers_finite as finite;
#[cfg(any(feature = "hdf5", feature = "tutte"))]
pub mod iarc;
#[cfg(any(feature = "iontof", feature = "tutte"))]
pub mod iontof;
#[cfg(any(feature = "isodat", feature = "tutte"))]
pub mod isodat;
#[cfg(any(feature = "jcamp", feature = "tutte"))]
pub mod jcamp;
pub mod json;
#[cfg(any(feature = "leco", feature = "tutte"))]
pub mod leco;
mod lockratio;
#[cfg(any(feature = "markup", feature = "tutte"))]
pub mod markup;
pub mod not_carried;
#[cfg(any(
    feature = "aperti",
    feature = "hdf5",
    feature = "mzpeak",
    feature = "mzxml",
    feature = "tutte"
))]
pub mod open;
#[cfg(any(
    feature = "aperti",
    feature = "hdf5",
    feature = "mzpeak",
    feature = "mzxml",
    feature = "shimadzu",
    feature = "tutte"
))]
pub mod order;
pub mod pair;
#[cfg(any(feature = "peaktext", feature = "tutte"))]
pub mod peaktext;
#[cfg(any(feature = "rare", feature = "tutte"))]
pub mod rare;
#[cfg(feature = "tutte")]
mod renamed;
#[cfg(any(feature = "shimadzu", feature = "tutte"))]
pub mod shimadzu;
#[cfg(any(feature = "spc", feature = "tutte"))]
pub mod spc;
pub mod srm;
#[cfg(any(feature = "t2d", feature = "tutte"))]
pub mod t2d;
#[cfg(any(
    feature = "aperti",
    feature = "hdf5",
    feature = "mzdb",
    feature = "mzpeak",
    feature = "mzxml",
    feature = "tutte"
))]
mod term_today;
mod textcopy;
#[cfg(any(
    feature = "hdf5",
    feature = "uimf",
    feature = "iontof",
    feature = "rare",
    feature = "uep",
    feature = "tutte"
))]
mod tof_frames;
#[cfg(any(feature = "hdf5", feature = "tutte"))]
pub mod tofwerk;
#[cfg(any(feature = "totalchrom", feature = "tutte"))]
pub mod totalchrom;
#[cfg(any(
    feature = "isodat",
    feature = "element",
    feature = "hdf5",
    feature = "tutte"
))]
mod tracerun;
#[cfg(any(
    feature = "traces",
    feature = "brukerbaf",
    feature = "brukerftms",
    feature = "thermo",
    feature = "tutte"
))]
pub mod traces;
#[cfg(feature = "uep")]
pub mod uep;
#[cfg(any(feature = "uimf", feature = "tutte"))]
pub mod uimf;
#[cfg(any(feature = "waters", feature = "tutte"))]
pub mod waters;
#[cfg(any(feature = "xms", feature = "tutte"))]
pub mod xms;
#[cfg(any(
    feature = "aperti",
    feature = "hdf5",
    feature = "mzpeak",
    feature = "mzxml",
    feature = "mzpeak-write",
    feature = "zstd",
    feature = "tutte"
))]
pub mod zstd_hook;

#[cfg(any(feature = "aperti", feature = "mzpeak-write", feature = "tutte"))]
mod zstd_array;

// The readers of each family, one `static` per `ReaderEntry` of the registry; a family without readers yet is born with its own package. The small formats of `misc` are named in `registry` itself.
#[cfg(any(feature = "aperti", feature = "tutte"))]
static ENTRY_MZML_NUMPRESS: ReaderEntry = open::mzml_numpress::ENTRY;
#[cfg(any(feature = "mzxml", feature = "tutte"))]
static ENTRY_MZDATA: ReaderEntry = open::mzdata::ENTRY;
#[cfg(any(feature = "aperti", feature = "tutte"))]
static ENTRY_MZML_XML: ReaderEntry = open::mzml_xml::ENTRY;
#[cfg(any(feature = "mzxml", feature = "tutte"))]
static ENTRY_MZXML: ReaderEntry = open::mzxml::ENTRY;
#[cfg(any(feature = "aperti", feature = "tutte"))]
static ENTRY_MZML_GZ: ReaderEntry = open::mzml_gz::ENTRY;
#[cfg(any(feature = "aperti", feature = "tutte"))]
static ENTRY_MZML_ENC: ReaderEntry = open::mzml_enc::ENTRY;
// the page gunzips an mzXML.gz itself (OPFS): only the app and the CLI carry this voice, so the module `aperti` keeps its size
#[cfg(feature = "tutte")]
static ENTRY_MZXML_GZ: ReaderEntry = open::mzml_gz::ENTRY_MZXML;
#[cfg(all(feature = "wrapped", not(target_arch = "wasm32")))]
static ENTRY_MZML_WRAPPED: ReaderEntry = open::mzml_wrapped::ENTRY;
#[cfg(any(feature = "aperti", feature = "tutte"))]
static ENTRY_IMZML: ReaderEntry = open::imzml::ENTRY;
#[cfg(any(feature = "hdf5", feature = "tutte"))]
static ENTRY_MZMLB: ReaderEntry = hdf5::mzmlb::ENTRY;
#[cfg(any(feature = "hdf5", feature = "tutte"))]
static ENTRY_MZ5: ReaderEntry = hdf5::mz5::ENTRY;
#[cfg(any(feature = "hdf5", feature = "tutte"))]
static ENTRY_MBI: ReaderEntry = mbi::reader::ENTRY;
#[cfg(any(feature = "hdf5", feature = "tutte"))]
static ENTRY_TOFWERK: ReaderEntry = tofwerk::reader::ENTRY;
#[cfg(any(feature = "iontof", feature = "tutte"))]
static ENTRY_IONTOF: ReaderEntry = iontof::reader::ENTRY;
#[cfg(any(feature = "mzpeak", feature = "tutte"))]
static ENTRY_MZPEAK: ReaderEntry = mzpeak::ENTRY;
#[cfg(any(feature = "andi", feature = "tutte"))]
static ENTRY_ANDI: ReaderEntry = andi::ms::ENTRY;
#[cfg(any(feature = "agilent", feature = "tutte"))]
static ENTRY_AGILENT: ReaderEntry = mzlab_core::agilent::reader::ENTRY;
#[cfg(any(feature = "agilent", feature = "tutte"))]
static ENTRY_OPENLAB: ReaderEntry = mzlab_core::agilent::reader::dx::ENTRY;
#[cfg(any(feature = "sciex", feature = "tutte"))]
static ENTRY_SCIEX: ReaderEntry = mzlab_core::wiff::reader::ENTRY;
#[cfg(any(feature = "shimadzu", feature = "tutte"))]
static ENTRY_SHIMADZU: ReaderEntry = shimadzu::ENTRY;
#[cfg(any(feature = "thermo", feature = "tutte"))]
static ENTRY_THERMO: ReaderEntry = mzlab_core::rawreader::ENTRY;
#[cfg(any(feature = "thermo", feature = "tutte"))]
static ENTRY_THERMO_METH: ReaderEntry = mzlab_core::methreader::ENTRY;
#[cfg(any(feature = "bruker", feature = "tutte"))]
static ENTRY_BRUKER_TDF: ReaderEntry = bruker::tdf::ENTRY;
#[cfg(any(feature = "bruker", feature = "tutte"))]
static ENTRY_BRUKER_TSF: ReaderEntry = bruker::tdf::ENTRY_TSF;
#[cfg(any(feature = "brukerbaf", feature = "tutte"))]
static ENTRY_BRUKER_LC: ReaderEntry = bruker::lc_only::ENTRY;
#[cfg(any(feature = "waters", feature = "tutte"))]
static ENTRY_WATERS: ReaderEntry = waters::ENTRY;

/// The name of the family this build serves (`"tutte"` for the desktop app and for tests).
pub fn famiglia() -> &'static str {
    if cfg!(feature = "tutte") {
        "tutte"
    } else if cfg!(feature = "agilent") {
        "agilent"
    } else if cfg!(feature = "sciex") {
        "sciex"
    } else if cfg!(feature = "thermo") {
        "thermo"
    } else if cfg!(feature = "aperti") {
        "aperti"
    } else if cfg!(feature = "misc") {
        "misc"
    } else if cfg!(feature = "traces") {
        "traces"
    } else if cfg!(feature = "mzxml") {
        "mzxml"
    } else if cfg!(feature = "andi") {
        "andi"
    } else if cfg!(feature = "hdf5") {
        "hdf5"
    } else if cfg!(feature = "mzpeak") {
        "mzpeak"
    } else if cfg!(feature = "waters") {
        "waters"
    } else if cfg!(feature = "shimadzu") {
        "shimadzu"
    } else if cfg!(feature = "bruker") {
        "bruker"
    } else if cfg!(feature = "brukerflex") {
        "brukerflex"
    } else if cfg!(feature = "brukerbaf") {
        "brukerbaf"
    } else if cfg!(feature = "uimf") {
        "uimf"
    } else if cfg!(feature = "brukeryep") {
        "brukeryep"
    } else {
        ""
    }
}

/// The open formats and the small ones rarely met: they come before those of the makers of instruments.
fn open_and_small() -> Vec<&'static ReaderEntry> {
    let entries: &[&'static ReaderEntry] = &[
        #[cfg(any(feature = "aperti", feature = "tutte"))]
        &ENTRY_MZML_NUMPRESS,
        #[cfg(any(feature = "mzxml", feature = "tutte"))]
        &ENTRY_MZXML,
        #[cfg(any(feature = "mzxml", feature = "tutte"))]
        &ENTRY_MZDATA,
        #[cfg(any(feature = "aperti", feature = "tutte"))]
        &ENTRY_MZML_XML,
        #[cfg(any(feature = "aperti", feature = "tutte"))]
        &ENTRY_MZML_GZ,
        #[cfg(any(feature = "aperti", feature = "tutte"))]
        &ENTRY_MZML_ENC,
        #[cfg(feature = "tutte")]
        &ENTRY_MZXML_GZ,
        #[cfg(all(feature = "wrapped", not(target_arch = "wasm32")))]
        &ENTRY_MZML_WRAPPED,
        #[cfg(any(feature = "aperti", feature = "tutte"))]
        &ENTRY_IMZML,
        #[cfg(any(feature = "hdf5", feature = "tutte"))]
        &ENTRY_MZMLB,
        #[cfg(any(feature = "hdf5", feature = "tutte"))]
        &ENTRY_MZ5,
        #[cfg(any(feature = "hdf5", feature = "tutte"))]
        &ENTRY_MBI,
        #[cfg(any(feature = "hdf5", feature = "tutte"))]
        &ENTRY_TOFWERK,
        #[cfg(any(feature = "hdf5", feature = "tutte"))]
        &iarc::reader::ENTRY,
        #[cfg(any(feature = "iontof", feature = "tutte"))]
        &ENTRY_IONTOF,
        #[cfg(feature = "uep")]
        &uep::reader::ENTRY,
        #[cfg(any(feature = "leco", feature = "tutte"))]
        &leco::reader::ENTRY,
        #[cfg(any(feature = "mzpeak", feature = "tutte"))]
        &ENTRY_MZPEAK,
        #[cfg(any(feature = "andi", feature = "tutte"))]
        &ENTRY_ANDI,
        #[cfg(any(feature = "jcamp", feature = "tutte"))]
        &jcamp::reader::ENTRY,
        #[cfg(any(feature = "misc", feature = "tutte"))]
        &qmp::ENTRY,
        #[cfg(any(feature = "misc", feature = "tutte"))]
        &fastflight::ENTRY,
        #[cfg(any(feature = "misc", feature = "tutte"))]
        &hiden::ENTRY,
        #[cfg(any(feature = "spc", feature = "tutte"))]
        &spc::reader::ENTRY,
        #[cfg(any(feature = "markup", feature = "tutte"))]
        &markup::GAML,
        #[cfg(any(feature = "markup", feature = "tutte"))]
        &markup::ANIML,
        #[cfg(any(feature = "brukerftms", feature = "tutte"))]
        &brukerftms::ENTRY,
        #[cfg(any(feature = "axima", feature = "tutte"))]
        &axima::ENTRY,
        #[cfg(any(feature = "mea", feature = "tutte"))]
        &mea::ENTRY,
        #[cfg(feature = "tutte")]
        &mea::gz::ENTRY,
        #[cfg(any(feature = "totalchrom", feature = "tutte"))]
        &totalchrom::ENTRY,
        #[cfg(any(feature = "mzdb", feature = "tutte"))]
        &mzdb::ENTRY,
        #[cfg(any(feature = "peaktext", feature = "tutte"))]
        &peaktext::reader::ENTRY,
    ];
    entries.to_vec()
}

/// The formats of the families that are on: `agilent` and `sciex` repeat the ones of the engine's registry (and serve their variants), `thermo` is the only home of the `.raw` reader of the web engine (the desktop app has it in the core with the default features).
pub fn registry() -> Vec<&'static ReaderEntry> {
    let entries: &[Option<&'static ReaderEntry>] = &[
        #[cfg(any(feature = "agilent", feature = "tutte"))]
        Some(&ENTRY_AGILENT),
        #[cfg(any(feature = "agilent", feature = "tutte"))]
        Some(&ENTRY_OPENLAB),
        #[cfg(any(feature = "sciex", feature = "tutte"))]
        Some(&ENTRY_SCIEX),
        #[cfg(any(feature = "shimadzu", feature = "tutte"))]
        Some(&ENTRY_SHIMADZU),
        #[cfg(any(feature = "thermo", feature = "tutte"))]
        Some(&ENTRY_THERMO),
        #[cfg(any(feature = "thermo", feature = "tutte"))]
        Some(&ENTRY_THERMO_METH),
        #[cfg(any(feature = "bruker", feature = "tutte"))]
        Some(&ENTRY_BRUKER_TDF),
        #[cfg(any(feature = "bruker", feature = "tutte"))]
        Some(&ENTRY_BRUKER_TSF),
        #[cfg(any(feature = "brukerbaf", feature = "tutte"))]
        Some(&brukerbaf::reader::ENTRY),
        #[cfg(any(feature = "brukerflex", feature = "tutte"))]
        Some(&brukerflex::reader::ENTRY),
        #[cfg(any(feature = "brukerflex", feature = "tutte"))]
        Some(&brukerflex::icr::ENTRY),
        #[cfg(any(feature = "uimf", feature = "tutte"))]
        Some(&uimf::reader::ENTRY),
        #[cfg(any(feature = "t2d", feature = "tutte"))]
        Some(&t2d::reader::ENTRY),
        #[cfg(any(feature = "xms", feature = "tutte"))]
        Some(&xms::reader::ENTRY),
        #[cfg(any(feature = "xms", feature = "tutte"))]
        Some(&xms::reader::ENTRY_SMS),
        #[cfg(any(feature = "brukeryep", feature = "tutte"))]
        Some(&brukeryep::reader::ENTRY),
        #[cfg(any(feature = "brukerbaf", feature = "tutte"))]
        Some(&ENTRY_BRUKER_LC),
        #[cfg(any(feature = "waters", feature = "tutte"))]
        Some(&ENTRY_WATERS),
    ];
    #[cfg(any(feature = "rare", feature = "tutte"))]
    let rare = &rare::ENTRIES[..];
    #[cfg(not(any(feature = "rare", feature = "tutte")))]
    let rare: &[ReaderEntry] = &[];
    let makers = entries.iter().flatten().copied().chain(rare);
    let first = open_and_small().into_iter();
    first.chain(makers).chain(of_traces()).collect()
}

/// The readers of `traces/`, none in a module without them.
fn of_traces() -> Vec<&'static ReaderEntry> {
    #[allow(unused_mut)]
    let mut v = Vec::new();
    #[cfg(any(feature = "traces", feature = "thermo", feature = "tutte"))]
    v.extend(traces::entries());
    v
}

/// Leave SRM handling to the engine except for Thermo RAW and crate-only formats, where `SrmFromScans` supplies chromatograms.
/// All readers pass through `finite::Finished`, which rejects NaN and infinity.
pub fn open_bare(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    open_as(fs, limits, false, None)
}

/// `open_bare` for a listing: a SCIEX pair is read from its container and index alone (`wiff::reader::open_listing`).
fn open_as(
    mut fs: FileSet,
    limits: &Limits,
    listing: bool,
    only: Option<Option<u32>>,
) -> Result<Box<dyn Reader>> {
    let name = fs
        .members
        .first()
        .map(|m| m.name.clone())
        .unwrap_or_default();
    let bytes = fs.members.iter().map(|m| m.dim).sum();
    let copied = textcopy::undo(&mut fs, limits.byte);
    #[cfg(feature = "tutte")]
    let known = riconosci(&mut fs).or_else(|| renamed::by_content(&mut fs));
    // the page looks at the content itself, before it chooses the module (`upload-helpers.js`)
    #[cfg(not(feature = "tutte"))]
    let known = riconosci(&mut fs);
    let Some(v) = known else {
        return Err(refusal::refusal(&mut fs, name));
    };
    // only a build with the SCIEX reader names it: the other families must not pull it in
    #[cfg(any(feature = "sciex", feature = "tutte"))]
    let sciex = (listing || only.is_some()) && v.id == mzlab_core::wiff::reader::ENTRY.id;
    #[cfg(not(any(feature = "sciex", feature = "tutte")))]
    let sciex = {
        let _ = (listing, only);
        false
    };
    let mut l = if sciex {
        #[cfg(any(feature = "sciex", feature = "tutte"))]
        {
            if listing {
                mzlab_core::wiff::reader::open_listing(fs, limits)?
            } else {
                mzlab_core::wiff::reader::open_only_id(fs, limits, only.flatten())?
            }
        }
        #[cfg(not(any(feature = "sciex", feature = "tutte")))]
        unreachable!()
    } else {
        (v.open)(fs, limits)?
    };
    let wrap = match l.format() {
        readers::Format::ThermoRaw => srm::has_srm_scans(&mut *l, 0),
        // the engine has no reader of its own for these: it never builds the traces
        readers::Format::Altro(_) => !listing,
        _ => false,
    };
    if wrap {
        l = Box::new(srm::SrmFromScans::new(l));
    }
    let mut l = finite::Finished::new(l).of_size(bytes);
    l.text_copy = copied;
    Ok(Box::new(l))
}

/// Opens `fs` with the reader that recognises it; the SRM traces of scans with an SRM filter become chromatograms (`srm::SrmFromScans`).
pub fn open(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    Ok(Box::new(srm::SrmFromScans::new(open_bare(fs, limits)?)))
}

/// `open` for a listing (`readers::list_samples`): the dataset is read as far as its index and no further where the reader can (a `.wiff.scan` is not read).
/// Not wrapped in `SrmFromScans`: it probes the scans of every sample, which a listing must not do (a refused sample would fail the whole file).
pub fn open_listing(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    open_as(fs, limits, true, None)
}

/// `open_bare` for the engine of the site, which reads a SCIEX pair through the `sciex` module (`natives/open.rs` of `mzlab-wasm`): `listing` reads the pair from its container and
/// index alone, `sample` decodes the blocks of the injection at that position alone (the index builder of one injection), as the engine's own reader does; other formats open as `open_bare`.
#[cfg(any(feature = "sciex", feature = "tutte"))]
pub fn open_bare_part(
    mut fs: FileSet,
    limits: &Limits,
    listing: bool,
    sample: Option<usize>,
) -> Result<Box<dyn Reader>> {
    match sample {
        Some(c)
            if riconosci(&mut fs).is_some_and(|v| v.id == mzlab_core::wiff::reader::ENTRY.id) =>
        {
            Ok(Box::new(finite::Finished::new(
                mzlab_core::wiff::reader::open_only(fs, limits, Some(c))?,
            )))
        }
        _ => open_as(fs, limits, listing, None),
    }
}

/// Like `open`, but decode only the requested SCIEX injection (first by default). List and build the others on demand.
pub fn open_sample(fs: FileSet, limits: &Limits, id: Option<u32>) -> Result<Box<dyn Reader>> {
    Ok(Box::new(srm::SrmFromScans::new(open_as(
        fs,
        limits,
        false,
        Some(id),
    )?)))
}

/// Every extension of the registry of this build, without repeats.
pub fn estensioni() -> Vec<&'static str> {
    let mut out: Vec<&'static str> = Vec::new();
    for e in registry().iter().flat_map(|v| v.estensioni.iter().copied()) {
        if !out.contains(&e) {
            out.push(e);
        }
    }
    out
}

/// Folder discovery excludes text peak lists, which are often sidecars.
pub fn found_in_folders() -> Vec<&'static str> {
    #[allow(unused_mut)]
    let mut all = estensioni();
    #[cfg(any(feature = "peaktext", feature = "tutte"))]
    all.retain(|e| !peaktext::reader::ENTRY.estensioni.contains(e));
    all
}

mod pick;
pub use pick::riconosci;
mod reasons;
pub use reasons::reasons;
#[cfg(any(feature = "agilent", feature = "tutte"))]
pub use reasons::reasons_together;
