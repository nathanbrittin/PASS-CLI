//! What the page needs when a file is uploaded, without Python (`mzidx.builder_inputs`, `source_and_run`, `probe` of `mzlab/reader/mzidx.py`):
//! the arrays of the scan table for the index builder, the `source` and `run` objects of the metadata, and the SHA-256 of the file;
//! `prepare_lettore` the same for a sample of a vendor file set (`mzidx_lettore`).

use sha1::{Digest as _, Sha1};

use crate::budget::MemBudget;
use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::json::Out;
use crate::mzidx::ScanTable;
use crate::mzidx_reader;
use crate::readers::{FileSet, Reader};
use crate::scantable::{Counted, Table};
#[cfg(not(target_arch = "wasm32"))]
use crate::{scantable, window::Windowed};
mod double;
pub mod identity;
mod late;
mod not_mzml;
mod one_pass;
mod prints;
#[cfg(test)]
mod tests;
pub use double::index_reader_twice;
use identity::set_print;
pub use late::prepare_counted;
#[cfg(not(target_arch = "wasm32"))]
pub use late::{prepare_late, prepare_late_counted};
pub use one_pass::Passata;
pub use prints::with_parallel_prints;
#[cfg(not(target_arch = "wasm32"))]
pub use prints::with_parallel_prints_then;

const PROBE: u64 = 65536;
const STEP: u64 = 1 << 20;

pub struct Prepared {
    pub table: ScanTable,
    pub sha256: String,
    pub probe: String,
}

fn hex(b: &[u8]) -> String {
    const DIGITS: &[u8; 16] = b"0123456789abcdef";
    let mut s = String::with_capacity(b.len() * 2);
    for x in b {
        s.push(char::from(DIGITS[usize::from(x >> 4)]));
        s.push(char::from(DIGITS[usize::from(x & 15)]));
    }
    s
}

fn probe_hex(size: u64, head: &[u8], tail: &[u8]) -> String {
    let mut p = Sha1::new();
    p.update(size.to_string().as_bytes());
    p.update(head);
    p.update(tail);
    hex(&p.finalize())
}

/// The `probe` of a file of `size` bytes, reading only its first and last 64 KB (what `Passata` gives, for a caller that already has the SHA-256).
pub fn probe<R: ReadAt>(r: &mut R, size: u64) -> Result<String> {
    let n = size.min(PROBE) as usize;
    // no read of length 0 (a JS callback may refuse it); a file that fits in the window has the same head and tail
    let mut head = vec![0u8; n];
    if n > 0 {
        r.read_at(0, &mut head)?;
    }
    if size > PROBE {
        let mut tail = vec![0u8; n];
        r.read_at(size - n as u64, &mut tail)?;
        return Ok(probe_hex(size, &head, &tail));
    }
    Ok(probe_hex(size, &head, &head))
}

/// Reads the whole file once for its three fingerprints (`Passata`): `(sha256, sha1, probe)`.
#[cfg(target_arch = "wasm32")]
pub fn fingerprint3(r: &mut dyn ReadAt, size: u64) -> Result<(String, String, String)> {
    fingerprint(r, size, Passata::new(size))
}

/// Native: SHA-256 and SHA-1 on two threads (`passata::two_threads`).
#[cfg(not(target_arch = "wasm32"))]
pub fn fingerprint3(r: &mut dyn ReadAt, size: u64) -> Result<(String, String, String)> {
    one_pass::two_threads(r, size, STEP)
}

fn fingerprint(r: &mut dyn ReadAt, size: u64, mut p: Passata) -> Result<(String, String, String)> {
    let mut at = 0;
    let mut buf = vec![0u8; STEP as usize];
    while at < size {
        let n = (size - at).min(STEP) as usize;
        r.read_at(at, &mut buf[..n])?;
        p.aggiorna(&buf[..n]);
        at += n as u64;
    }
    p.fine()
        .ok_or_else(|| Error::new("err.file.unknown").with("detail", "incomplete"))
}

/// Everything the index builder and the loading table need of an mzML: the scan table, the metadata objects and the fingerprints.
pub fn prepare<R: ReadAt>(r: &mut R, size: u64, name: &str) -> Result<Prepared> {
    prepare_with(r, size, name, None)
}

/// `prepare` with the `(sha256, probe)` of the file when the page took them while it copied the file (`Passata`): the file is then not read again for them.
pub fn prepare_with<R: ReadAt>(
    r: &mut R,
    size: u64,
    name: &str,
    known: Option<(String, String)>,
) -> Result<Prepared> {
    prepare_in(r, size, name, known, None)
}

/// `prepare_with` that refuses in order (`error.memoryBudget`, phase `table`, `stima`) a file whose scan table does not fit in `budget`.
pub fn prepare_in<R: ReadAt>(
    r: &mut R,
    size: u64,
    name: &str,
    known: Option<(String, String)>,
    budget: Option<&MemBudget>,
) -> Result<Prepared> {
    Ok(prepare_counted(r, size, name, known, budget)?.0)
}

/// Native only: `prepare` with the fingerprints taken by a second thread (`r2`, a second reader of the same file) while the scan table is read.
#[cfg(not(target_arch = "wasm32"))]
pub fn prepare_parallelo<R: ReadAt, R2: ReadAt + Send>(
    r: &mut R,
    mut r2: R2,
    size: u64,
    name: &str,
) -> Result<Prepared> {
    not_mzml::refuse(r, size, name)?;
    std::thread::scope(|s| {
        let h = s.spawn(move || fingerprint(&mut r2, size, Passata::without_sha1(size)));
        let t = scantable::read_counted(&mut Windowed::new(r, size), size, None);
        let prints = h
            .join()
            .unwrap_or_else(|_| Err(Error::new("error.workStopped").with("detail", "hash")));
        let (sha256, _, probe) = prints?;
        Ok(from_mzml_table(t?, name, size, sha256, probe))
    })
}

fn from_mzml_table(t: Counted, name: &str, size: u64, sha256: String, probe: String) -> Prepared {
    let (t, losses) = t;
    let table = late::table_with(t, late::source_text(name, size, &probe, &sha256, losses));
    Prepared {
        table,
        sha256,
        probe,
    }
}

/// The opening of the `source` object, up to `sha256`.
fn source_head(o: &mut Out, name: &str, size: u64, probe: &str, sha256: &str) {
    o.raw("{\"name\":")
        .str(name)
        .raw(",\"size\":")
        .int(size as i64)
        .raw(",\"mtime_ns\":0,\"probe\":")
        .str(probe)
        .raw(",\"sha256\":")
        .str(sha256);
}

/// The fingerprints of one member of a vendor file set (`fingerprint`).
#[derive(Debug, Clone, PartialEq)]
pub struct Fingerprint {
    pub name: String,
    pub dim: u64,
    pub sha256: String,
    pub sha1: String,
    pub probe: String,
}

/// The fingerprints of every member of `fs`, in its order: taken before `readers::open`, which consumes the set. The SHA-1 goes to the member too,
/// so the reader does not read the file again for the header of the mzML.
pub fn impronte(fs: &mut FileSet) -> Result<Vec<Fingerprint>> {
    fs.members
        .iter_mut()
        .map(|m| {
            let (sha256, sha1, probe) = fingerprint3(&mut m.data, m.dim)?;
            m.sha1 = Some(sha1.clone());
            Ok(Fingerprint {
                name: m.name.clone(),
                dim: m.dim,
                sha256,
                sha1,
                probe,
            })
        })
        .collect()
}

/// The fingerprints of a set already taken (during the copy of the file): `valori` are `(sha256, sha1, probe)` of each member of `fs`, in its order;
/// the SHA-1 goes to the members. `None` when they do not match the members (the caller takes them with `impronte`).
pub fn known_fingerprints(
    fs: &mut FileSet,
    values: &[(String, String, String)],
) -> Option<Vec<Fingerprint>> {
    if values.len() != fs.members.len() {
        return None;
    }
    Some(
        fs.members
            .iter_mut()
            .zip(values)
            .map(|(m, (sha256, sha1, probe))| {
                m.sha1 = Some(sha1.clone());
                Fingerprint {
                    name: m.name.clone(),
                    dim: m.dim,
                    sha256: sha256.clone(),
                    sha1: sha1.clone(),
                    probe: probe.clone(),
                }
            })
            .collect(),
    )
}

/// The SHA-256 the index of sample `sample` of a set with these fingerprints records as its source (`raw xic` with no index names the same).
pub fn set_sha256(members: &[Fingerprint], sample: u32) -> String {
    set_print(members, sample).0
}

/// The same for sample `c` of a vendor file set (`.mzidx` version 2, `mzidx_lettore`): `members` are the fingerprints of the set (`impronte`),
/// `name` the name the index goes by. `source` gains `members` and `sample`; `size` is the sum of the members.
pub fn prepare_reader(
    l: &mut dyn Reader,
    c: usize,
    members: &[Fingerprint],
    name: &str,
) -> Result<Prepared> {
    let t = mzidx_reader::righe(l, c)?;
    from_the_table(t, l, c, members, name)
}

/// The table, the index and the SHA-256 of sample `c` of a vendor file set with one decoding of the scans for the table and for pass 1 of the builder
/// (the later passes, when the peaks do not fit in `budget`, decode again). `phase(3)` is called when the table is done and the index starts.
/// Returns the statistics of the build and the `sha256` of the set. The index is the one `prepare_lettore` + `mzidx::build_lettore` write.
pub fn index_reader(
    l: &mut dyn Reader,
    c: usize,
    members: &[Fingerprint],
    name: &str,
    out: &mut dyn crate::mzidx::Output,
    budget: usize,
    phase: &mut dyn FnMut(u32),
) -> Result<(crate::mzidx::Stats, String)> {
    index_reader_with(
        l,
        c,
        &mut || Ok(members.to_vec()),
        name,
        out,
        budget,
        None,
        None,
        phase,
    )
}

/// `index_reader` for a caller that gives the fingerprints late and a scratch file:
/// - `members` is called once, when the table is done: a desktop build hashes the members in another thread while the scans are decoded (`with_parallel_prints`);
/// - `spill`: where the peaks go when they do not fit in `budget` (`mzidx_spill`), so the scans are decoded ONCE whatever the size of the file; without it the later rounds decode again.
#[allow(clippy::too_many_arguments)]
pub fn index_reader_with(
    l: &mut dyn Reader,
    c: usize,
    members: &mut dyn FnMut() -> Result<Vec<Fingerprint>>,
    name: &str,
    out: &mut dyn crate::mzidx::Output,
    budget: usize,
    spill: Option<&mut dyn crate::mzidx_spill::Spill>,
    par: Option<&crate::mzidx_par::Par<'_>>,
    phase: &mut dyn FnMut(u32),
) -> Result<(crate::mzidx::Stats, String)> {
    // the scans decoded on several threads where the caller gives readers for them (native builds); the same bytes
    #[cfg(not(target_arch = "wasm32"))]
    let (t, before) = match par {
        Some(p) if p.decoders > 0 => crate::mzidx_par::rows_before(l, c, budget, spill, p)?,
        _ => mzidx_reader::rows_before(l, c, budget, spill)?,
    };
    #[cfg(target_arch = "wasm32")]
    let (t, before) = {
        let _ = par;
        mzidx_reader::rows_before(l, c, budget, spill)?
    };
    let sample = sample_of(l, c)?;
    let mut t = t;
    let p = table_without_rows(&t);
    phase(3);
    let n = l.index(c)?.len();
    // the members are asked for last, where the source is written (`build_after`): their hash may still be running
    let mut sha256 = String::new();
    // the losses are asked once the scans are decoded (a damaged block of a `.wiff.scan` is seen there), where the source is written
    let l = std::cell::RefCell::new(l);
    let mut late = || -> Result<String> {
        let (source, sha, _) = sorgente(&members()?, &sample, name);
        sha256 = sha;
        let mut l = l.borrow_mut();
        let source = with_lost(source, &l.losses(c)?);
        Ok(with_centroids(source, l.centroids_note(c)))
    };
    let st = crate::mzidx::build_after(
        &p,
        before,
        &mut |on| {
            (0..n).try_for_each(|k| mzidx_reader::spettro(*l.borrow_mut(), c, k).map(&mut *on))
        },
        out,
        budget,
        true,
        Some(&mut late),
        Some(&mut |out, off| mzidx_reader::write_rows(&mut t, l.borrow_mut().index(c)?, out, off)),
    )?;
    Ok((st, sha256))
}

/// Marks the members as having a SHA-1 already (empty), so the reader does not read the whole file for the header of an mzML nobody asked for: the
/// index never uses it.
pub fn without_sha1(fs: &mut FileSet) {
    for m in &mut fs.members {
        m.sha1 = Some(String::new());
    }
}

/// The name of the dataset the members make, the one `mzlab-cli` gives the path: the shortest first component of their names (`X.raw`; `X.wiff` beside
/// `X.wiff.scan`; the folder `X.D`), whatever name the page gives its list entry; `None` without members.
pub fn set_name(members: &[Fingerprint]) -> Option<&str> {
    members
        .iter()
        .filter_map(|m| m.name.split('/').next().filter(|s| !s.is_empty()))
        .min_by(|a, b| a.len().cmp(&b.len()).then(a.cmp(b)))
}

/// The generation of what the readers give besides the scans (the chromatogram list: `wiff/chromatograms.rs`), written in the `source` of an index of a
/// vendor file set (`"reader"`): an index of an older generation (or without one) is built again once (`native_attach` of mzlab-wasm refuses it).
pub const READERS_GENERATION: u32 = 2;

fn from_the_table(
    t: Table,
    l: &mut dyn Reader,
    c: usize,
    members: &[Fingerprint],
    name: &str,
) -> Result<Prepared> {
    let (source, sha256, probe) = sorgente(members, &sample_of(l, c)?, name);
    table(t, l, c, source, sha256, probe)
}

fn table(
    mut t: Table,
    l: &mut dyn Reader,
    c: usize,
    source: String,
    sha256: String,
    probe: String,
) -> Result<Prepared> {
    let scans_json = mzidx_reader::rows_json(&mut t, l.index(c)?).into_bytes();
    let table = ScanTable {
        scans_json,
        source_json: source,
        ..table_without_rows(&t)
    };
    Ok(Prepared {
        table,
        sha256,
        probe,
    })
}

/// The table of the builder from the rows of `t`, whose text is not written yet (`mzidx_reader::write_rows`) and whose source comes late.
fn table_without_rows(t: &Table) -> ScanTable {
    late::scan_table(t, (String::new(), t.columns()), String::new())
}

fn sample_of(l: &mut dyn Reader, c: usize) -> Result<crate::readers::Sample> {
    l.samples()
        .get(c)
        .cloned()
        .ok_or_else(|| Error::new("error.badIndex").with("c", c))
}

/// `source` with `centroids` (`centroids::Note::json`) when the profile scans of the sample were reduced: the record of a run on the site reads it, as `lost`.
fn with_centroids(source: String, note: Option<String>) -> String {
    match (source.strip_suffix('}'), note) {
        (Some(head), Some(note)) => format!("{head},\"centroids\":{note}}}"),
        _ => source,
    }
}

/// `source` with `lost` (`Losses::note`) when the read of the sample was partial (`index.mzidx` records it; the page hands it to `record_prov`); a whole read keeps its bytes.
fn with_lost(source: String, lost: &crate::readers::Losses) -> String {
    match source.strip_suffix('}') {
        Some(head) if lost.partial() => format!(
            "{head},\"lost\":{{\"declared\":{},\"read\":{},\"cause\":\"{}\"}}}}",
            lost.declared, lost.read, lost.cause
        ),
        _ => source,
    }
}

/// The `source` of the index of sample `campione` of the members, its SHA-256 and probe.
fn sorgente(
    members: &[Fingerprint],
    sample: &crate::readers::Sample,
    name: &str,
) -> (String, String, String) {
    let (sha256, probe) = set_print(members, sample.id);
    let mut source = Out::default();
    source_head(
        &mut source,
        set_name(members).unwrap_or(name),
        members.iter().map(|m| m.dim).sum(),
        &probe,
        &sha256,
    );
    source.raw(",\"members\":[");
    for (i, m) in members.iter().enumerate() {
        source
            .raw(if i > 0 { ",{\"name\":" } else { "{\"name\":" })
            .str(&m.name)
            .raw(",\"size\":")
            .int(m.dim as i64)
            .raw(",\"sha256\":")
            .str(&m.sha256)
            .raw(",\"probe\":")
            .str(&m.probe)
            .raw("}");
    }
    source
        .raw("],\"reader\":")
        .int(i64::from(READERS_GENERATION))
        .raw(",\"sample\":{\"id\":")
        .int(i64::from(sample.id))
        .raw(",\"nome\":")
        .str(&sample.name)
        .raw("}}");
    (source.0, sha256, probe)
}
