//! The scan table of an mzML whose fingerprints are still being taken: `prepare_late` and the pieces `upload::prepare` shares with it.

use super::{fingerprint, from_mzml_table, not_mzml, source_head, Passata, Prepared};
use crate::budget::MemBudget;
#[cfg(not(target_arch = "wasm32"))]
use crate::error::Error;
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::json::Out;
use crate::mzidx::ScanTable;
use crate::readers::Losses;
use crate::scantable::{self, Columns, Table};
use crate::window::Windowed;

/// As `prepare_in`, keeping the parser's counts and cause for the run record.
pub fn prepare_counted<R: ReadAt>(
    r: &mut R,
    size: u64,
    name: &str,
    known: Option<(String, String)>,
    budget: Option<&MemBudget>,
) -> Result<(Prepared, Losses)> {
    not_mzml::refuse(r, size, name)?;
    let t = scantable::read_counted(&mut Windowed::new(r, size), size, budget)?;
    let (sha256, probe) = match known {
        Some(k) => k,
        None => {
            let (sha256, _, probe) = fingerprint(r, size, Passata::without_sha1(size))?;
            (sha256, probe)
        }
    };
    let losses = t.1;
    Ok((from_mzml_table(t, name, size, sha256, probe), losses))
}

/// The `source` object of the metadata of an mzML.
pub(super) fn source_text(
    name: &str,
    size: u64,
    probe: &str,
    sha256: &str,
    losses: Losses,
) -> String {
    let mut source = Out::default();
    source_head(&mut source, name, size, probe, sha256);
    if losses.partial() {
        source.raw(r#","lost":"#);
        crate::json::write_value(&mut source, &losses.note());
    }
    source.raw("}");
    source.0
}

pub(super) fn table_with(mut t: Table, source_json: String) -> ScanTable {
    let rows = t.drain_json();
    scan_table(&t, rows, source_json)
}

/// The table of the builder from the rows of `t`, already written.
pub(super) fn scan_table(
    t: &Table,
    (json, c): (String, Columns),
    source_json: String,
) -> ScanTable {
    let run = t.run_json();
    ScanTable {
        level: c.level,
        polarity: c.polarity,
        rt: c.rt,
        tic: c.tic,
        scans_json: json.into_bytes(),
        source_json,
        run_json: run,
        hr1: t.hr1,
        declared: t.declared,
    }
}

/// Native only: the scan table of an mzML (its `source_json` still empty) and the function that gives the `source` object once the fingerprints,
/// which a second thread takes from `r2` meanwhile, are done: `mzidx::build_mzml_late` asks for it only when it writes the metadata.
#[cfg(not(target_arch = "wasm32"))]
pub fn prepare_late<R: ReadAt, R2: ReadAt + Send + 'static>(
    r: &mut R,
    r2: R2,
    size: u64,
    name: &str,
) -> Result<(ScanTable, impl FnMut() -> Result<String> + use<R, R2>)> {
    let (table, _, late) = prepare_late_counted(r, r2, size, name)?;
    Ok((table, late))
}

/// As `prepare_late`, with the same losses available before the fingerprints finish.
#[cfg(not(target_arch = "wasm32"))]
pub fn prepare_late_counted<R: ReadAt, R2: ReadAt + Send + 'static>(
    r: &mut R,
    mut r2: R2,
    size: u64,
    name: &str,
) -> Result<(
    ScanTable,
    Losses,
    impl FnMut() -> Result<String> + use<R, R2>,
)> {
    not_mzml::refuse(r, size, name)?;
    let prints =
        std::thread::spawn(move || fingerprint(&mut r2, size, Passata::without_sha1(size)));
    let (t, losses) = scantable::read_counted(&mut Windowed::new(r, size), size, None)?;
    let name = name.to_string();
    let mut prints = Some(prints);
    Ok((table_with(t, String::new()), losses, move || {
        let h = prints
            .take()
            .ok_or_else(|| Error::new("error.workStopped").with("detail", "hash"))?;
        let (sha256, _, probe) = h
            .join()
            .unwrap_or_else(|_| Err(Error::new("error.workStopped").with("detail", "hash")))?;
        Ok(source_text(&name, size, &probe, &sha256, losses))
    }))
}
