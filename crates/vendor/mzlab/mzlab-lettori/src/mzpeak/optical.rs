//! The optical (DAD / PDA) spectra of the run (`wavelength_spectra_*`) as `MS:1000804` spectra of the mzML text, after the scans. Their arrays are the
//! placeholders `uv:N`; `open::mzml_uv` makes the matrix of them.
use std::fmt::Write;

use super::head::esc;
use super::spectra::placeholder;
use super::table::Table;

/// The start time (minutes) of each spectrum: its own column, else the one of its first scan.
fn times(meta: &Table, scans: Option<&Table>) -> Vec<Option<f64>> {
    let mut out = meta.f64s("time");
    out.resize(meta.rows, None);
    if let Some(s) = scans {
        let start = s.f64s("scan_start_time");
        for (k, t) in s.ints("source_index").into_iter().zip(start) {
            let row = k.and_then(|k| out.get_mut(usize::try_from(k).ok()?));
            if let Some(row) = row {
                *row = row.or(t);
            }
        }
    }
    out
}

/// One `<spectrum>` per row; `first` is the number of spectra before them in the list. A spectrum without a time has no place in the matrix and `mzml_dad` drops it.
pub fn build(meta: &Table, scans: Option<&Table>, first: usize) -> String {
    let (ids, kinds) = (meta.texts("id"), meta.texts("spectrum_type"));
    let mut xml = String::new();
    for (k, time) in times(meta, scans).into_iter().enumerate() {
        let id = ids.get(k).cloned().flatten();
        let id = id.unwrap_or_else(|| format!("uv={k}"));
        // emission and absorption are children of the general term: any other value would make the row a scan
        let kind = kinds.get(k).and_then(Option::as_deref);
        let (term, name) = match kind {
            Some("MS:1000805") => ("MS:1000805", "emission spectrum"),
            Some("MS:1000806") => ("MS:1000806", "absorption spectrum"),
            _ => ("MS:1000804", "electromagnetic radiation spectrum"),
        };
        let _ = write!(
            xml,
            "<spectrum index=\"{}\" id=\"{}\" defaultArrayLength=\"0\"><cvParam cvRef=\"MS\" accession=\"{term}\" name=\"{name}\" value=\"\"/>",
            first + k,
            esc(&id),
        );
        if let Some(t) = time {
            let _ = write!(xml, "<cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"{t}\" unitCvRef=\"UO\" unitAccession=\"UO:0000031\" unitName=\"minute\"/>");
        }
        let _ = write!(
            xml,
            "<binaryDataArrayList count=\"2\">{}</binaryDataArrayList></spectrum>",
            placeholder("uv", k)
        );
    }
    xml
}
