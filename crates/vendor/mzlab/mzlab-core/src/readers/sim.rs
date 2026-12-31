//! The ions in the filter of a SIM scan, for the Agilent reader and for the site, whose engine reads the same scan through the session of the readers module.

/// The ions of a SIM scan as its filter names them.
pub(crate) fn sim_ions(mz: &[f64]) -> String {
    let ions: Vec<_> = mz.iter().map(|m| format!("{m:.1}")).collect();
    ions.join(",")
}

/// The filter of a scan from the one of its row of the index: a row of a SIM scan does not name the ions, which are in the points (`agilent/reader_index.rs`).
pub fn filter_with_ions(row: &str, mz: &[f64]) -> String {
    match row.strip_suffix("SIM") {
        Some(source) => format!("{source}SIM {}", sim_ions(mz)),
        None => row.to_string(),
    }
}
