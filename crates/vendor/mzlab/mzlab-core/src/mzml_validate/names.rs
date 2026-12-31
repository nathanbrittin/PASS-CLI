//! Names that terms carried in older vocabularies or writers, met in real files (`data/psims-former-names.tsv`).
//! The validator reports them as a warning; any other mismatch stays an error.

use super::Severity;

const TABLE: &str = include_str!("../../data/psims-former-names.tsv");

/// (accession, former name) pairs.
pub(super) fn former() -> impl Iterator<Item = (&'static str, &'static str)> {
    TABLE.lines().filter_map(|l| l.split_once('\t'))
}

/// How bad it is that `accession` is called `name` instead of its current name.
pub(super) fn severity(accession: &str, name: &str) -> Severity {
    if former().any(|pair| pair == (accession, name)) {
        Severity::Warning
    } else {
        Severity::Error
    }
}
