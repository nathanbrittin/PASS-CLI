//! What each injection is to its sample: a re-injection of a vial is not a replicate, but it stands for the sample when the first injection is not
//! among the files (left out of the table, damaged). One rule for the design, the comparisons and the PCA.

/// An injection of a list of files.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Injection {
    /// The one injection that counts for its sample.
    Own,
    /// Another injection of the sample of this file.
    Again(usize),
    /// Flagged as a re-injection, with no sample ID to say of what.
    Untied,
}

/// The injections of files given as `(re-injection flag, sample)`; the sample is `None` without a sample ID. The first injection counts for the
/// sample; without it the first re-injection does.
pub fn injections<K: PartialEq>(files: &[(bool, Option<K>)]) -> Vec<Injection> {
    files
        .iter()
        .enumerate()
        .map(|(i, (again, key))| {
            if !again {
                return Injection::Own;
            }
            if key.is_none() {
                return Injection::Untied;
            }
            let at = |flag: bool| files.iter().position(|(a, k)| *a == flag && k == key);
            match at(false).or_else(|| at(true)) {
                Some(b) if b != i => Injection::Again(b),
                _ => Injection::Own,
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_reinjection_counts_only_without_its_first_injection() {
        let files = [
            (true, Some("a")),
            (false, Some("a")),
            (true, Some("b")),
            (true, Some("b")),
            (true, None),
            (false, None),
        ];
        assert_eq!(
            injections(&files),
            [
                Injection::Again(1),
                Injection::Own,
                Injection::Own,
                Injection::Again(2),
                Injection::Untied,
                Injection::Own,
            ]
        );
    }
}
