//! The amino acid residues: what stays in the chain, the amino acid without one water.

use std::sync::OnceLock;

use super::atoms::Atoms;

/// J is leucine or isoleucine: one formula, two structures. B, X and Z are not here: B and Z are two residues each (`choices`), X has no mass of its own.
const RESIDUES: [(u8, &str); 23] = [
    (b'A', "C3H5NO"),
    (b'C', "C3H5NOS"),
    (b'D', "C4H5NO3"),
    (b'E', "C5H7NO3"),
    (b'F', "C9H9NO"),
    (b'G', "C2H3NO"),
    (b'H', "C6H7N3O"),
    (b'I', "C6H11NO"),
    (b'J', "C6H11NO"),
    (b'K', "C6H12N2O"),
    (b'L', "C6H11NO"),
    (b'M', "C5H9NOS"),
    (b'N', "C4H6N2O2"),
    (b'O', "C12H19N3O2"),
    (b'P', "C5H7NO"),
    (b'Q', "C5H8N2O2"),
    (b'R', "C6H12N4O"),
    (b'S', "C3H5NO2"),
    (b'T', "C4H7NO2"),
    (b'U', "C3H5NOSe"),
    (b'V', "C5H9NO"),
    (b'W', "C11H10N2O"),
    (b'Y', "C9H9NO2"),
];

/// The atoms of one residue; none for B, X and Z.
pub(super) fn atoms_of(code: u8) -> Option<&'static Atoms> {
    static TABLE: OnceLock<Vec<(u8, Atoms)>> = OnceLock::new();
    TABLE
        .get_or_init(|| {
            RESIDUES
                .iter()
                .map(|(c, f)| (*c, Atoms::table(f)))
                .collect()
        })
        .iter()
        .find(|(c, _)| *c == code)
        .map(|(_, a)| a)
}

/// The residues a code stands for that differ in mass.
pub(super) fn choices(code: u8) -> &'static [u8] {
    match code {
        b'B' => b"DN",
        b'Z' => b"EQ",
        _ => &[],
    }
}
