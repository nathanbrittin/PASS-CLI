//! Glycan compositions of an ion (`glycan/1`): the numbers of each monosaccharide class that fit an m/z, with the derivatization and the reducing end
//! the user declares, and what the MS2 peaks say about each one. A composition is not a structure: `structure` is always `unresolved` here, and the
//! compositions that the data cannot tell apart are listed, never dropped. One entry (`route`) for the page, the app and `mzlab-cli ion glycan`.

mod answer;
mod fragments;
mod request;
mod residues;
mod search;
mod wurcs;

pub use answer::{route, run};
pub use request::{read_adducts, read_residues, Request};
pub(crate) use residues::{mass, name, Chem, Counts, DHEX, ENDS, HEX, HEXNAC, NEUAC, NEUGC};
pub use residues::{Deriv, End, Residue, RESIDUES};
