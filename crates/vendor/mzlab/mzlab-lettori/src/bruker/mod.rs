//! Bruker timsTOF `.d` folders (`analysis.tdf` + `analysis.tdf_bin`, `analysis.tsf` + `analysis.tsf_bin`): docs/agenti/bruker.md.
//! `sqlite_min` and its two parts are also the SQLite reader of `uimf`, and `lc` reads the traces of the LC for `brukerbaf` too.
#[cfg(any(feature = "bruker", feature = "tutte"))]
pub mod block;
#[cfg(any(feature = "bruker", feature = "tutte"))]
pub mod calib;
#[cfg(any(feature = "bruker", feature = "tutte"))]
pub mod guess;
#[cfg(any(feature = "bruker", feature = "tutte"))]
pub mod header;
#[cfg(any(feature = "bruker", feature = "tutte"))]
mod hystar;
#[cfg(any(
    feature = "bruker",
    feature = "brukerbaf",
    feature = "brukerftms",
    feature = "tutte"
))]
pub mod lc;
#[cfg(any(feature = "brukerbaf", feature = "tutte"))]
pub mod lc_only;
#[cfg(any(feature = "bruker", feature = "tutte"))]
pub mod mobility;
#[cfg(any(feature = "bruker", feature = "tutte"))]
mod per_frame;
#[cfg(any(feature = "bruker", feature = "tutte"))]
pub mod recal;
#[cfg(any(feature = "bruker", feature = "tutte"))]
pub mod spectra;
pub mod sqlite_min;
pub mod sqlite_schema;
pub mod sqlite_wal;
#[cfg(any(feature = "bruker", feature = "tutte"))]
pub mod sweep;
#[cfg(any(feature = "bruker", feature = "tutte"))]
pub mod tables;
#[cfg(any(feature = "bruker", feature = "tutte"))]
pub mod tdf;
#[cfg(any(feature = "bruker", feature = "tutte"))]
mod tdf_helpers;
#[cfg(any(feature = "bruker", feature = "tutte"))]
pub mod tsf;
#[cfg(any(feature = "brukerbaf", feature = "brukerftms", feature = "tutte"))]
mod u2;
#[cfg(any(feature = "brukerbaf", feature = "brukerftms", feature = "tutte"))]
mod unt;
