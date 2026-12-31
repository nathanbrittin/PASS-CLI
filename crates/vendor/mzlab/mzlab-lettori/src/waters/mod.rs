//! Waters MassLynx `.raw` folders (`X.raw/` with `_FUNCTNS.INF`, `_FUNCnnn.IDX/DAT`, `_HEADER.TXT`, `_extern.inf`, `_INLET.INF`, `_CHROMS.INF`): the `Lettore` of the family `waters`.
//! The layout was worked out from real folders (Xevo TQ in MRM/SIR, Xevo G2-XS, Synapt and Vion in MS, MSe and DDA) with the free `openwraw` reader (Apache-2.0) as a guide for the
//! TOF record encodings; the code is written here from scratch. Format notes: `docs/agenti/waters.md`. The drift times of an ion-mobility run are in `drift.rs`; the lock mass correction is in `lockmass.rs`.

pub mod reader;
mod rebuild;

mod analog;
mod chroms;
mod counts;
mod cuts;
mod dat;
mod doc;
mod drift;
mod folder;
mod functions;
mod idx;
mod inf;
mod load;
mod lockmass;
mod lzrw3;
mod mend;
mod mobcal;
mod mrm;
mod scans;
mod sides;
mod uv;

pub use reader::ENTRY;
