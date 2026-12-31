//! Mass spectra written as labelled text (docs/agenti/jcamp.md): `.jpf` and `.jsp`, which MassCenter of JEOL exports, and JCAMP-DX (`.jdx`, `.dx`, `.jcamp`), the open format of IUPAC.
//! `lines`: the lines of a file of any size; `text`: the labels, the blocks and the points; `header`: what the labels say of the instrument; `reader`: the `Reader`.
mod header;
pub(crate) mod lines;
pub mod reader;
mod text;

use crate::exchange::broken;
