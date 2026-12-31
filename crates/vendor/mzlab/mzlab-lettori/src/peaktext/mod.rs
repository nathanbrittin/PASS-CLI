//! Spectra saved as plain text (docs/agenti/peak-text.md): MGF, MS1 / MS2, DTA (one spectrum, or many joined in one file), PKL and two columns of m/z and intensity.
//! `kind`: which of them a file is, from its first lines; `line`: the numbers and the fields of one line; `book`: the spectra and where their points are; `reader`: the registry entry and the run.
mod book;
mod kind;
mod line;
pub mod reader;
