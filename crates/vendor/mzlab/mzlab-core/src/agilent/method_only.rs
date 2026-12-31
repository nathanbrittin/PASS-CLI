//! The part of `agilent` for a build without the `.D` reader (feature `agilent-d` off: the site engine): the method folders `*.m`, the text of the metadata and the dates of ChemStation.

pub mod info;
pub mod meta;
pub mod method;
pub mod quant;
