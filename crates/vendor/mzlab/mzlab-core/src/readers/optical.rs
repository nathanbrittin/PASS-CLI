//! The answers a reader gives about its optical detector (map, UV spectrum, trace of a band, proposed band), computed from the matrix of `Reader::dad_data`:
//! a reader that gives the matrix has them all. Without the feature `mappa-dad` they are `None`.
#![cfg_attr(not(feature = "mappa-dad"), allow(unused_variables))]

use super::Reader;
use crate::error::Result;

type Json = Result<Option<String>>;

pub(super) fn map<R: Reader + ?Sized>(l: &mut R, c: usize) -> Json {
    #[cfg(feature = "mappa-dad")]
    return Ok(l.dad_data(c)?.map(|d| d.to_map_json()));
    #[cfg(not(feature = "mappa-dad"))]
    Ok(None)
}

pub(super) fn spectrum<R: Reader + ?Sized>(l: &mut R, c: usize, rt0: f64, rt1: f64) -> Json {
    #[cfg(feature = "mappa-dad")]
    return Ok(l
        .dad_data(c)?
        .and_then(|d| crate::wiff::dad_uv::dad_spectrum_json(&d, rt0, rt1)));
    #[cfg(not(feature = "mappa-dad"))]
    Ok(None)
}

pub(super) fn wavelength<R: Reader + ?Sized>(l: &mut R, c: usize, nm0: f64, nm1: f64) -> Json {
    #[cfg(feature = "mappa-dad")]
    return Ok(l
        .dad_data(c)?
        .and_then(|d| crate::wiff::dad_uv::dad_wavelength_json(&d, nm0, nm1)));
    #[cfg(not(feature = "mappa-dad"))]
    Ok(None)
}

pub(super) fn propose<R: Reader + ?Sized>(l: &mut R, c: usize, rt0: f64, rt1: f64) -> Json {
    #[cfg(feature = "mappa-dad")]
    return Ok(l
        .dad_data(c)?
        .and_then(|d| crate::wiff::dad_uv::dad_propose_json(&d, rt0, rt1)));
    #[cfg(not(feature = "mappa-dad"))]
    Ok(None)
}
