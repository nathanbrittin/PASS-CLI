//! `.spc` files of GRAMS (docs/agenti/small-formats.md): the exchange format Galactic published, with mass spectra, traces, diode arrays and every kind of optical spectrum.
//! `head`: the two headers, new (`4B`) and old (`4D`); `subs`: the sub-files and their points; `reader`: what they are for this program. Written from the published layout.
mod head;
pub mod reader;
mod subs;

fn arr<const N: usize>(b: &[u8], at: usize) -> [u8; N] {
    let v = b.get(at..at + N).and_then(|v| v.try_into().ok());
    v.unwrap_or([0; N])
}
