//! Tells an mzML with numpress or zstd arrays, which the engine refuses, or with SRM scans alone, whose traces it does not build, from any other (`mzml_numpress::ENTRY`).
use super::srm_spectra;
use mzlab_core::numarray::ZSTD_ACCESSIONS;
use mzlab_core::numpress::ACCESSIONS;
use mzlab_core::readers::{Fiducia, FileSet};

/// The bytes of the start of the file that `riconosci` looks at first; it reads on (doubling) up to the end of the first spectrum of `LONG`
/// points, never past `MAX_HEAD`.
const HEAD: usize = 64 << 10;
const MAX_HEAD: usize = 16 << 20;
/// Fewer points than these are not worth a numpress codec: mzLab writes them with zlib alone (`mzmlwrite/matrix.rs`), so they say nothing of the file.
const LONG: usize = 3;

/// Yes when a numpress accession shows up before the end of the first spectrum of `LONG` points (the m/z array may be plain and hundreds of KB while only the intensities are numpress).
pub(super) fn recognize(fs: &mut FileSet) -> Fiducia {
    let Some(i) = fs.find(".mzml") else {
        return Fiducia::No;
    };
    let dim = fs.members.get(i).map_or(0, |m| m.dim);
    let mut n = HEAD;
    loop {
        let head = fs.testa(i, n);
        let text = String::from_utf8_lossy(&head);
        if ha_numpress(&text) {
            return if text.contains("<mzML") {
                Fiducia::Si
            } else {
                Fiducia::No
            };
        }
        if n == HEAD && text.contains("<mzML") && srm_spectra::alone(fs, i, &text) {
            return Fiducia::Si;
        }
        if !text.contains("<mzML") || long_spectrum(&text) || (n as u64) >= dim || n >= MAX_HEAD {
            return Fiducia::No;
        }
        n = (n * 2).min(MAX_HEAD);
    }
}

/// Whether a cvParam of the text names one of the numpress codecs or of the zstd arrays, which travel the same road (`np_rewrite` unpacks them).
fn ha_numpress(text: &str) -> bool {
    ACCESSIONS
        .iter()
        .chain(&ZSTD_ACCESSIONS)
        .any(|a| text.contains(&format!("accession=\"{a}\"")))
}

/// Whether the text holds the whole of a spectrum of `LONG` points or more, or of one that does not say how many.
fn long_spectrum(text: &str) -> bool {
    let Some((closed, _)) = text.rsplit_once("</spectrum>") else {
        return false;
    };
    closed.split("</spectrum>").any(|s| {
        let tag = s.rfind("<spectrum").map_or(s, |i| &s[i..]);
        tag.split_once("defaultArrayLength=\"")
            .and_then(|(_, r)| r.split('"').next()?.parse::<usize>().ok())
            .is_none_or(|n| n >= LONG)
    })
}

#[cfg(test)]
#[path = "np_recognize_tests.rs"]
mod tests;
