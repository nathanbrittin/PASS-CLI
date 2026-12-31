//! A numpress file is told from its first spectrum long enough to use the codec, not from the first of the file.
use super::{long_spectrum, recognize, HEAD};
use mzlab_core::readers::{Fiducia, FileSet, Member};

const NP: &str = "<cvParam accession=\"MS:1002312\"/>";
const ZLIB: &str = "<cvParam accession=\"MS:1000574\"/>";

fn spectrum(points: usize, codec: &str) -> String {
    format!("<spectrum index=\"0\" defaultArrayLength=\"{points}\"><binaryDataArray>{codec}</binaryDataArray></spectrum>")
}

fn takes(spectra: &str) -> Fiducia {
    let text =
        format!("<mzML><run><spectrumList count=\"9\">{spectra}</spectrumList></run></mzML>");
    let dim = text.len() as u64;
    recognize(&mut FileSet {
        members: vec![Member {
            name: "a.mzML".into(),
            dim,
            sha1: None,
            data: Box::new(text.into_bytes()),
        }],
    })
}

#[test]
fn scans_too_short_for_the_codec_do_not_hide_it() {
    // more of them than the first bytes read
    let short = [spectrum(0, ZLIB), spectrum(2, ZLIB)]
        .concat()
        .repeat(HEAD / 100);
    assert_eq!(takes(&(short.clone() + &spectrum(40, NP))), Fiducia::Si);
    assert_eq!(takes(&(short.clone() + &spectrum(40, ZLIB))), Fiducia::No);
    assert_eq!(takes(&short), Fiducia::No);
}

#[test]
fn a_long_plain_scan_settles_it() {
    let far = " ".repeat(HEAD * 2);
    let text = spectrum(40, ZLIB) + &far + &spectrum(40, NP);
    assert_eq!(takes(&text), Fiducia::No);
    assert!(long_spectrum("<spectrum id=\"a\"></spectrum>"));
    assert!(!long_spectrum(&spectrum(2, ZLIB)));
    assert!(!long_spectrum("<spectrum defaultArrayLength=\"40\">"));
}
