//! The wrappers of an mzML are peeled to the same spectra as the plain file; a wrapper that does not inflate is damaged, never another type.

use super::*;
use flate2::write::GzEncoder;
use flate2::Compression;
use std::io::Write;

/// A tiny invented mzML head: only the root element matters to `riconosci`.
const PLAIN: &[u8] = b"<?xml version=\"1.0\"?><mzML xmlns=\"http://psi.hupo.org/ms/mzml\" version=\"1.1.0\"><run id=\"r\"/></mzML>";

fn gz(b: &[u8]) -> Vec<u8> {
    let mut e = GzEncoder::new(Vec::new(), Compression::default());
    e.write_all(b).unwrap();
    e.finish().unwrap()
}

/// `PLAIN` through the reference bzip2 (Python `bz2.compress`), kept as bytes so the test needs no tool.
const BZ: &[u8] = &[
    0x42, 0x5a, 0x68, 0x39, 0x31, 0x41, 0x59, 0x26, 0x53, 0x59, 0x1b, 0xb6, 0x4d, 0x9b, 0x00, 0x00,
    0x0f, 0x1d, 0x80, 0x50, 0x01, 0xe0, 0x17, 0x80, 0x06, 0x06, 0xe7, 0xdf, 0x50, 0x20, 0x00, 0x40,
    0x95, 0x35, 0x21, 0xe4, 0xca, 0x79, 0x32, 0x6a, 0x7b, 0x48, 0x9a, 0x6f, 0x54, 0x28, 0x00, 0x00,
    0x00, 0x06, 0x3e, 0x78, 0xa6, 0x9c, 0x4c, 0x88, 0x84, 0x9d, 0x8c, 0xd2, 0x38, 0xaf, 0x36, 0xb3,
    0xbd, 0x1c, 0xdc, 0x37, 0x1e, 0xb0, 0xbe, 0x35, 0x24, 0xa3, 0x16, 0xec, 0x57, 0xd6, 0x7c, 0x21,
    0xd3, 0x9a, 0x29, 0xb4, 0xd0, 0x6c, 0x9d, 0x2d, 0x49, 0xb3, 0xe1, 0xb6, 0xbd, 0x92, 0xa6, 0x7d,
    0xee, 0x49, 0xb4, 0x4b, 0x8a, 0x90, 0x77, 0xf1, 0x77, 0x24, 0x53, 0x85, 0x09, 0x01, 0xbb, 0x64,
    0xd9, 0xb0,
];

fn set(name: &str, bytes: Vec<u8>) -> FileSet {
    FileSet {
        members: vec![Member {
            name: name.into(),
            dim: bytes.len() as u64,
            data: Box::new(bytes),
            sha1: None,
        }],
    }
}

#[test]
fn names_of_the_wrappers() {
    for n in [
        "a.mzML.bz2",
        "a.mzML.zip",
        "a.mzML.gz.gz",
        "A.MZML.BZ2",
        "a.mzML.bz2.gz",
    ] {
        assert!(wrapped_name(n), "{n}");
    }
    for n in ["a.mzML", "a.mzML.gz", "a.raw.bz2", "a.zip", "a.bz2"] {
        assert!(!wrapped_name(n), "{n}");
    }
}

#[test]
fn a_double_gzip_is_recognised_by_its_content() {
    let mut fs = set("a.mzML.gz.gz", gz(&gz(PLAIN)));
    assert_eq!(recognize(&mut fs), Fiducia::Si);
    let mut other = set("a.mzML.gz.gz", gz(&gz(b"<mzXML/>")));
    assert_eq!(recognize(&mut other), Fiducia::No);
}

#[test]
fn bzip2_alone_and_under_gzip() {
    let mut fs = set("a.mzML.bz2", BZ.to_vec());
    assert_eq!(recognize(&mut fs), Fiducia::Si);
    let mut nested = set("a.mzML.bz2.gz", gz(BZ));
    assert_eq!(recognize(&mut nested), Fiducia::Si);
}

#[test]
fn a_cut_wrapper_is_damaged_not_another_type() {
    let g = gz(&gz(PLAIN));
    let mut fs = set("a.mzML.gz.gz", g[..8].to_vec());
    assert_eq!(recognize(&mut fs), Fiducia::Forse);
}

#[test]
fn a_double_gzip_opens_like_the_plain_file() {
    let r = open(set("a.mzML.gz.gz", gz(&gz(PLAIN))), &Limits::default());
    assert!(r.is_ok(), "{:?}", r.err().map(|e| e.key));
}

#[test]
fn a_file_on_disk_is_recognised_as_a_set_in_memory_is() {
    let d = std::env::temp_dir().join(format!("mzlab_wrapped_{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    let p = d.join("a.mzML.bz2");
    std::fs::write(&p, BZ).unwrap();
    let f = std::fs::File::open(&p).unwrap();
    let mut fs = FileSet {
        members: vec![Member {
            name: "a.mzML.bz2".into(),
            dim: BZ.len() as u64,
            data: Box::new(f),
            sha1: None,
        }],
    };
    let got = crate::riconosci(&mut fs).map(|e| e.id);
    // `riconosci` only borrows the set: the member is still there for `open`
    let opened = crate::open_bare(fs, &Limits::default());
    std::fs::remove_dir_all(&d).unwrap();
    assert_eq!(got, Some("mzml-wrapped"));
    assert!(opened.is_ok(), "{:?}", opened.err().map(|e| e.key));
}
