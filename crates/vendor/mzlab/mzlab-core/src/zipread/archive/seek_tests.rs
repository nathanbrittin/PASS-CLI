use super::*;
use crate::readers::Limits;
use crate::zipread::Archive;

/// 9 MB that pack badly, so that states are kept on the way.
fn plain() -> Vec<u8> {
    let mut x = 0x2545_F491u32;
    let mut next = move || {
        x ^= x << 13;
        x ^= x >> 17;
        x ^= x << 5;
        x
    };
    (0..9 << 20).map(|_| (next() % 90) as u8).collect()
}

/// A zip of one file with no list at its end, as a copy cut short.
fn zip(name: &str, method: u16, packed: &[u8], size: usize) -> Vec<u8> {
    let mut b = b"PK\x03\x04\x14\0\0\0".to_vec();
    b.extend(method.to_le_bytes());
    b.extend([0; 8]);
    b.extend((packed.len() as u32).to_le_bytes());
    b.extend((size as u32).to_le_bytes());
    b.extend((name.len() as u16).to_le_bytes());
    b.extend([0; 2]);
    b.extend(name.as_bytes());
    b.extend(packed);
    b
}

fn seek(b: &[u8]) -> Seek {
    let a = Archive::open(Box::new(b.to_vec()), b.len() as u64, &Limits::sito()).unwrap();
    assert_eq!(a.entries.len(), 1);
    let mut src = b.to_vec();
    Seek::new(&mut src, b.len() as u64, &a.entries[0])
        .unwrap()
        .unwrap()
}

#[test]
fn any_place_gives_the_same_bytes_packed_or_stored() {
    let p = plain();
    let packed = miniz_oxide::deflate::compress_to_vec(&p, 1);
    for (method, body) in [(8, &packed), (0, &p)] {
        let mut b = zip("x/a.bin", method, body, p.len());
        let mut s = seek(&b);
        // onwards, back, across a kept state, the very end
        for (at, n) in [
            (0, 10),
            (10, 70_000),
            (8 << 20, 5000),
            (3, 1),
            (4 << 20, 200_000),
            (p.len() - 7, 7),
            (5 << 20, 0),
        ] {
            let got = s.read(&mut b, at as u64, n).unwrap().unwrap();
            assert!(got == p[at..at + n], "{method} {at} {n}");
        }
        if method == 8 {
            assert!(s.marks.len() > 2);
        }
        assert_eq!(s.held(&mut b).unwrap(), p.len() as u64);
        assert!(s.read(&mut b, p.len() as u64 - 3, 4).unwrap().is_none());
        assert!(s.read(&mut b, u64::MAX, 4).unwrap().is_none());
    }
}

#[test]
fn a_cut_or_damaged_file_gives_what_is_before() {
    let p = plain();
    let packed = miniz_oxide::deflate::compress_to_vec(&p, 1);
    let mut whole = zip("a.bin", 8, &packed, p.len());
    whole.truncate(whole.len() / 2);
    let mut s = seek(&whole);
    let held = s.held(&mut whole).unwrap() as usize;
    assert!(held > p.len() / 3 && held < p.len());
    assert!(s.read(&mut whole, held as u64 - 50, 50).unwrap().unwrap() == p[held - 50..held]);
    assert!(s.read(&mut whole, held as u64 - 50, 51).unwrap().is_none());
    assert!(s.read(&mut whole, 100, 50).unwrap().unwrap() == p[100..150]);
}
