//! A packed file read at any offset gives the bytes it was packed from; a cut or damaged one those before the damage.
use std::cell::RefCell;
use std::io::Write;
use std::rc::Rc;

use super::*;
use flate2::{write::DeflateEncoder, Compression};

/// Bytes that pack to about half, all different from place to place.
fn invented(n: usize) -> Vec<u8> {
    let mut x = 7u32;
    let mut one = |k: usize| {
        x = x.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        if k.is_multiple_of(2) {
            (x >> 24) as u8
        } else {
            (k >> 14) as u8
        }
    };
    (0..n).map(&mut one).collect()
}

fn packed(b: &[u8]) -> Vec<u8> {
    let mut e = DeflateEncoder::new(Vec::new(), Compression::fast());
    e.write_all(b).unwrap();
    e.finish().unwrap()
}

fn open(b: Vec<u8>, size: u64, crc: u32) -> (Packed, bool) {
    let len = b.len() as u64;
    let src = Rc::new(RefCell::new(Box::new(b) as Box<dyn ReadAt>));
    Packed::open(Stored { src, start: 0, len }, size, crc).unwrap()
}

#[test]
fn any_place_can_be_read_in_any_order() {
    let b = invented(5 * APART as usize * PIECE / 2 + 123);
    let (mut p, whole) = open(packed(&b), b.len() as u64, crate::zip::crc32(&b));
    assert!(whole && p.size == b.len() as u64);
    assert_eq!(p.marks.len(), 3);
    let last = b.len() - 9;
    for (at, n) in [
        (last, 9),
        (0, 10),
        (PIECE - 5, 10),
        (2_000_000, 3 * PIECE),
        (70_000, 100),
        (1_990_000, 1),
        (b.len(), 0),
    ] {
        let mut got = vec![0; n];
        p.read_at(at as u64, &mut got).unwrap();
        assert!(got == b[at..at + n], "{at} {n}");
    }
    assert!(p.read_at(last as u64, &mut [0; 10]).is_err());
    assert!(p.read_at(u64::MAX, &mut [0; 10]).is_err());
    // the pieces kept have a limit
    for k in 0..b.len() / PIECE {
        p.read_at((k * PIECE) as u64, &mut [0]).unwrap();
    }
    assert_eq!(p.kept.len(), KEPT);
}

#[test]
fn a_cut_file_keeps_the_bytes_before_the_cut() {
    let b = invented(400_000);
    let mut z = packed(&b);
    z.truncate(z.len() / 2);
    let (mut p, whole) = open(z, b.len() as u64, crate::zip::crc32(&b));
    assert!(!whole && p.size > 100_000 && p.size < 300_000);
    let mut got = vec![0; p.size as usize];
    p.read_at(0, &mut got).unwrap();
    assert!(b.starts_with(&got));
}

#[test]
fn a_file_is_never_longer_than_declared_and_a_wrong_sum_is_told() {
    let b = invented(200_000);
    let (p, whole) = open(packed(&b), 100, crate::zip::crc32(&b));
    assert!(!whole && p.size == 100);
    let (p, whole) = open(packed(&b), b.len() as u64, 1);
    assert!(!whole && p.size == b.len() as u64);
}
