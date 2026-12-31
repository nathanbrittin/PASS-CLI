//! The packed vectors: every code, against the packer of the tests.

use super::unpack;

#[path = "../../tests/common_leco/mod.rs"]
mod common_leco;
use common_leco::{pack, Packer};

fn round(v: &[i64]) {
    let mut out = vec![9.0; v.len()];
    unpack(&pack(v), &mut out).unwrap();
    let want: Vec<f64> = v.iter().map(|&x| x as f64).collect();
    assert_eq!(out, want);
}

#[test]
fn a_vector_comes_back_with_its_gaps_and_its_widths() {
    round(&[5]);
    round(&[0, 0, 0]);
    round(&[1, 1, 1, 1, 1, 1, 1, 1, 1, 1]);
    // from few bits to many and back: the codes 9 and 10, once and more
    round(&[
        3,
        4,
        5,
        6,
        7,
        2_000_000_000,
        -2_000_000_000,
        1,
        2,
        3,
        4,
        5,
        6,
        7,
    ]);
    round(&[
        3, 4, 5, 6, 7, 900_000, 900_001, 900_002, 900_003, 900_004, 900_005,
    ]);
    // gaps of 1, of 2 to 16 and longer, at the start, inside and at the end
    let mut v = vec![0; 200];
    for i in [1, 2, 4, 20, 21, 22, 23, 24, 25, 60, 199] {
        v[i] = 100 + i as i64;
    }
    round(&v);
    v.truncate(150);
    round(&v);
}

#[test]
fn codes_that_no_file_has_are_an_error() {
    // two codes without a meaning, a width change that never ends well, and a width below zero
    for (code, n) in [(13, 4), (14, 4), (0x9A, 8), (0, 16)] {
        let mut p = Packer::new();
        p.put(code, n);
        p.put(u64::MAX, 40);
        assert!(unpack(&p.words(), &mut [0.0; 50]).is_err(), "{code}");
    }
    assert!(unpack(&[], &mut [0.0; 5]).is_ok());
}
