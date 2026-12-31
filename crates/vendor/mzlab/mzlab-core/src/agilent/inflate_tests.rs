//! The small DEFLATE decoder against zlib: every level, every kind of block, cut and damaged streams.

use super::inflate;
use flate2::{Compress, Compression, FlushCompress};

fn deflate(s: &[u8], level: u32) -> Vec<u8> {
    let mut out = Vec::with_capacity(2 * s.len() + 1000);
    let mut c = Compress::new(Compression::new(level), false);
    c.compress_vec(s, &mut out, FlushCompress::Finish).unwrap();
    out
}

#[test]
fn every_kind_of_block_gives_back_its_bytes() {
    let mut x = 7u32;
    let mut noise = |n: usize, mask: u32| -> Vec<u8> {
        let mut next = || {
            x = x.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            (x >> 16 & mask) as u8
        };
        (0..n).map(|_| next()).collect()
    };
    let far: Vec<u8> = [noise(33_000, 255), noise(400, 1)].concat();
    let samples = [
        Vec::new(),
        b"a".to_vec(),
        vec![0; 100_000],
        noise(70_000, 255),
        noise(90_000, 7),
        [&far[..], &far[300..], &far[..]].concat(),
        (0..40_000u32).flat_map(|i| (i / 9).to_le_bytes()).collect(),
    ];
    for (k, s) in samples.iter().enumerate() {
        for level in 0..10 {
            let z = deflate(s, level);
            assert_eq!(inflate(&z, s.len()).as_ref(), Some(s), "{k} at {level}");
            assert!(inflate(&z, s.len() + 1).is_none());
            assert!(s.is_empty() || inflate(&z, s.len() - 1).is_none());
            assert!(inflate(&z[..z.len() - 1], s.len()).is_none());
        }
    }
}

#[test]
fn damaged_streams_end_without_a_panic() {
    let s: Vec<u8> = (0..300u32)
        .flat_map(|i| (i * i / 7).to_le_bytes())
        .collect();
    let z = deflate(&s, 6);
    for i in 0..z.len() {
        for bit in [1, 16, 128] {
            let mut z = z.clone();
            z[i] ^= bit;
            let _ = inflate(&z, s.len());
        }
    }
}
