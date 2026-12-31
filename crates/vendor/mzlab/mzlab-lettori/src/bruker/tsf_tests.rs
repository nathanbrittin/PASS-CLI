//! Unit tests of `tsf`: the sizes in front of a block, the lines and the profile of a frame.
use super::*;

#[test]
fn block_past_the_end() {
    let mut b = vec![0u8; 16];
    b[0] = 0xff;
    b[1] = 0xff;
    assert!(read_frame(&mut b.clone(), 16, 0, 1, 1, &Limits::sito()).is_err());
}

/// A zstd frame of one raw block holding `d`.
fn raw_zstd(d: &[u8]) -> Vec<u8> {
    let n = u32::try_from(d.len()).unwrap_or(0);
    let mut z = vec![0x28, 0xb5, 0x2f, 0xfd, 0xa0];
    z.extend(n.to_le_bytes());
    z.extend(((n << 3) | 1).to_le_bytes()[..3].iter());
    z.extend(d);
    z
}

/// A block as the instrument writes it: its whole length (header included), the size of the lines, the lines, the profile.
fn block(lines: &[u8], profile: &[u8]) -> Vec<u8> {
    let mut b = Vec::new();
    b.extend(
        u32::try_from(8 + lines.len() + profile.len())
            .unwrap_or(0)
            .to_le_bytes(),
    );
    b.extend(u32::try_from(lines.len()).unwrap_or(0).to_le_bytes());
    b.extend(lines);
    b.extend(profile);
    b
}

#[test]
fn the_first_size_counts_the_whole_block() {
    let mut lines = Vec::new();
    lines.extend(10.0f64.to_le_bytes());
    lines.extend(20.0f64.to_le_bytes());
    lines.extend(5.0f32.to_le_bytes());
    lines.extend(7.0f32.to_le_bytes());
    let samples: Vec<u8> = [0u32, 0, 9, 0]
        .iter()
        .flat_map(|x| x.to_le_bytes())
        .collect();
    let b = block(&raw_zstd(&lines), &raw_zstd(&samples));
    let dim = b.len() as u64;
    let read = |peaks: u64, dim: u64| {
        read_frame(&mut b.clone(), dim, 0, peaks, 4, &Limits::sito())
            .map(|l| (l.tof, l.int, l.profile))
            .map_err(|e| e.key)
    };
    // a file that ends where the block ends is whole: the lines, or with no peaks the profile in the rest of the block
    assert_eq!(read(2, dim), Ok((vec![10.0, 20.0], vec![5.0, 7.0], false)));
    assert_eq!(
        read(0, dim),
        Ok((vec![1.0, 2.0, 3.0], vec![0.0, 9.0, 0.0], true))
    );
    // one byte short, or a length smaller than header and lines: the block is refused
    assert!(read(2, dim - 1).is_err());
    let mut short = b.clone();
    short[..4].copy_from_slice(&7u32.to_le_bytes());
    assert!(read_frame(&mut short, dim, 0, 2, 4, &Limits::sito()).is_err());
}

#[test]
fn a_profile_keeps_the_zero_on_each_side_of_its_signal() {
    let v: Vec<u8> = [0u32, 0, 5, 0, 0, 0]
        .iter()
        .flat_map(|x| x.to_le_bytes())
        .collect();
    let l = profilo(&raw_zstd(&v), 6, &Limits::sito())
        .map_err(|e| e.key)
        .ok();
    let l = l.map(|l| (l.tof, l.int, l.profile));
    assert_eq!(l, Some((vec![1.0, 2.0, 3.0], vec![0.0, 5.0, 0.0], true)));
}
