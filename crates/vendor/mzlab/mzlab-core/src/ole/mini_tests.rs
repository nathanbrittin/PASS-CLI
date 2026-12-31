#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)] // a test builds a file by offsets

use super::tests::{entry, file, NONE};
use super::*;

/// The mini stream is in the sectors `chain`, of the file sectors 3, 4 and 5; streams `a` (300 bytes of 1) and `b` (300 bytes of 2) lie in its first and second
/// sector. The mini FAT is sector 2, sector 4 is of nobody.
fn with_mini(chain: [u32; 2]) -> Vec<u8> {
    let sized = |name: &str, typ, left, right, child, start: u32, size: u32| {
        let mut e = entry(name, typ, left, right, child);
        e[0x74..0x78].copy_from_slice(&start.to_le_bytes());
        e[0x78..0x7C].copy_from_slice(&size.to_le_bytes());
        e
    };
    let mut f = file(
        9,
        &[
            sized("Root Entry", 5, NONE, NONE, 1, chain[0], 512 + 320),
            sized("a", 2, NONE, 2, NONE, 0, 300),
            sized("b", 2, NONE, NONE, NONE, 8, 300),
        ],
    );
    let fat = |f: &mut Vec<u8>, sid: u32, next: u32| {
        let at = 512 + 4 * sid as usize;
        f[at..at + 4].copy_from_slice(&next.to_le_bytes());
    };
    fat(&mut f, 2, END);
    fat(&mut f, chain[0], chain[1]);
    fat(&mut f, chain[1], END);
    f[0x3C..0x40].copy_from_slice(&2u32.to_le_bytes());
    f.resize(512 * 7, 0);
    for first in [0u32, 8] {
        for k in 0..5 {
            let at = 512 * 3 + 4 * (first + k) as usize;
            let next = if k < 4 { first + k + 1 } else { END };
            f[at..at + 4].copy_from_slice(&next.to_le_bytes());
        }
    }
    for (sid, v) in [(chain[0], 1u8), (chain[1], 2)] {
        let at = 512 * (sid as usize + 1);
        f[at..at + 320].fill(v);
    }
    f
}

fn opened(f: &[u8]) -> Ole {
    Ole::open(f.to_vec(), "x", &Limits::held()).unwrap()
}

/// The mini stream of real files often starts in the last sectors: a copy that lacks them keeps the streams of the sectors it has.
#[test]
fn a_cut_in_the_first_sector_of_the_mini_stream_costs_that_sector_only() {
    let f = with_mini([5, 3]);
    let whole = opened(&f);
    assert_eq!(whole.read("a").unwrap(), [1u8; 300]);
    assert_eq!(whole.read("b").unwrap(), [2u8; 300]);
    assert_eq!((whole.cut_short(), whole.lost_streams()), (None, 0));
    for (missing, left, lost) in [(1, 300, 0), (192, 300, 0), (300, 212, 1), (512, 0, 1)] {
        let o = opened(&f[..f.len() - missing]);
        assert_eq!(o.read("a").unwrap(), vec![1u8; left], "{missing} missing");
        assert_eq!(o.read("b").unwrap(), [2u8; 300], "{missing} missing");
        assert_eq!(o.lost_streams(), lost, "{missing} missing");
        assert_eq!(o.cut_short(), Some(f.len() as u64), "{missing} missing");
    }
}

/// A writer may leave out the padding of the last sector: nothing is missing.
#[test]
fn a_last_sector_without_its_padding_is_not_a_cut() {
    let f = with_mini([3, 5]);
    let o = opened(&f[..f.len() - 192]);
    assert_eq!(o.read("b").unwrap(), [2u8; 300]);
    assert_eq!((o.cut_short(), o.lost_streams()), (None, 0));
    let o = opened(&f[..f.len() - 193]);
    assert_eq!(o.cut_short(), Some(f.len() as u64));
}
