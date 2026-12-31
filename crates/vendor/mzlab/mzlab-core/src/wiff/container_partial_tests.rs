#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)] // a test builds a file by offsets

use super::*;
use crate::readers::Limits;

const END: u32 = 0xFFFF_FFFE;
const NONE: u32 = 0xFFFF_FFFF;

/// A synthetic OLE2 file: sector 0 the FAT, 1 the directory, 2..5 the three sectors of stream `S` (1500 bytes, read by the big-stream chain).
fn file() -> Vec<u8> {
    let mut h = vec![0u8; 512];
    h[..8].copy_from_slice(&[0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1]);
    h[0x1E..0x20].copy_from_slice(&9u16.to_le_bytes());
    h[0x20..0x22].copy_from_slice(&6u16.to_le_bytes());
    h[0x2C..0x30].copy_from_slice(&1u32.to_le_bytes()); // one FAT sector
    h[0x30..0x34].copy_from_slice(&1u32.to_le_bytes()); // directory at sector 1
    h[0x38..0x3C].copy_from_slice(&0u32.to_le_bytes()); // every stream is a big one
    h[0x3C..0x40].copy_from_slice(&END.to_le_bytes());
    h[0x44..0x48].copy_from_slice(&END.to_le_bytes());
    for i in 0..109 {
        let sid = if i == 0 { 0 } else { NONE };
        h[0x4C + 4 * i..0x50 + 4 * i].copy_from_slice(&sid.to_le_bytes());
    }
    let entry = |name: &str, typ: u8, child: u32, start: u32, size: u32| {
        let mut e = [0u8; 128];
        for (i, u) in name.encode_utf16().enumerate() {
            e[2 * i..2 * i + 2].copy_from_slice(&u.to_le_bytes());
        }
        e[0x40..0x42].copy_from_slice(&((name.len() as u16 + 1) * 2).to_le_bytes());
        e[0x42] = typ;
        e[0x44..0x48].copy_from_slice(&NONE.to_le_bytes());
        e[0x48..0x4C].copy_from_slice(&NONE.to_le_bytes());
        e[0x4C..0x50].copy_from_slice(&child.to_le_bytes());
        e[0x74..0x78].copy_from_slice(&start.to_le_bytes());
        e[0x78..0x7C].copy_from_slice(&size.to_le_bytes());
        e
    };
    let mut fat = vec![NONE; 128];
    (fat[0], fat[1], fat[2], fat[3], fat[4]) = (0xFFFF_FFFD, END, 3, 4, END);
    let mut dir = entry("Root Entry", 5, 1, END, 0).to_vec();
    dir.extend(entry("S", 2, NONE, 2, 1500));
    dir.resize(512, 0);
    let mut out = h;
    out.extend(fat.iter().flat_map(|v| v.to_le_bytes()));
    out.extend(dir);
    out.extend((0..1536).map(|i| (i % 251) as u8));
    out
}

fn partial(f: &[u8]) -> Result<Ole> {
    container_partial(
        Box::new(f.to_vec()),
        f.len() as u64,
        "x.wiff",
        &Limits::held(),
    )
}

#[test]
fn a_copy_cut_in_a_stream_opens_and_counts_the_stream_it_lost() {
    let whole = file();
    assert_eq!(partial(&whole).unwrap().lost_streams(), 0);
    for cut in [whole.len() - 512, 512 * 4 + 100, 512 * 4] {
        let cut = cut.min(whole.len());
        let f = &whole[..cut];
        assert_eq!(
            container(f.to_vec(), "x.wiff").err().map(|e| e.key),
            Some("err.file.wiffTruncated"),
            "strict, cut {cut}"
        );
        let o = partial(f).unwrap();
        assert_eq!(o.lost_streams(), 1, "cut {cut}");
        // what the cut leaves is read, the rest is missing
        assert!(o.read("S").unwrap().len() < 1500, "cut {cut}");
    }
}

#[test]
fn a_copy_cut_in_its_fat_or_directory_is_still_refused() {
    let whole = file();
    for cut in [100, 512 + 40, 512 * 2 + 40] {
        assert_eq!(
            partial(&whole[..cut]).err().map(|e| e.key),
            Some("err.file.wiffTruncated"),
            "cut {cut}"
        );
    }
}

#[test]
fn the_loss_of_a_cut_container_is_counted_in_streams_never_in_spectra() {
    use crate::readers::{Losses, STREAMS};
    let l = Losses::of(460, 459, crate::readers::TRUNCATED).in_streams();
    assert_eq!(l.unit, STREAMS);
    assert!(l
        .report(std::path::Path::new("x.wiff"))
        .unwrap()
        .contains("459 of 460 streams of the container"));
    assert!(!l.unit_word().contains("spectra"));
}

/// `file` with a stream long enough to lose more than one sector of 4096 bytes: 40 sectors of 512 bytes.
fn long_file() -> Vec<u8> {
    let mut f = file();
    let u = |f: &mut Vec<u8>, at: usize, v: u32| f[at..at + 4].copy_from_slice(&v.to_le_bytes());
    for k in 2..42 {
        let next = if k == 41 { END } else { k + 1 };
        u(&mut f, 512 + 4 * k as usize, next);
    }
    u(&mut f, 1024 + 128 + 0x78, 40 * 512);
    f.truncate(512 * 3);
    f.extend((0..40 * 512).map(|i| (i % 251) as u8 + 1));
    f
}

#[test]
fn a_copy_whose_end_was_never_written_is_a_copy_cut_there() {
    let whole = long_file();
    assert_eq!(partial(&whole).unwrap().lost_streams(), 0);
    let blank = |at: usize| {
        let mut f = whole.clone();
        f[at..].fill(0);
        f
    };
    // the start of the stream, the directory and the FAT are blank
    let o = partial(&blank(1400)).unwrap();
    assert_eq!((o.lost_streams(), o.byte_len()), (1, whole.len() as u64));
    for at in [700, 520] {
        assert_eq!(
            partial(&blank(at)).err().map(|e| e.key),
            Some("err.file.wiffTruncated"),
            "blank from {at}"
        );
        // the size is what the copy holds, never the size it needs
        let told = partial(&blank(at)).err().unwrap();
        let of = |k: &str| {
            told.params
                .iter()
                .find(|p| p.0 == k)
                .map(|p| p.1.to_string())
        };
        assert_ne!(of("size"), of("needed"), "blank from {at}");
    }
    // the zeros at the end of a stream that has started can be what the detector gave
    assert_eq!(partial(&blank(9000)).unwrap().lost_streams(), 0);
    // no OLE2 file at all
    let mut other = vec![7u8; 600];
    other.resize(9000, 0);
    let key = partial(&other).err().map(|e| e.key);
    assert_eq!(key, Some("err.file.notWiff"));
}

/// The sectors of a stream that grew late can lie before the ones it began with: the zeros at the end of the file are then a hole in the middle of it.
#[test]
fn a_hole_in_the_part_of_a_stream_that_is_always_written_is_a_loss() {
    let mut f = long_file();
    let mut next = |k: usize, v: u32| f[512 + 4 * k..][..4].copy_from_slice(&v.to_le_bytes());
    // 2..=11, 22..=41, 12..=21
    next(11, 22);
    next(41, 12);
    next(21, END);
    let size = 40 * 512;
    let open = |f: &[u8], full: bool| {
        let last = |o: &crate::ole::Ole| {
            let paths = o.paths_list().filter(|_| full);
            paths.map(|p| (p.to_string(), size - 1)).collect()
        };
        let limits = crate::readers::Limits::desktop();
        let src = Box::new(f.to_vec());
        let o = crate::ole::Ole::open_written(src, f.len() as u64, "x", &limits, last).unwrap();
        let path = o.paths_list().next().unwrap().to_string();
        (o.lost_streams(), o.read(&path).unwrap())
    };
    let (lost, all) = open(&f, true);
    assert_eq!((lost, all.len()), (0, size));
    let mut blank = f.clone();
    blank[13_000..].fill(0);
    let (lost, held) = open(&blank, true);
    assert_eq!(lost, 1);
    // the last sector it keeps was written in part
    assert!(held.len() > 10 * 512 && held.len() < size);
    assert!(all.starts_with(&held[..held.len() - 512]));
    // zeros in the last sector only: the end of the stream is in it when the sectors follow each other
    let mut last = long_file();
    let at = last.len() - 300;
    last[at..].fill(0);
    assert_eq!(open(&last, true).0, 1);
    // nobody says that this stream is always written: its zeros can be values
    assert_eq!(open(&blank, false).0, 0);
}

/// Zeros over all its only stream: the directory is whole and lists no sample table, so what is missing to this file is its `.wiff.scan`.
#[test]
fn a_blank_stream_does_not_hide_that_the_partner_is_missing() {
    let mut f = long_file();
    f[1536..].fill(0);
    let o = partial(&f).unwrap();
    assert!(o.cut_short().is_some() && !o.tables_lost());
    assert!(!super::super::embedded::opens_alone(f.clone(), "x.wiff"));
    // the same for a small stream, which is in the mini stream
    let mut small = file();
    let mut u = |at: usize, v: u32| small[at..at + 4].copy_from_slice(&v.to_le_bytes());
    u(0x38, 4096);
    u(0x3C, 2);
    u(0x40, 1);
    u(512 + 8, END);
    u(512 + 12, END);
    u(1024 + 0x74, 3);
    u(1024 + 0x78, 64);
    u(1024 + 128 + 0x74, 0);
    u(1024 + 128 + 0x78, 32);
    small.truncate(1536);
    small.extend(END.to_le_bytes());
    small.resize(2048, 0xFF);
    small.resize(2560, 0);
    let o = partial(&small).unwrap();
    assert!(o.cut_short().is_some() && !o.tables_lost());
    assert!(!super::super::embedded::opens_alone(small, "x.wiff"));
    // without its directory nobody knows what the file listed
    f[700..].fill(0);
    assert!(super::super::embedded::opens_alone(f, "x.wiff"));
}
