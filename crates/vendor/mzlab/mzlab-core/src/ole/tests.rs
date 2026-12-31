#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)] // a test builds files by offsets and fails by panicking

use super::*;
use crate::readers::Limits;

pub(super) const NONE: u32 = 0xFFFF_FFFF;

/// One directory entry: name, type (5 root, 1 storage, 2 stream), left, right and child.
pub(super) fn entry(name: &str, typ: u8, left: u32, right: u32, child: u32) -> [u8; 128] {
    let mut e = [0u8; 128];
    let units: Vec<u16> = name.encode_utf16().collect();
    for (i, u) in units.iter().enumerate() {
        e[2 * i..2 * i + 2].copy_from_slice(&u.to_le_bytes());
    }
    e[0x40..0x42].copy_from_slice(&((units.len() as u16 + 1) * 2).to_le_bytes());
    e[0x42] = typ;
    e[0x44..0x48].copy_from_slice(&left.to_le_bytes());
    e[0x48..0x4C].copy_from_slice(&right.to_le_bytes());
    e[0x4C..0x50].copy_from_slice(&child.to_le_bytes());
    e[0x74..0x78].copy_from_slice(&END.to_le_bytes());
    e
}

/// A file with the FAT sectors first and then the directory, as many sectors as the entries need.
pub(super) fn file(shift: u16, entries: &[[u8; 128]]) -> Vec<u8> {
    let ss = 1usize << shift;
    let per = ss / 128;
    let dirs = entries.len().div_ceil(per);
    let mut fats = 1;
    while fats * (ss / 4) < fats + dirs {
        fats += 1;
    }
    let mut h = vec![0u8; 512.max(ss)];
    h[..8].copy_from_slice(&[0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1]);
    h[0x1E..0x20].copy_from_slice(&shift.to_le_bytes());
    h[0x20..0x22].copy_from_slice(&6u16.to_le_bytes());
    h[0x2C..0x30].copy_from_slice(&(fats as u32).to_le_bytes());
    h[0x30..0x34].copy_from_slice(&(fats as u32).to_le_bytes());
    h[0x38..0x3C].copy_from_slice(&4096u32.to_le_bytes());
    h[0x3C..0x40].copy_from_slice(&END.to_le_bytes());
    h[0x44..0x48].copy_from_slice(&END.to_le_bytes());
    for i in 0..109 {
        let sid = if i < fats { i as u32 } else { NONE };
        h[0x4C + 4 * i..0x50 + 4 * i].copy_from_slice(&sid.to_le_bytes());
    }
    let mut fat = vec![NONE; fats * ss / 4];
    fat[..fats].fill(0xFFFF_FFFD);
    for d in 0..dirs {
        fat[fats + d] = if d + 1 < dirs {
            (fats + d + 1) as u32
        } else {
            END
        };
    }
    let mut out = h;
    out.extend(fat.iter().flat_map(|v| v.to_le_bytes()));
    let mut dir: Vec<u8> = entries.iter().flatten().copied().collect();
    dir.resize(dirs * ss, 0);
    out.extend(dir);
    out
}

#[test]
fn a_small_file_lists_its_streams_in_tree_order() {
    let f = file(
        9,
        &[
            entry("Root Entry", 5, NONE, NONE, 1),
            entry("Sub", 1, NONE, NONE, 2),
            entry("a", 2, NONE, 3, NONE),
            entry("b", 2, NONE, NONE, NONE),
        ],
    );
    let o = Ole::open(f, "x", &Limits::held()).unwrap();
    assert_eq!(o.paths_list().collect::<Vec<_>>(), ["Sub/a", "Sub/b"]);
    assert!(o.has("Sub/b") && !o.has("a"));
}

#[test]
fn a_sector_size_the_standard_does_not_allow_is_refused() {
    let mut f = file(9, &[entry("Root Entry", 5, NONE, NONE, NONE)]);
    f[0x1E..0x20].copy_from_slice(&1u16.to_le_bytes()); // 2-byte sectors: `ss / 4 - 1` would go below zero
    assert!(Ole::open(f.clone(), "x", &Limits::held()).is_err());
    f[0x1E..0x20].copy_from_slice(&24u16.to_le_bytes());
    assert!(Ole::open(f, "x", &Limits::held()).is_err());
}

#[test]
fn a_difat_chain_that_points_to_itself_ends() {
    let mut f = file(9, &[entry("Root Entry", 5, NONE, NONE, NONE)]);
    // the first DIFAT sector is sector 1 (the directory) and its last word points to itself: 4 billion turns of 127 entries before
    f[0x44..0x48].copy_from_slice(&1u32.to_le_bytes());
    f[0x48..0x4C].copy_from_slice(&u32::MAX.to_le_bytes());
    let at = 512 * 2 + 512 - 4;
    f[at..at + 4].copy_from_slice(&1u32.to_le_bytes());
    assert!(Ole::open(f, "x", &Limits::held()).is_ok());
}

#[test]
fn a_directory_that_is_one_long_chain_or_a_loop_is_walked_without_recursion() {
    // 40 000 entries, each the left child of the one before: a recursive walk needs 40 000 frames
    let n = 40_000u32;
    let mut e = vec![entry("Root Entry", 5, NONE, NONE, 1)];
    for i in 1..n {
        let left = if i + 1 < n { i + 1 } else { NONE };
        e.push(entry(&format!("s{i}"), 2, left, NONE, NONE));
    }
    let o = Ole::open(file(12, &e), "x", &Limits::held()).unwrap();
    assert_eq!(o.paths_list().count(), (n - 1) as usize);
    assert_eq!(o.paths_list().next(), Some(format!("s{}", n - 1).as_str())); // in order: the deepest left child first
                                                                             // a loop: entry 2 has entry 1 as its right child
    let looped = file(
        9,
        &[
            entry("Root Entry", 5, NONE, NONE, 1),
            entry("a", 2, NONE, 2, NONE),
            entry("b", 2, NONE, 1, NONE),
        ],
    );
    assert_eq!(
        Ole::open(looped, "x", &Limits::held())
            .unwrap()
            .paths_list()
            .collect::<Vec<_>>(),
        ["a", "b"]
    );
}

#[test]
fn sector_numbers_at_the_top_of_the_range_read_nothing() {
    let mut big = entry("big", 2, NONE, NONE, NONE);
    big[0x74..0x78].copy_from_slice(&0xFFFF_FFFDu32.to_le_bytes());
    big[0x78..0x7C].copy_from_slice(&0x10000u32.to_le_bytes());
    let o = Ole::open(
        file(9, &[entry("Root Entry", 5, NONE, NONE, 1), big]),
        "x",
        &Limits::held(),
    )
    .unwrap();
    assert_eq!(o.read("big"), Some(vec![]));
    // `sector` alone, whatever its caller checks: `sid + 1` must not wrap to sector 0 on a 32-bit target
    assert!(o.sector(u32::MAX).is_empty() && o.sector(0xFFFF_FFFE).is_empty());
}

/// Storages nested `n` deep, each the only child of the one above, and a stream at the bottom.
fn nested(n: u32) -> Vec<u8> {
    let mut e = vec![entry("Root Entry", 5, NONE, NONE, 1)];
    for i in 1..n {
        e.push(entry(&format!("d{i}"), 1, NONE, NONE, i + 1));
    }
    e.push(entry("s", 2, NONE, NONE, NONE));
    file(12, &e)
}

#[test]
fn storages_nested_past_the_depth_limit_are_refused_not_walked() {
    // each level copied the path above it: 30 000 levels (a 3.8 MB file) cost 450 million copied names and the memory of the machine
    let t = std::time::Instant::now();
    let e = Ole::open(nested(30_000), "x", &Limits::held())
        .err()
        .unwrap();
    assert_eq!(e.key, "err.dam.unreadable");
    assert!(t.elapsed().as_secs() < 5, "{:?}", t.elapsed());
    // the limit itself is a valid file
    let o = Ole::open(
        nested(Limits::held().profondita as u32),
        "x",
        &Limits::held(),
    )
    .unwrap();
    assert_eq!(o.paths_list().count(), 1);
}

#[test]
fn a_file_past_the_byte_limit_is_a_fixed_limit_and_a_directory_past_the_entries_a_memory_error() {
    let f = file(9, &[entry("Root Entry", 5, NONE, NONE, NONE)]);
    let small = Limits {
        byte: 100,
        ..Limits::held()
    };
    assert_eq!(
        Ole::open(f.clone(), "x", &small).err().unwrap().key,
        "error.fixedLimit"
    );
    let few = Limits {
        entries: 1,
        ..Limits::held()
    };
    assert_eq!(
        Ole::open(f, "x", &few).err().unwrap().key,
        "error.memoryBudget"
    );
}

#[test]
fn a_mini_fat_that_loops_reads_no_more_than_the_stream_size() {
    // root entry with a ministream of one sector (sector `fats + 1`), a mini FAT (sector `fats + 2`) of 128 entries that all point to mini sector 0,
    // and a stream of 100 bytes in the ministream: the chain loops on mini sector 0 and used to copy 64 bytes per mini FAT entry
    let mut root = entry("Root Entry", 5, NONE, NONE, 1);
    let mut s = entry("s", 2, NONE, NONE, NONE);
    s[0x74..0x78].copy_from_slice(&0u32.to_le_bytes());
    s[0x78..0x7C].copy_from_slice(&100u32.to_le_bytes());
    let mut f = file(9, &[root, s]);
    let fats = u32::from_le_bytes(f[0x2C..0x30].try_into().unwrap()) as usize;
    let (ms, mf) = (fats as u32 + 1, fats as u32 + 2);
    root[0x74..0x78].copy_from_slice(&ms.to_le_bytes());
    root[0x78..0x7C].copy_from_slice(&512u32.to_le_bytes());
    let dir_at = 512 * (1 + fats);
    f[dir_at..dir_at + 128].copy_from_slice(&root);
    f[0x3C..0x40].copy_from_slice(&mf.to_le_bytes());
    let fat_at = |sid: u32| 512 + 4 * sid as usize;
    f[fat_at(ms)..fat_at(ms) + 4].copy_from_slice(&END.to_le_bytes());
    f[fat_at(mf)..fat_at(mf) + 4].copy_from_slice(&END.to_le_bytes());
    f.extend(vec![7u8; 512]);
    f.extend(vec![0u8; 512]);
    let o = Ole::open(f, "x", &Limits::held()).unwrap();
    let b = o.read("s").unwrap();
    assert_eq!(b, vec![7u8; 100]);
    assert!(
        b.capacity() < 100 + 2 * 64,
        "the chain was followed past the size: {}",
        b.capacity()
    );
}

/// A synthetic large container: `n_fat` FAT sectors (more than the 109 of the header means DIFAT sectors), laid out as DIFAT sectors, the one directory
/// sector, then the FAT sectors, so that the FAT sectors the DIFAT lists are the last ones in the file.
fn large(n_fat: usize) -> Vec<u8> {
    let ss = 512;
    let n_dif = n_fat.saturating_sub(109).div_ceil(127);
    let (dir, fat0) = (n_dif, n_dif + 1);
    let mut h = vec![0u8; 512];
    h[..8].copy_from_slice(&[0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1]);
    h[0x1E..0x20].copy_from_slice(&9u16.to_le_bytes());
    h[0x20..0x22].copy_from_slice(&6u16.to_le_bytes());
    h[0x2C..0x30].copy_from_slice(&(n_fat as u32).to_le_bytes());
    h[0x30..0x34].copy_from_slice(&(dir as u32).to_le_bytes());
    h[0x38..0x3C].copy_from_slice(&4096u32.to_le_bytes());
    h[0x3C..0x40].copy_from_slice(&END.to_le_bytes());
    let dif0 = if n_dif > 0 { 0 } else { END };
    h[0x44..0x48].copy_from_slice(&dif0.to_le_bytes());
    h[0x48..0x4C].copy_from_slice(&(n_dif as u32).to_le_bytes());
    let fat_sid = |j: usize| (fat0 + j) as u32;
    for i in 0..109 {
        let sid = if i < n_fat { fat_sid(i) } else { NONE };
        h[0x4C + 4 * i..0x50 + 4 * i].copy_from_slice(&sid.to_le_bytes());
    }
    let mut out = h;
    for d in 0..n_dif {
        for k in 0..127 {
            let j = 109 + 127 * d + k;
            let sid = if j < n_fat { fat_sid(j) } else { NONE };
            out.extend(sid.to_le_bytes());
        }
        let next = if d + 1 < n_dif { (d + 1) as u32 } else { END };
        out.extend(next.to_le_bytes());
    }
    let mut root = entry("Root Entry", 5, NONE, NONE, NONE);
    root[0x74..0x78].copy_from_slice(&END.to_le_bytes());
    let mut d: Vec<u8> = root.to_vec();
    d.resize(ss, 0);
    out.extend(d);
    let used = fat0 + n_fat;
    let mut fat = vec![NONE; n_fat * ss / 4];
    fat[..n_dif].fill(0xFFFF_FFFC);
    fat[dir] = END;
    fat[fat0..used].fill(0xFFFF_FFFD);
    out.extend(fat.iter().flat_map(|v| v.to_le_bytes()));
    out
}

fn wiff_key(f: &[u8]) -> &'static str {
    match crate::wiff::container(f.to_vec(), "x.wiff") {
        Ok(_) => "ok",
        Err(e) => e.key,
    }
}

#[test]
fn a_large_file_opens_whole_and_is_told_cut_at_every_length() {
    let f = large(130); // 21 FAT sectors listed by one DIFAT sector
    assert_eq!(wiff_key(&f), "ok");
    // no length may panic; the magic is checked first, the rest is a cut file
    // every 7th length, and the bytes around each sector boundary, where a cut changes what is missing
    for cut in
        (0..f.len()).filter(|c| c % 7 == 0 || matches!(c % 512, 0 | 1 | 4 | 508 | 511) || *c < 600)
    {
        let key = wiff_key(&f[..cut]);
        let want = if cut < 8 {
            "err.file.notWiff"
        } else {
            "err.file.wiffTruncated"
        };
        assert_eq!(key, want, "cut at {cut} of {}", f.len());
        // read at offsets, the DIFAT sectors past the header count too: the length asked for is never one the copy already has
        let need = Ole::header_cut_at(&mut f[..cut].to_vec(), cut as u64);
        assert_eq!(need, Ole::header_cut(&f[..cut]), "cut at {cut}");
        assert!(
            need.is_none_or(|n| n > cut as u64),
            "cut at {cut}: {need:?}"
        );
    }
}

#[test]
fn the_named_cut_points_of_a_large_file_are_told_cut() {
    let f = large(130);
    let at = |s: usize| 512 * (s + 1); // start of sector s
    for (what, cut) in [
        ("inside the header", 300),
        ("inside the first DIFAT sector", at(0) + 100),
        ("inside the directory", at(1) + 10),
        (
            "inside the FAT sectors listed by the header",
            at(2 + 50) + 7,
        ),
        (
            "inside the FAT sectors listed by the DIFAT",
            at(2 + 120) + 7,
        ),
        ("inside the last FAT sector", f.len() - 1),
    ] {
        assert_eq!(wiff_key(&f[..cut]), "err.file.wiffTruncated", "{what}");
    }
    // a wrong magic is the only way to «not a .wiff»
    let mut g = f;
    g[0] = 0;
    assert_eq!(wiff_key(&g), "err.file.notWiff");
}

#[test]
fn a_file_of_less_than_a_header_with_the_magic_is_cut_not_foreign() {
    let f = large(3);
    for n in 8..76 {
        assert_eq!(wiff_key(&f[..n]), "err.file.wiffTruncated", "{n} bytes");
    }
    assert_eq!(wiff_key(&f[..7]), "err.file.notWiff");
}

#[test]
fn a_hostile_difat_gives_a_clean_error_without_spinning_or_growing() {
    let mut f = large(130);
    let n = f.len();
    // the DIFAT sector (sector 0) points to itself, and the header claims four billion of them
    f[0x44..0x48].copy_from_slice(&0u32.to_le_bytes());
    f[0x48..0x4C].copy_from_slice(&u32::MAX.to_le_bytes());
    f[512 + 508..512 + 512].copy_from_slice(&0u32.to_le_bytes());
    let k = wiff_key(&f);
    assert!(
        k == "ok" || k == "err.file.wiffTruncated" || k == "err.file.notWiff",
        "{k}"
    );
    // a FAT count and a DIFAT start that point far past the file
    f[0x2C..0x30].copy_from_slice(&u32::MAX.to_le_bytes());
    f[0x44..0x48].copy_from_slice(&0x7FFF_0000u32.to_le_bytes());
    assert_eq!(wiff_key(&f), "err.file.wiffTruncated");
    // every prefix of the hostile file is also free of panics
    for cut in (0..n).step_by(7) {
        let _ = wiff_key(&f[..cut]);
    }
}

fn parsed(f: Vec<u8>) -> Ole {
    Ole::open(f, "a.wiff", &Limits::sito()).unwrap()
}

/// Where the entry of `name` starts in the file.
fn position(f: &[u8], name: &str) -> usize {
    let name: Vec<u8> = name.encode_utf16().flat_map(u16::to_le_bytes).collect();
    f.windows(name.len()).position(|w| w == name).unwrap()
}

/// The same name wherever the length field of the entry points: a damaged length would hide the storage and all under it.
#[test]
fn a_damaged_name_length_does_not_hide_an_entry() {
    let whole = file(
        9,
        &[
            entry("Root Entry", 5, NONE, NONE, 1),
            entry("DeviceMethod0", 1, NONE, NONE, 2),
            entry("MassSpec", 2, NONE, NONE, NONE),
        ],
    );
    let at = position(&whole, "DeviceMethod0");
    for length in [0u8, 1, 4, 255] {
        let mut f = whole.clone();
        f[at + 0x40] = length;
        let ole = parsed(f);
        assert!(ole.paths_list().any(|p| p == "DeviceMethod0/MassSpec"));
        assert_eq!(ole.damaged_entries(), 0);
    }
}

#[test]
fn entries_that_damage_puts_out_of_reach_are_counted() {
    let whole = file(
        9,
        &[
            entry("Root Entry", 5, NONE, NONE, 1),
            entry("Method", 1, NONE, 3, 2),
            entry("MassSpec", 2, NONE, NONE, NONE),
            entry("Sample", 2, NONE, NONE, NONE),
        ],
    );
    let damaged = |name: &str, byte: usize, value: u8| {
        let mut f = whole.clone();
        let at = position(&f, name);
        f[at + byte] = value;
        parsed(f).damaged_entries()
    };
    assert_eq!(parsed(whole.clone()).damaged_entries(), 0);
    // the child of the storage points nowhere, a letter of the name is no longer one, the type is one that does not exist
    assert_eq!(damaged("Method", 0x4F, 0xFF), 1);
    assert_eq!(damaged("Method", 1, 0x21), 1);
    assert_eq!(damaged("Sample", 0x42, 9), 1);
}

/// `chain_bytes` as it is written in the format: one sector after another, up to the first one that the file does not hold whole.
fn by_sector(o: &Ole, start: u32, cap: usize) -> Vec<u8> {
    let (mut out, mut sid, mut seen) = (Vec::new(), start, 0);
    while sid < END && out.len() < cap && seen <= o.fat.len().min(o.len() / o.ss) {
        out.extend(o.sector(sid));
        if (sid as usize + 2) * o.ss > o.len() {
            break;
        }
        sid = o.fat.get(sid as usize).copied().unwrap_or(END);
        seen += 1;
    }
    out
}

/// A file with a stretch of it that does not read.
struct Scratched(Vec<u8>, std::ops::Range<u64>);
impl ReadAt for Scratched {
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
        if off < self.1.end && self.1.start < off + buf.len() as u64 {
            return Err(bad());
        }
        self.0.read_at(off, buf)
    }
}

#[test]
fn a_chain_read_in_runs_gives_the_bytes_of_its_sectors() {
    // 64 sectors of data with a chain that runs, jumps back and forth, loops, or leaves the file
    let mut f = file(9, &[entry("Root Entry", 5, NONE, NONE, NONE)]);
    let data = (f.len() / 512 - 1) as u32;
    f.extend((0..64 * 512u32).map(|i| (i * 7 + i / 512) as u8));
    let chains: [&[u32]; 6] = [
        &[0, 1, 2, 3, 4, 5],
        &[0, 1, 2, 9, 10, 11, 3, 4, 50],
        &[5, 4, 3, 2],
        &[0, 1, 2, 0],
        &[60, 61, 62, 63, 64, 65, 7, 8],
        &[63, 90, 91, 2, 3],
    ];
    for chain in chains {
        for (cut, scratch) in [(0, 0..0), (700, 0..0), (0, 2100..2101)] {
            let mut b = f.clone();
            b.truncate(f.len() - cut);
            let from = u64::from(data + 1) * 512;
            let (len, scratch) = (b.len() as u64, from + scratch.start..from + scratch.end);
            let src = Box::new(Scratched(b, scratch));
            let mut o = Ole::open_at(src, len, "x", &Limits::held()).unwrap();
            for w in chain.windows(2) {
                o.fat[(data + w[0]) as usize] = data + w[1];
            }
            for cap in [0, 1, 512, 513, 1500, 4000, usize::MAX] {
                let start = data + chain[0];
                assert!(
                    o.chain_bytes(start, cap) == by_sector(&o, start, cap),
                    "{chain:?}, cut {cut}, {cap} bytes"
                );
            }
        }
    }
}
