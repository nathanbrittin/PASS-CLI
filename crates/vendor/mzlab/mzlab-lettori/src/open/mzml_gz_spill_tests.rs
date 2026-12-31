//! The temp file of the native gzip inflate: same bytes as the plain data, and none left behind on success, error or a cut stream.

use super::*;
use flate2::write::GzEncoder;
use flate2::Compression;

fn gz(b: &[u8]) -> Vec<u8> {
    let mut e = GzEncoder::new(Vec::new(), Compression::default());
    e.write_all(b).unwrap();
    e.finish().unwrap()
}

fn member(b: Vec<u8>) -> Member {
    Member {
        name: "a.gz".into(),
        dim: b.len() as u64,
        data: Box::new(b),
        sha1: None,
    }
}

fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("mzlab_spill_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn left(d: &Path) -> usize {
    std::fs::read_dir(d).unwrap().count()
}

fn data() -> Vec<u8> {
    (0..300_000u32)
        .flat_map(|i| (i % 251).to_le_bytes())
        .collect()
}

#[test]
fn the_file_holds_the_inflated_bytes_and_goes_with_the_reader() {
    let d = scratch("ok");
    let plain = data();
    let (mut r, n) = inflate_in(member(gz(&plain)), &d).unwrap();
    assert_eq!(n, plain.len() as u64);
    assert_eq!(left(&d), 1);
    let mut back = vec![0u8; plain.len()];
    r.read_at(0, &mut back).unwrap();
    assert_eq!(back, plain);
    drop(r);
    assert_eq!(left(&d), 0);
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn no_file_is_left_after_an_error_or_a_cut_stream() {
    let d = scratch("err");
    let good = gz(&data());
    // nothing inflates
    let e = inflate_in(member(good[..12].to_vec()), &d).err().unwrap();
    assert_eq!(e.key, "err.file.zlib");
    assert_eq!(left(&d), 0);
    // garbage after the header
    let mut bad = good.clone();
    for b in &mut bad[30..60] {
        *b ^= 0xff;
    }
    assert!(inflate_in(member(bad), &d).is_err());
    assert_eq!(left(&d), 0);
    // a cut stream keeps what it inflated, and still cleans up on drop
    let (r, n) = inflate_in(member(good[..good.len() * 3 / 4].to_vec()), &d).unwrap();
    assert!(n > 0 && n < data().len() as u64);
    assert_eq!(left(&d), 1);
    drop(r);
    assert_eq!(left(&d), 0);
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn a_cut_stream_with_a_large_false_size_fits_the_available_space() {
    let d = scratch("cut");
    let plain = b"<spectrum id='1'/>".repeat(1000);
    let mut cut = gz(&plain);
    // The download stops after the CRC, just before ISIZE.
    cut.truncate(cut.len() - 4);
    assert!(u32::from_le_bytes(cut[cut.len() - 4..].try_into().unwrap()) > 1 << 30);
    let (mut r, n) =
        inflate_with_room(member(cut), &d, Some(plain.len() as u64), u64::MAX).unwrap();
    let mut back = vec![0; n as usize];
    r.read_at(0, &mut back).unwrap();
    assert_eq!(back, plain);
    drop(r);
    assert_eq!(left(&d), 0);
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn a_stream_larger_than_the_free_disk_is_an_orderly_refusal() {
    let d = scratch("full");
    let plain = data();
    let e = inflate_with_room(
        member(gz(&plain)),
        &d,
        Some(plain.len() as u64 - 1),
        u64::MAX,
    )
    .err()
    .unwrap();
    assert_eq!(e.key, "err.file.diskFull");
    assert_eq!(left(&d), 0);
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn a_full_disk_during_a_write_removes_the_partial_file() {
    let d = scratch("write");
    let e = write_spill(
        &mut &b"payload"[..],
        create(0, &d).unwrap(),
        None,
        u64::MAX,
        |file, bytes| {
            file.write_all(&bytes[..1])?;
            Err(std::io::ErrorKind::StorageFull.into())
        },
    )
    .err()
    .unwrap();
    assert_eq!(e.key, "err.file.diskFull");
    assert_eq!(left(&d), 0);
    std::fs::remove_dir_all(d).unwrap();
}

#[cfg(any(unix, windows))]
#[test]
fn the_room_is_measured_where_the_folder_will_be() {
    let to = std::env::temp_dir().join("mzlab-no-such-folder/yet");
    assert!(room(&to, 1).is_ok());
    assert!(room(Path::new("not-there-yet"), 1).is_ok());
    let e = room(&to, u64::MAX).unwrap_err();
    assert_eq!(e.key, "err.run.output");
}

#[test]
fn a_stream_far_larger_than_its_file_is_refused_and_leaves_nothing() {
    let d = scratch("huge");
    let plain = data();
    let n = plain.len() as u64;
    let e = inflate_with_room(member(gz(&plain)), &d, None, n - 1)
        .err()
        .unwrap();
    assert_eq!(e.key, "err.file.gzHuge");
    assert_eq!(left(&d), 0);
    let (r, got) = inflate_with_room(member(gz(&plain)), &d, None, n).unwrap();
    assert_eq!(got, n);
    drop(r);
    let e = spill_in(&mut &plain[..], 0, n - 1, &d).err().unwrap();
    assert_eq!(e.key, "err.file.gzHuge");
    assert_eq!(left(&d), 0);
    std::fs::remove_dir_all(d).unwrap();
}
