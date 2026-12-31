//! XZ against streams another encoder wrote (invented text) and streams put together here.
use super::*;

fn run_as(stream: &[u8], piece: usize, size: u64) -> io::Result<Vec<u8>> {
    let (mut at, mut out) = (0, Vec::new());
    let mut next = |b: &mut [u8]| {
        let k = piece.min(b.len()).min(stream.len() - at);
        b[..k].copy_from_slice(&stream[at..at + k]);
        at += k;
        Ok(k)
    };
    unpack(&mut next, size, &mut out).map(|()| out)
}

fn run(stream: &[u8], piece: usize) -> io::Result<Vec<u8>> {
    run_as(stream, piece, 1 << 20)
}

fn bytes(hex: &str) -> Vec<u8> {
    let one = |i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap();
    (0..hex.len()).step_by(2).map(one).collect()
}

/// The usual properties with a CRC-64, and others (one bit of context, two of position) with a SHA-256.
const USUAL: &str = "fd377a585a000004e6d6b4460200210100000000372797d6e0049c00ef5d00399c08cdb015572282043eeec11ed4e4a363e09c491d881ceeed5e009804f237b6e8bffa556f5b\
    0d54cc8b41955df2a5e303bf9f4b0646c9a10d14a5a7018d3987017a4658f955473bdb2ce4b3d83363110c2a68cea3da368de90d5f1185dfb0f5be0eba64b372b12154508e2c\
    e692a3b768315e3e34561b75608e608d890371826cd838eb31b2ff45157ad5fe02417d29d43f28e497ca47d62ddae78dc9ac6ebc933182a0c332b2d8036e167be268eecbf944\
    8a66dd92a7b6ddc46cc84b6d8913ed09d3785c8bb9f501f6476ade95b2c06913a7ad5b09be1fc03fd49ff5937df61160f6b443342c2bb5a733bd2243000050b37a9b54900cc2\
    00018b029d0900005061198db1c467fb020000000004595a";
const OTHER: &str = "fd377a585a00000ae1fb0ca10200210100000000372797d6e0049c010b4000399c090b98be98b8e54b16d4d59de6199c192d5a7295ec4ba4b2bb52f1c77b945447c3699158bd\
    c5755179e207245dfd07c96aefc7487661a6ce6deccccafbd2ea180e6ac53290690b74eaec04fa7bfe989b46bf322d2d38d8f98d25c4c803e25a5d967b87e384606e25070940\
    6cf85979f316fb47c681e60cca07581c50ad3fab04c493780a1aff80b0efd53ad5eba195e096bc60d5763e6b8dde268a9178383ded5bf2ea45cde25aad7edd6e9fd9f090a933\
    5358ec7a6ea5acb4e905319b99060e377201d0d43f2dc059224a80fc3b5c7574c4e81d8657f2f160244c8db2fb8539d478caab2217e469dadc9632c3937aa8b6cc5fbf175059\
    d4638f94dfe9b1067b1fc07f89f8b66e5295000063e80caa1e81a757d652024fb53ec3417316e0e7b05da30005ebb087697cd6480001bf029d090000eb24f212b6e9df1c0200\
    0000000a595a";
/// 200,000 equal bytes, without a checksum.
const ALIKE: &str = "fd377a585a000000ff12d9410200210100000000372797d6e30d3f00615d0020effbbffea3b15ee5f83fb2aa2655f868704170150f8dfd1e4c1b8a42b719f4691871ae66238a8a4d2fa30dd97fa6e38c231153e05918c5758ae277f8b6947f0c6ac0de744964e2e95c53b204d8f7440cab5f0d6d46e9e5c37688b77f3fe7f30000000000000175c09a0c0000d05848aaa8000afc020000000000595a";
/// Three bytes behind the filter for programs, and with a dictionary of 512 MiB.
const FILTERED: &str = "fd377a585a000004e6d6b4460201040021010000da33ad0301000261626300002776271a4a09d82c00011b030b2fb9101fb6f37d010000000004595a";
const GREEDY: &str = "fd377a585a000004e6d6b44602002101220000008240acdc01000261626300002776271a4a09d82c00011b030b2fb9101fb6f37d010000000004595a";

fn text() -> Vec<u8> {
    let line = |i| format!("spectrum {i} peak {}\n", i * i % 97);
    (0..60).map(line).collect::<String>().into_bytes()
}

#[test]
fn a_text_comes_back_whatever_the_properties_and_the_pieces() {
    for piece in [1, 7, 1 << 20] {
        assert!(run(&bytes(USUAL), piece).unwrap() == text(), "{piece}");
        assert!(run(&bytes(OTHER), piece).unwrap() == text(), "{piece}");
    }
    assert!(run(&bytes(ALIKE), 64).unwrap() == vec![b'A'; 200_000]);
}

/// A stream whose one block holds these chunks, with a dictionary of 4 KiB and no checksum.
fn of_chunks(chunks: &[u8]) -> Vec<u8> {
    let mut b = bytes(ALIKE)[..12].to_vec();
    let head = [2, 0, 0x21, 1, 0, 0, 0, 0];
    b.extend(head);
    b.extend(crc32(&head).to_le_bytes());
    b.extend(chunks);
    b.resize(b.len().next_multiple_of(4), 0);
    b.push(0);
    b
}

#[test]
fn chunks_that_were_not_packed_are_copied_and_a_second_block_starts_anew() {
    let plain = |kind: u8, b: &[u8]| {
        let n = (b.len() - 1) as u16;
        [&[kind][..], &n.to_be_bytes(), b].concat()
    };
    let long: Vec<u8> = (0..9_000u32).map(|i| (i * i / 251) as u8).collect();
    let mut stream = of_chunks(&[plain(1, b"mz "), plain(2, &long), vec![0]].concat());
    assert_eq!(run(&stream, 50).unwrap(), [b"mz ", &long[..]].concat());
    // another block takes the place of the index
    stream.pop();
    stream.extend(&bytes(ALIKE)[12..]);
    let got = run(&stream, 50).unwrap();
    assert_eq!(got.len(), 209_003);
    assert!(got[9_003..].iter().all(|&b| b == b'A'));
    for (chunks, why) in [
        (plain(2, b"x"), "leans on nothing"),
        (plain(3, b"x"), "unknown kind"),
        (
            [plain(1, b"x"), vec![0x80, 0, 0, 0, 9]].concat(),
            "no properties",
        ),
    ] {
        assert!(run(&of_chunks(&chunks), 50).is_err(), "{why}");
    }
}

#[test]
fn another_filter_and_a_dictionary_over_the_limit_are_told_apart_from_damage() {
    let refused = |hex| run(&bytes(hex), 64).unwrap_err();
    let (filtered, greedy) = (refused(FILTERED), refused(GREEDY));
    assert_eq!(filtered.kind(), ErrorKind::Unsupported);
    assert_eq!(greedy.kind(), ErrorKind::Unsupported);
    assert_eq!(greedy.to_string(), "XZ dictionary of 512 MiB");
}

/// The size in the archive bounds what is set aside. A stream that goes on past it is stopped by the caller, which counts the bytes.
#[test]
fn a_size_smaller_than_the_dictionary_is_enough() {
    let stream = bytes(ALIKE);
    assert!(run_as(&stream, 64, 0).unwrap() == vec![b'A'; 200_000]);
}

#[test]
fn a_damaged_stream_is_an_error_and_never_a_panic() {
    for hex in [USUAL, OTHER] {
        let whole = bytes(hex);
        // the index after the block is not read
        let index = 28 + 8;
        for cut in 0..whole.len() - index {
            assert!(run(&whole[..cut], 64).is_err(), "cut at {cut}");
        }
        for i in 0..whole.len() {
            for bit in 0..8 {
                let mut b = whole.clone();
                b[i] ^= 1 << bit;
                let _ = run(&b, 64);
            }
        }
    }
}
