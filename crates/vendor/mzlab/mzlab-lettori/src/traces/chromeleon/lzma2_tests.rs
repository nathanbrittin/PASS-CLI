//! Streams packed by liblzma from invented bytes: `bytes` makes them again.
use super::unpack;

/// Bytes of a random sequence, among copies of those before at every distance.
fn bytes() -> Vec<u8> {
    let mut o: Vec<u8> = Vec::new();
    let mut s = 7u64;
    for _ in 0..300 {
        s = (s * 1_103_515_245 + 12_345) & 0x7fff_ffff;
        let part = |shift: u32| (s >> shift) as usize;
        if o.len() <= 40 || part(16).is_multiple_of(3) {
            o.push((s >> 16) as u8);
            continue;
        }
        let far = if part(20).is_multiple_of(4) {
            20
        } else {
            o.len()
        };
        let long = if part(12).is_multiple_of(50) { 400 } else { 12 };
        let distance = 1 + part(8) % far;
        for _ in 0..1 + part(4) % long {
            o.push(o[o.len() - distance]);
        }
    }
    o
}

/// The usual properties (lc 3, lp 0, pb 2), and lc 0, lp 2, pb 0.
const PACKED: [&str; 2] = [
    "e004e401c65d0036138a8957987299c85f43efb69c95f1959ec327a05d6b3d0f3321b5a2293a551f43207454ee27a026275f62a408a7aee1e1990d3a2c24e0a94abb9702ea33\
     2fc62ce86357d3d223877572fc74103d760ae50755a80f85fe53559cbda72d0600df0ee50572572a96d2d64efada22a245f4c75760167c96d717a32cc0f82af9e8281d9df50a\
     4bcd9198fad90999416a4890003d2221f37af31b911416dfd713990b09d04b1779367be4a8d933179bb75b8f6a44bf5382504fcad18beb4e4e628a43a01cf7b69501280d6a71\
     33fae26093e523813844460aa37f78aa2d4563dfd9c6597c6a8184afaa778976aaeccb3560f7bc2d050eeb2e0f21335c3938d6292b07d7e31c9eeb93864edd43c0f5df7dc205\
     cf6d3a169eb59436044595ae3164c356dc6159353b27a150bb0b7789beff26f3121d89eb380533abe914ff2fcd4d7993c854ad41a76a3bef63141a8a5cae580a2f7067096ad5\
     a1665c961a169980c57b0b05651354f74402c24c5c6478cb6ec3ad3a4463a227e6e83afd29b1960a021e8792f7f92f4434bcb7f0bcaff1737cb19d4b78bd4a686c74413300a5\
     2b2f0fda746c4b1493a11afbff12081e458d37135d86e5b55e0d383765f37d50424dbaabf27371480000",
    "e004e401c41200361427ea6651ccc2e189b8dde6c17e319217c0e5df52fccd006f6de79b077adf2d882cf6b059cc7cd1a4952ad73df49c0d65de10f5114e42570532597e0264\
     c8d9807fb6b8896da42ef65b81ac6fcdb22383c0ab1b897437d3a683e47036625d31744c46e68ff4d21f32cdd3816366ee445e73d87c36ab775d419808c5d509c93976358912\
     c693151cd9c0314ea2f1a41ac5222870b9794a0ed4642923724784cbfa07a5b67ecfef6279610ada8aac2acaf050b63081656a622606c54b810a22c65c5c66bb6e8d0a9522c4\
     7c45d977837ac66afcb384bdbcc88749fc6994a6d4ba7d6ea2baa46b94dc7ae90476d6acd1759462bcd92ad36d0a56205509c53d80e80eca977168a41fb89e048987c5f80fe6\
     8209692bbbde6cb2738c99b2cfe573e6a78cc1790329b33f31097a795145e9759f2fb7935774d36579bc0c9ff7df1c9b9e68702a386f656f225e12d6479a8f7bbb2db3b934ed\
     3d6174fe4287ff638e0067b4a1f786f733bf63736e670255704b3c3d4b0a08adddc86d7fc8908aa4bdafa08646b3595e422ec11e1f88e99b0b24c8ccc0247217e3af619d3473\
     3a2d3d6d3dea68c8153210825add4013a8df7cede3ed681f74ac42914f977a61beef830f42630000",
];

fn packed(k: usize) -> Vec<u8> {
    let digit = |c: u8| (c as char).to_digit(16).unwrap() as u8;
    let pairs = PACKED[k].as_bytes().as_chunks::<2>().0.iter();
    pairs.map(|p| digit(p[0]) << 4 | digit(p[1])).collect()
}

#[test]
fn the_bytes_come_back() {
    let bytes = bytes();
    for k in 0..PACKED.len() {
        assert_eq!(unpack(&packed(k), bytes.len()), (bytes.clone(), true));
    }
}

#[test]
fn chunks_of_every_kind_follow_one_another() {
    let bytes = bytes();
    // two packed chunks that start anew, with stored ones between and after them
    let mut b = packed(0);
    b.pop();
    b.extend([1, 0, 2, 7, 8, 9]);
    b.extend(packed(1));
    b.pop();
    b.extend([2, 0, 0, 5, 0]);
    let all = [&bytes[..], &[7, 8, 9], &bytes, &[5]].concat();
    assert_eq!(unpack(&b, all.len()), (all.clone(), true));
    // more or fewer than were said
    assert_eq!(unpack(&b, 10), (all[..10].to_vec(), false));
    assert_eq!(unpack(&b, all.len() + 1), (all, false));
}

#[test]
fn a_cut_or_damaged_stream_gives_what_comes_before() {
    let (bytes, b) = (bytes(), packed(0));
    let mut most = 0;
    for n in 0..b.len() - 1 {
        // the sizes of the chunk are in its head: what there is of it is read
        let (read, whole) = unpack(&b[..n], bytes.len());
        assert!(!whole && bytes.starts_with(&read), "{n}");
        most = most.max(read.len());
    }
    assert!(most > bytes.len() / 2, "{most}");
    for k in 0..b.len() {
        let mut b = b.clone();
        b[k] ^= 0x55;
        let (read, _) = unpack(&b, bytes.len());
        assert!(read.len() <= bytes.len());
    }
}
