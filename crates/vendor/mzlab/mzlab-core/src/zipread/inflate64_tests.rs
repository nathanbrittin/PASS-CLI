//! Deflate64 against streams another encoder wrote (invented text) and streams put together here for what only this method has.
use super::*;

fn run(stream: &[u8], piece: usize) -> io::Result<Vec<u8>> {
    let (mut at, mut out) = (0, Vec::new());
    let mut next = |b: &mut [u8]| {
        let k = piece.min(b.len()).min(stream.len() - at);
        b[..k].copy_from_slice(&stream[at..at + k]);
        at += k;
        Ok(k)
    };
    inflate(&mut next, &mut out).map(|()| out)
}

/// Writes bits from the low end, codes from their first bit.
#[derive(Default)]
struct Out {
    bytes: Vec<u8>,
    n: u32,
}
impl Out {
    fn bits(&mut self, v: u32, k: u32) -> &mut Self {
        for i in 0..k {
            if self.n.is_multiple_of(8) {
                self.bytes.push(0);
            }
            *self.bytes.last_mut().unwrap() |= ((v >> i & 1) as u8) << (self.n % 8);
            self.n += 1;
        }
        self
    }
    fn code(&mut self, v: u32, k: u32) -> &mut Self {
        self.bits(v.reverse_bits() >> (32 - k), k)
    }
}

const TEXT: &str = "05c1c18dc4400804c03f517408678fedb5c341a85f08093190ff55eda4754de00f4975fcc94e5ad7040e24d571c84e5ad7044e24d571c94e5ad7041692eaf86427ad6b021792\
    ea381ed949eb9ac08da43ace5b76d2ba26f020a98ef5c84e5ad7047e48aae3fa6427ad6b022f92ea782ed949eb9ac087a43ade4376d2ba2670fc21a98e253b695d13380e24d5\
    715eb293d63581e344521dd74f76d2ba26702c24d5f13b6527ad6b02c785a43a4ed949eb9ac07123a98e75c84e5ad7048e0749753ca7eca4754de0f821a98eef969db4ae091c\
    2f92ea584b76d2ba26707c48aae3f7273b695d1338ff9054c771ca4e5ad704ce034975dc4b76d2ba26709e48aae37b6427ad6b02e742521dd7253b695d13382f24d5f11db293\
    d63581f346521dd7929db4ae099c0f92eaf82ed949eb9ac0f943521df79feca4754de07c9154c72b3b695d13383f24d5f1dcb293d63581f587a43ace9feca4754d601d48aae3\
    7d6527ad6b02eb44521df7253b695d13580b49759ca7eca4754d605d48aae3fd6427ad6b02eb46521dcf213b695d13580f92ea58b7eca4754d60fd9054c771c84e5ad704d68b\
    a43ade4776d2ba26b03e24d5f13cb293d63581eb0f49755cafeca4754de03a9054c73a6527ad6b02d789a43a8e5776d2ba26702d24d5f1c84e5ad704ae0b49757c4b76d2ba26\
    70dd48aae3bd6527ad6b02d783a43a7e9feca4754de0fa21a98edf2d3b695d13b85e24d5f15bb293d63581eb43521dbf253b695d13b8ff9054c7ef969db4ae09dc0792eaf87d\
    b293d63581fb44521def2d3b695d13b81792eaf896eca4754de0be9054c7233b695d13b86f24d571bcb293d63581fb41521deb949db4ae09dc3f24d571bdb293d63581fb4552\
    1dcf233b695d13b83f24d5f13ef20f";

fn bytes(hex: &str) -> Vec<u8> {
    let one = |i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap();
    (0..hex.len()).step_by(2).map(one).collect()
}

#[test]
fn a_text_with_its_own_codes_comes_back_whatever_the_pieces() {
    let mut want = String::new();
    for i in 0..60 {
        want += &format!("spectrum {i} peak {}\n", i * i % 97);
    }
    for piece in [1, 7, 1 << 20] {
        assert_eq!(run(&bytes(TEXT), piece).unwrap(), want.as_bytes());
    }
    // the last length code carries 16 bits here: 200,000 equal bytes in four matches
    let run_of_a = bytes("73741cbdff07a3f7ffc071f4fe1f388e2e350000");
    assert_eq!(run(&run_of_a, 3).unwrap(), vec![b'A'; 200_000]);
}

/// A stored block of 60,000 bytes, then a match of `length` bytes at `distance` with the fixed codes.
fn far(length: u32, distance: u32) -> (Vec<u8>, Vec<u8>) {
    let block: Vec<u8> = (0..60_000u32).map(|i| (i * i / 251) as u8).collect();
    let mut o = Out::default();
    o.bits(0, 3)
        .bits(0, 5)
        .bits(60_000, 16)
        .bits(!60_000 & 0xFFFF, 16);
    for &b in &block {
        o.bits(b.into(), 8);
    }
    o.bits(1, 1).bits(1, 2);
    o.code(0b1100_0101, 8).bits(length - 3, 16);
    o.code(31, 5).bits(distance - 49_153, 14);
    o.code(0, 7);
    (block, o.bytes)
}

#[test]
fn a_match_reaches_back_64_kib_and_is_as_long() {
    let (block, stream) = far(65_538, 59_999);
    let got = run(&stream, 4096).unwrap();
    assert_eq!(got.len(), 125_538);
    assert_eq!(got[..60_000], block[..]);
    assert!((60_000..got.len()).all(|i| got[i] == got[i - 59_999]));
}

#[test]
fn a_damaged_stream_is_an_error_and_never_a_panic() {
    assert!(run(&far(10, 60_001).1, 4096).is_err(), "before the start");
    let whole = bytes(TEXT);
    for cut in 0..whole.len() - 1 {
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
