//! LZW as TIFF 6.0 writes it (section 13): codes from the high bit down, 9 to 12 bits wide, a clear code first and the end code last.
//! The widths change one code before the table is full, as every reader expects.

const CLEAR: u32 = 256;
const END: u32 = 257;
const FIRST: u32 = 258;
/// The table starts again here: code 4095 is never written.
const FULL: u32 = 4094;
/// Slots of the hash table, a power of two well above the 4094 codes.
const SLOTS: usize = 1 << 13;
const FREE: u32 = u32::MAX;

/// One strip at a time. The table is kept between strips, so a figure allocates it once.
pub(super) struct Encoder {
    /// `prefix << 8 | byte` and the code of that string.
    slots: Vec<(u32, u32)>,
    next: u32,
    width: u32,
    bits: u64,
    held: u32,
}

impl Encoder {
    pub(super) fn new() -> Self {
        Self {
            slots: vec![(FREE, 0); SLOTS],
            next: FIRST,
            width: 9,
            bits: 0,
            held: 0,
        }
    }

    /// Replaces `out` with the compressed strip.
    pub(super) fn strip(&mut self, mut bytes: impl Iterator<Item = u8>, out: &mut Vec<u8>) {
        out.clear();
        self.clear();
        self.put(CLEAR, out);
        if let Some(first) = bytes.next() {
            let mut prefix = u32::from(first);
            for byte in bytes {
                let key = prefix << 8 | u32::from(byte);
                let slot = self.slot(key);
                if self.slots[slot].0 == key {
                    prefix = self.slots[slot].1;
                    continue;
                }
                self.put(prefix, out);
                self.slots[slot] = (key, self.next);
                self.added(out);
                prefix = u32::from(byte);
            }
            self.put(prefix, out);
            // The reader adds a string after this code too: the end code may be one bit wider.
            self.added(out);
        }
        self.put(END, out);
        if self.held > 0 {
            out.push((self.bits << (8 - self.held)) as u8);
        }
        (self.bits, self.held) = (0, 0);
    }

    fn clear(&mut self) {
        self.slots.fill((FREE, 0));
        (self.next, self.width) = (FIRST, 9);
    }

    /// Where `key` is, or the free slot where it goes.
    fn slot(&self, key: u32) -> usize {
        let mut i = (key.wrapping_mul(0x9E37_79B1) >> 19) as usize;
        while self.slots[i].0 != key && self.slots[i].0 != FREE {
            i = (i + 1) % SLOTS;
        }
        i
    }

    fn added(&mut self, out: &mut Vec<u8>) {
        self.next += 1;
        if self.next == FULL {
            self.put(CLEAR, out);
            self.clear();
        } else if self.next == 1 << self.width {
            self.width += 1;
        }
    }

    fn put(&mut self, code: u32, out: &mut Vec<u8>) {
        self.bits = self.bits << self.width | u64::from(code);
        self.held += self.width;
        while self.held >= 8 {
            self.held -= 8;
            out.push((self.bits >> self.held) as u8);
        }
    }
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;

    /// A plain reader written from the specification, with no code shared with the encoder.
    pub(crate) fn decode(data: &[u8]) -> Vec<u8> {
        let (mut table, mut out) = (Vec::<Vec<u8>>::new(), Vec::new());
        let (mut width, mut at, mut last) = (9, 0, None::<Vec<u8>>);
        loop {
            let code = (at..at + width).fold(0, |n, i| {
                n << 1 | usize::from(data[i / 8] >> (7 - i % 8) & 1)
            });
            at += width;
            if code == 256 {
                table = (0..258_u32).map(|v| vec![v as u8]).collect();
                (width, last) = (9, None);
                continue;
            }
            if code == 257 {
                assert_eq!(at.div_ceil(8), data.len(), "nothing after the end code");
                return out;
            }
            let entry = match (table.get(code), &last) {
                (Some(e), _) => e.clone(),
                (None, Some(l)) => {
                    assert_eq!(code, table.len());
                    [l.as_slice(), &l[..1]].concat()
                }
                _ => panic!("code {code} before any string"),
            };
            out.extend_from_slice(&entry);
            if let Some(mut l) = last {
                l.push(entry[0]);
                table.push(l);
            }
            last = Some(entry);
            width = match table.len() {
                0..=510 => 9,
                511..=1022 => 10,
                1023..=2046 => 11,
                _ => 12,
            };
        }
    }

    #[test]
    fn every_strip_reads_back() {
        let mut e = Encoder::new();
        let mut out = Vec::new();
        let mut seed = 7_u32;
        let mut noise = |n: usize, m: u32| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                    (seed >> 16) as u8 % m as u8
                })
                .collect()
        };
        let mut cases = vec![vec![], vec![0], vec![255; 3], vec![255; 200_000]];
        // Every length near the changes of width and the restart of the table.
        for n in (240..=262)
            .chain(500..=516)
            .chain(760..=772)
            .chain(1780..=1796)
            .chain(3820..=3850)
        {
            cases.push(noise(n, 251));
        }
        cases.push(noise(262_144, 251));
        cases.push(noise(262_144, 3));
        for data in cases {
            e.strip(data.iter().copied(), &mut out);
            assert_eq!(decode(&out), data, "{} bytes", data.len());
        }
        e.strip(std::iter::repeat_n(255, 200_000), &mut out);
        assert!(out.len() < 1100, "one colour: {} bytes", out.len());
    }

    #[test]
    fn the_example_of_the_specification() {
        // TIFF 6.0, page 60: 7 7 7 8 8 7 7 6 6 gives 256 7 258 8 8 258 6 6 257
        let mut out = Vec::new();
        Encoder::new().strip([7, 7, 7, 8, 8, 7, 7, 6, 6].into_iter(), &mut out);
        let codes = [256_u32, 7, 258, 8, 8, 258, 6, 6, 257];
        let bits: String = codes.iter().map(|c| format!("{c:09b}")).collect();
        let bytes: Vec<u8> = (0..bits.len())
            .step_by(8)
            .map(|i| {
                u8::from_str_radix(&format!("{:0<8}", &bits[i..bits.len().min(i + 8)]), 2).unwrap()
            })
            .collect();
        assert_eq!(out, bytes);
    }
}
