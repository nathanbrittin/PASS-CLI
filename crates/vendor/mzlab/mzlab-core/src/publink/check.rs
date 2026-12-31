//! The check of a downloaded file against the list of its archive: the size, the MD5 (RFC 1321) when the archive gives one, and never an empty answer.

use super::Remote;
use crate::error::{Error, Result};

pub struct Check {
    name: String,
    want: Option<u64>,
    exact: bool,
    got: u64,
    md5: Option<(String, Md5)>,
}

/// Text files that MassIVE sends with other line ends than the ones it lists.
const TEXT: [&str; 6] = [".txt", ".inf", ".xml", ".sts", ".csv", ".tsv"];

impl Check {
    pub fn new(f: &Remote) -> Check {
        let l = f.path.to_ascii_lowercase();
        Check {
            name: f.path.clone(),
            want: f.bytes,
            exact: !(f.url.starts_with("https://massive.") && TEXT.iter().any(|t| l.ends_with(t))),
            got: 0,
            md5: f.md5.clone().map(|m| (m, Md5::default())),
        }
    }

    fn bad(&self) -> Error {
        Error::new("err.publink.damaged").with("name", &self.name)
    }

    /// The next bytes; more than the list says is refused at once.
    pub fn add(&mut self, b: &[u8]) -> Result<()> {
        self.got += b.len() as u64;
        if self.exact && self.want.is_some_and(|n| self.got > n) {
            return Err(self.bad());
        }
        if let Some((_, h)) = &mut self.md5 {
            h.add(b);
        }
        Ok(())
    }

    pub fn end(self) -> Result<()> {
        let size = match self.want {
            Some(n) if self.exact => self.got == n,
            _ => self.got > 0,
        };
        let bad = self.bad();
        let sum = self.md5.is_none_or(|(want, h)| h.hex() == want);
        if size && sum {
            Ok(())
        } else {
            Err(bad)
        }
    }
}

#[derive(Clone)]
struct Md5 {
    s: [u32; 4],
    buf: Vec<u8>,
    n: u64,
}

impl Default for Md5 {
    fn default() -> Md5 {
        Md5 {
            s: [0x6745_2301, 0xefcd_ab89, 0x98ba_dcfe, 0x1032_5476],
            buf: Vec::new(),
            n: 0,
        }
    }
}

const TURN: [[u32; 4]; 4] = [
    [7, 12, 17, 22],
    [5, 9, 14, 20],
    [4, 11, 16, 23],
    [6, 10, 15, 21],
];

/// floor(2^32 * |sin(i + 1)|), as in the RFC.
const SINE: [u32; 64] = [
    0xd76a_a478,
    0xe8c7_b756,
    0x2420_70db,
    0xc1bd_ceee,
    0xf57c_0faf,
    0x4787_c62a,
    0xa830_4613,
    0xfd46_9501,
    0x6980_98d8,
    0x8b44_f7af,
    0xffff_5bb1,
    0x895c_d7be,
    0x6b90_1122,
    0xfd98_7193,
    0xa679_438e,
    0x49b4_0821,
    0xf61e_2562,
    0xc040_b340,
    0x265e_5a51,
    0xe9b6_c7aa,
    0xd62f_105d,
    0x0244_1453,
    0xd8a1_e681,
    0xe7d3_fbc8,
    0x21e1_cde6,
    0xc337_07d6,
    0xf4d5_0d87,
    0x455a_14ed,
    0xa9e3_e905,
    0xfcef_a3f8,
    0x676f_02d9,
    0x8d2a_4c8a,
    0xfffa_3942,
    0x8771_f681,
    0x6d9d_6122,
    0xfde5_380c,
    0xa4be_ea44,
    0x4bde_cfa9,
    0xf6bb_4b60,
    0xbebf_bc70,
    0x289b_7ec6,
    0xeaa1_27fa,
    0xd4ef_3085,
    0x0488_1d05,
    0xd9d4_d039,
    0xe6db_99e5,
    0x1fa2_7cf8,
    0xc4ac_5665,
    0xf429_2244,
    0x432a_ff97,
    0xab94_23a7,
    0xfc93_a039,
    0x655b_59c3,
    0x8f0c_cc92,
    0xffef_f47d,
    0x8584_5dd1,
    0x6fa8_7e4f,
    0xfe2c_e6e0,
    0xa301_4314,
    0x4e08_11a1,
    0xf753_7e82,
    0xbd3a_f235,
    0x2ad7_d2bb,
    0xeb86_d391,
];

fn block(s: &mut [u32; 4], b: &[u8]) {
    let mut m = [0u32; 16];
    for (w, c) in m.iter_mut().zip(b.as_chunks::<4>().0) {
        *w = u32::from_le_bytes(*c);
    }
    let [mut a, mut x, mut c, mut d] = *s;
    for i in 0..64 {
        let (f, g) = match i / 16 {
            0 => ((x & c) | (!x & d), i),
            1 => ((d & x) | (!d & c), (5 * i + 1) % 16),
            2 => (x ^ c ^ d, (3 * i + 5) % 16),
            _ => (c ^ (x | !d), (7 * i) % 16),
        };
        let t = a.wrapping_add(f).wrapping_add(SINE[i]).wrapping_add(m[g]);
        (a, d, c) = (d, c, x);
        x = x.wrapping_add(t.rotate_left(TURN[i / 16][i % 4]));
    }
    for (v, n) in s.iter_mut().zip([a, x, c, d]) {
        *v = v.wrapping_add(n);
    }
}

impl Md5 {
    fn add(&mut self, mut b: &[u8]) {
        self.n += b.len() as u64;
        if !self.buf.is_empty() {
            let k = b.len().min(64 - self.buf.len());
            self.buf.extend_from_slice(&b[..k]);
            b = &b[k..];
            if self.buf.len() < 64 {
                return;
            }
            block(&mut self.s, &self.buf);
            self.buf.clear();
        }
        let mut whole = b.chunks_exact(64);
        for c in &mut whole {
            block(&mut self.s, c);
        }
        self.buf.extend_from_slice(whole.remainder());
    }

    fn hex(mut self) -> String {
        let bits = self.n.wrapping_mul(8);
        self.add(&[0x80]);
        while self.buf.len() != 56 {
            self.add(&[0]);
        }
        self.add(&bits.to_le_bytes());
        self.s
            .iter()
            .flat_map(|w| w.to_le_bytes())
            .map(|b| format!("{b:02x}"))
            .collect()
    }
}
