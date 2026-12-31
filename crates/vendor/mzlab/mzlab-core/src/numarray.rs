//! The number type of a binary data array of an mzML (floats and integers, 32 and 64 bits).

/// The base64 of the peak lists: the standard alphabet, with or without the `=` at the end (some writers leave them out and the values are whole).
pub const BASE64: base64::engine::GeneralPurpose = base64::engine::GeneralPurpose::new(
    &base64::alphabet::STANDARD,
    base64::engine::GeneralPurposeConfig::new()
        .with_decode_padding_mode(base64::engine::DecodePaddingMode::Indifferent),
);

/// `bytes` as base64, with the `=` at the end.
pub fn base64_of(bytes: &[u8]) -> String {
    use base64::Engine;
    BASE64.encode(bytes)
}

/// MS:1000521 / 1000523 floats, MS:1000519 / 1000522 integers.
#[derive(PartialEq, Clone, Copy)]
pub enum Num {
    F32,
    F64,
    I32,
    I64,
}

impl Num {
    pub fn width(self) -> usize {
        match self {
            Num::F32 | Num::I32 => 4,
            Num::F64 | Num::I64 => 8,
        }
    }

    /// The same kind at the other width (32 <-> 64 bits).
    pub fn other_width(self) -> Option<Num> {
        Some(match self {
            Num::F32 => Num::F64,
            Num::F64 => Num::F32,
            Num::I32 => Num::I64,
            Num::I64 => Num::I32,
        })
    }

    /// One little-endian value of `width()` bytes as `f64`.
    pub fn value(self, c: &[u8]) -> f64 {
        match (self, c) {
            (Num::F32, [a, b, c, d, ..]) => f32::from_le_bytes([*a, *b, *c, *d]) as f64,
            (Num::I32, [a, b, c, d, ..]) => i32::from_le_bytes([*a, *b, *c, *d]) as f64,
            (Num::F64, [a, b, c, d, e, f, g, h]) => {
                f64::from_le_bytes([*a, *b, *c, *d, *e, *f, *g, *h])
            }
            (Num::I64, [a, b, c, d, e, f, g, h]) => {
                i64::from_le_bytes([*a, *b, *c, *d, *e, *f, *g, *h]) as f64
            }
            _ => 0.0,
        }
    }

    /// The type named by the accession of a binary data array, if it names one.
    pub fn of_accession(acc: &str) -> Option<Num> {
        match acc {
            "MS:1000521" => Some(Num::F32),
            "MS:1000523" => Some(Num::F64),
            "MS:1000519" => Some(Num::I32),
            "MS:1000522" => Some(Num::I64),
            _ => None,
        }
    }
}

/// The accessions of an array compressed with zstd: plain (MS:1003780), byte-shuffled (81), dictionary (82) and Numpress followed by zstd (83-85).
pub const ZSTD_ACCESSIONS: [&str; 6] = [
    "MS:1003780",
    "MS:1003781",
    "MS:1003782",
    "MS:1003783",
    "MS:1003784",
    "MS:1003785",
];
