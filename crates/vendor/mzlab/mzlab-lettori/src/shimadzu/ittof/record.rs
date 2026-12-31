//! One scan of `TTFL Raw Data/MS Raw Data`: a header of 256 bytes and 16-bit words, runs of counts between runs of empty samples.

/// Bytes of the header.
pub(super) const HEAD: usize = 256;
/// A word with this bit says how many counts follow it; without it, how many samples hold nothing.
const COUNTS: u16 = 0x8000;
/// The most samples of a time axis (the real ones have under a hundred thousand): what a damaged header can ask for stays small.
const MAX_SAMPLES: u32 = 1 << 24;

pub(super) fn u16_at(b: &[u8], at: usize) -> Option<u16> {
    Some(u16::from_le_bytes(b.get(at..at + 2)?.try_into().ok()?))
}

pub(super) fn i32_at(b: &[u8], at: usize) -> Option<i32> {
    Some(i32::from_le_bytes(b.get(at..at + 4)?.try_into().ok()?))
}

fn u32_at(b: &[u8], at: usize) -> Option<u32> {
    i32_at(b, at).map(|v| v as u32)
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Head {
    /// Number of the scan, from 0.
    pub index: u32,
    pub cycle: u32,
    /// Time, ms.
    pub time: u32,
    /// Number of the event in its cycle, from 0.
    pub event: u16,
    pub negative: bool,
    pub level: u8,
    /// Charge of the precursor as the instrument saw it; 0: not known.
    pub charge: u8,
    /// Samples of the time axis, and the flight time (in samples) of the first.
    pub samples: u32,
    pub start: u32,
    /// What a stored count is multiplied by: 128, or more when the highest would not fit 16 bits.
    pub scale: u16,
    /// Words after the header.
    pub words: usize,
    /// Total of the scan.
    pub total: u64,
    /// m/z x 10,000 of the ion that was fragmented.
    pub ion: u32,
}

impl Head {
    pub(super) fn of(b: &[u8]) -> Option<Head> {
        let b = b.get(..HEAD)?;
        let h = Head {
            index: u32_at(b, 0)?,
            cycle: u32_at(b, 4)?,
            time: u32_at(b, 12)?,
            event: u16_at(b, 16)?,
            negative: u16_at(b, 20)? == 1,
            level: u8::try_from(u16_at(b, 22)?).ok()?,
            charge: b[49],
            samples: u32_at(b, 144)?,
            start: u32_at(b, 148)?,
            scale: u16_at(b, 154)?,
            words: u32_at(b, 164)? as usize,
            total: u64::from(u32_at(b, 168)?) | u64::from(u32_at(b, 172)?) << 32,
            ion: u32_at(b, 176)?,
        };
        (h.level > 0 && h.scale > 0 && h.samples <= MAX_SAMPLES).then_some(h)
    }

    /// The m/z of the ion that was fragmented. In a survey scan the field holds another value.
    pub(super) fn precursor(&self) -> Option<f64> {
        (self.level > 1 && self.ion > 0).then(|| f64::from(self.ion) / super::MZ)
    }
}

/// Gives `each` the samples that hold counts, in order; `None` when the words do not end where the header says.
pub(super) fn counts(h: &Head, b: &[u8], mut each: impl FnMut(u32, u16)) -> Option<()> {
    let end = HEAD.checked_add(h.words.checked_mul(2)?)?;
    let mut words = b
        .get(HEAD..end)?
        .chunks_exact(2)
        .map(|w| u16::from_le_bytes([w[0], w[1]]));
    let mut at = 0u32;
    while let Some(w) = words.next() {
        if w < COUNTS {
            at += u32::from(w);
        } else {
            for _ in 0..w - COUNTS {
                each(at, words.next()?);
                at += 1;
            }
        }
        if at > h.samples {
            return None;
        }
    }
    (at == h.samples).then_some(())
}

/// The profile of a scan, sample and intensity: each run of counts between two empty samples, so that a gap is drawn on the baseline.
pub(super) fn profile(h: &Head, b: &[u8]) -> Option<Vec<(u32, u64)>> {
    let mut out: Vec<(u32, u64)> = Vec::new();
    // the first sample after the last one written
    let mut next = 0;
    counts(h, b, |s, n| {
        if s > next && !out.is_empty() {
            out.push((next, 0));
            next += 1;
        }
        if s > next {
            out.push((s - 1, 0));
        }
        out.push((s, u64::from(n) * u64::from(h.scale)));
        next = s + 1;
    })?;
    if next < h.samples && !out.is_empty() {
        out.push((next, 0));
    }
    Some(out)
}
