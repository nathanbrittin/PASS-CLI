//! The stream of a FastFlight digitizer: a spectrum is a chain of frames of 24-bit little-endian words (docs/agenti/fastflight.md).

const WORD: usize = 3;
/// Opens a frame. The next word has the flags and, in its low bits, how many words the frame takes.
const SYNC: u32 = 0xFF_FFFF;
/// A word with this high byte is a tag, not a value.
const TAG: u32 = 0xFF_0000;
/// The next word is the number of a channel.
const ADDRESS: u32 = 0xFF_8000;
/// A tag below this one starts the values: its low bits are the channels to skip from the last address. A compressed spectrum has many.
const DATA_END: u32 = 0xFF_8000;
const FIRST: u32 = 0x4000;
const LAST: u32 = 0x8000;
const LENGTH: u32 = 0x3FFF;
/// The first channel repeats the clock of the digitizer.
const CLOCK: u32 = 0;
/// The data of the last frame end with the total of the spectrum, the low word and the high one.
const CLOSING: usize = 2;

/// What one spectrum holds, in the units of the digitizer.
#[derive(Debug, Default, PartialEq)]
pub(super) struct Record {
    pub(super) clock: Option<u32>,
    /// (channel, value), in the order of the channels.
    pub(super) values: Vec<(u32, u32)>,
    pub(super) total: Option<u64>,
    /// From the first frame to the last, with none damaged between them.
    pub(super) whole: bool,
    /// Bytes from the start to the end of the last frame read.
    pub(super) used: usize,
}

fn word(b: &[u8], at: usize) -> Option<u32> {
    let w = b.get(at..at + WORD)?;
    Some(u32::from_le_bytes([w[0], w[1], w[2], 0]))
}

/// Where a frame opens from `at` on: its place, flags and length in words.
fn next_frame(b: &[u8], at: usize) -> Option<(usize, u32, usize)> {
    (at..b.len().saturating_sub(2 * WORD - 1)).find_map(|p| {
        let head = word(b, p + WORD)?;
        let words = (head & LENGTH) as usize;
        let opens = word(b, p)? == SYNC && head & TAG == TAG && words > 2;
        opens.then_some((p, head & !TAG & !LENGTH, words))
    })
}

/// The first spectrum of `b`. `None` when no frame opens in it.
pub(super) fn record(b: &[u8]) -> Option<Record> {
    let mut out = Record::default();
    let (mut at, mut sound, mut begun) = (0, true, false);
    while let Some((p, flags, words)) = next_frame(b, at) {
        if begun && flags & FIRST != 0 {
            // the next spectrum: this one lost its last frame
            break;
        }
        sound &= p == at && (begun || flags & FIRST != 0);
        begun = true;
        let end = p + words * WORD;
        let body = &b[p + 2 * WORD..end.min(b.len())];
        let from = out.values.len();
        sound &= data(body, &mut out) && end <= b.len();
        at = end.min(b.len());
        out.used = at;
        if flags & LAST != 0 {
            if end <= b.len() && out.values.len() >= from + CLOSING {
                let keep = out.values.len() - CLOSING;
                let (low, high) = (out.values[keep].1, out.values[keep + 1].1);
                out.total = Some(u64::from(low) | u64::from(high) << 24);
                out.values.truncate(keep);
            }
            out.whole = sound;
            break;
        }
    }
    if out.values.first().is_some_and(|v| v.0 == CLOCK) {
        out.values.remove(0);
    }
    begun.then_some(out)
}

/// The values of one frame. `false` when a word is none of those known or a channel goes back.
fn data(body: &[u8], out: &mut Record) -> bool {
    let mut words = body.chunks_exact(WORD).filter_map(|w| word(w, 0));
    let (mut base, mut channel) = (None, None);
    while let Some(w) = words.next() {
        match w {
            ADDRESS => match words.next() {
                Some(a) => (base, channel) = (Some(a), None),
                None => return false,
            },
            w if w & TAG == TAG && w < DATA_END => {
                channel = base.map(|a| a + (w & !TAG));
                let last = out.values.last().map(|v| v.0);
                if channel.is_none() || last.is_some_and(|l| channel <= Some(l)) {
                    return false;
                }
            }
            w if w & TAG == TAG => return false,
            w => match channel.as_mut() {
                Some(c) => {
                    out.values.push((*c, w));
                    *c += 1;
                }
                // the only word before the tags is the clock
                None if out.clock.is_none() => out.clock = Some(w),
                None => return false,
            },
        }
    }
    true
}

impl Record {
    /// Every channel from the first to the last is there: the spectrum was not compressed.
    pub(super) fn dense(&self) -> bool {
        let ends = self.values.first().zip(self.values.last());
        ends.is_some_and(|(a, b)| (b.0 - a.0) as usize + 1 == self.values.len())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bytes(words: &[u32]) -> Vec<u8> {
        let low = |w: &u32| w.to_le_bytes()[..3].to_vec();
        words.iter().flat_map(low).collect()
    }

    #[test]
    fn a_compressed_spectrum_skips_channels() {
        let b = bytes(&[
            SYNC, 0xFF_C012, 9, ADDRESS, 0, 0xFF_0000, 9, 50, 51, 0xFF_0007, 60, 61, ADDRESS,
            0x1_0000, 0xFF_0002, 70, 5, 1,
        ]);
        let r = record(&b).unwrap();
        let want = [(1, 50), (2, 51), (7, 60), (8, 61), (0x1_0002, 70)];
        assert_eq!((r.clock, r.values.as_slice()), (Some(9), want.as_slice()));
        assert_eq!(
            (r.total, r.whole, r.used),
            (Some(5 + (1 << 24)), true, b.len())
        );
        assert!(!r.dense());
    }

    #[test]
    fn a_channel_that_goes_back_ends_the_frame() {
        let b = bytes(&[
            SYNC, 0xFF_C00D, 9, ADDRESS, 4, 0xFF_0000, 50, 51, 0xFF_0001, 60, 61, 5, 0,
        ]);
        assert!(!record(&b).unwrap().whole);
    }
}
