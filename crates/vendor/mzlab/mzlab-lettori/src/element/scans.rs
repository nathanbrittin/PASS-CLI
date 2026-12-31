//! The scans of an ELEMENT `.dat`. Each one is a header of 47 numbers and a row of words of 32 bits; the top four bits of a word tell what it is: the mass the magnet is
//! set to, the accelerating voltage, the time of a channel, a reading, the end of a mass, the end of the scan.
//! A scan is found by its header, not by the index at the end of the file: a file cut before the index, or with a damaged one, gives the scans it has.

/// The start of the file, in UTF-16.
pub const MAGIC: &[u8] = b"C\0H\0d\0r\0F\0i\0l\0e\0";
/// The numbers of the header of the file start here.
const HEAD: usize = 0x10;
/// Bytes of the header of a scan.
pub const SCAN_HEAD: usize = 188;
/// Numbers 3, 4 and 5 of the header of a scan: no word of a scan is this small.
const SCAN_MARK: [u8; 12] = [13, 0, 0, 0, 14, 0, 0, 0, 15, 0, 0, 0];

/// The detectors, by the bits of a reading.
pub const DETECTORS: [&str; 3] = ["analog", "pulse", "faraday"];

pub fn word(b: &[u8], at: usize) -> Option<u32> {
    let v = b.get(at..at.checked_add(4)?)?;
    Some(u32::from_le_bytes(v.try_into().ok()?))
}

/// The number `k` of the header of the file.
fn head(b: &[u8], k: usize) -> Option<u32> {
    word(b, HEAD + 4 * k).filter(|_| b.starts_with(MAGIC))
}

/// How many scans the header of the file announces.
pub fn announced(b: &[u8]) -> Option<usize> {
    head(b, 39).map(|n| n as usize)
}

/// Seconds after 1970 of the start.
pub fn started(b: &[u8]) -> Option<u32> {
    // no instrument of the series is older than 1990
    head(b, 40).filter(|&t| t > 631_152_000)
}

/// The place of the first scan from `from` on.
pub fn next_scan(b: &[u8], from: usize) -> Option<usize> {
    let mut at = from;
    loop {
        let rest = b.get(at..)?;
        let p = at + rest.iter().position(|&c| c == SCAN_MARK[0])?;
        if p >= from + 12 && b[p..].starts_with(&SCAN_MARK) && word(b, p + 16) == Some(188) {
            return Some(p - 12);
        }
        at = p + 1;
    }
}

/// One mass of a scan: the readings of each detector, in the order of `DETECTORS`.
#[derive(Default)]
pub struct Mass {
    pub mz: f64,
    /// Seconds spent on it.
    pub dwell: f64,
    pub readings: [Vec<f64>; 3],
    /// Readings the instrument marked as not valid: the counter was switched off, or the signal was over its limit.
    pub marked: [usize; 3],
}

pub struct Scan {
    pub number: u32,
    /// Milliseconds from the start.
    pub time: u32,
    pub resolution: u32,
    /// Factor from analog to counts, and from Faraday to counts.
    pub acf: u32,
    pub fcf: u32,
    pub masses: Vec<Mass>,
    /// The scan has its end, and every word of it is known.
    pub whole: bool,
}

/// The scan at `at`, which ends before `to`.
pub fn scan(b: &[u8], at: usize, to: usize) -> Option<Scan> {
    let h = |k: usize| word(b, at + 4 * k);
    let mut s = Scan {
        number: h(9)?,
        time: h(19)?,
        resolution: h(27)?,
        acf: h(12)?,
        fcf: h(34)?,
        masses: Vec::new(),
        whole: false,
    };
    let scale = f64::from(h(31)?) * 1_000.0;
    // the header can hold the first time of a channel (microseconds)
    let mut channel = h(46).filter(|w| w >> 28 == 3).map_or(0, |w| w & 0xFFF_FFFF);
    let (mut magnet, mut mass) = (0.0, Mass::default());
    let (mut mzs, mut n) = (0.0, 0.0);
    let mut p = at + SCAN_HEAD;
    while p + 4 <= to {
        let w = word(b, p)?;
        p += 4;
        let v = w & 0xFFF_FFFF;
        match w >> 28 {
            1 => {
                let k = match v >> 20 & 15 {
                    0 => 0,
                    1 => 1,
                    8 => 2,
                    _ => return Some(s),
                };
                let y = f64::from(v & 0xFFFF) * f64::from(1u32 << (v >> 16 & 15));
                match (v >> 24, y == 0.0 && k == 2) {
                    (0, _) => mass.readings[k].push(y),
                    // this detector was not used
                    (_, true) => {}
                    _ => mass.marked[k] += 1,
                }
            }
            2 => magnet = f64::from(v) / 262_144.0,
            3 => channel = v,
            4 if v > 0 => {
                mzs += magnet * scale / f64::from(v);
                n += 1.0;
                mass.dwell += f64::from(channel) / 1e6;
            }
            8 => {
                mass.mz = mzs / n;
                let done = std::mem::take(&mut mass);
                (mzs, n) = (0.0, 0.0);
                if !(0.5..1_000.0).contains(&done.mz) {
                    return Some(s);
                }
                s.masses.push(done);
            }
            0xF => {
                s.whole = true;
                return Some(s);
            }
            // what these say is not known
            0xB | 0xC => {}
            _ => return Some(s),
        }
    }
    Some(s)
}
