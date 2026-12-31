//! `.res` of UNICORN 3 to 5: a head, a list of blocks, the blocks. A block of a curve or of a list of marks starts with its axes, each with a name, a unit and the
//! factor from the numbers of the file to it; a row of a curve is the volume and the value, one row for each step of the axis of the time.
use super::{add_volume, curve, mark, minutes};
use crate::traces::{About, Run};

/// The first bytes, up to the name of the program.
pub const HEAD: usize = 36;
const MAGIC: [u8; 4] = [0x11, 0x47, 0x11, 0x47];
const PROGRAM: (usize, &[u8]) = (24, b"UNICORN");
const USER: (usize, usize) = (118, 40);
/// Where the blocks start, a number of the head.
const BLOCKS: usize = 12;
/// The list: where it starts, the size of an entry and of the name in it.
const LIST: (usize, usize, usize) = (686, 344, 296);
/// The kinds of block (two bytes of the entry; opening and saving a file adds 1 to the last but one).
const CURVE: ([u8; 2], u8) = ([0x01, 0x02], 0x14);
const TUBES: ([u8; 2], u8) = ([0x44, 0x45], 0x04);
const INJECTED: ([u8; 2], u8) = ([0x46, 0x47], 0x04);
const LOG: ([u8; 2], u8) = ([0x48, 0x49], 0x04);
/// The axes of a block: the bytes before them, the size of one, and in it its name, its unit, the factor.
const AXES: (usize, usize) = (6, 78);
const UNIT: (usize, usize) = (44, 16);
const FACTOR: usize = 62;
/// The first line of the log: `Method Run 16.06.2009, 21:51:45, Method : ...`.
const STARTED: &str = "Method Run ";
/// A row of a list of marks: the time, the volume, a text.
const MARK: usize = 180;

pub fn is(head: &[u8]) -> bool {
    let name = head.get(PROGRAM.0..).unwrap_or_default();
    head.starts_with(&MAGIC) && name.starts_with(PROGRAM.1)
}

fn at<const N: usize>(b: &[u8], p: usize) -> Option<[u8; N]> {
    b.get(p..)?.first_chunk::<N>().copied()
}

fn size(b: &[u8], p: usize) -> Option<usize> {
    usize::try_from(i32::from_le_bytes(at(b, p)?)).ok()
}

/// The text of `n` bytes at `p`, up to a zero (one byte for each character).
fn text(b: &[u8], p: usize, n: usize) -> String {
    let b = b.get(p..).unwrap_or_default();
    let t = b.iter().take(n).take_while(|c| **c != 0);
    t.map(|&c| char::from(c)).collect::<String>().trim().into()
}

struct Block<'a> {
    kind: [u8; 2],
    /// `run:1_UV` without the run: `UV`.
    name: String,
    axes: &'a [u8],
    rows: &'a [u8],
    whole: bool,
}

impl Block<'_> {
    fn is(&self, (kinds, last): ([u8; 2], u8)) -> bool {
        kinds.contains(&self.kind[0]) && self.kind[1] == last
    }

    /// The unit of an axis and its factor.
    fn axis(&self, k: usize) -> Option<(String, f64)> {
        let p = AXES.0 + k * AXES.1;
        let factor = f64::from_le_bytes(at(self.axes, p + FACTOR)?);
        let unit = text(self.axes, p + UNIT.0, UNIT.1);
        (factor.is_finite() && factor != 0.0).then_some((unit, factor))
    }
}

fn blocks(b: &[u8]) -> Vec<Block<'_>> {
    let end = size(b, BLOCKS).unwrap_or(0).min(b.len());
    let starts = (LIST.0..end.saturating_sub(LIST.1 - 1)).step_by(LIST.1);
    let one = |p: usize| {
        let name = text(b, p + 8, LIST.2);
        let after = p + 8 + LIST.2;
        let (n, start, rows) = (size(b, after)?, size(b, after + 8)?, size(b, after + 12)?);
        let end = start.checked_add(n)?;
        let there = b.get(start..end.min(b.len())).unwrap_or_default();
        let short = name.split_once(':').and_then(|n| n.1.split_once('_'));
        Some(Block {
            kind: at(b, p + 6)?,
            name: short.map_or(name.as_str(), |n| n.1).into(),
            axes: there.get(..rows).unwrap_or_default(),
            rows: there.get(rows..).unwrap_or_default(),
            whole: end <= b.len(),
        })
    };
    starts.map_while(one).collect()
}

pub fn read(b: &[u8]) -> (Run, About) {
    let mut run = Run::default();
    let mut about = About {
        operator: Some(text(b, USER.0, USER.1)).filter(|u| !u.is_empty()),
        ..About::default()
    };
    let program = text(b, PROGRAM.0, 16);
    let program = ("unicorn", "software".into(), program, String::new());
    about.fields.push(program);
    let mut volume = None;
    for block in blocks(b) {
        if block.is(CURVE) {
            match trace(&block) {
                Some((trace, v)) => {
                    run.lost += usize::from(!block.whole);
                    // the longest one, if the file was cut
                    if volume
                        .as_ref()
                        .is_none_or(|(_, t, _): &Volume| t.len() < v.1.len())
                    {
                        volume = Some(v);
                    }
                    run.traces.push(trace);
                }
                None if block.whole && block.rows.is_empty() => {}
                None => run.lost += 1,
            }
        }
        let marks = [(TUBES, "fraction"), (INJECTED, "injection"), (LOG, "log")];
        if let Some((_, name)) = marks.iter().find(|m| block.is(m.0)) {
            for (k, row) in block.rows.as_chunks::<MARK>().0.iter().enumerate() {
                let number = |p| at(row, p).map_or(0.0, f64::from_le_bytes);
                let said = text(row, 16, MARK - 16);
                if about.acquired.is_none() {
                    about.acquired = said.strip_prefix(STARTED).and_then(started);
                }
                let name = format!("{name} {}", k + 1);
                about.fields.push(mark(name, &said, number(0), number(8)));
            }
        }
    }
    if let Some((unit, time, v)) = volume {
        add_volume(&mut run, &unit, time, v);
    }
    (run, about)
}

/// The start of the run (local time) in ISO 8601. A date with slashes may have the month before the day: it stays a text of the log.
fn started(t: &str) -> Option<String> {
    let mut parts = t.splitn(3, ',').map(str::trim);
    let date: Vec<u32> = parts
        .next()?
        .split('.')
        .map_while(|n| n.parse().ok())
        .collect();
    let time = parts.next()?;
    let clock: Vec<u32> = time.split(':').map_while(|n| n.parse().ok()).collect();
    match (&date[..], &clock[..]) {
        ([day @ 1..=31, month @ 1..=12, year @ 1000..=9999], [0..24, 0..60, 0..60]) => {
            Some(format!("{year}-{month:02}-{day:02}T{time}"))
        }
        _ => None,
    }
}

/// The volume of a run: its unit, the times and the values.
type Volume = (String, Vec<f64>, Vec<f64>);

fn trace(block: &Block) -> Option<(mzlab_core::mzml::Chromatogram, Volume)> {
    let ((per, step), (ml, volume), (unit, factor)) =
        (block.axis(0)?, block.axis(1)?, block.axis(2)?);
    let step = step * minutes(&per)?;
    let rows = block.rows.as_chunks::<8>().0;
    if rows.is_empty() {
        return None;
    }
    let number = |r: &[u8; 8], p: usize| at(r, p).map_or(0.0, |v| f64::from(i32::from_le_bytes(v)));
    let time: Vec<f64> = (0..rows.len()).map(|k| k as f64 * step).collect();
    let volumes = rows.iter().map(|r| number(r, 0) * volume).collect();
    let values = rows.iter().map(|r| number(r, 4) * factor).collect();
    let trace = curve(&block.name, &unit, time.clone(), values);
    Some((trace, (ml, time, volumes)))
}
