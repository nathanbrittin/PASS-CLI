//! The side tables of a function: `_FUNCnnn.EE` (cone voltage and collision energy of each channel of an MRM function), `_FUNCnnn.STS` (the housekeeping values of each scan: collision
//! energy, set mass, lock mass correction...) and `_FUNCnnn.CMP` (the compound names of the channels). `EE` and `STS` share one layout: a 32-byte preamble (offset of the records `u16`,
//! bytes per record `u16` at 4, number of descriptors `u16` at 6), 48-byte descriptors (code, type, offset, name of 42 bytes), then the records. The programs of a SELECT SERIES
//! instrument leave every name blank: the code says what the column is, the same in every version.

use super::folder::{f32_at, u16_at, u32_at};
use mzlab_core::readers::Limits;

const PREAMBLE: usize = 32;
const DESCR: usize = 48;
/// No Waters quadrupole or TOF goes past this collision energy (eV): a value beyond it is a damaged byte.
const ENERGY_MAX: f64 = 300.0;

/// The name MassLynx writes for each code this reader looks for.
fn name_of(code: u16) -> &'static str {
    match code {
        0x09 => "Aim X Position",
        0x0a => "Aim Y Position",
        0x3e => "Collision Energy",
        0x4c => "Pusher Frequency",
        0x4d => "Set Mass",
        _ => "",
    }
}

#[derive(Debug, Clone)]
pub(super) struct Channel {
    pub(super) name: String,
    /// 0: `u8`, 1: `i16`, 2: `u32`, 3: `f32`.
    kind: u16,
    offset: usize,
}

#[derive(Debug, Clone, Default)]
pub(super) struct Table {
    pub(super) channels: Vec<Channel>,
    rec: usize,
    data: Vec<u8>,
    /// The two columns of the stage say more than 0: an imaging run. Every `.STS` has them, 0 in both without a stage.
    moved: bool,
}

/// The columns of the place of the stage at each scan, in mm.
pub(super) const STAGE: [&str; 2] = ["Aim X Position", "Aim Y Position"];

impl Table {
    /// The table of `b`; `None` for a file that is not one (the table is optional: the scans do not depend on it).
    pub(super) fn read(b: &[u8], limits: &Limits) -> Option<Table> {
        let (start, rec, n) = (
            u16_at(b, 0) as usize,
            u16_at(b, 4) as usize,
            u16_at(b, 6) as usize,
        );
        if rec == 0 || start != PREAMBLE + n * DESCR || b.len() < start {
            return None;
        }
        limits.ok_entries(n as u64).ok()?;
        let canali: Vec<Channel> = (0..n)
            .map(|i| {
                let d = &b[PREAMBLE + i * DESCR..PREAMBLE + (i + 1) * DESCR];
                let name: Vec<u8> = d[6..].iter().copied().take_while(|&c| c != 0).collect();
                let name = super::folder::text(&name);
                let name = Some(name.trim()).filter(|n| !n.is_empty());
                Channel {
                    name: name.unwrap_or(name_of(u16_at(d, 0))).to_string(),
                    kind: u16_at(d, 2),
                    offset: u16_at(d, 4) as usize,
                }
            })
            .collect();
        let larg = |t: u16| match t {
            0 => 1,
            1 => 2,
            _ => 4,
        };
        if canali
            .iter()
            .any(|c| c.kind > 3 || c.offset + larg(c.kind) > rec)
        {
            return None;
        }
        let nrec = (b.len() - start) / rec;
        let mut t = Table {
            channels: canali,
            rec,
            data: b[start..start + nrec * rec].to_vec(),
            moved: false,
        };
        let away = |v: Option<f64>| v.is_some_and(|v| v.is_finite() && v != 0.0);
        t.moved = STAGE.iter().any(|n| (0..nrec).any(|k| away(t.value(n, k))));
        Some(t)
    }

    /// The table without the records of zeros at its end, which the copy never wrote (an `.EE` record always has the kind of its channel; an `.STS` may be all zeros).
    pub(super) fn written(mut self) -> Table {
        let last = self.data.iter().rposition(|b| *b != 0);
        self.data
            .truncate(last.map_or(0, |i| (i / self.rec + 1) * self.rec));
        self
    }

    /// Whether the places of the stage of an imaging run stop before the last of its `n` scans.
    pub(super) fn stage_cut(&self, n: usize) -> bool {
        let blank = |r: Option<&[u8]>| r.is_none_or(|r| r.iter().all(|b| *b == 0));
        self.moved && n > 0 && blank(self.data.get((n - 1) * self.rec..n * self.rec))
    }

    /// Where the stage was at scan `k` of an imaging run (DESI), in mm.
    pub(super) fn place(&self, k: usize) -> Option<[f64; 2]> {
        let [x, y] = STAGE.map(|n| self.value(n, k).filter(|v| v.is_finite()));
        x.zip(y).filter(|_| self.moved).map(|(x, y)| [x, y])
    }

    fn value_of(&self, c: &Channel, k: usize) -> Option<f64> {
        let r = self.data.get(k * self.rec..(k + 1) * self.rec)?;
        Some(match c.kind {
            0 => f64::from(*r.get(c.offset)?),
            1 => f64::from(u16_at(r, c.offset) as i16),
            2 => f64::from(u32_at(r, c.offset)),
            _ => f64::from(f32_at(r, c.offset)),
        })
    }

    /// The value of channel `name` in record `k`.
    pub(super) fn value(&self, name: &str, k: usize) -> Option<f64> {
        let c = self.channels.iter().find(|c| c.name == name)?;
        self.value_of(c, k)
    }

    /// The collision energy of record `k` (a channel of an `EE` table, a scan of an `STS` one), without the sign a Cyclic IMS gives it in negative mode; `None` when the table has no such column or holds a value no instrument sets.
    pub(super) fn energy(&self, k: usize) -> Option<f64> {
        self.value("Collision Energy", k)
            .map(f64::abs)
            .filter(|v| *v <= ENERGY_MAX)
    }

    /// Every channel of record `k` as (name, value): what `campi` keeps of a scan.
    pub(super) fn all(&self, k: usize) -> Vec<(String, f64)> {
        self.channels
            .iter()
            .filter_map(|c| Some((c.name.clone(), self.value_of(c, k)?)))
            .filter(|(n, v)| !n.is_empty() && v.is_finite())
            .collect()
    }
}

/// The names of `_FUNCnnn.CMP`: 12 bytes of header, then records of 1024 bytes that begin with the name. Records of zeros at the end were never written.
pub(super) fn compound_names(b: &[u8], limits: &Limits) -> Vec<String> {
    if b.len() < 12 || limits.ok_entries(((b.len() - 12) / 1024) as u64).is_err() {
        return Vec::new();
    }
    let end = b.iter().rposition(|x| *x != 0).map_or(0, |i| i + 1);
    b[12..]
        .chunks_exact(1024)
        .take(end.saturating_sub(12).div_ceil(1024))
        .map(|r| {
            let n: Vec<u8> = r.iter().copied().take_while(|&c| c != 0).collect();
            super::folder::text(&n).trim().to_string()
        })
        .collect()
}
