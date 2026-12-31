//! Where the records of a run are, from the trailer index or from the chain itself, and the variables of its spectra by id.

use super::records::{self as rec, Acquisition, Segment, Source};
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;
use std::collections::BTreeMap;

/// The variables of a spectrum the reader uses, by id.
pub struct Ids {
    pub width: Option<u16>,
    pub energy: Option<u16>,
    pub charge: Option<u16>,
    pub fragmentation: Option<u16>,
    pub scan: [Option<u16>; 2],
    pub range: [Option<u16>; 2],
}

impl Ids {
    pub fn of(a: &Acquisition) -> Ids {
        Ids {
            width: a.id("Quadrupole_IsolationResolution_Act"),
            energy: a.id("Collision_Energy_Act"),
            charge: a.id("MSMS_PreCursorChargeState"),
            fragmentation: a.id("MSMS_FragmentationMode_Act"),
            scan: [a.id("Mode_ScanBegin"), a.id("Mode_ScanEnd")],
            range: [a.id("MW_low"), a.id("MW_high")],
        }
    }

    /// The scan range: of the segment for the scan type (a Q-TOF; without a list of that type, of all the lists when they agree), else of the spectrum itself, to the whole m/z (FT-ICR).
    pub fn window(
        &self,
        a: &Acquisition,
        segments: &[Segment],
        s: &rec::Spectrum,
    ) -> Option<(f64, f64)> {
        let pair =
            |v: &rec::Values, ids: [Option<u16>; 2]| a.number(v, ids[0]).zip(a.number(v, ids[1]));
        let own = || pair(&s.values, self.range).map(|(l, h)| (l.round(), h.round()));
        let lists = segments
            .iter()
            .find(|g| g.number == s.segment)
            .map_or(&[][..], |g| &g.lists);
        let of_type = lists.iter().position(|l| l.0 == s.kind);
        let lists = of_type.map_or(lists, |i| &lists[i..=i]);
        let first = lists.first().and_then(|l| pair(&l.1, self.scan));
        first
            .filter(|f| lists.iter().all(|l| pair(&l.1, self.scan) == Some(*f)))
            .or_else(own)
    }
}

/// The offsets of the records of the run.
#[derive(Default)]
pub struct Offsets {
    pub segments: Vec<u64>,
    pub spectra: Vec<u64>,
    pub profiles: BTreeMap<u32, u64>,
    pub lines: BTreeMap<u32, u64>,
    /// The summary table, met on the chain: for a file that lost the pointer to it.
    pub summary: u64,
}

impl Offsets {
    /// The offsets of the trailer, else of the chain from `end` on; `true` when the chain is cut short.
    /// An acquisition that did not finish, or a copy cut short, has no index at its end.
    pub fn of(
        src: &mut Source,
        trailer: u64,
        end: u64,
        limits: &Limits,
    ) -> Result<(Offsets, bool)> {
        let indexed = Offsets::indexed(src, trailer, limits)?;
        if indexed.spectra.is_empty() {
            Offsets::walked(src, end, limits)
        } else {
            Ok((indexed, false))
        }
    }

    pub fn add(&mut self, tag: u32, id: u32, at: u64) {
        match tag {
            rec::SEGMENT => self.segments.push(at),
            rec::SPECTRUM => self.spectra.push(at),
            rec::PROFILE => drop(self.profiles.insert(id, at)),
            rec::LINES => drop(self.lines.insert(id, at)),
            rec::SUMMARY => self.summary = at,
            _ => {}
        }
    }

    /// From the trailer index at `at`; nothing when there is none.
    fn indexed(src: &mut Source, at: u64, limits: &Limits) -> Result<Offsets> {
        let mut o = Offsets::default();
        if let Ok(t) = src.record(at, rec::TRAILER, limits) {
            let list = rec::trailer(&t);
            limits.ok_entries(list.len() as u64)?;
            for (id, at) in list {
                // an entry that leads to no record is a spectrum lost, counted against the summary table
                if let Ok((_, tag)) = src.head(at, limits) {
                    o.add(tag, id, at);
                }
            }
        }
        Ok(o)
    }

    /// From the chain itself, from `at` on; and whether it ends before the end of the file.
    fn walked(src: &mut Source, mut at: u64, limits: &Limits) -> Result<(Offsets, bool)> {
        let (mut o, mut n) = (Offsets::default(), 0u64);
        while at < src.dim {
            let Ok((len, tag)) = src.head(at, limits) else {
                return Ok((o, true));
            };
            let id = src
                .bytes(at + 12, 4, limits)
                .ok()
                .and_then(|b| super::u32_at(&b, 0));
            o.add(tag, id.unwrap_or(0), at);
            at += len;
            n += 1;
            limits.ok_entries(n)?;
        }
        Ok((o, false))
    }
}

/// The spectra `analysis.baf_idx` lists and the largest place in `analysis.baf` it names for one of them. The index is a file of its own, so it still
/// says how many spectra a run had when `analysis.baf` is cut. It is a chain of entries: a 12-byte head with the length of the whole entry, a body and a
/// 12-byte tail. The body of a spectrum is 24 bytes, with its tag at 0, its id at 8 and its offset at 16.
pub fn listed(idx: &[u8]) -> (usize, u64) {
    const HEAD: [u8; 8] = [12, 0, 0, 0, 1, 0x50, 0xA0, 0xBF];
    let (mut at, mut spectra, mut last) = (0, 0, 0);
    while let Some(h) = idx.get(at..).filter(|h| h.starts_with(&HEAD)) {
        let len = super::u32_at(h, 8).unwrap_or(0) as usize;
        let Some(entry) = h.get(..len).filter(|e| e.len() >= 24) else {
            break;
        };
        let body = &entry[12..len - 12];
        if body.len() == 24 && super::u32_at(body, 0) == Some(rec::SPECTRUM & 0xFFFF) {
            spectra += 1;
            last = last.max(super::u64_at(body, 16).unwrap_or(0));
        }
        at += len;
    }
    (spectra, last)
}
