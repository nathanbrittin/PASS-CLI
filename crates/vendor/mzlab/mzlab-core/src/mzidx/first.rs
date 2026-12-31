//! Pass 1 of the builder: the scans in groups of one level and polarity, their peaks counted and, while they fit, kept.

use super::{reserve, start, Num, Peak, NB};
use crate::error::Result;
use crate::mzidx_spill::{Parts, Spill};
use crate::mzml::Spectrum;

/// The scans of one level and polarity, as pass 1 of the builder sees them: the peaks per 1-unit bucket of m/z and, while they fit, the peaks themselves.
/// A section is the union of the groups it admits, so pass 1 can run before the table (and so the sections) is known.
pub(super) struct Group {
    pub(super) level: u8,
    pub(super) polarity: i8,
    pub(super) counts: Vec<u32>,
    /// The same as seen after rounding the m/z to 32 bits (where a section holds `f32`: only level 1).
    pub(super) counts32: Vec<u32>,
    pub(super) n: u64,
    /// Whether every m/z and every intensity of a group of level 2 or above is exactly a 32-bit number: its arrays are then written so (`narrow`).
    pub(super) exact: [bool; 2],
    /// The peaks are kept rounded to 32 bits (`kept32`, 12 B a peak instead of 24): MS1 of a high-resolution file, whose sections hold `f32`.
    pub(super) f32: bool,
    /// In scan order; `pos` is the number of the scan in the file.
    pub(super) kept: Vec<Peak<f64>>,
    pub(super) kept32: Vec<Peak<f32>>,
}

impl Group {
    pub(super) fn nuovo(level: u8, polarity: i8, f32: bool) -> Group {
        Group {
            level,
            polarity,
            counts: vec![0; NB],
            counts32: if level == 1 { vec![0; NB] } else { Vec::new() },
            n: 0,
            exact: [level >= 2; 2],
            f32: f32 && level == 1,
            kept: Vec::new(),
            kept32: Vec::new(),
        }
    }

    /// Peak `i` of what is kept, as `(mz, intensity, scan)`.
    pub(super) fn peak(&self, i: usize) -> Option<(f64, f64, u32)> {
        if !self.f32 {
            return self.kept.get(i).map(|p| (p.mz, p.it, p.pos));
        }
        self.kept32
            .get(i)
            .map(|p| (p.mz.to64(), p.it.to64(), p.pos))
    }

    #[allow(clippy::cast_possible_truncation)] // the cast is the question: does the value survive it
    fn see_width(&mut self, sp: &Spectrum) {
        // the bits, so that a value that only compares equal (-0.0, a NaN) keeps its 64 bits
        let fits = |x: f64| f64::from(x as f32).to_bits() == x.to_bits();
        if self.exact[0] {
            self.exact[0] = sp.mz.iter().all(|&x| fits(x));
        }
        if self.exact[1] {
            self.exact[1] = (0..sp.mz.len()).all(|j| fits(sp.intensity_f64(j)));
        }
    }

    pub(super) fn held(&self) -> usize {
        // capacity, not length: a vector that doubles holds up to twice what it uses
        self.kept.capacity() * std::mem::size_of::<Peak<f64>>()
            + self.kept32.capacity() * std::mem::size_of::<Peak<f32>>()
    }

    pub(super) fn leave(&mut self) {
        self.kept = Vec::new();
        self.kept32 = Vec::new();
    }
}

/// Pass 1 of the builder: the groups, filled one scan at a time. `budget / 4` bytes of peaks (counted by capacity: a growing vector briefly holds twice) are kept; past that, with a scratch file (`spill`) they go to it
/// split by m/z (`mzidx_spill`) and the rounds read them from there; without one they are dropped and the rounds decode again.
pub(crate) struct First<'a> {
    pub(super) groups: Vec<Group>,
    pub(super) keep: bool,
    pub(super) budget: usize,
    pub(super) visti: usize,
    pub(super) spill: Option<&'a mut dyn Spill>,
    pub(super) parts: Option<Parts>,
    /// Whether the MS1 sections will hold `f32` (`ScanTable::hr1`): known before pass 1 for an mzML, guessed from the first MS1 scan for a reader
    /// (`indovina`); a wrong guess of `true` is undone by `build_after`.
    pub(super) hr1: Option<bool>,
}

impl<'a> First<'a> {
    pub(crate) fn new(budget: usize, spill: Option<&'a mut dyn Spill>) -> First<'a> {
        First {
            groups: Vec::new(),
            keep: true,
            budget,
            visti: 0,
            spill,
            parts: None,
            hr1: None,
        }
    }

    /// `hr1` as the table says it (an mzML) or as the scans seen so far say it (a reader), if it is not known yet; the groups made from now on keep their peaks so.
    pub(crate) fn guess(&mut self, hr1: bool) {
        self.hr1.get_or_insert(hr1);
    }

    /// The next scan of the file, with the level and polarity (+1, -1, 0) of its row.
    #[allow(clippy::indexing_slicing, clippy::cast_possible_truncation)] // the indexes come from the table, checked against `n_scans`
    pub(crate) fn add(&mut self, level: u8, polarity: i8, sp: &Spectrum) -> Result<()> {
        let gi = match self
            .groups
            .iter()
            .position(|g| g.level == level && g.polarity == polarity)
        {
            Some(i) => i,
            None => {
                self.groups
                    .push(Group::nuovo(level, polarity, self.hr1 == Some(true)));
                self.groups.len() - 1
            }
        };
        let g = &mut self.groups[gi];
        g.see_width(sp);
        let n = sp.mz.len();
        let pos = self.visti as u32;
        if self.keep {
            if g.f32 {
                reserve(&mut g.kept32, n)?;
            } else {
                reserve(&mut g.kept, n)?;
            }
        }
        let spill = self.spill.as_deref_mut().map(|s| s as &mut dyn Spill);
        g.put(self.keep, (sp, pos), self.parts.as_mut().zip(spill))?;
        g.n += n as u64;
        self.visti += 1;
        self.too_dense()?;
        if self.keep {
            let held: usize = self.groups.iter().map(Group::held).sum();
            if held > self.budget / 4 {
                self.keep = false;
                if let Some(sp) = self.spill.as_deref_mut() {
                    self.parts = Some(start(&mut self.groups, sp)?);
                }
                self.groups.iter_mut().for_each(Group::leave);
            }
        }
        Ok(())
    }
}
