//! The survey scans of the sample. The index keeps every MS1 scan in its MS1 sections, those of a Waters lock mass too (their channel shows them); a feature is
//! made of scans of the sample alone, so what looks for features reads the section through `survey_of`, a view with the reference scans left out.

use std::sync::Arc;

use crate::idxread::{Index, ReadAt, Scan, Section};

/// The place in a view of a scan that is not in it.
pub(crate) const OUT: u32 = u32::MAX;

impl Section {
    /// The scans the arrays of the file hold: more than `n_scans` in a view.
    pub(crate) fn stored(&self) -> usize {
        self.view.as_ref().map_or(self.n_scans, |v| v.len())
    }

    /// Whether some scans of the file are left out: a range of the table then has fewer peaks than it is long.
    pub fn is_view(&self) -> bool {
        self.view.is_some()
    }
}

impl<R: ReadAt> Index<R> {
    /// The CRC-32 the index records of the ten arrays of section `si`: what the section holds, whatever the file is called. `None` for an index written
    /// before the sums and for a view, whose peaks are not all those of the arrays.
    pub fn whole_sums(&self, si: usize) -> Option<[f64; 10]> {
        let sums: [f64; 10] = self.crcs.get(si * 10..si * 10 + 10)?.try_into().ok()?;
        (!self.sections.get(si)?.is_view() && !sums.iter().any(|x| x.is_nan())).then_some(sums)
    }

    /// The m/z window the method declares for the survey scans (`run.scan_window`); None for an index that does not say.
    pub fn declared_window(&self) -> Option<(f64, f64)> {
        let w = self.run.get("scan_window")?;
        Some((w.at(0)?.f64()?, w.at(1)?.f64()?))
    }

    /// No scan of the file states a retention time (`scantable::Table::no_times`): the `rt` of every scan is a 0 that is only a position.
    pub fn no_times(&self) -> bool {
        self.run.get("no_times").and_then(|v| v.bool()) == Some(true)
    }

    /// The retention time `rt` of a scan as an answer shows it: NaN, which JSON writes as `null`, when the file states no time.
    pub fn stated(&self, rt: f64) -> f64 {
        if self.no_times() {
            f64::NAN
        } else {
            rt
        }
    }

    /// The survey scans of the section `pol`, by the rule that made it.
    pub(crate) fn survey_scans(&self, pol: Option<i8>) -> impl Iterator<Item = &Scan> {
        (self.scans.iter())
            .filter(move |s| s.level == 1 && pol.is_none_or(|p| s.polarity == p || s.polarity == 0))
    }

    /// A view of the section `si` as a section of its own, with `n` places.
    pub(crate) fn push_view(&mut self, si: usize, n: usize, view: Vec<u32>, joined: bool) -> usize {
        self.sections.push(Section {
            n_scans: n,
            view: Some(Arc::new(view)),
            joined,
            ..self.sections[si].clone()
        });
        self.arrays.push(None);
        self.arrays_tick.push(0);
        self.fences.push(None);
        let sums = self.crcs.get(si * 10..si * 10 + 10).map(<[f64]>::to_vec);
        self.crcs.extend(sums.unwrap_or_else(|| vec![f64::NAN; 10]));
        self.sections.len() - 1
    }

    /// Makes this index the one of the experiment `tag` of a mixed file (`iteminfo::file_parts`): its sections then hold the scans of that experiment only.
    /// A section with no other scan, and a tag the file does not have, stay as they are. For an index just opened (nothing read from it yet).
    pub fn keep_part(&mut self, tag: &str) {
        let tag = tag.replace('_', " ");
        let parts = crate::iteminfo::file_parts(&self.scans, true);
        let Some(part) = parts.into_iter().find(|p| p.mode != "mrm" && p.tag == tag) else {
            return;
        };
        let inside = |s: &Scan| crate::iteminfo::matches(s, Some(&part));
        let mut made: Vec<(usize, usize)> = Vec::new();
        for k in 0..self.keys.len() {
            let (name, si) = self.keys[k].clone();
            let Some((level, pol)) = name.split_once('/') else {
                continue;
            };
            // one polarity in the file: its key and the key of both name the same section
            if let Some(&(_, view)) = made.iter().find(|m| m.0 == si) {
                self.keys[k].1 = view;
                continue;
            }
            let of_section = |s: &&Scan| {
                level.parse() == Ok(s.level)
                    && match pol {
                        "+" => s.polarity >= 0,
                        "-" => s.polarity <= 0,
                        _ => true,
                    }
            };
            let mut left = 0;
            let view: Vec<u32> = (self.scans.iter().filter(of_section))
                .map(|s| {
                    if !inside(s) {
                        return OUT;
                    }
                    left += 1;
                    left - 1
                })
                .collect();
            let whole = self.sections[si].n_scans;
            if left == 0 || left as usize == view.len() || view.len() != whole {
                continue;
            }
            let to = self.push_view(si, left as usize, view, false);
            made.push((si, to));
            self.keys[k].1 = to;
        }
        self.part = (!made.is_empty()).then(|| Arc::new(part));
    }

    /// `section_of(level, pol)` without the scans of a lock mass: the section itself in a file that has none among the scans of the level, `None` when there is nothing else.
    /// The positions the walks and `arrays` give are those of the scans left; the ranges of `search` stay those of the table.
    pub fn own_of(&mut self, level: u8, pol: Option<i8>) -> Option<usize> {
        let si = self.section_of(level, pol)?;
        if !self.scans.iter().any(|s| s.level == level && s.is_lock()) {
            return Some(si);
        }
        if let Some(v) = self.surveys.iter().find(|v| v.0 == si) {
            return v.1;
        }
        // the scans of the section, by the rule that made it
        let mut left = 0;
        let view: Vec<u32> = (self.scans.iter())
            .filter(|s| s.level == level && pol.is_none_or(|p| s.polarity == p || s.polarity == 0))
            .map(|s| {
                if s.is_lock() {
                    return OUT;
                }
                left += 1;
                left - 1
            })
            .collect();
        let whole = self.sections.get(si)?.n_scans;
        let to = if view.len() != whole || left as usize == view.len() {
            Some(si)
        } else if left == 0 {
            None
        } else {
            Some(self.push_view(si, left as usize, view, false))
        };
        self.surveys.push((si, to));
        to
    }

    /// The section a trace or a mean spectrum of the level is made of: `own_of`, or the lock mass itself when the level has no other scan.
    pub fn trace_section(&mut self, level: u8, pol: Option<i8>) -> Option<usize> {
        let si = (self.own_of(level, pol)).or_else(|| self.section_of(level, pol));
        match self.only {
            Some((of, to)) if si == Some(of) => Some(to),
            _ => si,
        }
    }

    /// The points of a trace of the level (`trace_cycles`).
    pub fn trace_scans(&mut self, level: u8, pol: Option<i8>) -> usize {
        let si = self.trace_cycles(level, pol);
        si.map_or(0, |si| self.sections[si].n_scans)
    }
}

/// One section's arrays that are small enough to keep (per scan).
#[derive(Debug, Clone, Default)]
pub struct ScanArrays {
    pub rt: Vec<f64>,
    pub scan_ids: Vec<i64>,
    pub sumint: Vec<f64>,
    pub bp_mz: Vec<f64>,
    pub bp_inten: Vec<f64>,
}

impl ScanArrays {
    /// The arrays of the file without the scans the view `s` leaves out.
    pub(crate) fn seen_in(self, s: &Section) -> ScanArrays {
        let Some(view) = s.view.as_deref() else {
            return self;
        };
        if s.joined {
            return self.by_cycle(view, s.n_scans);
        }
        ScanArrays {
            rt: seen(view, &self.rt),
            scan_ids: seen(view, &self.scan_ids),
            sumint: seen(view, &self.sumint),
            bp_mz: seen(view, &self.bp_mz),
            bp_inten: seen(view, &self.bp_inten),
        }
    }
}

fn seen<T: Copy>(view: &[u32], v: &[T]) -> Vec<T> {
    let kept = v.iter().zip(view).filter(|x| *x.1 != OUT);
    kept.map(|x| *x.0).collect()
}
