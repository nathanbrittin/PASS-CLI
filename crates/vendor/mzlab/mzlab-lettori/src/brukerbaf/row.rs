//! A spectrum of the run: where its records are, its row of the index and the precursors of its mzML.

use mzlab_core::mzmlwrite::Precursore;
use mzlab_core::readers::ScanEntry;

/// A spectrum: where its records are and what the index and the mzML say of it.
pub struct Row {
    pub at: u64,
    pub profile: Option<u64>,
    pub lines: Option<u64>,
    pub id: u32,
    pub blocks: u32,
    pub mode: u8,
    pub precursors: Vec<f32>,
    /// Isolation window (width), collision energy, charge.
    pub width: f64,
    pub energy: f64,
    pub charge: i32,
    /// The dissociation as the file words it.
    pub fragmentation: Option<String>,
    pub window: Option<(f64, f64)>,
    pub base: f64,
}

impl Row {
    /// Broad-band and in-source CID isolate nothing: every ion of the scan range is fragmented.
    pub fn all_ions(&self) -> bool {
        self.precursors.is_empty() && matches!(self.mode, 4 | 5)
    }

    pub fn level(&self) -> u8 {
        if self.all_ions() {
            return 2;
        }
        u8::try_from(self.precursors.len() + 1).unwrap_or(u8::MAX)
    }

    /// The row of the index. An all-ions spectrum takes the whole scan range as its window, as msconvert writes it.
    pub fn entry(&mut self, ft: bool, rt_ms: u32, polarity: u8, tic: f64) -> ScanEntry {
        let precursore = if self.all_ions() {
            let (lo, hi) = self.window.unwrap_or_default();
            self.width = hi - lo;
            (hi > 0.0).then_some((lo + hi) / 2.0)
        } else {
            self.precursors.last().map(|&p| f64::from(p))
        };
        let kind = if ft { "FTICR" } else { "TOF" };
        let energy = (self.energy * 100.0).round() / 100.0;
        let filtro = match (self.level(), self.mode, precursore) {
            (1, ..) => format!("{kind} MS"),
            (_, 4, _) if self.all_ions() => format!("{kind} isCID MS2 @{}", energy),
            (_, 5, _) if self.all_ions() => format!("{kind} bbCID MS2 @{}", energy),
            (l, _, p) => format!("{kind} MS{l} {:.4}@{}", p.unwrap_or(0.0), energy),
        };
        ScanEntry {
            id: format!("scan={}", self.id),
            rt: f64::from(rt_ms) / 60_000.0,
            livello: self.level(),
            polarita: match polarity {
                0 => 1,
                1 => -1,
                _ => 0,
            },
            tic,
            base_peak: Some(self.base),
            filtro,
            precursore,
            position: None,
        }
    }

    /// The dissociation of the last stage: the word of the file, in-source CID by the scan mode.
    pub fn activation(&self) -> Vec<(String, String)> {
        let term = match (self.mode, self.fragmentation.as_deref()) {
            (4, _) if self.all_ions() => {
                Some(("MS:1001880", "in-source collision-induced dissociation"))
            }
            (_, Some(w)) => mzlab_core::mzmlwrite::activation_from_name(w),
            _ => None,
        };
        term.map(|(a, n)| (a.to_string(), n.to_string()))
            .into_iter()
            .collect()
    }

    pub fn chain(&self, precursor: Option<f64>) -> Vec<Precursore> {
        let half = (self.width > 0.0).then_some(self.width / 2.0);
        let last = |target: f64| Precursore {
            selected_mz: (!self.all_ions()).then_some(target),
            charge: (self.charge > 0).then_some(self.charge),
            iso_target: Some(target),
            iso_lower: half,
            iso_upper: half,
            activation: self.activation(),
            energy: (self.energy > 0.0).then(|| ("MS:1000045".to_string(), self.energy)),
            ..Precursore::default()
        };
        // the stages before the last: only their m/z is in the record
        let before = self.precursors.len().saturating_sub(1);
        let mut out: Vec<Precursore> = self.precursors[..before]
            .iter()
            .map(|&p| Precursore {
                selected_mz: Some(f64::from(p)),
                iso_target: Some(f64::from(p)),
                ..Precursore::default()
            })
            .collect();
        out.extend(precursor.map(last));
        if out.len() > 1 {
            for (l, p) in (1..).zip(&mut out) {
                p.ms_level = Some(l);
            }
        }
        out
    }
}
