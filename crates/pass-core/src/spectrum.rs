//! Parsed spectra and the packed (struct-of-arrays) set every later stage works on.

use std::ops::Range;

/// One spectrum as read from the file, before preprocessing.
#[derive(Debug, Clone, Default)]
pub struct RawSpectrum {
    /// 0-based position in the file.
    pub index: u32,
    /// Native scan number, or `index + 1` when the native ID has none.
    pub scan: u32,
    pub ms_level: u8,
    /// True when the file declares profile (not centroided) data.
    pub profile: bool,
    pub rt_s: f32,
    /// Selected-ion m/z, else isolation-window target, else 0.
    pub precursor_mz: f32,
    /// 0 when unknown.
    pub charge: u8,
    /// Lower and upper m/z of the precursor isolation window, if the file gives them.
    pub isolation: Option<[f32; 2]>,
    /// Measured by an ion trap, that is at low resolution.
    pub ion_trap: bool,
    /// 1 positive, -1 negative, 0 unknown.
    pub polarity: i8,
    /// From the file, else computed from the arrays.
    pub tic: f32,
    pub bpi: f32,
    /// Ascending, same length as `intensity`.
    pub mz: Vec<f64>,
    pub intensity: Vec<f32>,
}

#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct SpectrumMeta {
    pub scan: u32,
    pub rt_s: f32,
    pub precursor_mz: f32,
    pub charge: u8,
    pub tic: f32,
    pub bpi: f32,
    /// Peaks before preprocessing.
    pub raw_peaks: u32,
    /// 1 positive, -1 negative, 0 unknown.
    pub polarity: i8,
}

/// Spectra of one MS level. `offsets.len() == len() + 1`; peaks are m/z-ascending.
#[derive(Debug, Clone, PartialEq)]
pub struct SpectrumSet {
    pub offsets: Vec<u32>,
    pub mz: Vec<f32>,
    pub intensity: Vec<f32>,
    pub meta: Vec<SpectrumMeta>,
}

impl Default for SpectrumSet {
    fn default() -> Self {
        Self {
            offsets: vec![0],
            mz: Vec::new(),
            intensity: Vec::new(),
            meta: Vec::new(),
        }
    }
}

impl SpectrumSet {
    pub fn len(&self) -> usize {
        self.meta.len()
    }

    pub fn is_empty(&self) -> bool {
        self.meta.is_empty()
    }

    pub fn push(&mut self, meta: SpectrumMeta, mz: &[f32], intensity: &[f32]) {
        debug_assert_eq!(mz.len(), intensity.len());
        self.mz.extend_from_slice(mz);
        self.intensity.extend_from_slice(intensity);
        self.offsets
            .push(u32::try_from(self.mz.len()).expect("more than u32::MAX peaks"));
        self.meta.push(meta);
    }

    #[inline]
    pub fn range(&self, i: usize) -> Range<usize> {
        self.offsets[i] as usize..self.offsets[i + 1] as usize
    }

    /// `(mz, intensity)` of spectrum `i`.
    #[inline]
    pub fn peaks(&self, i: usize) -> (&[f32], &[f32]) {
        let r = self.range(i);
        (&self.mz[r.clone()], &self.intensity[r])
    }

    /// Copy of the given spectra in the given order.
    pub fn select(&self, order: &[u32]) -> SpectrumSet {
        let peaks = order.iter().map(|&i| self.range(i as usize).len()).sum();
        let mut out = SpectrumSet {
            offsets: Vec::with_capacity(order.len() + 1),
            mz: Vec::with_capacity(peaks),
            intensity: Vec::with_capacity(peaks),
            meta: Vec::with_capacity(order.len()),
        };
        out.offsets.push(0);
        for &i in order {
            let (mz, intensity) = self.peaks(i as usize);
            out.push(self.meta[i as usize], mz, intensity);
        }
        out
    }

    /// Copy with only the `n` most intense peaks of each spectrum, ties going to
    /// the lower m/z, as `LevelParams::top_n` keeps them.
    pub fn strongest(&self, n: usize) -> SpectrumSet {
        let mut out = SpectrumSet {
            offsets: vec![0],
            meta: self.meta.clone(),
            ..Default::default()
        };
        let mut order: Vec<usize> = Vec::new();
        for i in 0..self.len() {
            let (mz, intensity) = self.peaks(i);
            order.clear();
            order.extend(0..mz.len());
            if order.len() > n {
                order.sort_unstable_by(|&a, &b| intensity[b].total_cmp(&intensity[a]).then(a.cmp(&b)));
                order.truncate(n);
                order.sort_unstable();
            }
            out.mz.extend(order.iter().map(|&k| mz[k]));
            out.intensity.extend(order.iter().map(|&k| intensity[k]));
            out.offsets.push(out.mz.len() as u32);
        }
        out
    }

    /// Copy of a contiguous block of spectra.
    pub fn slice(&self, spectra: Range<usize>) -> SpectrumSet {
        let peaks = self.offsets[spectra.start] as usize..self.offsets[spectra.end] as usize;
        let base = self.offsets[spectra.start];
        SpectrumSet {
            offsets: self.offsets[spectra.start..=spectra.end]
                .iter()
                .map(|o| o - base)
                .collect(),
            mz: self.mz[peaks.clone()].to_vec(),
            intensity: self.intensity[peaks].to_vec(),
            meta: self.meta[spectra].to_vec(),
        }
    }
}

const META_BYTES: usize = 8 * 4;

impl SpectrumSet {
    /// Compact little-endian encoding, used to hand blocks to web workers.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(8 + self.offsets.len() * 4 + self.mz.len() * 8 + self.meta.len() * META_BYTES);
        out.extend_from_slice(&(self.meta.len() as u32).to_le_bytes());
        out.extend_from_slice(&(self.mz.len() as u32).to_le_bytes());
        for o in &self.offsets {
            out.extend_from_slice(&o.to_le_bytes());
        }
        for v in self.mz.iter().chain(&self.intensity) {
            out.extend_from_slice(&v.to_le_bytes());
        }
        for m in &self.meta {
            out.extend_from_slice(&m.scan.to_le_bytes());
            out.extend_from_slice(&m.rt_s.to_le_bytes());
            out.extend_from_slice(&m.precursor_mz.to_le_bytes());
            out.extend_from_slice(&u32::from(m.charge).to_le_bytes());
            out.extend_from_slice(&m.tic.to_le_bytes());
            out.extend_from_slice(&m.bpi.to_le_bytes());
            out.extend_from_slice(&m.raw_peaks.to_le_bytes());
            out.extend_from_slice(&i32::from(m.polarity).to_le_bytes());
        }
        out
    }

    /// Inverse of [`SpectrumSet::to_bytes`]; `None` if the buffer is malformed.
    pub fn from_bytes(bytes: &[u8]) -> Option<SpectrumSet> {
        let (words, rest) = bytes.as_chunks::<4>();
        if !rest.is_empty() || words.len() < 2 {
            return None;
        }
        let spectra = u32::from_le_bytes(words[0]) as usize;
        let peaks = u32::from_le_bytes(words[1]) as usize;
        let expected = 2 + (spectra + 1) + 2 * peaks + spectra * (META_BYTES / 4);
        if words.len() != expected {
            return None;
        }
        let (offsets, words) = words[2..].split_at(spectra + 1);
        let (mz, words) = words.split_at(peaks);
        let (intensity, meta) = words.split_at(peaks);
        let float = |w: &[u8; 4]| f32::from_le_bytes(*w);
        let set = SpectrumSet {
            offsets: offsets.iter().map(|w| u32::from_le_bytes(*w)).collect(),
            mz: mz.iter().map(float).collect(),
            intensity: intensity.iter().map(float).collect(),
            meta: meta
                .as_chunks::<{ META_BYTES / 4 }>()
                .0
                .iter()
                .map(|m| SpectrumMeta {
                    scan: u32::from_le_bytes(m[0]),
                    rt_s: float(&m[1]),
                    precursor_mz: float(&m[2]),
                    charge: m[3][0],
                    tic: float(&m[4]),
                    bpi: float(&m[5]),
                    raw_peaks: u32::from_le_bytes(m[6]),
                    // Low byte of the sign-extended value.
                    polarity: m[7][0] as i8,
                })
                .collect(),
        };
        let ordered =
            set.offsets.first() == Some(&0) && set.offsets.last() == Some(&(peaks as u32)) && set.offsets.is_sorted();
        ordered.then_some(set)
    }
}
