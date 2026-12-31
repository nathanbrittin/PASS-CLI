//! What the mzML says of a spectrum of a `.wiff` besides its points (vendor TIC, collision energy, isolation window, scan-type term): read from the sample
//! and experiment named in the spectrum id.

use super::reader::WiffReader;
use crate::mzml::{Chromatogram, Spectrum};

/// userParam of a product-ion spectrum: the collision energy spread (eV) of its experiment (`CES`), which no PSI-MS term covers.
pub const CES_PARAM: &str = "collision energy spread (eV)";

/// The number after `key` in a spectrum id (`sample=2 ... experiment=1`).
fn id_field(id: &str, key: &str) -> Option<usize> {
    id.split_whitespace()
        .find_map(|w| w.strip_prefix(key))
        .and_then(|v| v.parse::<usize>().ok())
}

/// The TIC the index of the file holds for the block of `s`, when the block is where the spectrum number says and the value is usable.
fn header_tic(l: &WiffReader, s: &Spectrum) -> Option<f64> {
    let p = l
        .parts
        .iter()
        .find(|p| Some(p.w.sample as usize) == id_field(&s.id, "sample="))?;
    let r = p.w.records.get(*p.scans.get(s.index)?)?;
    let same = id_field(&s.id, "cycle=") == Some(r.cycle + 1)
        && id_field(&s.id, "experiment=") == Some(r.experiment + 1);
    (same && r.tic.is_finite() && r.tic > 0.0).then_some(r.tic)
}

impl super::Wiff {
    /// The fill time (ms) of the trap for the scan `r` with points `p`.
    pub(super) fn fill_of(&self, r: &super::Record, p: &super::scan::Points) -> Option<f64> {
        let e = self.experiments.get(r.experiment)?;
        e.fill?.of_scan(&p.ranges)
    }
}

impl WiffReader {
    /// Keeps the fill time of scan `k` of injection `c`, read with its points, for the header of its spectrum.
    pub(super) fn note_fill(&mut self, c: usize, k: usize, fill: Option<f64>) {
        let (Some(p), Some(ms)) = (self.parts.get_mut(c), fill) else {
            return;
        };
        if p.fills.len() != p.scans.len() {
            p.fills = vec![f64::NAN; p.scans.len()];
        }
        if let Some(slot) = p.fills.get_mut(k) {
            *slot = ms;
        }
    }
}

#[cfg(not(target_arch = "wasm32"))]
impl WiffReader {
    /// What each reader of the pair keeps for its samples (`Reader::worker_cache_bytes`): the rows of the index, the entries of the scans and, at
    /// most as large as the container, the DAD stream with its matrix.
    pub(super) fn held_bytes(&self) -> usize {
        // the id of a scan names its sample, cycle and experiment
        const ID: usize = 64;
        let row = size_of::<super::Record>() + size_of::<Option<u32>>();
        let entry = size_of::<crate::readers::ScanEntry>() + ID + size_of::<usize>();
        let of = |p: &super::reader::Part| p.w.records.len() * row + p.scans.len() * entry;
        let dad = usize::try_from(self.ole.byte_len()).map_or(usize::MAX, |n| n.saturating_mul(2));
        dad.saturating_add(self.parts.iter().map(of).sum())
    }

    /// Scan `k` of injection `c` holds at most `limit` points, as the opening counted them.
    pub(super) fn points_within(&self, c: usize, k: usize, limit: usize) -> bool {
        let n = self
            .parts
            .get(c)
            .and_then(|p| *p.counts.get(*p.scans.get(k)?)?);
        n.is_some_and(|n| n as usize <= limit)
    }
}

/// The fill time (ms) of the trap for the scan of `s`, when `Reader::scan` read one.
fn fill_time(l: &WiffReader, s: &Spectrum) -> Option<f64> {
    let p = l
        .parts
        .iter()
        .find(|p| Some(p.w.sample as usize) == id_field(&s.id, "sample="))?;
    p.fills.get(s.index).copied().filter(|t| t.is_finite())
}

/// The method stores the energy of a negative-mode experiment with a minus sign; the mzML term is the energy in eV, so its magnitude (as msconvert writes it).
pub(super) fn energy_magnitude(ce: f64) -> f64 {
    ce.abs()
}

/// What the mzML says of a spectrum besides its points: the collision energy and isolation window of its experiment, and (readers module) the spectrum
/// type (CV term) of precursor-ion and neutral-loss scans.
pub(super) fn extra_of(l: &WiffReader, s: &Spectrum) -> crate::mzmlwrite::SpectrumExtra {
    let number = id_field(&s.id, "experiment=");
    let part = id_field(&s.id, "sample=")
        .and_then(|n| l.parts.iter().find(|p| p.w.sample as usize == n))
        .zip(number);
    let e = part.and_then(|(p, e)| p.w.experiments.get(e.wrapping_sub(1)));
    let charge = part
        .zip(id_field(&s.id, "cycle="))
        .and_then(|((p, e), c)| p.w.charge_of(c.checked_sub(1)?, e.checked_sub(1)?));
    // the vendor TIC of the block in every build: the engine (no `estesi`) writes the same mzML and index as the CLI and the app
    let mut extra = crate::mzmlwrite::SpectrumExtra {
        tic: header_tic(l, s),
        // as msconvert writes it
        preset: number.and_then(|n| u32::try_from(n).ok()),
        charge: charge.map(i32::from),
        ..Default::default()
    };
    let Some(e) = e else { return extra };
    (extra.ce, extra.iso_half) = (e.ce.map(energy_magnitude), e.iso_half);
    extra.window = e.range.map(|[a, b]| (a, b));
    extra.beam = super::modes::beam_type(e.code);
    if let Some(v) = e.ces {
        extra.params.push((CES_PARAM.into(), v.to_string()));
    }
    // no CV term for a spread (the PSI-MS ramp terms are another thing); the declustering potential has one (`MS:1000875`, written in every build)
    extra.declustering = e.dp;
    extra.fill_ms = fill_time(l, s);
    if let Some(p) = e.parent {
        extra
            .params
            .push((super::modes::PARENT_PARAM.into(), p.to_string()));
    }
    if e.code == Some(super::modes::CODE_PRECURSOR_ION) {
        // Q3 stays on a product and Q1 is scanned: the fixed mass is no precursor (`Wiff::precursor_of`), as ProteoWizard writes it
        (extra.product, extra.product_half) = (e.precursor, extra.iso_half.take());
    }
    // no precursor, so no `<activation>` for the energy
    if let (Some(super::modes::CODE_PRECURSOR_ION | super::modes::CODE_NEUTRAL_LOSS), Some(ce)) =
        (e.code, e.ce)
    {
        extra.ce = None;
        let ce = energy_magnitude(ce).to_string();
        extra.params.push((super::modes::CE_PARAM.into(), ce));
    }
    if let (Some(super::modes::CODE_NEUTRAL_LOSS), Some(l)) = (e.code, e.fixed) {
        extra.no_window = true;
        extra
            .params
            .push((super::modes::LOSS_PARAM.into(), l.to_string()));
    }
    if let Some(sg) = super::modes::tag(e.code) {
        extra
            .params
            .push((super::modes::SCAN_TYPE_PARAM.into(), sg.into()));
    }
    #[cfg(feature = "estesi")]
    if let Some((acc, name)) = super::extended::spectrum_term(e.code) {
        extra.params.push((format!("cv:{acc}"), name.to_string()));
    }
    extra
}

/// The trace of the optical detector named `id` (`DAD TWC`, `DAD <nm> nm`).
pub(super) fn dad_chrom(dad: Option<&super::dad::DadData>, id: &str) -> Option<Chromatogram> {
    let dad = dad?;
    if id == "DAD TWC" || id.eq_ignore_ascii_case("pda") {
        return Some(dad.twc_chromatogram(0));
    }
    let nm: f64 = id
        .strip_prefix("DAD ")?
        .strip_suffix(" nm")?
        .trim()
        .parse()
        .ok()?;
    dad.wavelength_chromatogram(nm, None, 0)
}

#[cfg(test)]
mod tests {
    use super::energy_magnitude;

    #[test]
    fn the_energy_of_a_negative_mode_experiment_has_no_minus_sign() {
        assert_eq!(energy_magnitude(-35.0), 35.0);
        assert_eq!(energy_magnitude(35.0), 35.0);
    }
}
