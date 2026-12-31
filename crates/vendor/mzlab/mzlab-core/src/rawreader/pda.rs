//! The diode-array field of a `.raw` (one UV spectrum per instant): its total trace and its matrix, as the optical matrix of the other readers (`DadData`).

use super::RawReader;
#[cfg(any(not(target_family = "wasm"), feature = "uv-out", feature = "mappa-dad"))]
use crate::error::Result;
use crate::mzml::{ChromKind, Chromatogram};

/// The id of the total trace, the one every reader of an optical matrix gives.
pub(super) const TWC: &str = "DAD TWC";

/// The axes and the total of the field, read once. A field that cannot be read counts as none here, and in `lost_detectors`.
pub(super) fn field(l: &mut RawReader) -> Option<&opentfraw::PdaField> {
    if l.pda.is_none() {
        let read = l.raw.pda_field(&mut l.src);
        l.lost_detectors += usize::from(read.is_err());
        l.pda = Some(read.unwrap_or(None));
    }
    l.pda.as_ref()?.as_ref()
}

pub(super) fn total(l: &mut RawReader) -> Option<Chromatogram> {
    let index = usize::from(!l.indice.is_empty());
    field(l).map(|f| Chromatogram {
        index,
        id: TWC.into(),
        kind: ChromKind::Pda,
        q1: None,
        q3: None,
        unit: "mAU".into(),
        time: f.time_min.clone(),
        intensity: f.total_mau.clone(),
    })
}

/// The whole matrix, read from the file at each call: it can be the largest block of the run, so it is not kept.
#[cfg(any(not(target_family = "wasm"), feature = "uv-out", feature = "mappa-dad"))]
pub(super) fn matrix(l: &mut RawReader) -> Result<Option<crate::wiff::dad::DadData>> {
    if field(l).is_none() {
        return Ok(None);
    }
    let Some(Some(f)) = &l.pda else {
        return Ok(None);
    };
    let matrix_mau = l
        .raw
        .pda_matrix(&mut l.src, f)
        .map_err(|e| crate::raw::thermo_error(&e))?;
    let ends = f.time_min.first().zip(f.time_min.last());
    Ok(Some(crate::wiff::dad::DadData {
        time_min: f.time_min.clone(),
        twc_mau: f.total_mau.clone(),
        wavelengths_nm: (0..f.channels)
            .map(|i| f.start_nm + i as f64 * f.step_nm)
            .collect(),
        wl_start_nm: f.start_nm,
        wl_stop_nm: f.stop_nm,
        wl_step_nm: f.step_nm,
        duration_min: ends.map_or(0.0, |(a, b)| b - a),
        matrix_mau,
    }))
}
