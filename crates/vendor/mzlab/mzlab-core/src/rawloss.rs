//! The nominal neutral losses of the `raw` commands (`docs/studies/RAW_ACCESS_STUDY_2.md` §5, §8): the in-source and product-ion losses an ESI+ chemist
//! looks for first. One list, read by `raw ms2 spectrum` (`loss_name`) and meant for `raw companions`; the same numbers as the `losses` default of
//! `features.companions`. A nominal match names the list entry only: a loss of 28 is written `CO` even where C2H4 also fits.

/// (nominal loss in Da, name), in mass order.
pub const LOSSES: [(i64, &str); 6] = [
    (17, "NH3"),
    (18, "H2O"),
    (28, "CO"),
    (42, "C2H2O"),
    (44, "CO2"),
    (46, "HCOOH"),
];

/// The name of a loss of `da` Da when its nearest whole mass is in the list and it is within `tol` Da of it.
pub fn name_of(da: f64, tol: f64) -> Option<&'static str> {
    let k = da.round();
    if !da.is_finite() || (da - k).abs() > tol {
        return None;
    }
    LOSSES.iter().find(|l| l.0 as f64 == k).map(|l| l.1)
}
