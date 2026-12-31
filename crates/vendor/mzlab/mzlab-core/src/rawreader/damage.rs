//! The trailer values of a Thermo `.raw` that cannot be real: which ones, how a scan names the fields that hold them, and which fields the
//! instrument only left empty. Used by the userParams of a scan (`extra.rs`).

use opentfraw::ScanParams;

/// Name of the userParam that lists the fields of a scan whose trailer value no instrument writes (`SILENT-DAMAGE-CHECKS`).
pub(super) const DAMAGED_HEADER: &str = "mzLab damaged header";

/// Smallest nonzero magnitude a trailer value can have. A real Orbitrap, ion trap or TSQ trailer gave 4e-6 at the lowest over 54 files from every
/// family; junk bytes read as a 4-byte float give 1e-12 (a repeated 0xAB) or a power of two anywhere in the range, so this one limit finds about
/// half of the junk floats of a record, and a record has dozens (`SILENT-DAMAGE-CHECKS`, `tools/recovery_cases.py` case J1).
const TRAILER_MIN: f64 = 1e-9;

/// The step of a 64-bit `(a / b - 1) * 1e6` around zero. A Fusion trailer holds such a rounding residue in a ppm correction that is zero.
const PPM_STEP: f64 = f64::EPSILON / 2.0 * 1e6;

/// A number no instrument writes in a trailer: not finite, above 1e30 in magnitude, or nonzero below `TRAILER_MIN` and no whole number of `PPM_STEP`.
fn impossible_number(v: f64) -> bool {
    !v.is_finite()
        || v.abs() > 1e30
        || (v != 0.0 && v.abs() < TRAILER_MIN && (v / PPM_STEP).fract() != 0.0)
}

/// `impossible_number` of a trailer value written as text (text that is no number is not judged).
fn impossible(text: &str) -> bool {
    text.parse::<f64>().is_ok_and(impossible_number)
}

/// The NaN a processor makes for a division that has no result, of either sign. An Astral Zoom writes it in `Pre-Accumulation Time (ms)` of a scan that has none:
/// the field is empty, not damaged. Junk bytes give another of the 16 million NaN.
fn is_empty(v: &opentfraw::generic_data::GenericValue) -> bool {
    use opentfraw::generic_data::GenericValue::{Float32, Float64};
    match v {
        Float32(x) => x.to_bits() << 1 == f32::NAN.to_bits() << 1,
        Float64(x) => x.to_bits() << 1 == f64::NAN.to_bits() << 1,
        _ => false,
    }
}

/// The name a trailer field has among the userParams (`trailer_extras_of`), without `opentfraw.`.
fn param_name(label: &str) -> String {
    let words: Vec<&str> = label
        .trim()
        .trim_end_matches(':')
        .split_whitespace()
        .collect();
    format!("trailer.{}", words.join("_"))
}

/// The names of the trailer fields the instrument left empty (`is_empty`): they say nothing, so the scan does without them.
pub(super) fn empty_fields(p: &ScanParams<'_>) -> Vec<String> {
    p.record()
        .values
        .iter()
        .filter(|(_, v)| is_empty(v))
        .map(|(label, _)| param_name(label))
        .collect()
}

/// The labels, in file order, of the float fields of the trailer fields a row reads (`scan_params_known`) that hold a value no instrument writes.
pub(super) fn damaged_known(p: &ScanParams<'_>) -> Vec<String> {
    use opentfraw::generic_data::GenericValue::{Float32, Float64};
    p.record()
        .values
        .iter()
        .filter(|(_, v)| !is_empty(v))
        .filter(|(_, v)| match v {
            Float32(x) => impossible_number(f64::from(*x)),
            Float64(x) => impossible_number(*x),
            _ => false,
        })
        .map(|(label, _)| param_name(label))
        .collect()
}

/// The userParams of a scan without the values that cannot be real: each such field is left out and the scan carries `mzLab damaged header` with
/// the names of the fields (in the key order of the map they come from, `opentfraw.` removed), so a damaged trailer is no longer read as true.
pub(super) fn screen(all: impl Iterator<Item = (String, String)>) -> Vec<(String, String)> {
    let (mut kept, mut bad) = (Vec::new(), Vec::new());
    for (k, v) in all {
        if impossible(&v) {
            bad.push(k.trim_start_matches("opentfraw.").to_string());
        } else {
            kept.push((k, v));
        }
    }
    if !bad.is_empty() {
        kept.push((DAMAGED_HEADER.to_string(), bad.join(",")));
    }
    kept
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_trailer_value_no_instrument_writes_is_left_out_and_named() {
        // the fields come in the order of the map `scan_extras_with` gives (by key), which the marker keeps
        let all = [
            ("opentfraw.agc", "true"),
            ("opentfraw.trailer.Elapsed_Scan_Time_(sec)", "NaN"),
            ("opentfraw.trailer.Ion_Injection_Time_(ms)", "12.5"),
            ("opentfraw.trailer.Conversion_Parameter_B", "-3.4e38"),
            ("opentfraw.trailer.Zero", "0"),
            ("opentfraw.trailer.Tiny", "1e-45"),
        ]
        .map(|(k, v)| (k.to_string(), v.to_string()));
        let got = screen(all.into_iter());
        let keys: Vec<&str> = got.iter().map(|(k, _)| k.as_str()).collect();
        assert_eq!(
            keys,
            [
                "opentfraw.agc",
                "opentfraw.trailer.Ion_Injection_Time_(ms)",
                "opentfraw.trailer.Zero",
                DAMAGED_HEADER
            ]
        );
        assert_eq!(
            got.last().unwrap().1,
            "trailer.Elapsed_Scan_Time_(sec),trailer.Conversion_Parameter_B,trailer.Tiny"
        );
        // a clean scan gets no marker
        let clean = screen([("opentfraw.agc".to_string(), "false".to_string())].into_iter());
        assert_eq!(clean.len(), 1);
    }

    #[test]
    fn a_float_read_from_junk_bytes_is_no_trailer_value_but_the_smallest_real_ones_are() {
        // 0xABABABAB read as a 4-byte float, written as the reader writes it
        assert!(impossible("-0.0000000000012197928"));
        assert!(impossible("1e-10"));
        // the smallest nonzero values of real Orbitrap, ion trap and TSQ trailers (4.3e-6, 8.8e-4), zero and a plain negative
        for ok in ["0.0000043", "0.00088", "0", "-0.0908626", "-1", "4.75e7"] {
            assert!(!impossible(ok), "{ok}");
        }
        // the rounding residue of a 64-bit ppm correction that is zero: (1 + 2^-52 - 1) * 1e6
        for steps in [1.0, 2.0, -2.0] {
            let v = steps * f64::EPSILON / 2.0 * 1e6;
            assert!(!impossible(&v.to_string()), "{v}");
        }
    }

    #[test]
    fn the_nan_of_an_instrument_is_an_empty_field_and_any_other_is_damage() {
        use opentfraw::generic_data::GenericValue::{Float32, Float64};
        assert!(is_empty(&Float32(f32::NAN)) && is_empty(&Float32(-f32::NAN)));
        assert!(is_empty(&Float64(f64::NAN)) && is_empty(&Float64(-f64::NAN)));
        for bits in [0x7fc0_0001, 0xffff_ffff, 0x7fab_abab, 0x7f80_0000u32] {
            assert!(!is_empty(&Float32(f32::from_bits(bits))), "{bits:x}");
        }
        assert!(!is_empty(&Float32(0.0)));
        assert_eq!(param_name(" Wait  Time (ms):"), "trailer.Wait_Time_(ms)");
    }
}
