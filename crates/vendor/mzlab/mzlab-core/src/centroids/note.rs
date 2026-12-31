//! What the record of a run says of the centroids of one file (`spectra.centroid` of `prov/1`): the values used, where they come from, the warnings. The CLI
//! records it from the conversion it makes; the index of the centroids keeps it (`source.centroids`), so the site, which keeps the index and not the mzML,
//! records the same.

use super::Estimate;
use crate::json::Value;

/// The report of the centroids of one file, in the fields of a job of the record.
#[derive(Clone, Debug)]
pub struct Note {
    /// `{"via": "centroided", "fwhm", "fwhm_basis", "fwhm_model", "threshold", "merged", "saturated"}`.
    pub file: Value,
    /// `(name, value, proof)`: only a measured width is an estimate.
    pub estimates: Vec<(String, Value, Value)>,
    pub warnings: Vec<&'static str>,
}

/// Where the width used comes from: given in the plan, measured on the file, or the fallback (too few isolated peaks).
fn width_basis(given: bool, e: &Estimate) -> &'static str {
    match (given, e.peaks) {
        (true, _) => "given",
        (false, 0) => "fallback",
        _ => "measured",
    }
}

fn obj(fields: Vec<(&str, Value)>) -> Value {
    Value::Obj(fields.into_iter().map(|(k, v)| (k.into(), v)).collect())
}

impl Note {
    /// The note of the centroids made with `e`; `given`: the width is the one of the plan. A fallback width is never called estimated and raises
    /// `warn.centroid.widthFallback`; a merged centroid raises `warn.centroid.merged` (a notice). `fwhm_model` is `single` when one width holds for every m/z.
    pub fn of(e: &Estimate, given: bool) -> Note {
        let basis = width_basis(given, e);
        let (mut estimates, mut warnings) = (Vec::new(), Vec::new());
        match basis {
            "measured" => estimates.push((
                "fwhm".into(),
                Value::Num(e.params.w),
                Value::Str(format!(
                    "median FWHM of {} isolated peaks of the profile scans of the file",
                    e.peaks
                )),
            )),
            "fallback" => warnings.push("warn.centroid.widthFallback"),
            _ => {}
        }
        if e.merged > 0 {
            warnings.push("warn.centroid.merged");
        }
        let model = match e.params.wm {
            Some((a, b)) => obj(vec![("a", Value::Num(a)), ("b", Value::Num(b))]),
            None => Value::Str("single".into()),
        };
        let file = obj(vec![
            ("via", Value::Str("centroided".into())),
            ("fwhm", Value::Num(e.params.w)),
            ("fwhm_basis", Value::Str(basis.into())),
            ("fwhm_model", model),
            ("threshold", Value::Num(e.params.k)),
            ("merged", Value::Num(e.merged as f64)),
            ("saturated", Value::Num(e.saturated as f64)),
        ]);
        Note {
            file,
            estimates,
            warnings,
        }
    }

    /// The note as the report of a job `record_prov` reads: `{"file", "estimates": [{"name", "value", "proof"}], "warnings"}`.
    pub fn json(&self) -> String {
        let estimates = self.estimates.iter().map(|(name, value, proof)| {
            obj(vec![
                ("name", Value::Str(name.clone())),
                ("value", value.clone()),
                ("proof", proof.clone()),
            ])
        });
        let warnings = self.warnings.iter().map(|w| Value::Str((*w).into()));
        crate::flow::value_text(&obj(vec![
            ("file", self.file.clone()),
            ("estimates", Value::Arr(estimates.collect())),
            ("warnings", Value::Arr(warnings.collect())),
        ]))
    }
}
