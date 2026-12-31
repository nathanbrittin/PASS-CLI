//! What the user chose for the proteins, from the query.

use super::label::{Kind, Label};
use super::lfq;
use crate::error::{Error, Result};
use crate::routes::Query;

/// What the user chose for the proteins.
#[derive(Debug, Clone, PartialEq)]
pub struct Choices {
    /// The highest error rate of the protein groups listed.
    pub protein_q: f64,
    /// The areas of the runs are brought to the same level.
    pub normalize: bool,
    /// Only the proteins with this text in their accession set the level: what is known not to change.
    pub reference: Option<String>,
    /// Peptide ions two runs must share to be compared.
    pub common: usize,
    /// The lowest share of its own signal a labelled peptide is used with.
    pub purity: f64,
}

/// A spectrum with less than half of its ions from its peptide says more of the others.
pub const PURITY: f64 = 0.5;
/// Of the areas of a SILAC peptide, less than this explained by its forms is another peptide on one of them.
pub const FIT: f64 = 0.7;

impl Choices {
    pub(crate) fn of(q: &Query, label: Option<&Label>) -> Result<Choices> {
        let bad = |name: &str, v: &str| {
            Error::new("err.request.badValue")
                .with("name", name)
                .with("value", v)
        };
        let protein_q = q.num("protq")?.unwrap_or(0.01);
        if !(protein_q > 0.0 && protein_q <= 1.0) {
            return Err(bad("protq", &protein_q.to_string()));
        }
        let normalize = match q.some("normalize") {
            None | Some("median") => true,
            Some("none") => false,
            Some(odd) => return Err(bad("normalize", odd)),
        };
        let common = match q.num("common")? {
            None => lfq::COMMON,
            Some(v) if v.fract() == 0.0 && (1.0..=100.0).contains(&v) => v as usize,
            Some(v) => return Err(bad("common", &v.to_string())),
        };
        let forms = matches!(label, Some(l) if matches!(l.kind, Kind::Silac(_)));
        let usual = if forms { FIT } else { PURITY };
        let purity = q.num("purity")?.unwrap_or(usual);
        if !(0.0..=1.0).contains(&purity) {
            return Err(bad("purity", &purity.to_string()));
        }
        let reference = q.some("reference").map(String::from);
        if let Some(text) = reference.as_ref().filter(|_| !normalize) {
            return Err(bad("reference", text));
        }
        Ok(Choices {
            protein_q,
            normalize,
            reference,
            common,
            purity,
        })
    }
}

/// The query with the fixed modifications of the label, which nobody has to write.
pub(super) fn with_label(q: &Query, label: Option<&Label>) -> Query {
    let Some(label) = label.filter(|l| !l.fixed.is_empty()) else {
        return q.clone();
    };
    let given = q.get("fixed").map_or("Carbamidomethyl@C", str::trim);
    let mut rules: Vec<&str> = match given {
        "none" => vec![],
        text => text
            .split(';')
            .map(str::trim)
            .filter(|t| !t.is_empty())
            .collect(),
    };
    let more = label.fixed.iter().map(String::as_str);
    more.for_each(|r| {
        if !rules.contains(&r) {
            rules.push(r);
        }
    });
    let others = q.0.iter().filter(|(k, _)| k != "fixed").cloned();
    let fixed = ("fixed".to_string(), rules.join(";"));
    Query(others.chain([fixed]).collect())
}
