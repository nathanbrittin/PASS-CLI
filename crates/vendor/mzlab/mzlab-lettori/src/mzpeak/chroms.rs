//! The chromatograms of the run as mzML (`chromatograms_metadata` with its precursors and products); their arrays are placeholders like those of the spectra.
use std::fmt::Write;

use super::auxiliary::Aux;
use super::child::{Precursors, Products};
use super::head::{esc, param_xml, polarity_xml};
use super::names;
use super::spectra::placeholder;
use super::table::{Param, Table};

/// `<chromatogramList>`: `cols` are the arrays of `chromatograms_data` (`None`: no data file).
pub fn build(
    meta: &Table,
    prec: Option<&Precursors>,
    products: Option<&Products>,
    cols: Option<&[&str]>,
    aux: &mut Aux,
) -> String {
    let (ids, pol, kind) = (
        meta.texts("id"),
        meta.ints("scan_polarity"),
        meta.texts("chromatogram_type"),
    );
    let (n, dp, params) = (
        meta.ints("number_of_data_points"),
        meta.texts("data_processing_id"),
        meta.params("parameters"),
    );
    let mut xml = format!("<chromatogramList count=\"{}\">", meta.rows);
    for k in 0..meta.rows {
        let id = ids[k]
            .clone()
            .unwrap_or_else(|| format!("chromatogram={k}"));
        let _ = write!(
            xml,
            "<chromatogram index=\"{k}\" id=\"{}\" defaultArrayLength=\"{}\"",
            esc(&id),
            n[k].unwrap_or(0).max(0)
        );
        if let Some(d) = &dp[k] {
            let _ = write!(xml, " dataProcessingRef=\"{}\"", esc(d));
        }
        xml.push('>');
        if let Some(c) = &kind[k] {
            xml.push_str(&param_xml(&Param {
                accession: Some(c.clone()),
                name: names::name(c).into(),
                value: None,
                unit: None,
            }));
        }
        xml.push_str(&polarity_xml(pol[k]));
        params[k].iter().for_each(|p| xml.push_str(&param_xml(p)));
        if let Some(p) = prec {
            p.of_trace(&mut xml, k);
        }
        if let Some(p) = products {
            p.of_trace(&mut xml, k);
        }
        let points = cols.map_or(0, |_| n[k].unwrap_or(0).max(0) as usize);
        let more = aux.fit(k, cols.unwrap_or_default(), points);
        let (kind, all) = match cols {
            Some(c) if points > 0 || more == 0 => ("chrom", c.len() + more),
            _ => ("aux-chrom", more),
        };
        match (all > 0).then_some(all) {
            Some(a) => {
                let _ = write!(
                    xml,
                    "<binaryDataArrayList count=\"{a}\">{}</binaryDataArrayList>",
                    placeholder(kind, k)
                );
            }
            None => xml.push_str("<binaryDataArrayList count=\"0\"/>"),
        }
        xml.push_str("</chromatogram>");
    }
    xml.push_str("</chromatogramList>");
    xml
}
