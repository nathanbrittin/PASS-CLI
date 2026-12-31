//! The spectra of the run as mzML: one `<spectrum>` per row of `spectra_metadata`, with its scans, precursors and selected ions joined by `source_index`.
//! The arrays are one placeholder per spectrum (`MS:1002841` = `data:N` or `peaks:N`) that `fill::Fill` replaces with the real arrays when the reader asks for the spectrum.
use std::fmt::Write;

use super::auxiliary::Aux;
use super::child::{Precursors, Products, Scans};
use super::head::{esc, param_xml, polarity_xml};
use super::names;
use super::table::{PVal, Param, Table};

/// A column of a metadata table that is one controlled term.
#[derive(Debug, Clone)]
pub struct Mapped {
    pub path: String,
    pub accession: String,
    pub name: String,
    pub unit: Option<String>,
    /// The value of the column is itself a term (a CURIE), or a flag that the term is present.
    pub term: bool,
}

fn std_term(path: &str, acc: &str, unit: Option<&str>, term: bool) -> Mapped {
    Mapped {
        path: path.into(),
        accession: acc.into(),
        name: names::name(acc).into(),
        unit: unit.map(String::from),
        term,
    }
}

/// The columns the specification defines for the spectrum table.
pub fn standard_meta() -> Vec<Mapped> {
    vec![
        std_term("ms_level", "MS:1000511", None, false),
        std_term("spectrum_representation", "MS:1000525", None, true),
        std_term("spectrum_type", "MS:1000559", None, true),
        std_term(
            "lowest_observed_mz",
            "MS:1000528",
            Some("MS:1000040"),
            false,
        ),
        std_term(
            "highest_observed_mz",
            "MS:1000527",
            Some("MS:1000040"),
            false,
        ),
        std_term("base_peak_mz", "MS:1000504", Some("MS:1000040"), false),
        std_term(
            "base_peak_intensity",
            "MS:1000505",
            Some("MS:1000131"),
            false,
        ),
        std_term("total_ion_current", "MS:1000285", None, false),
    ]
}

/// The columns the specification defines for the scan table.
pub fn standard_scans() -> Vec<Mapped> {
    vec![
        std_term("scan_start_time", "MS:1000016", Some("UO:0000031"), false),
        std_term("filter_string", "MS:1000512", None, false),
        std_term(
            "ion_injection_time",
            "MS:1000927",
            Some("UO:0000028"),
            false,
        ),
        std_term("preset_scan_configuration", "MS:1000616", None, false),
    ]
}

pub fn num(v: f64) -> String {
    if v.fract() == 0.0 && v.abs() < 1e15 {
        format!("{}", v as i64)
    } else {
        v.to_string()
    }
}

/// One cvParam of a column value; `None` when the row has no value.
fn term_xml(
    m: &Mapped,
    text: Option<String>,
    n: Option<f64>,
    flag: Option<bool>,
) -> Option<String> {
    let unit = m.unit.as_deref().map(String::from);
    let p = |acc: &str, name: &str, value: Option<PVal>| {
        param_xml(&Param {
            accession: Some(acc.into()),
            name: name.into(),
            value,
            unit: unit.clone(),
        })
    };
    if m.term {
        return match (text, flag) {
            (Some(c), _) if !c.is_empty() => Some(p(&c, names::name(&c), None)),
            (_, Some(true)) => Some(p(&m.accession, &m.name, None)),
            _ => None,
        };
    }
    let value = text.map(PVal::Text).or(n.map(|v| PVal::Text(num(v))))?;
    Some(p(&m.accession, &m.name, Some(value)))
}

/// For each row, the cvParams of the `cols` that have a value there.
pub fn mapped_rows(t: &Table, cols: &[Mapped]) -> Vec<String> {
    let mut rows = vec![String::new(); t.rows];
    for m in cols {
        let (texts, nums, flags) = match t.kind(&m.path) {
            't' => (t.texts(&m.path), Vec::new(), Vec::new()),
            'i' => (
                Vec::new(),
                t.ints(&m.path)
                    .into_iter()
                    .map(|v| v.map(|x| x as f64))
                    .collect(),
                Vec::new(),
            ),
            'f' => (Vec::new(), t.f64s(&m.path), Vec::new()),
            'b' => (Vec::new(), Vec::new(), t.bools(&m.path)),
            _ => continue,
        };
        for (i, row) in rows.iter_mut().enumerate() {
            let x = term_xml(
                m,
                texts.get(i).cloned().flatten(),
                nums.get(i).copied().flatten(),
                flags.get(i).copied().flatten(),
            );
            row.push_str(&x.unwrap_or_default());
        }
    }
    rows
}

pub struct Inputs<'a> {
    pub meta: &'a Table,
    pub scans: Option<&'a Table>,
    pub prec: Option<&'a Table>,
    pub ions: Option<&'a Table>,
    pub products: Option<&'a Table>,
    pub meta_cols: Vec<Mapped>,
    pub scan_cols: Vec<Mapped>,
    /// The arrays that the signal file of profile data / of peaks gives per spectrum (`None`: no file).
    pub data_arrays: Option<Vec<&'a str>>,
    pub peak_arrays: Option<Vec<&'a str>>,
}

/// Spectra written before the size of the whole text is estimated.
const SAMPLE: usize = 256;

/// The array list of a spectrum: placeholders when the data of `source` have `n` arrays per spectrum, else an empty list.
fn array_list(source: &str, n: Option<usize>, k: usize) -> String {
    match n {
        Some(n) if !source.is_empty() => format!(
            "<binaryDataArrayList count=\"{n}\">{}</binaryDataArrayList>",
            placeholder(source, k)
        ),
        _ => "<binaryDataArrayList count=\"0\"/>".into(),
    }
}

/// Adds the `<spectrum>` elements to `xml`, without their list, and gives the spacing model of each spectrum
/// (`polynomial_delta_coordinate_interpolation_parameters`), for null marking.
pub fn build(i: &Inputs, aux: &mut Aux, xml: &mut String) -> Vec<Vec<f64>> {
    let m = i.meta;
    let (ids, pol, repr) = (
        m.texts("id"),
        m.ints("scan_polarity"),
        m.texts("spectrum_representation"),
    );
    let (n_data, n_peaks, dp) = (
        m.ints("number_of_data_points"),
        m.ints("number_of_peaks"),
        m.texts("data_processing_id"),
    );
    let own = mapped_rows(m, &i.meta_cols);
    let extra = m.params("parameters");
    let scans = i.scans.map(|s| Scans::new(s, mapped_rows(s, &i.scan_cols)));
    let precursors = i
        .prec
        .map(|p| Precursors::new(p, i.ions).in_order(&m.ints("ms_level")));
    let products = i.products.map(Products::new);
    let how = m.texts("spectra_combination");
    let start = xml.len();
    for k in 0..m.rows {
        // room for all the spectra from the size of the first ones: a text that doubles takes three times its size for a moment
        if k == SAMPLE {
            let each = (xml.len() - start) / SAMPLE + 1;
            let _ = xml.try_reserve((each + each / 16).saturating_mul(m.rows - SAMPLE));
        }
        let (pts, pk) = (
            n_data[k].unwrap_or(0).max(0),
            n_peaks[k].unwrap_or(0).max(0),
        );
        let profile = repr[k].as_deref() == Some("MS:1000128");
        let source = match (profile, pts > 0, pk > 0) {
            (true, true, _) | (false, true, false) => ("data", pts, i.data_arrays.as_deref()),
            (_, _, true) => ("peaks", pk, i.peak_arrays.as_deref()),
            _ => ("", 0, None),
        };
        let cols = source.2.unwrap_or_default();
        let points = if cols.is_empty() { 0 } else { source.1 };
        let list = match aux.fit(k, cols, points as usize) + cols.len() {
            n if points > 0 => (source.0, Some(n)),
            n => ("aux", (n > 0).then_some(n)),
        };
        let id = ids[k].clone().unwrap_or_else(|| format!("index={k}"));
        let _ = write!(
            xml,
            "<spectrum index=\"{k}\" id=\"{}\" defaultArrayLength=\"{}\"",
            esc(&id),
            source.1
        );
        if let Some(d) = &dp[k] {
            let _ = write!(xml, " dataProcessingRef=\"{}\"", esc(d));
        }
        xml.push('>');
        xml.push_str(&own[k]);
        xml.push_str(&polarity_xml(pol[k]));
        extra[k].iter().for_each(|p| xml.push_str(&param_xml(p)));
        if let Some(s) = &scans {
            s.write(xml, k, &id, how[k].as_deref());
        }
        if let Some(p) = &precursors {
            p.write(xml, k);
        }
        if let Some(p) = &products {
            p.write(xml, k);
        }
        xml.push_str(&array_list(list.0, list.1, k));
        xml.push_str("</spectrum>");
    }
    if m.has("polynomial_delta_coordinate_interpolation_parameters.list.item") {
        m.list_f64("polynomial_delta_coordinate_interpolation_parameters.list.item")
    } else {
        vec![Vec::new(); m.rows]
    }
}

/// The array placeholder that `fill::Fill` replaces.
pub fn placeholder(kind: &str, k: usize) -> String {
    format!("<binaryDataArray encodedLength=\"0\"><cvParam cvRef=\"MS\" accession=\"MS:1002841\" name=\"external HDF5 dataset\" value=\"{kind}:{k}\"/><binary/></binaryDataArray>")
}
