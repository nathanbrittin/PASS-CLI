//! The file-level metadata of `mzpeak_index.json` (`metadata`) as the head of an mzML: cvList, fileDescription, sampleList, softwareList,
//! scanSettingsList, instrumentConfigurationList, dataProcessingList and the opening of the run.
pub use mzlab_core::xmltree::markup as esc;
use std::fmt::Write;

use mzlab_core::json::Value;

use super::names;
use super::table::{PVal, Param};

/// `mzpeak_write` gives this name to a start time without its offset from UTC, which `start_time` must have.
const LOCAL_START: &str = "startTimeStamp";

/// A JSON scalar as the text of an attribute (`1`, not `1.0`).
pub fn scalar(v: &Value) -> String {
    match v {
        Value::Str(s) => s.clone(),
        Value::Num(n) if n.fract() == 0.0 && n.abs() < 1e15 => format!("{}", *n as i64),
        Value::Num(n) => n.to_string(),
        Value::Bool(b) => b.to_string(),
        _ => String::new(),
    }
}

/// `unitCvRef`, `unitAccession` and `unitName` attributes for a unit CURIE.
fn unit_attrs(u: Option<&str>) -> String {
    match u {
        Some(u) if !u.is_empty() => format!(
            " unitCvRef=\"{}\" unitAccession=\"{}\" unitName=\"{}\"",
            esc(names::cv_ref(u)),
            esc(u),
            esc(names::name(u))
        ),
        _ => String::new(),
    }
}

/// A cvParam (with an accession) or a userParam (without).
pub fn param_xml(p: &Param) -> String {
    let value = match &p.value {
        Some(PVal::Int(v)) => v.to_string(),
        Some(PVal::Float(v)) => v.to_string(),
        Some(PVal::Text(v)) => v.clone(),
        Some(PVal::Bool(v)) => v.to_string(),
        None => String::new(),
    };
    match p.accession.as_deref().filter(|a| !a.is_empty()) {
        Some(a) => format!(
            "<cvParam cvRef=\"{}\" accession=\"{}\" name=\"{}\" value=\"{}\"{}/>",
            esc(names::cv_ref(a)),
            esc(a),
            esc(&p.name),
            esc(&value),
            unit_attrs(p.unit.as_deref())
        ),
        None => format!(
            "<userParam name=\"{}\" value=\"{}\"{}/>",
            esc(&p.name),
            esc(&value),
            unit_attrs(p.unit.as_deref())
        ),
    }
}

/// The params of a JSON object (`parameters`: `[{accession, name, value, unit}]`).
/// The polarity term of a scan (`scan_polarity`: 1 positive, -1 negative); nothing for another value.
pub fn polarity_xml(p: Option<i64>) -> String {
    let (acc, name) = match p {
        Some(1) => ("MS:1000130", "positive scan"),
        Some(-1) => ("MS:1000129", "negative scan"),
        _ => return String::new(),
    };
    param_xml(&Param {
        accession: Some(acc.into()),
        name: name.into(),
        value: None,
        unit: None,
    })
}

pub fn json_params(v: Option<&Value>) -> Vec<Param> {
    v.map_or(&[][..], Value::arr)
        .iter()
        .map(|p| Param {
            accession: p.get("accession").and_then(Value::str).map(String::from),
            name: p
                .get("name")
                .and_then(Value::str)
                .unwrap_or_default()
                .to_string(),
            value: p.get("value").and_then(|v| match v {
                Value::Str(s) => Some(PVal::Text(s.clone())),
                Value::Num(n) if n.fract() == 0.0 && n.abs() < 1e15 => Some(PVal::Int(*n as i64)),
                Value::Num(n) => Some(PVal::Float(*n)),
                Value::Bool(b) => Some(PVal::Bool(*b)),
                _ => None,
            }),
            unit: p.get("unit").and_then(Value::str).map(String::from),
        })
        .collect()
}

pub fn params_xml(v: Option<&Value>) -> String {
    json_params(v).iter().map(param_xml).collect()
}

fn id_of(v: &Value) -> String {
    esc(&v.get("id").map(scalar).unwrap_or_default())
}

fn list<'a>(o: &mut String, tag: &str, items: &'a [Value], each: impl Fn(&'a Value) -> String) {
    if items.is_empty() {
        return;
    }
    let _ = write!(o, "<{tag}List count=\"{}\">", items.len());
    items.iter().for_each(|i| o.push_str(&each(i)));
    let _ = write!(o, "</{tag}List>");
}

fn instrument(c: &Value) -> String {
    let mut x = format!("<instrumentConfiguration id=\"{}\">", id_of(c));
    x.push_str(&params_xml(c.get("parameters")));
    let comps = c.get("components").map_or(&[][..], Value::arr);
    if !comps.is_empty() {
        let _ = write!(x, "<componentList count=\"{}\">", comps.len());
        for k in comps {
            let tag = match k.get("component_type").and_then(Value::str) {
                Some("ionsource") => "source",
                Some("analyzer") => "analyzer",
                _ => "detector",
            };
            let order = k.get("order").map(scalar).unwrap_or_else(|| "1".into());
            let _ = write!(
                x,
                "<{tag} order=\"{}\">{}</{tag}>",
                esc(&order),
                params_xml(k.get("parameters"))
            );
        }
        x.push_str("</componentList>");
    }
    if let Some(s) = c.get("software_id").and_then(Value::str) {
        let _ = write!(x, "<softwareRef ref=\"{}\"/>", esc(s));
    }
    x.push_str("</instrumentConfiguration>");
    x
}

/// `<cvList>`: the vocabularies of the index, or the PSI-MS one when it lists none.
fn cv_list(meta: &Value) -> String {
    let mut o = String::new();
    let cvs = meta.get("cv_list").map_or(&[][..], Value::arr);
    o.push_str("<cvList count=\"");
    let _ = write!(o, "{}\">", cvs.len().max(1));
    if cvs.is_empty() {
        o.push_str("<cv id=\"MS\" fullName=\"Proteomics Standards Initiative Mass Spectrometry Ontology\" URI=\"https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo\"/>");
    }
    for c in cvs {
        let g = |k: &str| esc(&c.get(k).map(scalar).unwrap_or_default());
        let _ = write!(
            o,
            "<cv id=\"{}\" fullName=\"{}\" version=\"{}\" URI=\"{}\"/>",
            g("id"),
            g("full_name"),
            g("version"),
            g("uri")
        );
    }
    o.push_str("</cvList>");
    o
}

/// One `<dataProcessing>` with its methods.
fn data_processing(d: &Value) -> String {
    let mut x = format!("<dataProcessing id=\"{}\">", id_of(d));
    for m in d.get("methods").map_or(&[][..], Value::arr) {
        let sw = m
            .get("software_id")
            .and_then(Value::str)
            .map_or(String::new(), |s| format!(" softwareRef=\"{}\"", esc(s)));
        let _ = write!(
            x,
            "<processingMethod order=\"{}\"{sw}>{}</processingMethod>",
            esc(&m.get("order").map(scalar).unwrap_or_else(|| "1".into())),
            params_xml(m.get("parameters"))
        );
    }
    x.push_str("</dataProcessing>");
    x
}

/// Everything before `<run>`. `meta` is the `metadata` object of the index.
pub fn head(meta: &Value) -> String {
    let mut o = String::from("<?xml version=\"1.0\" encoding=\"utf-8\"?>\n<mzML xmlns=\"http://psi.hupo.org/ms/mzml\" version=\"1.1.0\">\n");
    o.push_str(&cv_list(meta));
    o.push_str("<fileDescription><fileContent>");
    let fd = meta.get("file_description");
    o.push_str(&params_xml(fd.and_then(|f| f.get("contents"))));
    o.push_str("</fileContent>");
    let files = fd
        .and_then(|f| f.get("source_files"))
        .map_or(&[][..], Value::arr);
    list(&mut o, "sourceFile", files, |f| {
        let g = |k: &str| esc(&f.get(k).map(scalar).unwrap_or_default());
        format!(
            "<sourceFile id=\"{}\" name=\"{}\" location=\"{}\">{}</sourceFile>",
            id_of(f),
            g("name"),
            g("location"),
            params_xml(f.get("parameters"))
        )
    });
    o.push_str("</fileDescription>");
    let get = |k: &str| meta.get(k).map_or(&[][..], Value::arr);
    list(&mut o, "sample", get("sample_list"), |s| {
        format!(
            "<sample id=\"{}\" name=\"{}\">{}</sample>",
            id_of(s),
            esc(&s.get("name").map(scalar).unwrap_or_default()),
            params_xml(s.get("parameters"))
        )
    });
    list(&mut o, "software", get("software_list"), |s| {
        format!(
            "<software id=\"{}\" version=\"{}\">{}</software>",
            id_of(s),
            esc(&s.get("version").map(scalar).unwrap_or_default()),
            params_xml(s.get("parameters"))
        )
    });
    list(&mut o, "scanSettings", get("scan_settings_list"), |s| {
        format!(
            "<scanSettings id=\"{}\">{}</scanSettings>",
            id_of(s),
            params_xml(s.get("parameters"))
        )
    });
    list(
        &mut o,
        "instrumentConfiguration",
        get("instrument_configuration_list"),
        instrument,
    );
    list(
        &mut o,
        "dataProcessing",
        get("data_processing_method_list"),
        data_processing,
    );
    o
}

/// `<run ...>` with its attributes; `note` is a problem found when opening, written as a userParam of the run (it reaches the mzML we write).
pub fn run_open(meta: &Value, note: Option<&str>) -> String {
    let run = meta.get("run");
    let g = |k: &str| {
        run.and_then(|r| r.get(k))
            .map(scalar)
            .filter(|s| !s.is_empty())
    };
    let mut o = format!(
        "<run id=\"{}\"",
        esc(&g("id").unwrap_or_else(|| "run".into()))
    );
    if let Some(v) = g("default_instrument_configuration_id") {
        let _ = write!(o, " defaultInstrumentConfigurationRef=\"{}\"", esc(&v));
    }
    if let Some(v) = g("default_source_file_id") {
        let _ = write!(o, " defaultSourceFileRef=\"{}\"", esc(&v));
    }
    let mut params = json_params(run.and_then(|r| r.get("parameters")));
    let is_local = |p: &Param| p.name == LOCAL_START && matches!(p.value, Some(PVal::Text(_)));
    let local = params.iter().position(is_local);
    let local = local.and_then(|i| match params.remove(i).value {
        Some(PVal::Text(t)) => Some(t),
        _ => None,
    });
    if let Some(v) = g("start_time").or(local) {
        let _ = write!(o, " startTimeStamp=\"{}\"", esc(&v));
    }
    o.push('>');
    params.iter().for_each(|p| o.push_str(&param_xml(p)));
    if let Some(n) = note {
        o.push_str(&param_xml(&Param {
            accession: None,
            name: "mzPeak note".into(),
            value: Some(PVal::Text(n.into())),
            unit: None,
        }));
    }
    o
}
