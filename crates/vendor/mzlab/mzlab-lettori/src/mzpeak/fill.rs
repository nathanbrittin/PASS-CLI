//! Puts the arrays back in the XML: each placeholder (`MS:1002841` = `data:N`, `peaks:N`, `chrom:N`, `uv:N`) of the spectrum or chromatogram that the mzML reader asks for
//! becomes its `<binaryDataArray>` elements, read from the signal files (plain base64, the precision the file has), then its auxiliary arrays (`aux:N`, `aux-chrom:N`: these alone).
use base64::Engine;
use mzlab_core::error::Result;

use super::auxiliary::Aux;
use super::head::esc;
use super::names;
use super::signal::{Series, Signal};
use super::{bad, MARK};
use crate::open::np_rewrite::Externals;

pub struct Fill {
    pub data: Option<Signal>,
    pub peaks: Option<Signal>,
    pub chrom: Option<Signal>,
    pub uv: Option<Signal>,
    pub models: Vec<Vec<f64>>,
    /// The auxiliary arrays of the spectra and of the chromatograms.
    pub aux: (Aux, Aux),
    /// The members missing or damaged, and the cause.
    pub damaged: (usize, &'static str),
}

impl Externals for Fill {
    fn damaged(&self) -> (usize, &'static str) {
        self.damaged
    }

    fn fill(&mut self, xml: Vec<u8>) -> Result<Vec<u8>> {
        let Ok(s) = std::str::from_utf8(&xml) else {
            return Ok(xml);
        };
        if !s.contains(MARK) {
            return Ok(xml);
        }
        const TAG: &str = "</binaryDataArray>";
        let (mut out, mut at, mut length) = (String::with_capacity(s.len()), 0usize, None);
        while let Some(rel) = s[at..].find("<binaryDataArray ") {
            let a = at + rel;
            let Some(end) = s[a..].find(TAG).map(|e| a + e + TAG.len()) else {
                break;
            };
            out.push_str(&s[at..a]);
            out.push_str(&match placeholder(&s[a..end]) {
                Some((kind, k)) => {
                    let (text, n) = self.arrays(kind, k)?;
                    length = Some(n);
                    text
                }
                None => s[a..end].to_string(),
            });
            at = end;
        }
        out.push_str(&s[at..]);
        // the length that the metadata gives can differ from the arrays: the arrays are the truth
        if let (Some(n), Some(a)) = (length, out.find("defaultArrayLength=\"")) {
            let (from, to) = (
                a + 20,
                out[a + 20..].find('"').map_or(a + 20, |e| a + 20 + e),
            );
            out.replace_range(from..to, &n.to_string());
        }
        Ok(out.into_bytes())
    }
}

/// `(kind, index)` of a placeholder block.
fn placeholder(block: &str) -> Option<(&str, u64)> {
    let a = block.find(MARK)?;
    let v = &block[a..];
    let v = &v[v.find("value=\"")? + 7..];
    let v = &v[..v.find('"')?];
    let (kind, k) = v.split_once(':')?;
    Some((kind, k.parse().ok()?))
}

impl Fill {
    fn arrays(&mut self, kind: &str, k: u64) -> Result<(String, usize)> {
        // the spacing models are those of the scans
        let model = match kind {
            "data" | "peaks" => self.models.get(k as usize).cloned().unwrap_or_default(),
            _ => Vec::new(),
        };
        let sig = match kind {
            "data" => self.data.as_mut(),
            "peaks" => self.peaks.as_mut(),
            "uv" => self.uv.as_mut(),
            _ => self.chrom.as_mut(),
        };
        let mut series = match sig {
            _ if kind.starts_with("aux") => Vec::new(),
            Some(s) => s.read(k, &model)?,
            None => return Err(bad(format!("a {kind} array but no {kind} file"))),
        };
        let n = series.first().map_or(0, |s| s.values.len());
        let trace = kind.ends_with("chrom");
        let (row, aux) = match kind {
            "uv" => (usize::MAX, &self.aux.0),
            _ if trace => (k as usize, &self.aux.1),
            _ => (k as usize, &self.aux.0),
        };
        let (more, alone) = aux.xml(row, (n > 0).then_some(n), trace);
        if n == 0 && !more.is_empty() {
            series.clear();
        }
        let text: String = series.iter().map(block).collect();
        Ok((text + &more, alone.unwrap_or(0)))
    }
}

/// `<cvParam>` of an array; without a unit when `unit` is empty.
pub fn term_xml(term: &str, name: &str, value: &str, unit: &str) -> String {
    let unit = match unit {
        "" => String::new(),
        u => format!(
            " unitCvRef=\"{}\" unitAccession=\"{}\" unitName=\"{}\"",
            esc(names::cv_ref(u)),
            esc(u),
            esc(names::name(u))
        ),
    };
    format!(
        "<cvParam cvRef=\"MS\" accession=\"{}\" name=\"{}\" value=\"{}\"{unit}/>",
        esc(term),
        esc(name),
        esc(value)
    )
}

fn block(s: &Series) -> String {
    let (term, bytes): (&str, Vec<u8>) = match s.data_type.as_str() {
        "MS:1000521" => (
            "MS:1000521",
            s.values
                .iter()
                .flat_map(|v| (*v as f32).to_le_bytes())
                .collect(),
        ),
        "MS:1000519" => (
            "MS:1000519",
            s.values
                .iter()
                .flat_map(|v| (*v as i32).to_le_bytes())
                .collect(),
        ),
        "MS:1000522" => (
            "MS:1000522",
            s.values
                .iter()
                .flat_map(|v| (*v as i64).to_le_bytes())
                .collect(),
        ),
        _ => (
            "MS:1000523",
            s.values.iter().flat_map(|v| v.to_le_bytes()).collect(),
        ),
    };
    let text = base64::engine::general_purpose::STANDARD.encode(&bytes);
    format!(
        "<binaryDataArray encodedLength=\"{}\">{}{}{}<binary>{text}</binary></binaryDataArray>",
        text.len(),
        term_xml(term, names::name(term), "", ""),
        term_xml("MS:1000576", "no compression", "", ""),
        term_xml(
            &s.array_type,
            names::name(&s.array_type),
            "",
            s.unit.as_deref().unwrap_or("")
        ),
    )
}
