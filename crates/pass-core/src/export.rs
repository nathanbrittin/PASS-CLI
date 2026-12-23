//! Text exports. Matrix output is written in row chunks so it can be streamed.

use crate::graph::Edge;
use crate::library::{Hit, Library};
use crate::raw::Scans;
use crate::SpectrumSet;
use std::borrow::Cow;
use std::collections::HashMap;
use std::io::{self, Write};

/// One unique label per spectrum: the scan number, suffixed `.2`, `.3`, ... on repeats.
pub fn labels(set: &SpectrumSet) -> Vec<String> {
    let mut seen: HashMap<u32, u32> = HashMap::with_capacity(set.len());
    set.meta
        .iter()
        .map(|m| {
            let count = seen.entry(m.scan).or_insert(0);
            *count += 1;
            if *count == 1 {
                m.scan.to_string()
            } else {
                format!("{}.{count}", m.scan)
            }
        })
        .collect()
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MatrixFormat {
    Csv,
    Tsv,
    /// `{"scans": [...], "matrix": [[...], ...]}`
    Json,
}

pub fn matrix_begin<W: Write>(w: &mut W, format: MatrixFormat, labels: &[String]) -> io::Result<()> {
    let delimiter = match format {
        MatrixFormat::Csv => ",",
        MatrixFormat::Tsv => "\t",
        MatrixFormat::Json => {
            w.write_all(b"{\"scans\":")?;
            serde_json::to_writer(&mut *w, labels)?;
            return w.write_all(b",\"matrix\":[");
        }
    };
    // The corner cell above the row labels is empty.
    let mut line = String::new();
    for label in labels {
        line.push_str(delimiter);
        line.push_str(label);
    }
    line.push('\n');
    w.write_all(line.as_bytes())
}

/// Same text as `{:.4}`, without the formatting machinery for the usual range.
fn push_score(out: &mut Vec<u8>, value: f32) -> io::Result<()> {
    if !(0.0..=1.0).contains(&value) {
        if !value.is_finite() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "a similarity score is not a finite number",
            ));
        }
        return write!(out, "{value:.4}");
    }
    // The product is exact in f64, so this rounds as `{:.4}` does.
    let scaled = (f64::from(value) * 10_000.0).round_ties_even() as u32;
    let digit = |d: u32| b'0' + (d % 10) as u8;
    out.extend_from_slice(&[
        digit(scaled / 10_000),
        b'.',
        digit(scaled / 1000),
        digit(scaled / 100),
        digit(scaled / 10),
        digit(scaled),
    ]);
    Ok(())
}

/// `values` holds whole rows (`k * labels.len()`), starting at row `first_row`.
/// Scores are written with 4 decimals.
pub fn matrix_rows<W: Write>(
    w: &mut W,
    format: MatrixFormat,
    labels: &[String],
    first_row: usize,
    values: &[f32],
) -> io::Result<()> {
    if values.is_empty() {
        return Ok(());
    }
    let n = labels.len();
    if n == 0 || !values.len().is_multiple_of(n) || first_row.checked_add(values.len() / n).is_none_or(|end| end > n) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "matrix rows do not fit the list of scans",
        ));
    }
    let delimiter = if format == MatrixFormat::Tsv { b'\t' } else { b',' };
    let mut line = Vec::with_capacity(n * 7 + 32);
    for (row, scores) in values.chunks_exact(n).enumerate() {
        let row = first_row + row;
        line.clear();
        if format == MatrixFormat::Json {
            if row > 0 {
                line.push(b',');
            }
            line.push(b'[');
        } else {
            line.extend_from_slice(labels[row].as_bytes());
            line.push(delimiter);
        }
        for (col, &score) in scores.iter().enumerate() {
            if col > 0 {
                line.push(delimiter);
            }
            push_score(&mut line, score)?;
        }
        line.push(if format == MatrixFormat::Json { b']' } else { b'\n' });
        w.write_all(&line)?;
    }
    Ok(())
}

pub fn matrix_end<W: Write>(w: &mut W, format: MatrixFormat) -> io::Result<()> {
    if format == MatrixFormat::Json {
        w.write_all(b"]}\n")?;
    }
    Ok(())
}

/// `label,scan,rt_min,precursor_mz,charge,tic,bpi,peaks_raw,peaks_kept`
pub fn spectra_csv<W: Write>(w: &mut W, set: &SpectrumSet) -> io::Result<()> {
    writeln!(w, "label,scan,rt_min,precursor_mz,charge,tic,bpi,peaks_raw,peaks_kept")?;
    for (i, (label, m)) in labels(set).iter().zip(&set.meta).enumerate() {
        writeln!(
            w,
            "{label},{},{:.4},{:.4},{},{},{},{},{}",
            m.scan,
            m.rt_s / 60.0,
            m.precursor_mz,
            m.charge,
            m.tic,
            m.bpi,
            m.raw_peaks,
            set.range(i).len()
        )?;
    }
    Ok(())
}

/// A field of free text from a library, quoted when needed. A leading `=`, `+`,
/// `-` or `@` gets a `'` in front, so that spreadsheets do not evaluate it.
fn csv_text(value: &str) -> Cow<'_, str> {
    let formula = value.starts_with(['=', '+', '-', '@', '\t', '\r']);
    if !formula && !value.contains([',', ';', '"', '\n', '\r']) {
        return Cow::Borrowed(value);
    }
    let guard = if formula { "'" } else { "" };
    // Spreadsheets in some locales split on `;`, which would start a new cell.
    let mut escaped = value.replace('"', "\"\"");
    for sign in ['=', '+', '-', '@'] {
        escaped = escaped.replace(&format!(";{sign}"), &format!(";'{sign}"));
    }
    Cow::Owned(format!("\"{guard}{escaped}\""))
}

pub fn hits_csv_header<W: Write>(w: &mut W) -> io::Result<()> {
    writeln!(
        w,
        "query_index,scan,rt_min,precursor_mz,library_index,name,score,matched,library_precursor_mz,adduct,formula,smiles,inchikey"
    )
}

/// Library search hits, one per line under [`hits_csv_header`]. `query` of a hit
/// is an index into `scans`, `library` one into `library`.
pub fn hits_csv_rows<W: Write>(w: &mut W, hits: &[Hit], library: &Library, scans: &Scans) -> io::Result<()> {
    for hit in hits {
        let (query, entry) = (hit.query as usize, hit.library as usize);
        let (Some(compound), Some(scan)) = (library.compounds.get(entry), scans.scan.get(query)) else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "a search hit refers to a missing spectrum",
            ));
        };
        writeln!(
            w,
            "{query},{scan},{:.4},{:.4},{entry},{},{:.4},{},{:.4},{},{},{},{}",
            scans.rt[query],
            scans.precursor_mz[query],
            csv_text(&compound.name),
            hit.score,
            hit.matched,
            library.spectra.meta[entry].precursor_mz,
            csv_text(&compound.adduct),
            csv_text(&compound.formula),
            csv_text(&compound.smiles),
            csv_text(&compound.inchikey),
        )?;
    }
    Ok(())
}

fn check_edges(set: &SpectrumSet, edges: &[Edge]) -> io::Result<()> {
    if edges
        .iter()
        .any(|e| e.a as usize >= set.len() || e.b as usize >= set.len())
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "a network edge refers to a missing spectrum",
        ));
    }
    Ok(())
}

/// `scan_a,scan_b,score,matched,precursor_mz_a,precursor_mz_b`
pub fn edges_csv<W: Write>(w: &mut W, set: &SpectrumSet, edges: &[Edge]) -> io::Result<()> {
    check_edges(set, edges)?;
    let labels = labels(set);
    writeln!(w, "scan_a,scan_b,score,matched,precursor_mz_a,precursor_mz_b")?;
    for e in edges {
        let (a, b) = (e.a as usize, e.b as usize);
        writeln!(
            w,
            "{},{},{:.4},{},{:.4},{:.4}",
            labels[a], labels[b], e.score, e.matched, set.meta[a].precursor_mz, set.meta[b].precursor_mz
        )?;
    }
    Ok(())
}

fn escape_xml(text: &str) -> String {
    text.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

/// GraphML with node attributes (scan, rt_min, precursor_mz) and edge attributes (score, matched).
/// Only spectra that take part in an edge become nodes.
pub fn graphml<W: Write>(w: &mut W, set: &SpectrumSet, edges: &[Edge]) -> io::Result<()> {
    check_edges(set, edges)?;
    let mut linked = vec![false; set.len()];
    for e in edges {
        linked[e.a as usize] = true;
        linked[e.b as usize] = true;
    }
    w.write_all(
        br#"<?xml version="1.0" encoding="UTF-8"?>
<graphml xmlns="http://graphml.graphdrawing.org/xmlns">
  <key id="scan" for="node" attr.name="scan" attr.type="string"/>
  <key id="rt_min" for="node" attr.name="rt_min" attr.type="double"/>
  <key id="precursor_mz" for="node" attr.name="precursor_mz" attr.type="double"/>
  <key id="score" for="edge" attr.name="score" attr.type="double"/>
  <key id="matched" for="edge" attr.name="matched" attr.type="int"/>
  <graph edgedefault="undirected">
"#,
    )?;
    for (i, label) in labels(set).iter().enumerate().filter(|&(i, _)| linked[i]) {
        let m = &set.meta[i];
        writeln!(
            w,
            "    <node id=\"n{i}\"><data key=\"scan\">{}</data><data key=\"rt_min\">{:.4}</data><data key=\"precursor_mz\">{:.4}</data></node>",
            escape_xml(label),
            m.rt_s / 60.0,
            m.precursor_mz
        )?;
    }
    for e in edges {
        writeln!(
            w,
            "    <edge source=\"n{}\" target=\"n{}\"><data key=\"score\">{:.4}</data><data key=\"matched\">{}</data></edge>",
            e.a, e.b, e.score, e.matched
        )?;
    }
    w.write_all(b"  </graph>\n</graphml>\n")
}
