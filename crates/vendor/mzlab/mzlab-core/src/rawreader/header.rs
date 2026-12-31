//! The mzML header of a `.raw` (`testata`) and the light one the scan table needs (`testata_tabella`); used by `rawlettore` through `Lettore`.

use super::RawReader;
use crate::error::Result;
use crate::method::{self, sha1_hex};
use crate::mzmlwrite::Header;

/// The ion source the scan filter names, as its PSI-MS term.
fn source_term(kind: &str) -> Option<(&'static str, &'static str)> {
    Some(match kind {
        "ESI" => ("MS:1000073", "electrospray ionization"),
        "NSI" => ("MS:1000398", "nanoelectrospray"),
        "APCI" => ("MS:1000070", "atmospheric pressure chemical ionization"),
        "APPI" => ("MS:1000382", "atmospheric pressure photoionization"),
        "MALDI" => ("MS:1000075", "matrix-assisted laser desorption ionization"),
        "EI" => ("MS:1000389", "electron ionization"),
        "CI" => ("MS:1000071", "chemical ionization"),
        _ => return None,
    })
}

/// The detector that goes with an analyzer of a Thermo instrument: image current for the Orbitrap and the ion cyclotron resonance cell, an electron multiplier for traps, quadrupoles
/// and the Astral analyzer (as msconvert writes it).
fn detector_term(analyzer: &str) -> Option<(&'static str, &'static str)> {
    match analyzer {
        "MS:1000484" | "MS:1000079" => Some(("MS:1000624", "inductive detector")),
        "MS:1000264" | "MS:1000082" | "MS:1000081" | "MS:1003379" => {
            Some(("MS:1000253", "electron multiplier"))
        }
        _ => None,
    }
}

/// The components of the instrument: the source of the first scan filter, the analyzers the scan events use, one detector per kind of analyzer.
/// A kind the file does not say stays out (the writer then puts the generic term). `stages`: the analyzers of one kind in a row (`RunTerms::stages`).
fn components(
    source: Option<&str>,
    analyzers: &[(&'static str, &'static str)],
    stages: usize,
) -> Vec<(String, String, String)> {
    let part = |kind: &str, t: (&str, &str)| (kind.to_string(), t.0.to_string(), t.1.to_string());
    let mut out: Vec<(String, String, String)> = Vec::new();
    out.extend(source.and_then(source_term).map(|t| part("source", t)));
    for a in analyzers {
        let c = part("analyzer", *a);
        if !out.contains(&c) {
            out.extend(std::iter::repeat_n(c, stages));
        }
    }
    for t in analyzers.iter().filter_map(|a| detector_term(a.0)) {
        let c = part("detector", t);
        if !out.contains(&c) {
            out.push(c);
        }
    }
    out
}

/// One configuration per analyzer, as msconvert writes a run whose scans are read by more than one (an Orbitrap with a trap, an Astral MS2 after an
/// Orbitrap MS1): the source, the analyzer and its detector. Fewer than two analyzers: none, the run has the one configuration of `components`.
fn configs(
    source: Option<&str>,
    analyzers: &[(&'static str, &'static str)],
) -> Vec<Vec<(String, String, String)>> {
    if analyzers.len() < 2 {
        return Vec::new();
    }
    analyzers
        .iter()
        .map(|a| components(source, std::slice::from_ref(a), 1))
        .collect()
}

/// The analyzer term a Thermo filter string starts with.
fn filter_analyzer_term(filter: &str) -> Option<&'static str> {
    match filter.split(' ').next()? {
        "ITMS" => Some("MS:1000264"),
        "TQMS" | "SQMS" => Some("MS:1000081"),
        "TOFMS" => Some("MS:1000084"),
        "FTMS" => Some("MS:1000484"),
        "ASTMS" => Some("MS:1003379"),
        _ => None,
    }
}

/// The instrument configuration (1-based, as `Header::configs`) that read a scan with this filter; 0 when the run has one configuration or the filter
/// names no analyzer of the run.
pub(super) fn config_of(l: &mut RawReader, filter: &str) -> u8 {
    let order = l.ic_order.get_or_insert_with(|| {
        opentfraw::mzml::run_terms(&l.raw)
            .analyzers
            .iter()
            .map(|a| a.0)
            .collect()
    });
    if order.len() < 2 {
        return 0;
    }
    let Some(t) = filter_analyzer_term(filter) else {
        return 0;
    };
    // the filter word FTMS is also the one of an LTQ FT, whose cell has its own term
    order
        .iter()
        .position(|a| *a == t || (t == "MS:1000484" && *a == "MS:1000079"))
        .map_or(0, |i| u8::try_from(i + 1).unwrap_or(0))
}

fn source_of(l: &mut RawReader) -> Option<&'static str> {
    crate::method_raw::source_type(&l.raw, &mut l.src)
}

/// String `n` of the instrument identification (2 = serial number, 3 = software version), when the file fills it.
fn inst_id(l: &RawReader, n: usize) -> Option<String> {
    let s = l.raw.inst_id_strings.get(n)?.trim();
    (!s.is_empty()).then(|| s.to_string())
}

/// The acquisition program with the version the file states.
fn acquisition_software(l: &RawReader) -> Vec<(String, String, String)> {
    inst_id(l, 3)
        .map(|v| ("MS:1000532".into(), "Xcalibur".into(), v))
        .into_iter()
        .collect()
}

/// The spectrum type of a precursor-ion (`pr`) or neutral-loss scan, by the word of its filter.
pub(super) fn parent_term(word: &str) -> (&'static str, &'static str) {
    match word {
        "pr" => ("MS:1000341", "precursor ion spectrum"),
        "cnl" => ("MS:1000326", "constant neutral loss spectrum"),
        _ => ("MS:1000325", "constant neutral gain spectrum"),
    }
}

/// The kinds of spectra of `fileContent`, as msconvert lists them: MSn when a scan has level 2 or more, MS1 only when a scan has level 1 (a run whose
/// levels are all unknown keeps the MS1 term the writer puts by default).
fn spectrum_kinds(index: &[crate::readers::ScanEntry]) -> (bool, Vec<(String, String)>) {
    let ms1 = index.iter().any(|r| r.livello == 1);
    let msn = index.iter().any(|r| r.livello >= 2);
    // precursor-ion and neutral-loss scans are named as such, in place of `MSn`
    let mut content: Vec<(String, String)> = Vec::new();
    for r in index.iter().filter(|r| r.livello >= 2) {
        let word = ["pr", "cnl", "cng"]
            .into_iter()
            .find(|w| r.filtro.contains(&format!(" {w} ")));
        let (accession, name) = word.map_or(("MS:1000580", "MSn spectrum"), parent_term);
        if content.iter().all(|(a, _)| a != accession) {
            content.push((accession.into(), name.into()));
        }
    }
    (index.is_empty() || (msn && !ms1), content)
}

/// The header of the mzML: the instrument, the run terms the Thermo converter writes (`opentfraw.*`), the start of the acquisition, the SHA-1 of the
/// file and the `method/1` document, so that the download of a `.raw` loses none of them.
fn file_header(l: &mut RawReader) -> Header {
    if l.sha1.is_none() {
        let len = l.src.len;
        l.sha1 = Some(sha1_hex(&mut l.src.inner, len).ok());
    }
    let sha1 = l.sha1.clone().flatten();
    let t = opentfraw::mzml::run_terms(&l.raw);
    let run = l
        .campioni
        .first()
        .map(|c| c.name.clone())
        .unwrap_or_default();
    let document = crate::raw::method_sha1(&l.raw, &mut l.src, &l.name, sha1.clone(), &l.notes);
    let acquired = t
        .start_timestamp
        .or_else(|| crate::method_raw::fields::clock(l.raw.header.audit_start.time));
    let (no_ms1, content) = spectrum_kinds(&l.indice);
    let mut run_params: Vec<(String, String)> = t.extra;
    run_params.push((method::USERPARAM.to_string(), document));
    Header {
        run,
        sources: vec![l.name.clone()],
        source_sha1: sha1.into_iter().collect(),
        source_cv: vec![
            ("MS:1000563".into(), "Thermo RAW format".into()),
            ("MS:1000768".into(), "Thermo nativeID format".into()),
        ],
        instrument: Some(instrument(&l.raw, t.instrument)),
        components: components(source_of(l), &t.analyzers, t.stages),
        configs: configs(source_of(l), &t.analyzers),
        serial: inst_id(l, 2),
        extra_software: acquisition_software(l),
        acquired,
        run_params,
        no_ms1,
        content,
        software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
        ..Header::default()
    }
}

/// The instrument of the header. A model the vocabulary has no term for (an LCQ Deca XP) keeps its name beside the generic Thermo term: the writer
/// gives it as a `userParam`.
fn instrument(raw: &opentfraw::RawFileReader, term: (String, String)) -> (String, String) {
    match raw.instrument_model {
        Some(model) if term.0 == "MS:1000483" => (term.0, model.to_string()),
        _ => term,
    }
}

/// The fields of `testata` that `scantable::Head::da_testata` reads (sources, instrument, analyzers), without the SHA-1 of the file or the `method/1`
/// document: the table is the same, the header costs a fraction.
fn table_header(l: &mut RawReader) -> Header {
    let t = opentfraw::mzml::run_terms(&l.raw);
    let (no_ms1, content) = spectrum_kinds(&l.indice);
    Header {
        sources: vec![l.name.clone()],
        source_cv: vec![
            ("MS:1000563".into(), "Thermo RAW format".into()),
            ("MS:1000768".into(), "Thermo nativeID format".into()),
        ],
        instrument: Some(instrument(&l.raw, t.instrument)),
        components: components(source_of(l), &t.analyzers, t.stages),
        extra_software: acquisition_software(l),
        no_ms1,
        content,
        ..Header::default()
    }
}

pub(super) fn complete(l: &mut RawReader, c: usize) -> Result<Option<Header>> {
    l.one(c)?;
    Ok(Some(file_header(l)))
}

pub(super) fn leggera(l: &mut RawReader, c: usize) -> Result<Option<Header>> {
    l.one(c)?;
    Ok(Some(table_header(l)))
}

#[cfg(test)]
mod tests;
