//! The CSV of a `glycopeptide-search/1` answer, made from the JSON as that of the peptide search. The three levels of evidence stay in columns of their own:
//! peptide, composition and site, each with its confidence.

use crate::csv_out::csv_text;
use crate::json::Value;
use crate::pepsearch::table::{flag, joined, number, text, Table};

const SPECTRA: &str = "scan,rt,mz,charge,isotope,ppm,peptide,sequence,proteins,decoy,peptide_score,peptide_q,peptide_ions,peptide_ions_of,glycan,glycan_decoy,glycan_score,glycan_q,glycan_ions,glycan_ions_of,composition,other_compositions,site,site_confidence,site_ions,score,next\n";
const GLYCOPEPTIDES: &str = "sequence,proteins,decoy,peptide_q,glycan,glycan_decoy,glycan_q,composition,other_compositions,site,site_confidence,site_ions,score,spectra,best_scan\n";

/// A protein that holds the peptide twice is written once.
fn proteins(v: &Value) -> String {
    let held = v.get("proteins").map_or(&[][..], Value::arr);
    let mut names: Vec<&str> = held.iter().map(|p| text(p, "accession")).collect();
    names.dedup();
    csv_text(&names.join(";"), ',')
}

/// The confidence of the composition with the others, then the possible sites with theirs. A site no ion was asked for has no count of ions.
fn doubts(v: &Value) -> [String; 5] {
    let none = Value::Null;
    let (glycan, site) = (
        v.get("composition").unwrap_or(&none),
        v.get("site").unwrap_or(&none),
    );
    [
        text(glycan, "confidence").to_string(),
        joined(glycan, "others", |o| text(o, "glycan").to_string()),
        joined(site, "at", |n| number(Some(n), 0)),
        text(site, "confidence").to_string(),
        number(site.get("ions"), 0),
    ]
}

fn spectrum(m: &Value) -> Vec<String> {
    let n = |key: &str, d: usize| number(m.get(key), d);
    let ions = |key: &str, i: usize| number(m.get(key).and_then(|v| v.at(i)), 0);
    let mut out = vec![
        n("scan", 0),
        n("rt", 4),
        n("mz", 5),
        n("charge", 0),
        n("isotope", 0),
        n("ppm", 3),
        csv_text(text(m, "peptide"), ','),
        text(m, "sequence").to_string(),
        proteins(m),
        flag(m, "decoy"),
        n("peptide_score", 3),
        n("peptide_q", 6),
        ions("peptide_ions", 0),
        ions("peptide_ions", 1),
        text(m, "glycan").to_string(),
        flag(m, "glycan_decoy"),
        n("glycan_score", 3),
        n("glycan_q", 6),
        ions("glycan_ions", 0),
        ions("glycan_ions", 1),
    ];
    out.extend(doubts(m));
    out.extend([n("score", 3), n("next", 3)]);
    out
}

fn glycopeptide(p: &Value) -> Vec<String> {
    let n = |key: &str, d: usize| number(p.get(key), d);
    let mut out = vec![
        text(p, "sequence").to_string(),
        proteins(p),
        flag(p, "decoy"),
        n("peptide_q", 6),
        text(p, "glycan").to_string(),
        flag(p, "glycan_decoy"),
        n("glycan_q", 6),
    ];
    out.extend(doubts(p));
    out.extend([n("score", 3), n("spectra", 0), n("best_scan", 0)]);
    out
}

/// `spectra` or `glycopeptides`.
pub(in crate::pepsearch) fn named(table: &str) -> Option<Table> {
    match table {
        "spectra" => Some((SPECTRA, "matches", spectrum)),
        "glycopeptides" => Some((GLYCOPEPTIDES, "glycopeptides", glycopeptide)),
        _ => None,
    }
}
