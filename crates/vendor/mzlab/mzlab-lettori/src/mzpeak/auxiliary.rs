//! The auxiliary arrays of a metadata table: the arrays that are not a column of the signal file, kept as bytes in the row of their spectrum or chromatogram.
//! `Aux::fit` keeps the ones the mzML text can hold and names the others, for the `mzPeak note`; `fill::Fill` writes them next to the arrays of the signal file.
use base64::Engine;
use mzlab_core::mzml::mobility_of;
use mzlab_core::numarray::{Num, ZSTD_ACCESSIONS};
use mzlab_core::numpress;

use super::names;
use super::table::{PVal, Table};

const LIST: &str = "auxiliary_arrays.list.item";
const MZ: &str = "MS:1000514";
const INTENSITY: &str = "MS:1000515";
const NAMED: &str = "MS:1000786";
/// The arrays the engine keeps beside the peaks under their own term: any other becomes a named one (`NAMED`).
const KEPT: [&str; 2] = ["MS:1000516", "MS:1000517"];
/// How many arrays the note names.
const NOTED: usize = 8;

#[derive(Debug, Clone)]
pub struct Array {
    term: String,
    name: String,
    data_type: String,
    compression: String,
    unit: String,
    items: usize,
    bytes: Vec<u8>,
}

#[derive(Default)]
pub struct Aux {
    /// One list per row; none at all when no row has an array.
    rows: Vec<Vec<Array>>,
    /// What was left out, and why, each text once.
    left: Vec<String>,
}

/// What an array is on the axis of its spectrum: two of one role cannot stand together.
fn role(term: &str) -> &str {
    match term {
        // the y values of a flow, pressure or temperature trace
        "MS:1000820" | "MS:1000821" | "MS:1000822" => INTENSITY,
        t if mobility_of(t).is_some() => "mobility",
        t => t,
    }
}

fn unpacks(term: &str) -> bool {
    matches!(term, "MS:1000576" | "MS:1000574")
        || numpress::ACCESSIONS.contains(&term)
        || ZSTD_ACCESSIONS.contains(&term)
}

impl Aux {
    /// The arrays of every row of `t`; their bytes leave the table.
    pub fn take(t: &mut Table) -> Aux {
        let at = |s: &str| format!("{LIST}.{s}");
        let mut out = Aux::default();
        if !t.has(&at("items")) {
            return out;
        }
        let bytes = t.take_bytes(&at("data.list.item"));
        let spans = t.spans(&at("items"));
        if !spans.iter().any(|s| !s.is_empty()) {
            return out;
        }
        let names = t.params_at(&at("name"));
        let texts = |s: &str| t.all_texts(&at(s));
        let (types, packs, units) = (texts("data_type"), texts("compression"), texts("unit"));
        let items = t.all_ints(&at("items"));
        for (span, bytes) in spans.into_iter().zip(bytes) {
            let text = |v: &[Option<String>], i: usize| v.get(i).cloned().flatten();
            let list = span.zip(bytes).filter_map(|(i, bytes)| {
                let p = names.get(i)?.clone()?;
                let own = match p.value {
                    Some(PVal::Text(v)) if !v.is_empty() => v,
                    _ => p.name,
                };
                Some(Array {
                    term: p.accession.unwrap_or_else(|| NAMED.into()),
                    name: own,
                    data_type: text(&types, i).unwrap_or_default(),
                    compression: text(&packs, i).unwrap_or_default(),
                    unit: text(&units, i).or(p.unit).unwrap_or_default(),
                    items: usize::try_from(items.get(i).copied().flatten()?).ok()?,
                    bytes,
                })
            });
            out.rows.push(list.collect());
        }
        out
    }

    /// Keeps the arrays of row `k` that can stand beside its columns (`cols`, of `points` values when it has any) and gives how many they are.
    pub fn fit(&mut self, k: usize, cols: &[&str], points: usize) -> usize {
        let Some(list) = self.rows.get_mut(k).map(std::mem::take) else {
            return 0;
        };
        // without columns the axis among the arrays gives the length
        let axis = list.iter().find(|a| [MZ, "MS:1000595"].contains(&&*a.term));
        let n = match axis {
            Some(a) if points == 0 => a.items,
            _ => points,
        };
        let mut kept: Vec<Array> = Vec::new();
        for a in list {
            let r = role(&a.term);
            let twice = r != NAMED
                && (points > 0 && cols.iter().any(|c| role(c) == r)
                    || kept.iter().any(|b| role(&b.term) == r));
            let why = if a.items != n || n == 0 {
                "not one value for each point"
            } else if Num::of_accession(&a.data_type).is_none() {
                "not numbers"
            } else if !unpacks(&a.compression) {
                "unknown compression"
            } else if twice {
                "a second array of its kind"
            } else {
                kept.push(a);
                continue;
            };
            self.drop(&a.name, why);
        }
        self.rows[k] = kept;
        self.rows[k].len()
    }

    /// Every array is left out: nothing holds the ones of this table.
    pub fn leave(&mut self, why: &str) {
        for row in std::mem::take(&mut self.rows) {
            row.iter().for_each(|a| self.drop(&a.name, why));
        }
    }

    fn drop(&mut self, name: &str, why: &str) {
        let text = format!("{name} ({why})");
        if !self.left.contains(&text) {
            self.left.push(text);
        }
    }

    /// `<binaryDataArray>` of the arrays of row `k` that have `points` values (any, without columns), and their length. The arrays of a `trace` keep their term.
    pub fn xml(&self, k: usize, points: Option<usize>, trace: bool) -> (String, Option<usize>) {
        let list = self.rows.get(k).map_or(&[][..], Vec::as_slice);
        let fits = |a: &&Array| points.is_none_or(|n| a.items == n);
        let own = |a: &Array| {
            let known = role(&a.term) == "mobility" || [MZ, INTENSITY].contains(&&*a.term);
            trace || known || KEPT.contains(&&*a.term)
        };
        let xml = list.iter().filter(fits).map(|a| block(a, own(a))).collect();
        (xml, points.or(list.first().map(|a| a.items)))
    }

    /// The text of the note, none when every array is read.
    pub fn note(all: [&Aux; 3]) -> Option<String> {
        let mut left = all.map(|a| &a.left[..]).concat();
        let more = left.len().saturating_sub(NOTED);
        left.truncate(NOTED);
        let mut text = left.join(", ");
        if more > 0 {
            text.push_str(&format!(" and {more} more"));
        }
        (!text.is_empty()).then(|| format!("auxiliary arrays not read: {text}"))
    }
}

/// One array as the mzML text has it; `own`: under its term, else as a named array.
fn block(a: &Array, own: bool) -> String {
    let (term, name, value) = if own && a.term != NAMED {
        (&*a.term, names::name(&a.term), "")
    } else {
        (NAMED, "non-standard data array", &*a.name)
    };
    let mut head = format!(
        "<binaryDataArray encodedLength=\"0\" arrayLength=\"{}\">",
        a.items
    );
    for t in [&a.data_type, &a.compression] {
        head.push_str(&super::fill::term_xml(t, names::name(t), "", ""));
    }
    head.push_str(&super::fill::term_xml(term, name, value, &a.unit));
    let text = base64::engine::general_purpose::STANDARD.encode(&a.bytes);
    format!("{head}<binary>{text}</binary></binaryDataArray>")
}
