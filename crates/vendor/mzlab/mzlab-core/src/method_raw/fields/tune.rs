//! The tune data and the calibration (`opentfraw::RawFileReader::tune_data`) as fields of `method/1`. The same label comes once per polarity and
//! mode, so the key carries the titles above it: `POSITIVE POLARITY/Tube Lens`.

use super::{shown, Field};
use opentfraw::generic_data::{GenericRecord, GenericValue};
use opentfraw::status_log::split_label;

/// The titles above a value: the group, the polarity inside it, the scan mode (quoted in the files) inside the polarity.
#[derive(Default)]
struct Titles([String; 3]);

impl Titles {
    fn step(&mut self, label: &str) {
        let quoted = label.trim().starts_with('"');
        let t = label.trim_matches(|c: char| c.is_whitespace() || "=:\"".contains(c));
        if t.is_empty() {
            return;
        }
        let level = if quoted {
            2
        } else {
            usize::from(t.to_ascii_lowercase().ends_with("polarity"))
        };
        self.0[level] = t.to_string();
        self.0[level + 1..].iter_mut().for_each(String::clear);
    }

    fn key(&self, name: &str) -> String {
        let above = self.0.iter().map(String::as_str);
        let all: Vec<&str> = above.chain([name]).filter(|t| !t.is_empty()).collect();
        all.join("/")
    }
}

/// `Tube Lens (V):` is a name and a unit. Brackets also hold a polarity (`(+)`, `(neg)`), an index (`(12)`) or a remark (`(0 = Automatic)`), which stay
/// in the name, and nothing in `Aux Gas Flow ():`.
fn name_unit(label: &str) -> (String, String) {
    let (name, unit) = split_label(label);
    let is_unit = unit.starts_with(|c: char| c.is_alphabetic() || "%°µ".contains(c))
        && !unit.contains(' ')
        && !matches!(unit.as_str(), "pos" | "neg" | "Low" | "Medium" | "High");
    if !unit.is_empty() && !is_unit {
        return (format!("{name} ({unit})"), String::new());
    }
    (name.trim_end_matches("()").trim_end().to_string(), unit)
}

/// A run made with several tune files has one record for each: the ones after the first are numbered, and left out when they repeat it.
pub fn fields(records: &[GenericRecord]) -> Vec<Field> {
    let mut out: Vec<Field> = Vec::new();
    let mut first = 0;
    for (n, r) in records.iter().enumerate() {
        let origin = match n {
            0 => "thermo-raw:TuneData".to_string(),
            _ => format!("thermo-raw:TuneData#{}", n + 1),
        };
        let v = one(&origin, r);
        let repeated = n > 0
            && v.iter()
                .map(|f| &f.valore)
                .eq(out[..first].iter().map(|f| &f.valore));
        if !repeated {
            out.extend(v);
        }
        if n == 0 {
            first = out.len();
        }
    }
    out
}

/// `Name[0][7]` is the cell `7` of the table `Name[0]`.
fn cell(name: &str) -> Option<(&str, &str)> {
    name.strip_suffix(']')?.rsplit_once('[')
}

fn one(origin: &str, r: &GenericRecord) -> Vec<Field> {
    let mut titles = Titles::default();
    let mut rows: Vec<(String, String, String)> = Vec::new();
    for (label, v) in &r.values {
        if matches!(v, GenericValue::Gap) {
            titles.step(label);
            continue;
        }
        let (value, (name, unit)) = (shown(v), name_unit(label));
        if !value.is_empty() && !name.is_empty() {
            rows.push((titles.key(&name), value, unit));
        }
    }
    let table = |r: &(String, String, String)| cell(&r.0).map(|c| c.0.trim_end().to_string());
    rows.chunk_by(|a, b| table(a).is_some_and(|t| table(b) == Some(t)))
        .flat_map(|run| joined(origin, run, run.first().and_then(table)))
        .collect()
}

/// The cells of one table (a Tribrid has thousands of them) are one field, `cell=value; ...`; anything else is a field of its own.
fn joined(origin: &str, run: &[(String, String, String)], table: Option<String>) -> Vec<Field> {
    if let Some(name) = table.filter(|_| run.len() > 2) {
        let cells: Vec<String> = run
            .iter()
            .filter_map(|(k, v, _)| Some(format!("{}={v}", cell(k)?.1)))
            .collect();
        return vec![Field::new(origin, &name, cells.join("; "))];
    }
    run.iter()
        .map(|(k, v, unit)| {
            let f = Field::new(origin, k, v).unit(unit);
            // the serial numbers and hardware ids of the instrument
            if k.starts_with("Identification/") || k.to_ascii_lowercase().contains("serial") {
                f.id()
            } else {
                f
            }
        })
        .collect()
}

#[cfg(test)]
mod tests;
