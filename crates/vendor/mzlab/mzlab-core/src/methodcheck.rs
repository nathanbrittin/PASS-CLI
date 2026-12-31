//! `check_against` and `method_kind` of `mzlab/reader/methodinfo.py`: a method (`.dam`, `.meth`, `.EXP`) against what an mzML says about its own acquisition.

use crate::json::{fmt_g, Out, Value};
use crate::methodinfo::{Experiment, Kind, Lc, Method};

/// A text of a row: plain, or an i18n message `{"key", "params"}`.
pub enum Cell {
    S(String),
    M(&'static str, Vec<(&'static str, Param)>),
}

pub enum Param {
    S(String),
    I(i64),
}

pub struct Row {
    pub what: Cell,
    pub method: Cell,
    pub data: Cell,
    pub status: &'static str,
}

fn msg(key: &'static str) -> Cell {
    Cell::M(key, vec![])
}

fn s(x: impl Into<String>) -> Cell {
    Cell::S(x.into())
}

/// The label of a transition; of a SIM ion (no Q3) its m/z alone.
fn transition(q1: f64, q3: f64) -> Cell {
    if q3.is_nan() {
        return Cell::M("chk.ion", vec![("q1", Param::S(fmt_g(q1)))]);
    }
    Cell::M("chk.transition", vec![("q1", Param::S(fmt_g(q1))), ("q3", Param::S(fmt_g(q3)))])
}

impl Cell {
    fn write(&self, o: &mut Out) {
        match self {
            Cell::S(t) => {
                o.str(t);
            }
            Cell::M(k, ps) => {
                o.raw("{\"key\":").str(k).raw(",\"params\":{");
                for (i, (n, p)) in ps.iter().enumerate() {
                    o.raw(if i > 0 { "," } else { "" }).str(n).raw(":");
                    match p {
                        Param::S(t) => o.str(t),
                        Param::I(v) => o.int(*v),
                    };
                }
                o.raw("}}");
            }
        }
    }
}

pub fn write_rows(rows: &[Row], o: &mut Out) {
    o.raw("[");
    for (i, r) in rows.iter().enumerate() {
        o.raw(if i > 0 { ",{\"what\":" } else { "{\"what\":" });
        r.what.write(o);
        o.raw(",\"method\":");
        r.method.write(o);
        o.raw(",\"data\":");
        r.data.write(o);
        o.raw(",\"status\":").str(r.status).raw("}");
    }
    o.raw("]");
}

fn nums(v: Option<&Value>) -> Vec<f64> {
    v.map(|a| a.arr().iter().filter_map(Value::f64).collect()).unwrap_or_default()
}

fn truthy_num(v: Option<&Value>) -> Option<f64> {
    v.and_then(Value::f64).filter(|x| *x != 0.0)
}

fn mrm_rows(rows: &mut Vec<Row>, m_tr: &[&crate::methodinfo::Transition], data: &Value) {
    let d_tr: Vec<&Value> = data.get("transitions").map(|a| a.arr().iter().collect()).unwrap_or_default();
    let mut used = vec![false; d_tr.len()];
    let g = |x: &Value, k: &str| x.get(k).and_then(Value::f64);
    for t in m_tr {
        let hit = (0..d_tr.len()).find(|&i| match (g(d_tr[i], "q1"), g(d_tr[i], "q3")) {
            (Some(a), Some(b)) => !used[i] && (a - t.q1).abs() <= 0.2 && (b - t.q3).abs() <= 0.2,
            // a SIM ion: neither side has a Q3
            (Some(a), None) => !used[i] && t.q3.is_nan() && (a - t.q1).abs() <= 0.2,
            _ => false,
        });
        let mtxt = match t.ce {
            Some(ce) => format!("CE {} eV, dwell {} ms", fmt_g(ce), fmt_g(t.dwell)),
            None => format!("dwell {} ms", fmt_g(t.dwell)),
        };
        let Some(h) = hit else {
            rows.push(Row { what: transition(t.q1, t.q3), method: s(mtxt), data: msg("chk.absentFile"), status: "diff" });
            continue;
        };
        used[h] = true;
        let x = d_tr[h];
        let (ce, dwell) = (g(x, "ce"), g(x, "dwell").map(|d| if d < 5.0 { d * 1000.0 } else { d }));
        // the method of a negative-mode run stores the energy with its sign, the data its magnitude
        let ok = ce.is_none_or(|c| t.ce.is_none_or(|m| (c.abs() - m.abs()).abs() < 0.5)) && dwell.is_none_or(|d| (d - t.dwell).abs() < 1.0);
        let got = match (ce, dwell) {
            (Some(c), Some(d)) => s(format!("CE {} eV, dwell {} ms", fmt_g(c), fmt_g(d))),
            (None, Some(d)) if t.q3.is_nan() => s(format!("dwell {} ms", fmt_g(d))),
            _ => msg("chk.present"),
        };
        rows.push(Row { what: transition(t.q1, t.q3), method: s(mtxt), data: got, status: if ok { "ok" } else { "diff" } });
    }
    for (i, x) in d_tr.iter().enumerate() {
        if let (false, Some(q1)) = (used[i], g(x, "q1")) {
            rows.push(Row { what: transition(q1, g(x, "q3").unwrap_or(f64::NAN)), method: msg("chk.absentMethod"), data: msg("chk.presentFile"), status: "diff" });
        }
    }
}

/// The run time, and the diode array of a method that describes one.
fn lc_rows(rows: &mut Vec<Row>, lab: &Method, lc: &Lc, data: &Value) {
    if let (Some(rt), Some(mx)) = (lc.run_time.filter(|r| *r != 0.0), truthy_num(data.get("rt_max"))) {
        rows.push(Row {
            what: msg("chk.runTime"),
            method: s(fmt_g(rt)),
            data: Cell::M("chk.reachesTo", vec![("t", Param::S(format!("{mx:.1}")))]),
            status: if mx <= rt + 0.1 { "ok" } else { "diff" },
        });
    }
    // only a `.dam` describes the LC stack: the run time of another format says nothing about a diode array
    let has = data.get("pda").and_then(Value::bool).unwrap_or(false);
    if lab.maker.is_empty() || lc.pda.start.is_some() || !lc.channels.is_empty() {
        rows.push(Row { what: msg("chk.pda"), method: msg("chk.pdaOn"), data: msg(if has { "chk.pdaSignal" } else { "chk.pdaNone" }), status: if has { "ok" } else { "diff" } });
    }
}

/// Rows `{what, method, data, status}` (`ok`, `diff`, `na`) comparing the method `lab` with `data`, the `Item.method()` of the file.
pub fn check_against(data: &Value, lab: &Method) -> Vec<Row> {
    let mut rows = Vec::new();
    if lab.experiments.is_empty() {
        return rows;
    }
    let kind = data.get("kind").and_then(Value::str).unwrap_or("");
    // a method that mixes transitions and scans is compared with the part of it this item is made of
    let is_mrm = |e: &&Experiment| matches!(e.kind, Kind::Mrm(_));
    let m_mrm = if kind == "mrm" { lab.experiments.iter().any(|e| is_mrm(&e)) } else { lab.experiments.iter().all(|e| is_mrm(&e)) };
    let scans: Vec<&Experiment> = lab.experiments.iter().filter(|e| !is_mrm(e)).collect();
    let d_name = match kind {
        "full" => msg("chk.type.full"),
        "ms2" => msg("chk.type.ms2"),
        "mrm" => s("MRM"),
        _ => msg("chk.type.unknown"),
    };
    let ok = (kind == "mrm") == m_mrm && ["full", "ms2", "mrm"].contains(&kind);
    rows.push(Row { what: msg("chk.type"), method: if m_mrm { s("MRM") } else { msg("chk.type.scan") }, data: d_name, status: if ok { "ok" } else { "diff" } });
    if kind == "mrm" && m_mrm {
        let m_tr: Vec<_> = lab.experiments.iter().flat_map(|e| if let Kind::Mrm(t) = &e.kind { t.iter().collect() } else { vec![] }).collect();
        if m_tr.is_empty() && data.get("transitions").is_some_and(|t| !t.arr().is_empty()) {
            // the table of the method was not read (older `.dam` layout, damaged stream): nothing to compare, not a difference of each transition
            rows.push(Row { what: s("MRM"), method: msg("chk.notDecodable"), data: msg("chk.presentFile"), status: "na" });
        } else {
            mrm_rows(&mut rows, &m_tr, data);
        }
    } else if (kind == "full" || kind == "ms2") && !m_mrm {
        let rngs: Vec<Option<[f64; 2]>> = scans.iter().map(|e| if let Kind::Scan { range, .. } = &e.kind { *range } else { None }).collect();
        let win = data.get("scan_window").filter(|w| !w.is_null()).map(|w| nums(Some(w)));
        let all = rngs.iter().all(Option::is_some);
        let w = win.as_ref().filter(|w| w.len() >= 2);
        if let (Some(w), true) = (w, all) {
            let lo = rngs.iter().flatten().map(|r| r[0]).fold(f64::INFINITY, f64::min);
            let hi = rngs.iter().flatten().map(|r| r[1]).fold(f64::NEG_INFINITY, f64::max);
            let ok = (lo - w[0]).abs() <= 1.0 && (hi - w[1]).abs() <= 1.0;
            rows.push(Row { what: msg("chk.massRange"), method: s(format!("{}-{}", fmt_g(lo), fmt_g(hi))), data: s(format!("{}-{}", fmt_g(w[0]), fmt_g(w[1]))), status: if ok { "ok" } else { "diff" } });
        } else if let Some(w) = w {
            rows.push(Row { what: msg("chk.massRange"), method: msg("chk.notDecodable"), data: s(format!("{}-{}", fmt_g(w[0]), fmt_g(w[1]))), status: "na" });
        }
        if kind == "ms2" {
            let mut ces: Vec<f64> = lab.experiments.iter().flat_map(|e| if let Kind::Scan { ce, .. } = &e.kind { ce.clone() } else { vec![] }).collect();
            crate::sortc::by(&mut ces, f64::total_cmp);
            ces.dedup();
            let mut dce = nums(data.get("ce"));
            crate::sortc::by(&mut dce, f64::total_cmp);
            if !ces.is_empty() && !dce.is_empty() {
                let ok = ces.len() == dce.len() && ces.iter().zip(&dce).all(|(a, b)| (a - b).abs() < 0.5);
                let j = |v: &[f64]| v.iter().map(|x| fmt_g(*x)).collect::<Vec<_>>().join(", ");
                rows.push(Row { what: msg("chk.ce"), method: s(j(&ces)), data: s(j(&dce)), status: if ok { "ok" } else { "diff" } });
            }
            let prec = nums(data.get("precursors"));
            if !prec.is_empty() {
                let list = prec.iter().map(|x| fmt_g(*x)).collect::<Vec<_>>().join(", ");
                rows.push(Row {
                    what: msg("chk.experiments"),
                    method: s(scans.len().to_string()),
                    data: Cell::M("chk.precursorsN", vec![("n", Param::I(prec.len() as i64)), ("list", Param::S(list))]),
                    status: if prec.len() == scans.len() { "ok" } else { "diff" },
                });
            }
        }
    }
    if let Some(lc) = &lab.lc {
        lc_rows(&mut rows, lab, lc, data);
    }
    if let Some(row) = polarity_row(&lab.polarity, data.get("polarity").and_then(Value::str).unwrap_or("")) {
        rows.push(row);
    }
    if let Some(inst) = data.get("instrument").and_then(Value::str).filter(|i| !i.trim().is_empty()) {
        rows.push(vendor_row(lab.maker, inst));
    }
    rows
}

/// The polarity row: what the method declares against the polarity of the file (`positive`, `negative`, `mixed`); none when either side does not say.
fn polarity_row(declared: &[&str], file: &str) -> Option<Row> {
    let word = |p: &str| match p {
        "positive" => msg("chk.pol.positive"),
        "negative" => msg("chk.pol.negative"),
        _ => msg("chk.pol.mixed"),
    };
    if declared.is_empty() || !["positive", "negative", "mixed"].contains(&file) {
        return None;
    }
    let method = if declared.len() > 1 { "mixed" } else { declared[0] };
    Some(Row { what: msg("chk.polarity"), method: word(method), data: word(file), status: if method == file { "ok" } else { "diff" } })
}

/// Words an instrument name of a maker carries (ProteoWizard writes the model, often with no maker name). The default maker is SCIEX (`.dam`, `.wiff`);
/// a new method format sets `Method::maker` and adds its words here.
const MAKERS: [(&str, &[&str]); 4] = [
    ("SCIEX", &["sciex", "applied biosystems", "mds", "api ", "qtrap", "q trap", "triple tof", "tripletof", "qstar"]),
    ("Thermo", &["thermo", "orbitrap", "exploris", "exactive", "astral", "tsq", "ltq", "lcq", "velos", "fusion", "altis", "quantiva", "endura", "vantage"]),
    ("Waters", &["waters", "micromass", "xevo", "synapt", "quattro", "acquity", "vion", "tqd", "tq-s", "tq-xs", "zspray", "select series", "lct premier", "q-tof micro", "q-tof premier", "q-tof ultima"]),
    ("Shimadzu", &["shimadzu", "lcms-", "lcms 80", "gcms-", "nexera", "labsolutions"]),
];

/// The instrument row: the maker of the method against the (named) instrument of the file.
fn vendor_row(maker: &str, inst: &str) -> Row {
    let maker = if maker.is_empty() { "SCIEX" } else { maker };
    let low = inst.trim().to_lowercase();
    let words = MAKERS.iter().find(|m| m.0 == maker).map_or(&[][..], |m| m.1);
    let status = if words.iter().any(|w| low.contains(w)) { "ok" } else { "diff" };
    Row { what: msg("chk.instrument"), method: s(maker), data: s(inst.trim()), status }
}

fn word_at(b: &[u8], i: usize, len: usize) -> bool {
    let w = |c: u8| c.is_ascii_alphanumeric() || c == b'_';
    (i == 0 || !w(b[i - 1])) && (i + len >= b.len() || !w(b[i + len]))
}

/// `\bword\b` anywhere in `name`.
fn has_word(name: &str, word: &str) -> bool {
    name.match_indices(word).any(|(i, _)| word_at(name.as_bytes(), i, word.len()))
}

/// Experiment type a method is for: `mrm` (decoded), `ms2` or `full` (only the NAME says), `None` when it cannot be said.
pub fn method_kind(lab: &Method) -> Option<&'static str> {
    if !lab.experiments.is_empty() && lab.experiments.iter().all(|e| matches!(e.kind, Kind::Mrm(_))) {
        return Some("mrm");
    }
    let n = lab.name.to_lowercase();
    let epi = n.match_indices("epi").any(|(i, _)| i + 3 >= n.len() || !(n.as_bytes()[i + 3].is_ascii_alphanumeric() || n.as_bytes()[i + 3] == b'_'));
    if ["ms2", "msms", "ms-ms", "product", "prodotti"].iter().any(|k| n.contains(k)) || epi {
        return Some("ms2");
    }
    if n.contains("full") || n.contains("scan") || ["q1", "ems", "ms1"].iter().any(|k| has_word(&n, k)) {
        return Some("full");
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::methodinfo::Transition;

    /// The transition row (after the scan-type row): a negative-mode method (energy stored as -20) agrees with data that carry the magnitude (20); a different magnitude still differs.
    #[test]
    fn a_negative_mode_energy_matches_its_magnitude() {
        let t = Transition { q1: 364.1, q3: 194.1, dwell: 25.0, ce: Some(-20.0), ..Default::default() };
        let lab = Method { name: String::new(), sample: None, source: vec![], compound: vec![], file: vec![], experiments: vec![Experiment { index: 0, period: 0, kind: Kind::Mrm(vec![t]), damaged: vec![], fill: None, q1_resolution: None }], lc: None, maker: "", polarity: vec![] };
        let status = |ce: f64| {
            let data = crate::json::parse(format!(r#"{{"kind":"mrm","transitions":[{{"q1":364.1,"q3":194.1,"ce":{ce},"dwell":0.025}}]}}"#).as_bytes()).unwrap();
            check_against(&data, &lab)[1].status
        };
        assert_eq!(status(20.0), "ok");
        assert_eq!(status(30.0), "diff");
    }

    /// The instrument row: a SCIEX name agrees with a `.dam`, another maker differs, an unnamed instrument (or no `instrument` key) has no row.
    #[test]
    fn the_instrument_row_compares_the_maker() {
        let lab = Method { name: String::new(), sample: None, source: vec![], compound: vec![], file: vec![], experiments: vec![Experiment { index: 0, period: 0, kind: Kind::Mrm(vec![]), damaged: vec![], fill: None, q1_resolution: None }], lc: None, maker: "", polarity: vec![] };
        let last = |inst: &str| {
            let data = crate::json::parse(format!(r#"{{"kind":"mrm","transitions":[],"instrument":"{inst}"}}"#).as_bytes()).unwrap();
            check_against(&data, &lab).last().map(|r| r.status)
        };
        assert_eq!(last("3200 QTRAP"), Some("ok"));
        assert_eq!(last("Orbitrap Exploris 480"), Some("diff"));
        let n = |inst: &str| check_against(&crate::json::parse(format!(r#"{{"kind":"mrm","transitions":[],"instrument":"{inst}"}}"#).as_bytes()).unwrap(), &lab).len();
        assert_eq!(n(""), n("3200 QTRAP") - 1);
        let thermo = Method { maker: "Thermo", ..lab.clone() };
        let t = |inst: &str| {
            let data = crate::json::parse(format!(r#"{{"kind":"mrm","transitions":[],"instrument":"{inst}"}}"#).as_bytes()).unwrap();
            check_against(&data, &thermo).last().map(|r| (r.status, matches!(&r.method, Cell::S(m) if m == "Thermo")))
        };
        assert_eq!(t("Orbitrap Exploris 480"), Some(("ok", true)));
        assert_eq!(t("3200 QTRAP"), Some(("diff", true)));
        let data = crate::json::parse(br#"{"kind":"mrm","transitions":[]}"#).unwrap();
        assert_eq!(check_against(&data, &lab).len(), n(""));
    }

    /// The polarity row: a method that declares one polarity agrees with a file of it, differs from the other, and says nothing when it declares none.
    #[test]
    fn the_polarity_row_compares_declared_and_file() {
        let lab = |pol: Vec<&'static str>| Method { name: String::new(), sample: None, source: vec![], compound: vec![], file: vec![], experiments: vec![Experiment { index: 0, period: 0, kind: Kind::Mrm(vec![]), damaged: vec![], fill: None, q1_resolution: None }], lc: None, maker: "", polarity: pol };
        let last = |pol: Vec<&'static str>, file: &str| {
            let data = crate::json::parse(format!(r#"{{"kind":"mrm","transitions":[],"polarity":"{file}"}}"#).as_bytes()).unwrap();
            let rows = check_against(&data, &lab(pol));
            rows.iter().find(|r| matches!(&r.what, Cell::M("chk.polarity", _))).map(|r| r.status)
        };
        assert_eq!(last(vec!["positive"], "positive"), Some("ok"));
        assert_eq!(last(vec!["positive"], "negative"), Some("diff"));
        assert_eq!(last(vec!["negative", "positive"], "mixed"), Some("ok"));
        assert_eq!(last(vec![], "positive"), None);
        assert_eq!(last(vec!["positive"], "unknown"), None);
    }
}
