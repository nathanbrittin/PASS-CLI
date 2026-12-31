//! A formula in the search box: with an adduct written after it, the ion (m/z, XIC, isotope pattern); without, the neutral mass and the
//! common ions of the polarity of the files. Both end with the two compound links and the features of the table at those m/z.

use super::{
    catalog, f, fixed, jn, quote, rows_of, s, short, table_rows, unit, Answer, Ask, Req, Row,
};
use crate::json::{parse, Value};

/// Common ions shown for a formula.
const MAX_ADDUCTS: usize = 4;
/// Most isotope peaks in the pattern row, and the smallest one kept (%).
const MAX_PEAKS: usize = 8;
const MIN_PCT: f64 = 0.5;

/// The adducts tab with the formula typed in the calculator.
pub(super) fn open_calc(fm: &str) -> String {
    format!("{{\"tab\":\"adducts\",\"f\":{}}}", quote(fm))
}

fn xic_args(fm: &str, ads: &[&str]) -> String {
    let a: Vec<String> = ads.iter().map(|a| quote(a)).collect();
    format!(
        "{{\"formula\":{},\"adducts\":[{}]}}",
        quote(fm),
        a.join(",")
    )
}

/// `encodeURIComponent` of a formula.
fn uri(t: &str) -> String {
    let mut o = String::new();
    for c in t.bytes() {
        if c.is_ascii_alphanumeric() || b"-_.!~*'()".contains(&c) {
            o.push(char::from(c));
        } else {
            o.push_str(&format!("%{c:02X}"));
        }
    }
    o
}

/// The unit-resolution pattern of the ion (`ion_pattern/1`) as one row: its peaks of 0.5 % or more, at most eight.
#[inline(never)]
fn pattern(fm: &str, ad: &str, hr: bool) -> Option<String> {
    let j = parse(crate::ionpattern::route(fm, ad).ok()?.as_bytes()).ok()?;
    let pk: Vec<(f64, f64)> = j
        .get("peaks")?
        .arr()
        .iter()
        .filter_map(|p| Some((f(p, "mz")?, f(p, "abundance_pct")?)))
        .filter(|p| p.1 >= MIN_PCT)
        .take(MAX_PEAKS)
        .collect();
    let mzt = |m: f64| if hr { fixed(m, 4) } else { unit(m) };
    let list: Vec<String> = pk
        .iter()
        .map(|&(m, p)| format!("{} ({}%)", mzt(m), fixed(p, if p < 10.0 { 1 } else { 0 })))
        .collect();
    let pcts: Vec<String> = pk.iter().map(|p| jn(crate::json::round(p.1, 2))).collect();
    let mzs: Vec<String> = pk.iter().map(|p| quote(&mzt(p.0))).collect();
    let row = Row::new("pattern", "pal.iso.peaks")
        .v("adduct", ad)
        .v("mz", &mzt(pk.first()?.0))
        .raw("n", &pk.len().to_string())
        .v("list", &list.join(", "))
        .raw("pcts", &format!("[{}]", pcts.join(",")))
        .raw("mzs", &format!("[{}]", mzs.join(",")));
    Some(row.act("pal.iso.label", "open_tab", &open_calc(fm)))
}

/// The two web pages of the compound, opened only when chosen.
#[inline(never)]
fn links(fm: &str) -> [String; 2] {
    let url = format!("https://pubchem.ncbi.nlm.nih.gov/#query={}", uri(fm));
    let pubchem = format!("{{\"site\":\"pubchem\",\"url\":{}}}", quote(&url));
    [
        Row::new("link", "pal.go.pubchem")
            .v("f", fm)
            .act("", "link", &pubchem),
        Row::new("link", "pal.go.bio")
            .v("f", fm)
            .act("", "link", "{\"site\":\"biotransformer\"}"),
    ]
}

fn ion_json(t: &str, ad: Option<&str>) -> Option<Value> {
    parse(crate::elements::formula_mz_ext(t, ad).ok()?.as_bytes()).ok()
}

/// A formula with an adduct written after it: the ion, its XIC, its pattern and links, then the table at its m/z. `false` when it is no ion.
#[inline(never)]
fn as_ion(q: &Req, t: &str, out: &mut Answer) -> bool {
    let Some(j) =
        ion_json(t, Some(crate::elements::NO_ADDUCT)).filter(|j| !s(j, "adduct").is_empty())
    else {
        return false;
    };
    let hr = out.hr;
    let (fm, ad) = (s(&j, "formula"), s(&j, "adduct"));
    let mz = f(&j, "mz").unwrap_or(0.0);
    let mzt = if hr {
        fixed(mz, 4)
    } else {
        short(f(&j, "mz0").unwrap_or(0.0))
    };
    let ion = Row::new("ion", "")
        .v("formula", fm)
        .v("adduct", ad)
        .v("mz", &mzt);
    let mut rows = vec![ion.act("pal.formula.ion", "open_tab", &open_calc(fm))];
    if q.scans {
        let x = Row::new("xic", "pal.go.ion").v("f", fm).v("ad", ad);
        rows.push(x.act("", "xic", &xic_args(t, &["none"])));
    }
    rows.extend(pattern(fm, ad, hr));
    rows.extend(links(fm));
    out.groups.push(("formula", "pal.res.formula", rows));
    out.groups.extend(table_rows(q, hr, &Ask::Mz(vec![mz]), fm));
    out.ion = Some((fm.to_string(), ad.to_string()));
    out.mz = Some(mz);
    true
}

/// The rows of a formula; an unreadable formula gives none.
#[inline(never)]
pub fn for_formula(q: &Req, out: &mut Answer) {
    for_formula_text(q, &q.text, out);
}

/// The rows of a formula given as text (the typed one, or the one a SMILES gave).
#[inline(never)]
pub fn for_formula_text(q: &Req, text: &str, out: &mut Answer) {
    let t: String = text.chars().filter(|c| !c.is_whitespace()).collect();
    if super::read::embedded_adduct(&t) && as_ion(q, &t, out) {
        return;
    }
    let Some(j) = ion_json(&t, None) else {
        return;
    };
    let hr = out.hr;
    let fm = s(&j, "formula");
    let mass = if hr {
        fixed(f(&j, "neutral_da").unwrap_or(0.0), 4)
    } else {
        short(f(&j, "neutral0").unwrap_or(0.0))
    };
    let calc = open_calc(fm);
    let mut rows = vec![Row::new("formula", "pal.formula.mass")
        .v("formula", fm)
        .v("mass", &mass)
        .act("", "open_tab", &calc)];
    let cat = catalog(fm).unwrap_or(Value::Null);
    let pol = f64::from(q.pol);
    let mine: Vec<&Value> = rows_of(&cat)
        .iter()
        .filter(|a| a.get("common").and_then(Value::bool) == Some(true) && f(a, "pol") == Some(pol))
        .collect();
    for a in mine.iter().take(MAX_ADDUCTS) {
        let mz = if hr { f(a, "mz4") } else { f(a, "nominal") };
        let row = Row::new("ion", "")
            .v("adduct", s(a, "n"))
            .v("mz", &mz.map_or(String::new(), short));
        rows.push(row.act("", "open_tab", &calc));
    }
    let xic_ok = crate::elements::adducts();
    let ads: Vec<&str> = mine
        .iter()
        .map(|a| s(a, "n"))
        .filter(|n| xic_ok.iter().any(|(x, _)| x == n))
        .take(MAX_ADDUCTS)
        .collect();
    if q.scans && !fm.is_empty() && !ads.is_empty() {
        let x = Row::new("xic", "pal.go.xic")
            .v("f", fm)
            .v("ad", &ads.join(", "));
        rows.push(x.act("", "xic", &xic_args(fm, &ads)));
    }
    if let Some(a) = mine.first() {
        rows.extend(pattern(fm, s(a, "n"), hr));
    }
    rows.extend(links(fm));
    let ions: Vec<f64> = mine.iter().filter_map(|a| f(a, "mz4")).collect();
    out.groups.push(("formula", "pal.res.formula", rows));
    out.groups.extend(table_rows(q, hr, &Ask::Mz(ions), fm));
}

/// The ion of a typed neutral mass («M+H 363.07»): its m/z to copy, its XIC, then the features of the table at that m/z.
#[inline(never)]
pub(super) fn for_adduct_mass(q: &Req, mass: f64, adduct: &str, out: &mut Answer) {
    let shifts = crate::elements::adducts();
    let Some((_, shift)) = shifts.iter().find(|(n, _)| *n == adduct) else {
        return;
    };
    let mz = crate::json::round(mass + shift, 4);
    if mz <= 0.0 {
        return; // [M-H]- of a mass below one hydrogen
    }
    let shown = if out.hr { fixed(mz, 4) } else { unit(mz) };
    let mz = shown.parse().unwrap_or(mz); // the m/z extracted is the one shown
    let ion = Row::new("ion", "")
        .v("adduct", adduct)
        .v("mz", &shown)
        .v("mass", &short(mass))
        .act("pal.ion.ofmass", "copy", &super::row::copy_args(&shown));
    out.groups.push(("formula", "pal.res.ion", vec![ion]));
    out.groups
        .extend(super::jump_rows(q, Some(mz), None, false));
    out.groups
        .extend(table_rows(q, out.hr, &Ask::Mz(vec![mz]), ""));
    out.mz = Some(mz);
}
