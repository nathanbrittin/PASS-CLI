//! Names of the contaminant lists and of the compound catalogue in the search box: one entry per name and formula (the preferred adduct kept), found
//! by every word of the text (in the name or in one synonym) with accents and punctuation ignored; each offers its XIC and its features in the table at the m/z of its ion.

use super::formula::open_calc;
use super::{f, fixed, quote, s, short, table_rows, Answer, Ask, Req, Row};
use crate::error::Result;
use crate::json::{parse, Value};
use crate::sortc;

/// Most names of the lists offered for a word.
const MAX_NAMES: usize = 3;
/// Most adducts of one name in its XIC row.
const MAX_ADDUCTS: usize = 4;

/// A name of the lists or of the catalogue; `key` is the text that matched (the name, or a synonym): lower case, accents and punctuation off.
#[derive(Default)]
struct Name {
    name: String,
    formula: String,
    adduct: String,
    key: String,
}

/// `C2H4Ox3` (a repeat count written as a suffix) -> `C6H12O3`.
pub(super) fn plain_formula(fm: &str) -> String {
    let Some((head, n)) = fm
        .rsplit_once('x')
        .filter(|(h, n)| !h.is_empty() && !n.is_empty() && n.bytes().all(|c| c.is_ascii_digit()))
    else {
        return fm.to_string();
    };
    let k: u64 = n.parse().unwrap_or(1);
    let mut out = String::new();
    let b = head.as_bytes();
    let mut i = 0;
    while i < b.len() {
        if b[i].is_ascii_uppercase() {
            let mut j = i + 1;
            if j < b.len() && b[j].is_ascii_lowercase() {
                j += 1;
            }
            let d = b[j..].iter().take_while(|c| c.is_ascii_digit()).count();
            let c: u64 = if d > 0 {
                head[j..j + d].parse().unwrap_or(1)
            } else {
                1
            };
            out.push_str(&head[i..j]);
            if c * k != 1 {
                out.push_str(&(c * k).to_string());
            }
            i = j + d;
        } else {
            out.push(char::from(b[i]));
            i += 1;
        }
    }
    out
}

/// One entry per name and formula of the lists whose name holds every word, the preferred adduct kept ([M+H]+, [M-H]-, [M]+, [M]- first).
fn name_rows(list: &[Value], holds: &dyn Fn(&str) -> bool) -> Vec<Name> {
    let rank = |a: &str| {
        ["[M+H]+", "[M-H]-", "[M]+", "[M]-"]
            .iter()
            .position(|x| *x == a)
            .unwrap_or(9)
    };
    let mut out: Vec<Name> = Vec::new();
    for x in list {
        let (name, fm) = (s(x, "name"), s(x, "formula"));
        if name.is_empty() || fm.is_empty() {
            continue;
        }
        let key = crate::molecules::fold(name);
        if !holds(&key) {
            continue;
        }
        let (fm, ad) = (plain_formula(fm), s(x, "adduct"));
        match out.iter_mut().find(|r| r.name == name && r.formula == fm) {
            Some(r) if rank(ad) < rank(&r.adduct) => r.adduct = ad.to_string(),
            Some(_) => {}
            None => out.push(Name {
                name: name.to_string(),
                formula: fm,
                adduct: ad.to_string(),
                key,
            }),
        }
    }
    out
}

/// Adds the compounds of the catalogue whose name or synonym holds every word. A compound the lists already gave (same formula, same name with or
/// without its bracket: `dibutyl phthalate (DBP)`) stays one entry.
/// The few ions by themselves (`[M]+`) are left out: the XIC row can only extract the adducts of a neutral molecule.
fn add_catalogue(csv: &str, holds: &dyn Fn(&str) -> bool, out: &mut Vec<Name>) {
    let bare = |n: &str| crate::molecules::fold(n.split(" (").next().unwrap_or(n));
    let listed = out.len();
    super::convert::catalogue_rows(csv, &mut |[name, synonyms, formula, adducts]| {
        let key = std::iter::once(name)
            .chain(synonyms.split('|'))
            .map(crate::molecules::fold)
            .find(|k| holds(k));
        if let Some(key) = key.filter(|_| !formula.is_empty() && !adducts.starts_with("[M]")) {
            let same = |r: &Name| r.formula == formula && bare(&r.name) == bare(name);
            if !out[..listed].iter().any(same) {
                out.push(Name {
                    name: name.to_string(),
                    formula: formula.to_string(),
                    adduct: adducts.split('|').next().unwrap_or("").to_string(),
                    key,
                });
            }
        }
        false
    });
}

/// The adducts of the polarity of the files that a name offers for its XIC: the common ones of the calculator the XIC can extract.
fn common_adducts(fm: &str, pol: i32) -> Vec<String> {
    let Ok(cat) = super::catalog(fm) else {
        return Vec::new();
    };
    let ok = crate::elements::adducts();
    super::rows_of(&cat)
        .iter()
        .filter(|a| {
            a.get("common").and_then(Value::bool) == Some(true)
                && f(a, "pol") == Some(f64::from(pol))
        })
        .map(|a| s(a, "n"))
        .filter(|n| ok.iter().any(|(x, _)| x == n))
        .take(MAX_ADDUCTS)
        .map(str::to_string)
        .collect()
}

/// A name, the adduct it is read with and the m/z of that ion (exact, and as shown at the decimals of the files).
type Ion<'a> = (&'a Name, String, Option<(f64, String)>);

/// One XIC row per name: the adduct typed, else the common adducts of the polarity of the files (the adduct of the list when none fits).
fn xic_rows(q: &Req, ions: &[Ion], typed: bool) -> Vec<String> {
    ions.iter()
        .map(|(r, a, _)| {
            let ads = if typed {
                vec![a.clone()]
            } else {
                let c = common_adducts(&r.formula, q.pol);
                if c.is_empty() {
                    vec![a.clone()]
                } else {
                    c
                }
            };
            let quoted: Vec<String> = ads.iter().map(|x| quote(x)).collect();
            let args = format!(
                "{{\"formula\":{},\"adducts\":[{}]}}",
                quote(&r.formula),
                quoted.join(",")
            );
            Row::new("xic", "")
                .v("name", &r.name)
                .v("formula", &r.formula)
                .act("", "xic", &args)
        })
        .collect()
}

/// The ion rows of the names (name, formula, adduct, m/z); the first ion is the one the page asks the open files about.
fn ion_rows(ions: &[Ion], out: &mut Answer) {
    let rows: Vec<String> = ions
        .iter()
        .filter_map(|(r, a, mz)| {
            let (_, t) = mz.as_ref()?;
            let row = Row::new("ion", "")
                .v("name", &r.name)
                .v("formula", &r.formula)
                .v("adduct", a)
                .v("mz", t);
            Some(row.act("pal.formula.ion", "open_tab", &open_calc(&r.formula)))
        })
        .collect();
    if !rows.is_empty() {
        out.groups.push(("nameion", "pal.res.formula", rows));
    }
    if let Some((r, a, Some((m, _)))) = ions.first() {
        out.ion = Some((r.formula.clone(), a.clone()));
        out.mz = Some(*m);
    }
}

/// The names of the lists and of the catalogue that hold every word of the text (names that start with it first), at most `MAX_NAMES`.
fn pick(list: &[Value], catalogue: &str, text: &str) -> Vec<Name> {
    let w = crate::molecules::fold(text);
    let words: Vec<&str> = w.split_whitespace().collect();
    if words.is_empty() {
        return Vec::new();
    }
    let q1 = words.join(" ");
    let holds = |key: &str| words.iter().all(|t| key.contains(t));
    let mut rows = name_rows(list, &holds);
    add_catalogue(catalogue, &holds, &mut rows);
    let rank = |r: &Name| {
        if r.key.starts_with(&q1) {
            0
        } else if r.key.contains(&format!(" {q1}")) {
            1
        } else {
            2
        }
    };
    let mut order: Vec<(u8, usize, usize)> = rows
        .iter()
        .enumerate()
        .map(|(i, r)| (rank(r), r.key.len(), i))
        .collect();
    sortc::by(&mut order, |a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
    let pos: Vec<usize> = order.iter().take(MAX_NAMES).map(|o| o.2).collect();
    pos.into_iter()
        .map(|i| std::mem::take(&mut rows[i]))
        .collect()
}

/// A name of three letters or more, with or without an adduct before or after it (`caffeine M+Na`, `[M+H]+ caffeine`): the names of the lists and the catalogue
/// that hold every word of it (names that start with it first), the ion of each (the adduct typed, else the preferred one), its XIC (the
/// adduct typed, else the common ones of the polarity of the files) and its features in the table at that m/z. Two names that tie give two rows.
#[inline(never)]
pub(super) fn for_word(q: &Req, out: &mut Answer) -> Result<()> {
    let (text, typed) = match super::read::split_adduct(&q.text) {
        Some((t, a)) => (t, Some(a)),
        None => (q.text.clone(), None),
    };
    let listed = q.scans || q.table.is_some_and(|t| !t.is_empty());
    if text.trim().chars().count() < 3 || (typed.is_none() && !listed) {
        return Ok(());
    }
    let Some(list) = q.names else {
        out.needs.extend(["names", "catalogue"]);
        return Ok(());
    };
    let names = pick(list, q.catalogue.unwrap_or(""), &text);
    if names.is_empty() {
        return Ok(());
    }
    let ad = |r: &Name| match typed {
        Some(a) => a.to_string(),
        None if r.adduct.is_empty() => "[M+H]+".to_string(),
        None => r.adduct.clone(),
    };
    // the ion of each name: its m/z with the adduct (typed or preferred), at the decimals of the files
    let ions: Vec<Ion> = names
        .iter()
        .map(|r| {
            let a = ad(r);
            let j = crate::elements::formula_mz(&r.formula, Some(&a))
                .ok()
                .and_then(|t| parse(t.as_bytes()).ok());
            let mz = j.as_ref().and_then(|j| {
                let m = f(j, "mz")?;
                Some((
                    m,
                    if out.hr {
                        fixed(m, 4)
                    } else {
                        short(f(j, "mz0")?)
                    },
                ))
            });
            (r, a, mz)
        })
        .collect();
    if typed.is_some() {
        ion_rows(&ions, out);
    }
    if q.scans {
        let rows = xic_rows(q, &ions, typed.is_some());
        if !rows.is_empty() {
            out.groups.push(("xicname", "pal.res.xic", rows));
        }
    }
    for (r, _, mz) in &ions {
        if let Some((m, _)) = mz {
            out.groups
                .extend(table_rows(q, out.hr, &Ask::Mz(vec![*m]), &r.name));
        }
    }
    Ok(())
}
