//! Calculations typed in the search box (`search/1`, kind `calc`): the difference of two masses with its ppm, a window in Da or ppm, the
//! resolving power, then the conversions (`convert.rs`) and the homologue series (`series.rs`). Every row copies its value and names its rule
//! (a detail key); nothing is guessed: a text that matches no form is left to the other readers.
//!
//! Two numbers: «a b» is the signed difference b − a and its ppm on a, unless b is smaller than a by more than 1 Da: then it reads as a loss
//! a − b, with the losses and adduct shifts it is compatible with. «a - b» is the loss a − b when a is larger, and a range (not a pair)
//! otherwise, so «250.8-251.5» stays a range.

use super::read::{self, number_at};
use super::row::{copy_args, fixed, grouped, signed, unit};
use super::{compat_rows, convert, series, Answer, Req, Row};
use crate::error::Result;

/// One word of the text: a number (with the decimals it was typed with) or any other piece.
pub(super) enum Tok {
    Num(f64, usize),
    Word(String),
}

/// The text cut into numbers and words: «5ppm» is `5`, `ppm`; «305.1-261.1» is `305.1`, `-`, `261.1`.
pub(super) fn tokens(q: &str) -> Vec<Tok> {
    let mut out = Vec::new();
    for piece in q.split_whitespace() {
        let mut p = piece;
        while !p.is_empty() {
            if let Some((v, rest)) = number_at(p) {
                out.push(Tok::Num(v, read::decimals(&p[..p.len() - rest.len()])));
                p = rest;
            } else if let Some(c) = p.chars().next().filter(|c| matches!(c, '-' | '–' | '−')) {
                out.push(Tok::Word("-".into()));
                p = &p[c.len_utf8()..];
            } else {
                out.push(Tok::Word(p.to_string()));
                break;
            }
        }
    }
    out
}

/// A calc row: label key, the values, the detail (rule) key and the text the copy action puts on the clipboard.
pub(super) fn row(label: &str, vals: &[(&str, &str)], rule: &str, copy: &str) -> String {
    let mut r = Row::new("calc", label);
    for (k, v) in vals {
        r = r.v(k, v);
    }
    r.act(rule, "copy", &copy_args(copy))
}

fn pair_row(a: f64, b: f64) -> String {
    let d = b - a;
    let (ds, ps) = (signed(d, 4), signed(d / a * 1e6, 1));
    row(
        "pal.calc.pair",
        &[("d", &ds), ("ppm", &ps)],
        "pal.calc.pair.rule",
        &format!("{ds} Da · {ps} ppm"),
    )
}

/// `a − b` as a loss with the compatibilities of that mass (needs the contaminant list like a number does).
fn loss(q: &Req, a: f64, b: f64, dec: usize, out: &mut Answer) -> Result<()> {
    let Some(contam) = q.contam else {
        out.needs.push("contam");
        return Ok(());
    };
    let d = a - b;
    let ds = fixed(d, dec.clamp(1, 4));
    let r = row("pal.calc.loss", &[("d", &ds)], "pal.calc.loss.rule", &ds);
    out.groups.push(("calc", "pal.res.calc", vec![r]));
    let rows = compat_rows(q, d, out.hr, contam)?;
    if !rows.is_empty() {
        out.groups.push(("compat", "pal.res.compat", rows));
    }
    Ok(())
}

/// «5 ppm 400», «0.002 Da 400»: the window of an m/z in Da with its limits, or in ppm.
fn window(v: f64, unit_word: &str, mz: f64) -> Option<String> {
    let u = unit_word.to_ascii_lowercase();
    if mz <= 0.0 || v <= 0.0 {
        return None;
    }
    Some(match u.as_str() {
        "ppm" => {
            let da = mz * v / 1e6;
            let (d, lo, hi) = (fixed(da, 4), fixed(mz - da, 4), fixed(mz + da, 4));
            let c = format!("±{d} Da ({lo}-{hi})");
            row(
                "pal.calc.winda",
                &[("da", &d), ("lo", &lo), ("hi", &hi)],
                "pal.calc.winda.rule",
                &c,
            )
        }
        "da" | "mda" => {
            let da = if u == "mda" { v / 1000.0 } else { v };
            let p = fixed(da / mz * 1e6, 1);
            row(
                "pal.calc.winppm",
                &[("ppm", &p)],
                "pal.calc.winppm.rule",
                &format!("±{p} ppm"),
            )
        }
        _ => return None,
    })
}

/// «xic 305.1234 5 ppm»: the XIC of that m/z with its own window, half-width 5 ppm (or Da, mDa), shown as read before Enter runs it. Needs scan files,
/// like the XIC of a bare m/z.
fn xic_tol(q: &Req, mz: f64, v: f64, unit_word: &str, out: &mut Answer) -> bool {
    if !q.scans {
        return false;
    }
    let u = unit_word.to_ascii_lowercase();
    let (da, shown) = match u.as_str() {
        "ppm" => (mz * v / 1e6, format!("{} ppm", super::row::short(v))),
        "mda" => (v / 1000.0, format!("{} mDa", super::row::short(v))),
        _ => (v, format!("{} Da", super::row::short(v))),
    };
    let w = fixed_w(da);
    if !(w > 0.0 && w.is_finite() && mz.is_finite()) {
        return false; // a window that rounds to nothing or overflows must not open the default one
    }
    let args = format!("{{\"mz\":{},\"w\":{}}}", super::jn(mz), super::jn(w));
    let r = Row::new("xic", "pal.go.xictol")
        .v("mz", &super::row::short(mz))
        .v("tol", &shown)
        .act("", "xic", &args);
    // no `mz` in the answer: the per-file rows would open the default window and lose the one typed
    out.groups.push(("jump", "pal.res.jump", vec![r]));
    true
}

/// The half-width rounded to 6 decimals, so the same text gives the same bytes everywhere.
fn fixed_w(da: f64) -> f64 {
    (da * 1e6).round() / 1e6
}

fn is_unit(t: &str) -> bool {
    ["ppm", "da", "mda"].contains(&t.to_ascii_lowercase().as_str())
}

/// «R 400 0.01»: the FWHM is below 1 Da, so the numbers are m/z and FWHM; otherwise «R 70000 400» is the resolving power and the m/z.
fn resolution(a: f64, b: f64) -> Option<String> {
    if a <= 0.0 || b <= 0.0 {
        return None;
    }
    let (mz, r, w) = if b < 1.0 {
        (a, a / b, b)
    } else {
        (b, a, b / a)
    };
    let (rs, ws, ms) = (grouped(&unit(r)), fixed(w, 4), fixed(mz, 4));
    let (key, rule) = if b < 1.0 {
        ("pal.calc.resr", "pal.calc.resr.rule")
    } else {
        ("pal.calc.resw", "pal.calc.resw.rule")
    };
    let copy = if b < 1.0 { rs.clone() } else { ws.clone() };
    Some(row(
        key,
        &[("r", &rs), ("fwhm", &ws), ("mz", &ms)],
        rule,
        &copy,
    ))
}

/// The calculation a text asks for, if it asks for one: `true` when the answer is in `out` (or the lists it needs are asked for).
#[inline(never)]
pub(super) fn answer(q: &Req, out: &mut Answer) -> Result<bool> {
    let t = tokens(&q.text);
    let hr_of = |da: usize, db: usize| q.hr_files.unwrap_or(da.max(db) >= 3);
    let one = |r: Option<String>, out: &mut Answer| {
        let found = r.is_some();
        if let Some(r) = r {
            out.groups.push(("calc", "pal.res.calc", vec![r]));
        }
        found
    };
    use Tok::{Num, Word};
    match t.as_slice() {
        [Word(p), Num(a, da), Num(b, db)] if p.eq_ignore_ascii_case("ppm") && *a > 0.0 => {
            out.hr = hr_of(*da, *db);
            return Ok(one(Some(pair_row(*a, *b)), out));
        }
        [Word(p), Num(a, _), Num(b, _)] if p.eq_ignore_ascii_case("r") => {
            return Ok(one(resolution(*a, *b), out));
        }
        [Num(a, da), Num(b, db)] if *a > 0.0 && *b > 0.0 => {
            out.hr = hr_of(*da, *db);
            if a - b > 1.0 {
                loss(q, *a, *b, *da.max(db), out)?;
            } else {
                one(Some(pair_row(*a, *b)), out);
            }
            return Ok(true);
        }
        [Num(a, da), Word(d), Num(b, db)] if d == "-" && a > b && *b > 0.0 => {
            out.hr = hr_of(*da, *db);
            loss(q, *a, *b, *da.max(db), out)?;
            return Ok(true);
        }
        [Word(c), Num(m, md), Num(v, _), Word(u)]
            if c.eq_ignore_ascii_case("xic") && is_unit(u) && *m > 0.0 && *v > 0.0 =>
        {
            out.hr = hr_of(*md, *md);
            return Ok(xic_tol(q, *m, *v, u, out));
        }
        [Num(v, _), Word(u), Num(m, _)] if is_unit(u) => {
            return Ok(one(window(*v, u, *m), out));
        }
        [Num(m, _), Num(v, _), Word(u)] if is_unit(u) => {
            return Ok(one(window(*v, u, *m), out));
        }
        _ => {}
    }
    if convert::answer(q, &t, out)? {
        return Ok(true);
    }
    if series::mdf(q, &t, out) {
        return Ok(true);
    }
    series::answer(q, &t, out)
}
