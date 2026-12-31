//! Homologue series typed in the search box: «CF2 series 412.9664», «412.9664 +CF2» (the members n = −5..+5 as m/z, the features of the table
//! that fit, one XIC of the series) and «kmd CF2 412.9664» (Kendrick mass and defect from `kendrick`, the one code of the engine). The unit
//! is any formula. Series found over a whole table are the Statistics panel's work, not this one's.

use super::calc::{row, Tok};
use super::jn;
use super::row::fixed;
use super::{table_rows, Answer, Ask, Req, Row};
use crate::elements::{mass, parse_formula};
use crate::error::Result;
use crate::kendrick::{js_round, kendrick, Unit};

/// Members on each side of the typed mass, and the most traces one XIC panel holds.
const SPAN: i32 = 5;
const MAX_TRACES: usize = 10;
/// The m/z range of a mass-defect window typed without one (the route's own default).
const DEFAULT_MZ: (f64, f64) = (0.0, 3000.0);

fn unit_mass(fm: &str) -> Option<f64> {
    fm.starts_with(|c: char| c.is_ascii_uppercase())
        .then(|| parse_formula(fm).ok())
        .flatten()
        .map(|f| mass(&f))
        .filter(|m| *m > 0.0)
}

#[inline(never)]
/// The Kendrick rows for one m/z and one unit.
fn kmd_rows(fm: &str, um: f64, x: f64) -> Vec<String> {
    let u = Unit {
        id: "unit".into(),
        mass: um,
        nominal: js_round(um),
    };
    let (km, nkm, d) = kendrick(x, &u);
    vec![
        row(
            "pal.calc.kmd",
            &[
                ("km", &fixed(km, 4)),
                ("nkm", &fixed(nkm, 0)),
                ("kmd", &fixed(d, 4)),
                ("unit", fm),
            ],
            "pal.calc.kmd.rule",
            &fixed(d, 4),
        ),
        Row::new("calc", "pal.calc.kmdplot").v("unit", fm).act(
            "",
            "open_tab",
            // the unit and typed point go with the tab: the Kendrick panel opens on that unit and marks the typed m/z
            &format!(
                "{{\"tab\":\"stat\",\"unit\":{},\"mz\":{},\"km\":{},\"kmd\":{}}}",
                crate::json::Out::default().str(fm).0,
                jn(x),
                jn(km),
                jn(d)
            ),
        ),
    ]
}

/// `mdf 0.90-0.99 [m/z 200-800]`: the mass-defect window (and the m/z range) of the filtered chromatogram, with the command that draws it
/// (`mzlab-cli raw mdf`, the route `/api/mdf`). A window outside 0..1 or with its ends the wrong way round is no question.
pub(super) fn mdf(q: &Req, t: &[Tok], out: &mut Answer) -> bool {
    use Tok::{Num, Word};
    let dash = |w: &Tok| matches!(w, Word(s) if s == "-");
    let (md, range) = match t {
        [Word(k), Num(lo, d), w, Num(hi, e)] if dash(w) && k.eq_ignore_ascii_case("mdf") => {
            ((*lo, *hi, (*d).max(*e).max(2)), None)
        }
        [Word(k), Num(lo, d), w, Num(hi, e), Word(m), Num(a, _), w2, Num(b, _)]
            if dash(w)
                && dash(w2)
                && k.eq_ignore_ascii_case("mdf")
                && ["m/z", "mz"].contains(&m.to_ascii_lowercase().as_str()) =>
        {
            ((*lo, *hi, (*d).max(*e).max(2)), Some((*a, *b)))
        }
        _ => return false,
    };
    let (lo, hi, dec) = md;
    if !(0.0..1.0).contains(&lo)
        || !(0.0..1.0).contains(&hi)
        || lo > hi
        || range.is_some_and(|(a, b)| a > b)
    {
        return false;
    }
    let win = format!("{}-{}", fixed(lo, dec), fixed(hi, dec));
    let (mz, cmd) = match range {
        Some((a, b)) => (
            format!("{}-{}", fixed(a, 0), fixed(b, 0)),
            format!(
                "mzlab-cli raw mdf FILE --md {win} --mz {},{}",
                fixed(a, 0),
                fixed(b, 0)
            ),
        ),
        None => (
            format!("{}-{}", fixed(DEFAULT_MZ.0, 0), fixed(DEFAULT_MZ.1, 0)),
            format!("mzlab-cli raw mdf FILE --md {win}"),
        ),
    };
    let r = row(
        "pal.calc.mdf",
        &[("md", &win), ("mz", &mz)],
        "pal.calc.mdf.rule",
        &cmd,
    );
    let mut rows = vec![r];
    // with scans open: one row draws the trace (an XIC panel with the filtered chromatogram of each file)
    if q.scans {
        let (a, b) = range.unwrap_or(DEFAULT_MZ);
        let args = format!(
            "{{\"md\":[{},{}],\"mz\":[{},{}]}}",
            jn(lo),
            jn(hi),
            jn(a),
            jn(b)
        );
        let draw = Row::new("xic", "pal.calc.mdfplot")
            .v("md", &win)
            .v("mz", &mz);
        rows.push(draw.act("", "mdf", &args));
    }
    out.groups.push(("calc", "pal.res.calc", rows));
    true
}

pub(super) fn answer(q: &Req, t: &[Tok], out: &mut Answer) -> Result<bool> {
    use Tok::{Num, Word};
    let (fm, x, kmd) = match t {
        [Word(u), Word(s), Num(x, _)] if s.eq_ignore_ascii_case("series") => {
            (u.as_str(), Some(*x), false)
        }
        [Word(u), Word(s)] if s.eq_ignore_ascii_case("series") => (u.as_str(), None, false),
        [Num(x, _), Word(u)] if u.len() > 1 && u.starts_with('+') => (&u[1..], Some(*x), false),
        [Word(k), Word(u), Num(x, _)] if k.eq_ignore_ascii_case("kmd") => {
            (u.as_str(), Some(*x), true)
        }
        _ => return Ok(false),
    };
    let Some(um) = unit_mass(fm) else {
        return Ok(false);
    };
    let decimals = t
        .iter()
        .find_map(|k| if let Num(_, d) = k { Some(*d) } else { None })
        .unwrap_or(4);
    out.hr = q.hr_files.unwrap_or(decimals >= 3 || x.is_none());
    let mut rows = vec![row(
        "pal.calc.unit",
        &[("unit", fm), ("mass", &fixed(um, 4))],
        "pal.calc.unit.rule",
        &fixed(um, 4),
    )];
    let Some(x) = x.filter(|x| *x > 0.0) else {
        out.groups.push(("calc", "pal.res.calc", rows));
        return Ok(true);
    };
    if kmd {
        rows.extend(kmd_rows(fm, um, x));
        out.groups.push(("calc", "pal.res.calc", rows));
        return Ok(true);
    }
    let members: Vec<f64> = (-SPAN..=SPAN).map(|n| x + f64::from(n) * um).collect();
    let list: Vec<String> = members.iter().map(|m| fixed(*m, 4)).collect();
    let text = list.join(", ");
    rows.push(row(
        "pal.calc.series",
        &[
            ("unit", fm),
            ("list", &text),
            ("n", &members.len().to_string()),
        ],
        "pal.calc.series.rule",
        &text,
    ));
    if q.scans {
        let traces: Vec<String> = members
            .iter()
            .take(MAX_TRACES)
            .map(|m| super::jn(*m))
            .collect();
        let args = format!("{{\"mz\":{},\"mzs\":[{}]}}", traces[0], traces.join(","));
        rows.push(
            Row::new("xic", "pal.calc.xics")
                .v("n", &traces.len().to_string())
                .v("unit", fm)
                .act("", "xic", &args),
        );
    }
    out.groups.push(("calc", "pal.res.calc", rows));
    if q.scans {
        out.mzs = Some(members.clone());
    }
    out.groups
        .extend(table_rows(q, out.hr, &Ask::Mz(members), ""));
    Ok(true)
}
