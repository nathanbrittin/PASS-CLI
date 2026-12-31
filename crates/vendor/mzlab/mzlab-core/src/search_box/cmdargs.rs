//! Commands that take their arguments in the search box (SEARCH-CMD-ARGS, parts 2 and 3): «spectrum 4.2», «spectrum 4.1-4.3»,
//! «map 250-400», «zoom rt 3-5», «zoom mz 300-310», «3d», «export table csv», «export mzml». The row shows the reading before Enter; the page maps its verb to the panel call.
//! A fixed grammar, offline: a text that matches no form is left to the other readers. Needs scan files (a spectrum, a map).

use super::calc::{tokens, Tok};
use super::jn;
use super::row::{fixed, short};
use super::{Answer, Req, Row};

fn is(w: &str, x: &str) -> bool {
    w.eq_ignore_ascii_case(x)
}

fn range(a: f64, b: f64) -> Option<(f64, f64)> {
    (a.is_finite() && b.is_finite() && a >= 0.0 && a < b).then_some((a, b))
}

/// The jump row: kind `go_rt`, the label key, the values, and the action (`verb` + JSON args).
fn jump(out: &mut Answer, label: &str, vals: &[(&str, String)], verb: &str, args: String) -> bool {
    let mut r = Row::new("go_rt", label);
    for (k, v) in vals {
        r = r.v(k, v);
    }
    out.groups
        .push(("jump", "pal.res.jump", vec![r.act("", verb, &args)]));
    true
}

/// The answer of a command typed with its arguments; `true` when the text was one.
pub(super) fn answer(q: &Req, out: &mut Answer) -> bool {
    if !q.scans {
        return false;
    }
    let t = tokens(&q.text);
    use Tok::{Num, Word};
    match t.as_slice() {
        [Num(n, _), Word(d)] if *n == 3.0 && is(d, "d") => {
            jump(out, "pal.go.map3d", &[], "cmd_3d", "{}".to_string())
        }
        [Word(c), Word(w), Word(f)] if is(c, "export") && is(w, "table") && is(f, "csv") => jump(
            out,
            "pal.go.exptable",
            &[],
            "cmd_export",
            "{\"what\":\"table\",\"format\":\"csv\"}".to_string(),
        ),
        [Word(c), Word(w)] if is(c, "export") && is(w, "mzml") => jump(
            out,
            "pal.go.expmzml",
            &[],
            "cmd_export",
            "{\"what\":\"mzml\"}".to_string(),
        ),
        [Word(c), Num(rt, _)] if is(c, "spectrum") => jump(
            out,
            "pal.go.spec",
            &[("rt", short(*rt))],
            "cmd_spec",
            format!("{{\"rt0\":{},\"rt1\":{}}}", jn(*rt), jn(*rt)),
        ),
        [Word(c), Num(a, _), Word(d), Num(b, _)] if is(c, "spectrum") && d == "-" => {
            let Some((a, b)) = range(*a, *b) else {
                return false;
            };
            jump(
                out,
                "pal.go.specavg",
                &[("a", short(a)), ("b", short(b))],
                "cmd_spec",
                format!("{{\"rt0\":{},\"rt1\":{}}}", jn(a), jn(b)),
            )
        }
        [Word(c), Num(a, _), Word(d), Num(b, _)] if is(c, "map") && d == "-" => {
            let Some((a, b)) = range(*a, *b) else {
                return false;
            };
            jump(
                out,
                "pal.go.map",
                &[("a", short(a)), ("b", short(b))],
                "cmd_map",
                format!("{{\"mz0\":{},\"mz1\":{}}}", jn(a), jn(b)),
            )
        }
        [Word(c), Word(ax), Num(a, _), Word(d), Num(b, _)]
            if is(c, "zoom") && d == "-" && (is(ax, "rt") || is(ax, "mz")) =>
        {
            let Some((a, b)) = range(*a, *b) else {
                return false;
            };
            let rt = is(ax, "rt");
            jump(
                out,
                if rt { "pal.go.zoomrt" } else { "pal.go.zoommz" },
                &[("a", fixed(a, 4)), ("b", fixed(b, 4))],
                "cmd_zoom",
                format!(
                    "{{\"axis\":\"{}\",\"a\":{},\"b\":{}}}",
                    if rt { "rt" } else { "mz" },
                    jn(a),
                    jn(b)
                ),
            )
        }
        _ => false,
    }
}
