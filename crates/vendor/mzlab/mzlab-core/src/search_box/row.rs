//! The text pieces of a `search/1` answer: a row as JSON text, and the numbers written as the page writes them (`toFixed`, `String(x)`,
//! `Math.round`). Shared by every group of the search box.

use crate::json::number as jn;
use crate::json::Out;

/// A row as JSON text: kind, label key, values (strings, or raw JSON with `raw`), then `act` closes it with the detail key and the action.
/// Text, not a value tree: the `.wasm` of the engine stays small.
pub struct Row(Out, bool);

impl Row {
    #[inline(never)]
    pub fn new(kind: &str, label: &str) -> Row {
        let mut o = Out::default();
        o.raw("{\"kind\":")
            .str(kind)
            .raw(",\"label_key\":")
            .str(label)
            .raw(",\"values\":{");
        Row(o, false)
    }
    #[inline(never)]
    pub fn raw(mut self, k: &str, json: &str) -> Row {
        self.0
            .raw(if self.1 { "," } else { "" })
            .str(k)
            .raw(":")
            .raw(json);
        self.1 = true;
        self
    }
    #[inline(never)]
    pub fn v(self, k: &str, t: &str) -> Row {
        let q = quote(t);
        self.raw(k, &q)
    }
    /// The row closed with its detail key and its action: `args` is a JSON object text.
    #[inline(never)]
    pub fn act(mut self, detail: &str, verb: &str, args: &str) -> String {
        self.0
            .raw("},\"detail_key\":")
            .str(detail)
            .raw(",\"action\":{\"verb\":")
            .str(verb);
        self.0.raw(",\"args\":").raw(args).raw("}}");
        self.0 .0
    }
}

/// A JSON string.
#[inline(never)]
pub fn quote(t: &str) -> String {
    let mut o = Out::default();
    o.str(t);
    o.0
}

/// `toFixed`: `d` decimals, never «-0».
pub fn fixed(v: f64, d: usize) -> String {
    let s = format!("{v:.d$}");
    match s.strip_prefix('-') {
        Some(r) if r.bytes().all(|c| c == b'0' || c == b'.') => r.to_string(),
        _ => s,
    }
}

/// The shortest text of a number (`String(x)` of the page).
pub fn short(v: f64) -> String {
    format!("{v}")
}

/// Rounded to the unit, halves up (`Math.round`).
pub fn unit(v: f64) -> String {
    short((v + 0.5).floor())
}

pub(super) fn signed(v: f64, d: usize) -> String {
    format!("{}{}", if v >= 0.0 { "+" } else { "−" }, fixed(v.abs(), d))
}

/// `v` with `n` significant digits, plain up to six digits before the point and down to 0.001, else in the `1.23e-5` form. The exponent is
/// found by dividing, not with `log10` or `{:e}`: those would grow the `.wasm` of the search box.
pub(super) fn sig(v: f64, n: usize) -> String {
    if v == 0.0 || !v.is_finite() {
        return "0".into();
    }
    let (mut m, mut e) = (v.abs(), 0i32);
    while m >= 10.0 {
        m /= 10.0;
        e += 1;
    }
    while m < 1.0 {
        m *= 10.0;
        e -= 1;
    }
    if (-3..=5).contains(&e) {
        let d = (n as i32 - 1 - e).clamp(0, 12) as usize;
        let t = fixed(v, d);
        if t.contains('.') {
            t.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            t
        }
    } else {
        let mut t = fixed(m.copysign(v), n - 1);
        if t.contains('.') {
            t = t.trim_end_matches('0').trim_end_matches('.').to_string();
        }
        format!("{t}e{e}")
    }
}

/// An integer text with a comma every three digits («40,000»).
pub(super) fn grouped(t: &str) -> String {
    let (neg, d) = t.strip_prefix('-').map_or((false, t), |r| (true, r));
    let mut out = String::new();
    for (i, c) in d.chars().enumerate() {
        if i > 0 && (d.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(c);
    }
    if neg {
        format!("-{out}")
    } else {
        out
    }
}

/// The copy action of a calculated row: the text goes to the clipboard.
pub(super) fn copy_args(text: &str) -> String {
    format!("{{\"text\":{}}}", quote(text))
}

/// The members of a series (`mzs`) and the rewritten fragment text (`ms2`) of an answer, each only when there is one: `,"mzs":[..],"ms2":".."`.
pub fn optional(mzs: Option<&[f64]>, ms2: Option<&str>) -> String {
    let mut o = String::new();
    if let Some(m) = mzs {
        let l: Vec<String> = m.iter().map(|x| jn(*x)).collect();
        o += &format!(",\"mzs\":[{}]", l.join(","));
    }
    if let Some(t) = ms2 {
        o += &format!(",\"ms2\":{}", quote(t));
    }
    o
}
