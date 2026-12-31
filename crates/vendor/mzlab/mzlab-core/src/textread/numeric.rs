//! The numeric readings of a text: a number, an m/z (with a tolerance or a signed shift), a retention time and a range. The shift and range rule is
//! the one of `elements::split_offset`: after a base, `-b` with `b` larger than the base is a range, any other `+b` or `-b` is a literal shift of the m/z.

use super::{Fail, Reading};
use crate::json::round;
use crate::jsonb::{text, Obj};

/// Lowest m/z a reading may give: below it no ion exists (H+ is 1.007).
pub(super) const MZ_MIN: f64 = 1.0;

enum Axis {
    None,
    Mz,
    Rt,
}

enum Shape {
    Single(f64),
    Tol(f64, f64, &'static str),
    Range(f64, f64),
    Shift(f64, f64),
}

pub(super) struct Cur<'a> {
    pub c: &'a [char],
    pub i: usize,
}

// `#[inline(never)]` here and in `rowfilter.rs`: one copy of each step, or the `.wasm` goes over its cap (`tools/moduli/textread.toml`)
impl Cur<'_> {
    #[inline(never)]
    pub fn ws(&mut self) {
        while self.c.get(self.i).is_some_and(|c| c.is_whitespace()) {
            self.i += 1;
        }
    }
    #[inline(never)]
    pub fn eat(&mut self, w: &str) -> bool {
        let mut i = self.i;
        for x in w.chars() {
            if !self.c.get(i).is_some_and(|y| y.eq_ignore_ascii_case(&x)) {
                return false;
            }
            i += 1;
        }
        self.i = i;
        true
    }
    pub fn at_end(&self) -> bool {
        self.i >= self.c.len()
    }
    /// An unsigned number (`.` or `,` decimal, also `.5`, and `305.` at the end of a text still being typed); `None` leaves the cursor.
    #[inline(never)]
    pub fn number(&mut self) -> Option<f64> {
        let a = self.i;
        self.digits();
        let whole = self.i > a;
        if matches!(self.c.get(self.i), Some('.' | ',')) {
            if self.c.get(self.i + 1).is_some_and(char::is_ascii_digit) {
                self.i += 1;
                self.digits();
            } else if whole && self.i + 1 == self.c.len() {
                self.i += 1;
            }
        }
        let t: String = self.c[a..self.i]
            .iter()
            .map(|&c| if c == ',' { '.' } else { c })
            .collect();
        let v = t.parse().ok();
        if v.is_none() {
            self.i = a;
        }
        v
    }
    fn digits(&mut self) {
        while self.c.get(self.i).is_some_and(char::is_ascii_digit) {
            self.i += 1;
        }
    }
    #[inline(never)]
    pub fn unit(&mut self) -> Option<&'static str> {
        self.ws();
        if self.eat("ppm") {
            Some("ppm")
        } else if self.eat("mda") {
            Some("mda")
        } else if self.eat("da") {
            Some("da")
        } else {
            None
        }
    }
}

fn shape(c: &mut Cur) -> Option<Shape> {
    let neg = matches!(c.c.get(c.i), Some('-'));
    let signed = matches!(c.c.get(c.i), Some('-' | '+'));
    c.i += usize::from(signed);
    let n1 = c.number()? * if neg { -1.0 } else { 1.0 };
    c.ws();
    if c.at_end() {
        return Some(Shape::Single(n1));
    }
    let tol = c.eat("±") || c.eat("+/-") || c.eat("+-");
    if tol {
        c.ws();
        let t = c.number()?;
        let u = c.unit().unwrap_or("da");
        c.ws();
        return c.at_end().then_some(Shape::Tol(n1, t, u));
    }
    let sign = c.c.get(c.i).copied().filter(|s| matches!(s, '+' | '-'));
    if let Some(s) = sign {
        c.i += 1;
        c.ws();
        let b = c.number()?;
        c.ws();
        return c.at_end().then(|| {
            if s == '-' && b > n1 {
                Shape::Range(n1, b)
            } else {
                Shape::Shift(n1, if s == '-' { -b } else { b })
            }
        });
    }
    let t = c.number()?;
    let u = c.unit()?;
    c.ws();
    c.at_end().then_some(Shape::Tol(n1, t, u))
}

fn rd(kind: &'static str, score: u32, body: Obj) -> Reading {
    Reading { kind, score, body }
}

fn mz_obj(mz: f64) -> Obj {
    Obj::new().n("mz", mz)
}

/// The frame of a text: its axis word before (`m/z`, `rt`, `t`) or after (`min`) the quantity, where the quantity starts and ends, and whether a word was there.
fn frame(norm: &[char]) -> (Axis, usize, usize, bool) {
    let mut cur = Cur { c: norm, i: 0 };
    cur.ws();
    let mut axis = Axis::None;
    let t_word = norm.get(cur.i).is_some_and(|c| matches!(c, 't' | 'T'))
        && norm
            .get(cur.i + 1)
            .is_some_and(|c| c.is_whitespace() || matches!(c, ':' | '=') || c.is_ascii_digit());
    if cur.eat("m/z") || cur.eat("mz") {
        axis = Axis::Mz;
    } else if cur.eat("rt") || (t_word && cur.eat("t")) {
        axis = Axis::Rt;
    }
    let mut marked = !matches!(axis, Axis::None);
    if marked {
        cur.ws();
        cur.i += usize::from(matches!(norm.get(cur.i), Some(':' | '=')));
        cur.ws();
    }
    let mut end = norm.len();
    while end > cur.i && norm[end - 1].is_whitespace() {
        end -= 1;
    }
    let min = end >= cur.i + 3
        && norm[end - 3..end]
            .iter()
            .collect::<String>()
            .eq_ignore_ascii_case("min");
    if min && !matches!(axis, Axis::Mz) {
        end -= 3;
        marked = true;
        axis = Axis::Rt;
    }
    (axis, cur.i, end, marked)
}

/// Pushes the readings of the numeric shapes of `typed` (spans count characters of the typed text).
pub(super) fn read(typed: &str, out: &mut Vec<Reading>, fails: &mut Vec<Fail>) {
    let norm: Vec<char> = typed
        .chars()
        .map(|c| {
            if matches!(c, '−' | '–' | '—') {
                '-'
            } else {
                c
            }
        })
        .collect();
    let (axis, at, end, marked) = frame(&norm);
    let mut c = Cur {
        c: &norm[..end],
        i: at,
    };
    let signed = matches!(norm.get(at), Some('+' | '-'));
    let Some(sh) = shape(&mut c) else {
        if marked {
            fails.push(Fail::span("err.read.quantity", at, norm.len()).with("text", typed.trim()));
        }
        return;
    };
    let low = |z: f64| Fail::span("err.read.mzLow", at, norm.len()).with("mz", round(z, 4));
    let mz = |score: u32, m: f64, extra: Obj| rd("mz", score, mz_obj(m).extend(extra));
    let tag = |ax: &Axis, on: u32, off: u32| if matches!(ax, Axis::Mz) { on } else { off };
    match (axis, sh) {
        (Axis::None, Shape::Single(v)) => {
            out.push(rd("number", 70, Obj::new().n("value", v)));
            if !signed && v >= MZ_MIN {
                out.push(mz(60, v, Obj::new()));
            }
            if !signed {
                out.push(rd("rt", 30, Obj::new().n("rt", v)));
            }
        }
        (Axis::Mz, Shape::Single(v)) if v < MZ_MIN => fails.push(low(v)),
        (Axis::Mz, Shape::Single(v)) => out.push(mz(100, v, Obj::new())),
        (Axis::Rt, Shape::Single(v)) => out.push(rd("rt", 100, Obj::new().n("rt", v))),
        (Axis::Rt, Shape::Range(a, b)) => out.push(rd(
            "range",
            100,
            Obj::new().put("axis", text("rt")).n("lo", a).n("hi", b),
        )),
        (Axis::Rt, _) => {
            fails.push(Fail::span("err.read.rtForm", at, norm.len()).with("text", typed.trim()))
        }
        (ax, Shape::Range(a, b)) => {
            let name = if matches!(ax, Axis::Mz) { "mz" } else { "" };
            out.push(rd(
                "range",
                tag(&ax, 100, 85),
                Obj::new().put("axis", text(name)).n("lo", a).n("hi", b),
            ));
        }
        (ax, Shape::Tol(m, t, u)) if m >= MZ_MIN => {
            out.push(mz(
                tag(&ax, 100, 90),
                m,
                Obj::new().put("tol", Obj::new().n("value", t).put("unit", text(u)).done()),
            ));
        }
        (_, Shape::Tol(m, ..)) => fails.push(low(m)),
        (ax, Shape::Shift(m, d)) if m + d >= MZ_MIN => out.push(mz(
            tag(&ax, 100, 85),
            round(m + d, 6),
            Obj::new().n("base", m).n("offset_da", d),
        )),
        (_, Shape::Shift(m, d)) => fails.push(low(m + d)),
    }
}
