//! What `Out` writes besides numbers and text: a list of texts, a list of positions, an optional text.

use super::Out;

impl Out {
    /// `["a","b"]`.
    pub fn strs(&mut self, v: &[impl AsRef<str>]) -> &mut Self {
        self.raw("[");
        for (i, s) in v.iter().enumerate() {
            self.raw(if i > 0 { "," } else { "" }).str(s.as_ref());
        }
        self.raw("]")
    }

    /// `[0,3]`: positions of atoms, rows or files.
    pub fn indices(&mut self, v: &[usize]) -> &mut Self {
        self.raw("[");
        for (i, x) in v.iter().enumerate() {
            self.raw(if i > 0 { "," } else { "" }).int(*x as i64);
        }
        self.raw("]")
    }

    /// The text, or `null`.
    pub fn opt_str(&mut self, v: Option<&str>) -> &mut Self {
        match v {
            Some(s) => self.str(s),
            None => self.raw("null"),
        }
    }

    /// `v` rounded to `nd` decimals, `null` when it is not finite.
    pub fn rounded_or_null(&mut self, v: f64, nd: usize) -> &mut Self {
        if v.is_finite() {
            self.num(super::round(v, nd))
        } else {
            self.raw("null")
        }
    }
}

/// `s` as a JSON string.
pub fn quoted(s: &str) -> String {
    let mut o = Out::default();
    o.str(s);
    o.0
}

/// `v` as a JSON number (null when not finite).
#[inline(never)]
pub fn number(v: f64) -> String {
    let mut o = Out::default();
    o.num(v);
    o.0
}
