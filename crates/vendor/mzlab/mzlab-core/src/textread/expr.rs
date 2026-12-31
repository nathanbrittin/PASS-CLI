//! Arithmetic of the header calculator (`calcola.js`, moved to Rust): digits, decimal point or comma, `+ - x * / ( )` and `Ans`.
//! A recursive descent without `eval`; a failure names the offending character span of the typed text.

use super::Fail;

/// Stands for `Ans` once the text is tokenised (a typed `A` stays a letter).
const ANS: char = '\u{E000}';

/// Parentheses and signs that may stand inside each other: each one is a call, and a long row of `(` would fill the stack.
const MAX_DEPTH: usize = 200;

/// The characters an expression may hold (the `calcIsExpr` set, `Ans` aside).
fn is_op(c: char) -> bool {
    matches!(
        c,
        '+' | '-' | '−' | '–' | '—' | '*' | 'x' | 'X' | '×' | '/' | '÷' | '(' | ')'
    )
}

/// A character of an expression text: a digit, the decimal separators or an operator.
pub(super) fn is_expr_char(c: char) -> bool {
    c.is_ascii_digit() || c == '.' || c == ',' || is_op(c) || c.is_whitespace()
}

/// The chars of `text` without whitespace and with `Ans` replaced by a marker, each with its index in the typed text.
fn tokens(text: &str) -> Vec<(char, usize)> {
    let c: Vec<char> = text.chars().collect();
    let mut out = Vec::new();
    let mut i = 0;
    while i < c.len() {
        if c[i..].len() >= 3
            && c[i..i + 3]
                .iter()
                .collect::<String>()
                .eq_ignore_ascii_case("ans")
        {
            out.push((ANS, i));
            i += 3;
        } else {
            if !c[i].is_whitespace() {
                out.push((c[i], i));
            }
            i += 1;
        }
    }
    out
}

struct P<'a> {
    t: &'a [(char, usize)],
    i: usize,
    ans: f64,
    len: usize,
    used: bool,
    depth: usize,
}

impl P<'_> {
    fn peek(&self) -> Option<char> {
        self.t.get(self.i).map(|x| x.0)
    }
    /// The span of the token at the cursor, or the end of the text.
    fn here(&self, key: &'static str) -> Fail {
        let at = self.t.get(self.i).map_or(self.len, |x| x.1);
        Fail::span(key, at, at + usize::from(self.i < self.t.len()))
    }
    fn number(&mut self) -> Result<f64, Fail> {
        let mut s = String::new();
        let (mut dots, start) = (0, self.i);
        while let Some(c) = self
            .peek()
            .filter(|c| c.is_ascii_digit() || *c == '.' || *c == ',')
        {
            dots += usize::from(c == '.' || c == ',');
            s.push(if c == ',' { '.' } else { c });
            self.i += 1;
        }
        if s.is_empty() || s == "." || dots > 1 {
            self.i = start;
            return Err(self.here(if self.i >= self.t.len() {
                "err.read.exprUnfinished"
            } else {
                "err.read.exprSign"
            }));
        }
        Ok(s.parse().unwrap_or(f64::NAN))
    }
    fn factor(&mut self) -> Result<f64, Fail> {
        if self.depth >= MAX_DEPTH {
            return Err(self.here("err.read.exprSign"));
        }
        self.depth += 1;
        let v = self.signed();
        self.depth -= 1;
        v
    }
    /// A factor with its signs, a group in parentheses, `Ans` or a number.
    fn signed(&mut self) -> Result<f64, Fail> {
        match self.peek() {
            Some('-' | '−' | '–' | '—') => {
                self.i += 1;
                Ok(-self.factor()?)
            }
            Some('+') => {
                self.i += 1;
                self.factor()
            }
            Some('(') => {
                self.i += 1;
                let v = self.expr()?;
                if self.peek() != Some(')') {
                    return Err(self.here("err.read.exprUnfinished"));
                }
                self.i += 1;
                Ok(v)
            }
            Some(ANS) => {
                self.i += 1;
                self.used = true;
                Ok(self.ans)
            }
            _ => self.number(),
        }
    }
    fn term(&mut self) -> Result<f64, Fail> {
        let mut v = self.factor()?;
        while let Some(o @ ('*' | 'x' | 'X' | '×' | '/' | '÷')) = self.peek() {
            self.i += 1;
            let r = self.factor()?;
            if matches!(o, '/' | '÷') {
                if r == 0.0 {
                    let at = self.t[self.i - 1].1;
                    return Err(Fail::span("err.read.divZero", at, at + 1));
                }
                v /= r;
            } else {
                v *= r;
            }
        }
        Ok(v)
    }
    fn expr(&mut self) -> Result<f64, Fail> {
        let mut v = self.term()?;
        while let Some(o @ ('+' | '-' | '−' | '–' | '—')) = self.peek() {
            self.i += 1;
            let r = self.term()?;
            v = if o == '+' { v + r } else { v - r };
        }
        Ok(v)
    }
}

/// True when the text is made only of expression characters (and `Ans`) and holds a digit or `Ans`: the shapes the calculator reads.
pub(super) fn looks_like(text: &str) -> bool {
    let t = tokens(text);
    !t.is_empty()
        && t.iter().all(|(c, _)| *c == ANS || is_expr_char(*c))
        && t.iter().any(|(c, _)| c.is_ascii_digit() || *c == ANS)
}

/// True when the text is only expression characters without a digit or `Ans` yet (`(`, `+`, `x`, `,`): an expression the user has barely begun.
pub(super) fn only_signs(text: &str) -> bool {
    let t = tokens(text);
    !t.is_empty()
        && t.iter().all(|(c, _)| is_expr_char(*c))
        && !t.iter().any(|(c, _)| c.is_ascii_digit())
}

/// True when the expression is more than a signed number: an operator after the first token, a bracket or `Ans`.
pub(super) fn is_compound(text: &str) -> bool {
    let t = tokens(text);
    t.iter().skip(1).any(|(c, _)| is_op(*c) || *c == ANS)
        || t.first().is_some_and(|(c, _)| matches!(*c, '(' | ANS))
}

/// The value of an expression and whether it used `Ans`.
pub(super) fn eval(text: &str, ans: f64) -> Result<(f64, bool), Fail> {
    let t = tokens(text);
    let mut p = P {
        t: &t,
        i: 0,
        ans,
        len: text.chars().count(),
        used: false,
        depth: 0,
    };
    let v = p.expr()?;
    if p.i < t.len() {
        return Err(p.here(if p.peek() == Some(')') {
            "err.read.exprClose"
        } else {
            "err.read.exprSign"
        }));
    }
    if v.is_finite() {
        Ok((v, p.used))
    } else {
        Err(Fail::span("err.read.exprTooBig", 0, p.len))
    }
}
