//! Reading a few top-level members of a large JSON text: the other values are checked exactly as `json::parse` checks them, but never built.
//! `run-report/2` reads two or three keys of every output file of a run; a group step's `ionnet/1` can be hundreds of MB.

use crate::error::Result;
use crate::json::{bad, Value, P};

impl P<'_> {
    /// Checks a string as `string` does, in the scratch buffer.
    fn skip_string(&mut self) -> Result<()> {
        let mut out = std::mem::take(&mut self.scratch);
        out.clear();
        let r = self.string_into(&mut out);
        let ok = r.is_ok() && std::str::from_utf8(&out).is_ok();
        self.scratch = out;
        r.and_then(|()| if ok { Ok(()) } else { Err(bad()) })
    }
    /// Checks one value as `value` does, building nothing that outlives the call.
    fn skip(&mut self, depth: usize) -> Result<()> {
        if depth > 64 {
            return Err(bad());
        }
        self.ws();
        let (open, close) = match self.b.get(self.i).copied() {
            Some(b'{') => (b'{', b'}'),
            Some(b'[') => (b'[', b']'),
            Some(b'"') => return self.skip_string(),
            Some(b't') => return self.lit(b"true", Value::Null).map(drop),
            Some(b'f') => return self.lit(b"false", Value::Null).map(drop),
            Some(b'n') => return self.lit(b"null", Value::Null).map(drop),
            Some(b'N') => return self.lit(b"NaN", Value::Null).map(drop),
            Some(_) => return self.number().map(drop),
            None => return Err(bad()),
        };
        self.i += 1;
        self.ws();
        if self.b.get(self.i) == Some(&close) {
            self.i += 1;
            return Ok(());
        }
        loop {
            if open == b'{' {
                self.ws();
                self.skip_string()?;
                self.eat(b':')?;
            }
            self.skip(depth + 1)?;
            self.ws();
            match self.b.get(self.i) {
                Some(b',') => self.i += 1,
                Some(&c) if c == close => {
                    self.i += 1;
                    return Ok(());
                }
                _ => return Err(bad()),
            }
        }
    }
}

/// Walks the top-level array `b`, calling `el` once per element with the parser at its start; `el` must consume the element. Fails where `parse` fails.
fn walk(b: &[u8], mut el: impl FnMut(&mut P) -> Result<()>) -> Result<()> {
    let mut p = P {
        b,
        i: 0,
        scratch: Vec::new(),
    };
    p.eat(b'[')?;
    p.ws();
    if p.b.get(p.i) == Some(&b']') {
        p.i += 1;
    } else {
        loop {
            el(&mut p)?;
            p.ws();
            match p.b.get(p.i) {
                Some(b',') => p.i += 1,
                Some(b']') => {
                    p.i += 1;
                    break;
                }
                _ => return Err(bad()),
            }
        }
    }
    p.ws();
    if p.i == b.len() {
        Ok(())
    } else {
        Err(bad())
    }
}

/// The number of elements of the array `b`, building none of them.
pub fn count_elements(b: &[u8]) -> Result<usize> {
    let mut n = 0usize;
    walk(b, |p| {
        n += 1;
        p.skip(1)
    })?;
    Ok(n)
}

/// The elements of the array `b`, each parsed and handed to `f` in turn: only one is held as a `Value` at a time (the scan table of a `.mzidx`: a
/// tree of all its rows would take about ten times the bytes of the JSON).
pub fn each_element(b: &[u8], mut f: impl FnMut(&Value) -> Result<()>) -> Result<()> {
    walk(b, |p| f(&p.value(1)?))
}

/// The number of rows of the array of rows `b`, from its brackets alone: exact when `b` is well formed, and only a guess otherwise (what reads the rows
/// next finds the damage). The scan table of a run with a million scans is hundreds of MB: checking it twice costs seconds.
pub fn count_rows(b: &[u8]) -> usize {
    let (mut n, mut depth, mut i) = (0usize, 0usize, 0usize);
    while let Some(c) = b.get(i) {
        i += 1;
        match c {
            b'[' | b'{' => {
                depth += 1;
                n += usize::from(depth == 2);
            }
            b']' | b'}' => depth = depth.saturating_sub(1),
            b'"' => {
                while let Some(c) = b.get(i).filter(|c| **c != b'"') {
                    i += if *c == b'\\' { 2 } else { 1 };
                }
                i += 1;
            }
            _ => {}
        }
    }
    n
}

/// `each_element` over rows (arrays) of which the caller does not read the column `unread`: it is checked like the others, but never built, and is
/// `Null` in the row handed over.
pub fn each_row(b: &[u8], unread: usize, mut f: impl FnMut(&Value) -> Result<()>) -> Result<()> {
    let mut row = Value::Arr(Vec::new());
    walk(b, |p| {
        p.ws();
        if p.b.get(p.i) != Some(&b'[') {
            return f(&p.value(1)?);
        }
        let Value::Arr(cells) = &mut row else {
            return Err(bad());
        };
        cells.clear();
        p.i += 1;
        p.ws();
        if p.b.get(p.i) == Some(&b']') {
            p.i += 1;
            return f(&row);
        }
        loop {
            cells.push(if cells.len() == unread {
                p.skip(2)?;
                Value::Null
            } else {
                p.value(2)?
            });
            p.ws();
            match p.b.get(p.i) {
                Some(b',') => p.i += 1,
                Some(b']') => {
                    p.i += 1;
                    return f(&row);
                }
                _ => return Err(bad()),
            }
        }
    })
}

/// The top-level object of `b` with only the members named in `keep` (in file order, repeats kept): the other values are checked as `parse` checks
/// them but never built, so a large output file read for a few keys costs no tree. Fails where `parse` fails; a top level that is not an object gives `Null`.
pub fn parse_members(b: &[u8], keep: &[&str]) -> Result<Value> {
    let mut p = P {
        b,
        i: 0,
        scratch: Vec::new(),
    };
    p.ws();
    let v = if p.b.get(p.i) == Some(&b'{') {
        p.i += 1;
        let mut o = Vec::new();
        p.ws();
        if p.b.get(p.i) == Some(&b'}') {
            p.i += 1;
        } else {
            loop {
                p.ws();
                let k = p.string()?;
                p.eat(b':')?;
                if keep.contains(&k.as_str()) {
                    o.push((k, p.value(1)?));
                } else {
                    p.skip(1)?;
                }
                p.ws();
                match p.b.get(p.i) {
                    Some(b',') => p.i += 1,
                    Some(b'}') => {
                        p.i += 1;
                        break;
                    }
                    _ => return Err(bad()),
                }
            }
        }
        Value::Obj(o)
    } else {
        p.skip(0)?;
        Value::Null
    };
    p.ws();
    if p.i == b.len() {
        Ok(v)
    } else {
        Err(bad())
    }
}

#[cfg(test)]
#[path = "json_members_tests.rs"]
mod tests;
