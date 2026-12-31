//! How the search box reads a text (`search/1`): a feature ID («feature 12», «#12»), a jump («m/z 305.1», «xic 305.1», «rt 4.2», «4.2 min»), a
//! neutral mass with an adduct («M+H 304.1»), a number, a formula (with an adduct written after it or not) or a word. Hand-written readers instead of a regex crate: the `.wasm` of the engine stays small.

/// What the text is read as.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Kind {
    Empty,
    Jump,
    Number,
    Formula,
    Word,
    /// A calculation typed in words and numbers (two masses, a window, a conversion, a series): `calc`.
    Calc,
}

impl Kind {
    pub fn name(self) -> &'static str {
        match self {
            Kind::Empty => "empty",
            Kind::Jump => "jump",
            Kind::Number => "number",
            Kind::Formula => "formula",
            Kind::Word => "word",
            Kind::Calc => "calc",
        }
    }
}

/// A jump: an m/z to extract or a retention time (minutes) to move the cursor to.
#[derive(Clone, Copy, PartialEq, Debug, Default)]
pub struct Jump {
    pub mz: Option<f64>,
    pub rt: Option<f64>,
}

/// `\d+([.,]\d+)?` at the start of `s`: the number (a comma is a decimal point) and the rest.
pub(super) fn number_at(s: &str) -> Option<(f64, &str)> {
    let b = s.as_bytes();
    let int = b.iter().take_while(|c| c.is_ascii_digit()).count();
    if int == 0 {
        return None;
    }
    let mut end = int;
    if matches!(b.get(int), Some(b'.' | b',')) {
        let frac = b[int + 1..]
            .iter()
            .take_while(|c| c.is_ascii_digit())
            .count();
        if frac > 0 {
            end = int + 1 + frac;
        }
    }
    let v = s[..end].replace(',', ".").parse::<f64>().ok()?;
    Some((v, &s[end..]))
}

/// `s` without a leading ASCII prefix, case ignored.
fn strip_ci<'a>(s: &'a str, p: &str) -> Option<&'a str> {
    let head = s.get(..p.len())?;
    head.eq_ignore_ascii_case(p).then(|| &s[p.len()..])
}

/// `\s*[:=]?\s*` at the start of `s`.
fn sep(s: &str) -> &str {
    let s = s.trim_start();
    s.strip_prefix([':', '=']).unwrap_or(s).trim_start()
}

/// A number that is the whole of `s`.
fn whole_number(s: &str) -> Option<f64> {
    number_at(s).filter(|(_, r)| r.is_empty()).map(|(v, _)| v)
}

/// The words typed before an m/z to ask for its chromatogram; the longer one first.
const XIC_WORDS: [&str; 4] = ["xic", "eic", "extract ion", "extract"];

/// The text after «m/z» or «mz».
fn after_mz(s: &str) -> Option<&str> {
    strip_ci(s, "m/z").or_else(|| strip_ci(s, "mz"))
}

/// «m/z 305.1», «mz 305,1», «xic 305.1», «xic m/z 305.1» -> m/z; «rt 4.2», «t 4.2», «4.2 min» -> RT; `None` for anything else.
pub fn jump(q: &str) -> Option<Jump> {
    let s = q.trim();
    let asked = XIC_WORDS.iter().find_map(|w| strip_ci(s, w)).map(sep);
    if let Some(r) = asked
        .map(|r| after_mz(r).unwrap_or(r))
        .or_else(|| after_mz(s))
    {
        return whole_number(sep(r)).map(|mz| Jump {
            mz: Some(mz),
            rt: None,
        });
    }
    let r = strip_ci(s, "rt").or_else(|| strip_ci(s, "t"));
    if let Some((v, rest)) = r.and_then(|r| number_at(sep(r))) {
        let rest = rest.trim_start();
        if rest.is_empty() || rest.eq_ignore_ascii_case("min") {
            return Some(Jump {
                mz: None,
                rt: Some(v),
            });
        }
    }
    let (v, rest) = number_at(s)?;
    rest.trim_start()
        .eq_ignore_ascii_case("min")
        .then_some(Jump {
            mz: None,
            rt: Some(v),
        })
}

/// «feature 12», «#12», «id 12», «row 12»: the ID of a feature of the table.
pub fn feature_id(q: &str) -> Option<&str> {
    let s = q.trim();
    let rest = if let Some(r) = s.strip_prefix('#') {
        r
    } else if let Some(r) = strip_ci(s, "id") {
        sep(r)
    } else {
        let r = strip_ci(s, "feature").or_else(|| strip_ci(s, "row"))?;
        let r = r.trim_start();
        r.strip_prefix('#').unwrap_or(r).trim_start()
    };
    (!rest.is_empty() && rest.bytes().all(|c| c.is_ascii_digit())).then_some(rest)
}

/// A signed number with an optional sign («18», «-18», «− 18,01»): its value.
pub fn number(q: &str) -> Option<f64> {
    let s = q.trim();
    let (neg, r) = match s.chars().next()? {
        '+' => (false, &s[1..]),
        '-' => (true, &s[1..]),
        '−' => (true, &s['−'.len_utf8()..]),
        _ => (false, s),
    };
    let v = whole_number(r.trim_start())?;
    Some(if neg { -v } else { v })
}

/// One element symbol with its count, or a bracket group with its count: the bytes it takes.
fn formula_token(b: &[u8]) -> usize {
    let digits = |i: usize| i + b[i..].iter().take_while(|c| c.is_ascii_digit()).count();
    match b.first() {
        Some(c) if c.is_ascii_uppercase() => {
            let i = if b.get(1).is_some_and(u8::is_ascii_lowercase) {
                2
            } else {
                1
            };
            digits(i)
        }
        Some(b'(') => {
            let run = 1 + b[1..]
                .iter()
                .take_while(|c| c.is_ascii_alphanumeric() || **c == b'(' || **c == b')')
                .count();
            match b[1..run].iter().rposition(|c| *c == b')') {
                Some(p) => digits(p + 2),
                None => 0,
            }
        }
        _ => 0,
    }
}

/// `\s*\[?M?[+-][A-Za-z0-9]+\]?[+-]?` that is the whole of `s`.
fn adduct_tail(s: &str) -> bool {
    let s = s.trim_start();
    let s = s.strip_prefix('[').unwrap_or(s);
    let s = s.strip_prefix('M').unwrap_or(s);
    let Some(s) = s.strip_prefix(['+', '-']) else {
        return false;
    };
    let n = s.bytes().take_while(u8::is_ascii_alphanumeric).count();
    let s = &s[n..];
    let s = s.strip_prefix(']').unwrap_or(s);
    n > 0 && (s.is_empty() || s == "+" || s == "-")
}

/// A strict formula (element symbols with their counts, groups in brackets) with an optional adduct: C6H12O6, C6H12O6+Na, C9H8O4 [M-H]-;
/// or a looser text with a digit that starts with a letter and holds only letters, digits, brackets, signs and spaces.
fn formula_like(s: &str) -> bool {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() {
        let n = formula_token(&b[i..]);
        if n == 0 {
            break;
        }
        i += n;
    }
    if i > 0 && (i == b.len() || adduct_tail(&s[i..])) {
        return true;
    }
    let ok = |c: u8| c.is_ascii_alphanumeric() || b"()+-[] \t".contains(&c);
    b.iter().any(u8::is_ascii_digit) && b.iter().all(|c| ok(*c)) && b[0].is_ascii_alphabetic()
}

/// The kind of a text, in the order the search box tries them.
pub fn classify(q: &str) -> Kind {
    let s = q.trim();
    if s.is_empty() {
        Kind::Empty
    } else if jump(s).is_some() || adduct_mass(s).is_some() {
        Kind::Jump
    } else if number(s).is_some() {
        Kind::Number
    } else if formula_like(s) {
        Kind::Formula
    } else {
        Kind::Word
    }
}

/// An adduct written after the formula (C6H12O6+Na, C9H8O4-H, C9H8O4[M-H]-): the text (spaces taken out) is already an ion.
pub fn embedded_adduct(text: &str) -> bool {
    if crate::formula_any::grammar::split_adduct(text).is_some() {
        return true; // a free adduct: [2M+Na]+, [M+2H]2+, [M6C13+H]+
    }
    let t = text.strip_suffix(['+', '-']).unwrap_or(text);
    if let Some(open) = t.rfind("[M")
        && t.ends_with(']')
        && !t[open..t.len() - 1].contains(']')
    {
        return true;
    }
    let b = text.as_bytes();
    let n = b
        .iter()
        .rev()
        .take_while(|c| c.is_ascii_alphanumeric())
        .count();
    let at = b.len() - n;
    n > 0
        && at >= 2
        && matches!(b[at - 1], b'+' | b'-')
        && (b[at - 2].is_ascii_alphanumeric() || b[at - 2] == b')')
}

/// The digits after the decimal point of a typed number: three or more read as high resolution when no file says otherwise.
pub fn decimals(q: &str) -> usize {
    let s = q.trim_end();
    match s.rfind(['.', ',']) {
        Some(p) => s[p + 1..].bytes().take_while(u8::is_ascii_digit).count(),
        None => 0,
    }
}

/// The adducts a name can be typed with, as written inside the brackets (`M+Na`); the order is the one of `elements::adducts`.
const ADDUCT_CORES: [&str; 7] = ["M+H", "M+NH4", "M+Na", "M+K", "M-H", "M+Cl", "M+HCOO"];

/// One word as an adduct of the catalogue: `M+Na`, `[M+Na]+`, `[M-H]-`, any case; `None` for any other word.
fn adduct_word(w: &str) -> Option<&'static str> {
    let core = match w.rfind(']') {
        Some(p) => w[..p].strip_prefix('[')?,
        None => w,
    };
    let at = ADDUCT_CORES
        .iter()
        .position(|c| c.eq_ignore_ascii_case(core))?;
    Some(crate::elements::adducts()[at].0)
}

/// A name or SMILES with an adduct before or after it (`caffeine M+Na`, `[M+H]+ caffeine`): the text without the adduct, and the adduct
/// as the catalogue writes it. `None` when no adduct is typed or nothing else is.
pub fn split_adduct(text: &str) -> Option<(String, &'static str)> {
    let words: Vec<&str> = text.split_whitespace().collect();
    if words.len() < 2 {
        return None;
    }
    if let Some(a) = adduct_word(words[words.len() - 1]) {
        return Some((words[..words.len() - 1].join(" "), a));
    }
    adduct_word(words[0]).map(|a| (words[1..].join(" "), a))
}

/// A neutral mass with an adduct before or after it («M+H 363.07», «363.07 [M+Na]+»): the mass and the adduct as the catalogue writes it.
pub fn adduct_mass(q: &str) -> Option<(f64, &'static str)> {
    let (mass, adduct) = split_adduct(q)?;
    whole_number(&mass)
        .filter(|m| *m > 0.0)
        .map(|m| (m, adduct))
}
