//! The structure readings of a text: a SMILES (the characters and the pairing of the page's `looksLikeSmiles`, moved to Rust) and an InChI.
//! One line may say more than the structure: a title after it (`CCO ethanol`, a line of a .smi file), a CXSMILES block, or a reaction (`CC=O.OCC>>CC(=O)OCC`).
//! Only the shape is checked here (atoms, brackets, ring closures); the drawing code does the chemistry.

use super::{Fail, Reading};
use crate::formula_any::parse_formula_any;
use crate::jsonb::{int, text, Obj};

/// The text without its bracket atoms and two-letter atoms: what is left holds the plain atoms and the ring digits.
fn bare(t: &str) -> String {
    let (mut out, mut inside) = (String::new(), false);
    for c in t.replace("Cl", "").replace("Br", "").chars() {
        inside = (inside || c == '[') && c != ']';
        if !inside && c != ']' {
            out.push(c);
        }
    }
    out
}

/// The atoms of a text that can be one SMILES: its tokens, rings and branches closed, an aromatic atom only with a ring closure
/// (`c`, `n`... with no ring is a word: `Co`, `In`, `Sc`).
fn molecule(t: &str) -> Option<usize> {
    let n = atoms(t).filter(|n| *n > 0)?;
    let b = bare(t);
    let aromatic = b.contains(['c', 'n', 'o', 'p', 's']);
    (balanced(t) && (!aromatic || b.contains(|c: char| c.is_ascii_digit()))).then_some(n)
}

/// The atoms of a reaction `reactants>agents>products` (any part may be empty, not all).
fn reaction(t: &str) -> Option<usize> {
    let parts: Vec<&str> = t.split('>').collect();
    if parts.len() != 3 || parts.iter().all(|p| p.is_empty()) {
        return None;
    }
    let filled = parts.into_iter().filter(|p| !p.is_empty());
    filled
        .map(molecule)
        .try_fold(0, |sum, n| n.map(|n| sum + n))
}

/// The atom tokens of a SMILES text, or `None` when a character is not part of the language. Bracket atoms count as one.
fn atoms(t: &str) -> Option<usize> {
    let c: Vec<char> = t.chars().collect();
    let (mut i, mut n) = (0, 0);
    while i < c.len() {
        match c[i] {
            '[' => {
                let j = c[i..].iter().position(|x| *x == ']')? + i;
                if j == i + 1 || c[i..j].iter().any(|x| x.is_whitespace()) {
                    return None;
                }
                n += 1;
                i = j + 1;
            }
            'C' if c.get(i + 1) == Some(&'l') => {
                n += 1;
                i += 2;
            }
            'B' if c.get(i + 1) == Some(&'r') => {
                n += 1;
                i += 2;
            }
            'B' | 'C' | 'N' | 'O' | 'P' | 'S' | 'F' | 'I' | 'c' | 'n' | 'o' | 'p' | 's' => {
                n += 1;
                i += 1;
            }
            '0'..='9'
            | '%'
            | '='
            | '#'
            | '$'
            | ':'
            | '/'
            | '\\'
            | '.'
            | '@'
            | '+'
            | '-'
            | '('
            | ')'
            | '*' => i += 1,
            _ => return None,
        }
    }
    Some(n)
}

/// Ring closure digits pair up (a digit, or `%nn`, an even number of times) and the branches close.
fn balanced(t: &str) -> bool {
    let c: Vec<char> = t.chars().collect();
    let (mut depth, mut i, mut rings) = (0i32, 0, Vec::<String>::new());
    while i < c.len() {
        match c[i] {
            '[' => {
                i = c[i..]
                    .iter()
                    .position(|x| *x == ']')
                    .map_or(c.len(), |j| i + j)
            }
            '(' => depth += 1,
            ')' => {
                depth -= 1;
                if depth < 0 || c.get(i.wrapping_sub(1)) == Some(&'(') {
                    return false;
                }
            }
            '%' => {
                let d: String = c.iter().skip(i + 1).take(2).collect();
                i += 2;
                rings.push(d);
            }
            d if d.is_ascii_digit() => rings.push(d.to_string()),
            _ => {}
        }
        i += 1;
    }
    depth == 0
        && rings
            .iter()
            .all(|r| rings.iter().filter(|x| *x == r).count() % 2 == 0)
}

pub(super) fn read(typed: &str, out: &mut Vec<Reading>, fails: &mut Vec<Fail>) {
    let t = typed.trim();
    if t.is_empty() || t.contains(['\n', '\r']) {
        return;
    }
    let (first, rest) = t.split_once(char::is_whitespace).unwrap_or((t, ""));
    let rest = rest.trim();
    if first
        .get(..6)
        .is_some_and(|p| p.eq_ignore_ascii_case("inchi="))
    {
        return inchi(first, rest, out, fails);
    }
    let (n, react) = match (molecule(first), reaction(first)) {
        (Some(n), _) => (n, false),
        (None, Some(n)) => (n, true),
        _ => return,
    };
    // a text of plain capital letters (`CCO`) is also a formula: it ranks below the formula; any bond, branch, ring or aromatic letter is SMILES only.
    // Words after it may be a title or the rest of a name (`N oxide`): the weakest reading
    let plain = !first.contains('[') && bare(first).chars().all(|c| c.is_ascii_uppercase());
    let score = match (plain, rest.is_empty() || rest.starts_with('|')) {
        (true, true) => 40,
        (true, false) => 20,
        (false, true) => 80,
        (false, false) => 75,
    };
    let mut body = Obj::new()
        .put("smiles", text(first))
        .put("atoms", int(n as i64));
    if react {
        body = body.b("reaction", true);
    }
    out.push(Reading {
        kind: "smiles",
        score,
        body: after(body, rest),
    });
}

/// What follows the structure on its line: a CXSMILES block (`|a:1|`) or a title; nothing when the line ends there.
fn after(body: Obj, rest: &str) -> Obj {
    match rest {
        "" => body,
        r if r.starts_with('|') => body.put("cxsmiles", text(r)),
        r => body.put("title", text(r)),
    }
}

/// `InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3`: the version and the formula layer are checked, the rest is read by the drawing code.
fn inchi(t: &str, rest: &str, out: &mut Vec<Reading>, fails: &mut Vec<Fail>) {
    let mut layers = t[6..].split('/');
    let version = layers.next().unwrap_or("");
    let formula = layers.next().unwrap_or("");
    if !matches!(version, "1" | "1S") || formula.is_empty() {
        return fails.push(Fail::span("err.read.inchi", 0, t.chars().count()).with("text", t));
    }
    let f = parse_formula_any(formula)
        .ok()
        .map(|f| crate::elements::fmt(&f));
    out.push(Reading {
        kind: "inchi",
        score: 100,
        body: after(
            Obj::new().put("inchi", text(t)).put(
                "formula",
                f.as_deref().map_or(crate::json::Value::Null, text),
            ),
            rest,
        ),
    });
}
