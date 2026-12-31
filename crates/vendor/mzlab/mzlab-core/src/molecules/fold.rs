//! The folding of a name for the name search: lower case, no accents, Greek letters spelled out, every other run of characters one space. Written by hand
//! (no Unicode tables: they cost about 10 KB of `.wasm`) for ASCII, Latin-1, Latin Extended-A and Greek.

fn greek(c: char) -> Option<&'static str> {
    Some(match c {
        'α' => "alpha",
        'β' => "beta",
        'γ' => "gamma",
        'δ' => "delta",
        'ε' => "epsilon",
        'ζ' => "zeta",
        'η' => "eta",
        'θ' => "theta",
        'ι' => "iota",
        'κ' => "kappa",
        'λ' => "lambda",
        'μ' | 'µ' => "mu",
        'ν' => "nu",
        'ξ' => "xi",
        'ο' => "omicron",
        'π' => "pi",
        'ρ' => "rho",
        'σ' | 'ς' => "sigma",
        'τ' => "tau",
        'υ' => "upsilon",
        'φ' => "phi",
        'χ' => "chi",
        'ψ' => "psi",
        'ω' => "omega",
        _ => return None,
    })
}

fn plain(c: char) -> char {
    match c {
        'à'..='å' | 'ā' | 'ă' | 'ą' => 'a',
        'ç' | 'ć' | 'č' => 'c',
        'è'..='ë' | 'ē' | 'ę' | 'ě' => 'e',
        'ì'..='ï' | 'ī' => 'i',
        'ñ' | 'ń' | 'ň' => 'n',
        'ò'..='ö' | 'ø' | 'ō' | 'ő' => 'o',
        'ù'..='ü' | 'ū' | 'ů' | 'ű' => 'u',
        'ý' | 'ÿ' => 'y',
        'š' | 'ś' => 's',
        'ž' | 'ź' | 'ż' => 'z',
        'ł' => 'l',
        'ß' => 's',
        _ => c,
    }
}

/// The folded form of a name: lower case, accents off, Greek letters spelled out, every run of other characters one space (hyphen and space are the same).
pub fn fold(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut gap = true;
    for c in s.chars() {
        let c = lower(c);
        if let Some(g) = greek(c) {
            out.push_str(g);
            gap = false;
            continue;
        }
        let c = plain(c);
        if letter(c) {
            out.push(c);
            gap = false;
        } else if !gap {
            out.push(' ');
            gap = true;
        }
    }
    out.truncate(out.trim_end().len());
    out
}

/// Lower case without the Unicode tables (they cost about 10 KB of `.wasm`): ASCII, Latin-1, Latin Extended-A and the Greek capitals.
fn lower(c: char) -> char {
    let u = c as u32;
    let l = match u {
        0x41..=0x5A | 0xC0..=0xDE if u != 0xD7 => u + 32,
        0x100..=0x17F if u.is_multiple_of(2) => u + 1,
        0x391..=0x3A9 if u != 0x3A2 => u + 32,
        _ => u,
    };
    char::from_u32(l).unwrap_or(c)
}

/// A digit, a letter, or any other character above Latin-1 punctuation that is not a symbol or a space (no Unicode table).
fn letter(c: char) -> bool {
    let u = c as u32;
    c.is_ascii_alphanumeric()
        || (u >= 0xC0
            && u != 0xD7
            && u != 0xF7
            && !(0x2000..=0x2BFF).contains(&u)
            && !(0x3000..=0x303F).contains(&u))
}
