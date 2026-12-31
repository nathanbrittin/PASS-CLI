//! Label, treatment time, type and concentration guessed from a file name: the same rules, in the same order, as `mzlab/project.py`
//! (`guess_sample`, `guess_conc`). No regex crate (size in the WASM): every pattern is matched by hand with the backtracking order of `re`.

const STD_WORDS: [&str; 10] = [
    "std",
    "stds",
    "standard",
    "stand",
    "cal",
    "calib",
    "calibr",
    "calibrazione",
    "taratura",
    "curva",
];
/// Extensions of the other files a sample name is read from.
const OTHER: [&str; 4] = ["scan", "xml", "txt", "csv"];

/// File name without a REAL extension: 'std_0.5ppm' keeps its decimals.
pub(crate) fn stem(name: &str) -> String {
    let base = crate::runname::base(name);
    let other = |e: &str| OTHER.iter().any(|o| o.eq_ignore_ascii_case(e));
    match base.rsplit_once('.') {
        Some((head, ext)) if !head.is_empty() && other(ext) && !crate::runname::is_run(base) => {
            head
        }
        _ => crate::runname::label(base),
    }
    .to_string()
}

fn is_sep(c: char) -> bool {
    c == '_' || c == '-' || c.is_whitespace()
}
fn digits(s: &[char], mut i: usize) -> usize {
    while i < s.len() && s[i].is_ascii_digit() {
        i += 1;
    }
    i
}
fn skip_ws(s: &[char], mut i: usize) -> usize {
    while i < s.len() && s[i].is_whitespace() {
        i += 1;
    }
    i
}
fn starts(s: &[char], i: usize, w: &str) -> bool {
    // `w` is ASCII: compare in place, no allocation
    let w = w.as_bytes();
    s.len() >= i + w.len()
        && s[i..i + w.len()]
            .iter()
            .zip(w)
            .all(|(c, b)| *c == char::from(*b))
}
fn lookbehind_ok(s: &[char], i: usize) -> bool {
    i == 0 || !(s[i - 1].is_ascii_digit() || s[i - 1] == '.')
}
fn not_lower(s: &[char], i: usize) -> bool {
    i >= s.len() || !s[i].is_ascii_lowercase()
}

/// `\d+(?:[.,p]\d+)?`: end positions in the order the engine tries them (with the fraction first).
fn number_ends(s: &[char], i: usize, frac: &[char]) -> impl Iterator<Item = usize> + use<> {
    let d = digits(s, i);
    let with_fraction = (d < s.len() && frac.contains(&s[d]))
        .then(|| digits(s, d + 1))
        .filter(|f| *f > d + 1);
    [with_fraction, (d > i).then_some(d)].into_iter().flatten()
}
/// The first of `number_ends`: the end of the longest number at `i`.
#[inline(never)]
fn number_end(s: &[char], i: usize) -> Option<usize> {
    number_ends(s, i, &['.', ',', 'p']).next()
}
/// The number written in `s`: `p`, `,` and `_` (between two digits) are the decimal point.
#[inline(never)]
fn num(s: &[char]) -> f64 {
    let dot = |c: &char| matches!(c, 'p' | ',' | '_');
    s.iter()
        .map(|c| if dot(c) { '.' } else { *c })
        .collect::<String>()
        .parse()
        .unwrap_or(0.0)
}

/// `(ppm|ppb|ppt|[munp]?g[/_.\- ]?[mu]?l(?:-1)?)` followed by `(?![a-z])`: the end and the key, without separators and the final `-1`
/// (`ngml`, `ugl`: a key of `UNITS_MGL` in `mzlab/project.py`; the factor to mg/L lives in the page, `ordine.js`).
#[inline(never)]
pub(crate) fn unit_at(s: &[char], i: usize) -> Option<(usize, String)> {
    for w in ["ppm", "ppb", "ppt"] {
        if starts(s, i, w) && not_lower(s, i + 3) {
            return Some((i + 3, w.to_string()));
        }
    }
    let at = |j: usize, set: &[char]| j < s.len() && set.contains(&s[j]);
    let mut j = i + usize::from(at(i, &['m', 'u', 'n', 'p']));
    if !at(j, &['g']) {
        return None;
    }
    j += 1;
    let mut key: String = s[i..j].iter().collect();
    j += usize::from(at(j, &['/', '_', '.', '-', ' ']));
    if at(j, &['m', 'u']) {
        key.push(s[j]);
        j += 1;
    }
    if !at(j, &['l']) {
        return None;
    }
    key.push('l');
    j += 1;
    if starts(s, j, "-1") && not_lower(s, j + 2) {
        return Some((j + 2, key));
    }
    not_lower(s, j).then_some((j, key))
}

/// `(?:ppq|%|[munpf]g|[munpf]?mol|[munpf]m(?![a-z]))`: a unit that is not converted to mg/L (`nM`, `ppq`, `mg/kg`, a mass alone).
fn foreign_unit_at(s: &[char], i: usize) -> bool {
    if ["ppq", "%", "mol"].iter().any(|w| starts(s, i, w)) {
        return true;
    }
    i < s.len()
        && matches!(s[i], 'm' | 'u' | 'n' | 'p' | 'f')
        && (starts(s, i + 1, "g")
            || starts(s, i + 1, "mol")
            || (starts(s, i + 1, "m") && not_lower(s, i + 2)))
}

/// `(^|[_\-\s])(word)(?=[_\-\s\d]|$)`: position right after the word of the first match from `from`, or None.
fn std_word_at(s: &[char], p: usize) -> Option<usize> {
    for w in STD_WORDS {
        if starts(s, p, w) {
            let e = p + w.chars().count();
            if e >= s.len() || is_sep(s[e]) || s[e].is_ascii_digit() {
                return Some(e);
            }
        }
    }
    None
}
/// Word positions where `(^|[_\-\s])` can sit, in the order the engine tries them.
fn after_prefix(s: &[char]) -> impl Iterator<Item = usize> + '_ {
    std::iter::once(0).chain(
        s.iter()
            .enumerate()
            .filter(|(_, c)| is_sep(**c))
            .map(|(i, _)| i + 1),
    )
}
fn has_std(s: &[char]) -> bool {
    after_prefix(s).any(|p| std_word_at(s, p).is_some())
}

/// The name has a word of a standard (`std`, `cal`, ...), not only a concentration.
pub fn has_standard_word(name: &str) -> bool {
    has_std(&folded(name))
}

/// Lower case stem with the micro signs as `u`.
fn folded(name: &str) -> Vec<char> {
    let fold = |c: char| match c {
        '\u{b5}' | '\u{3bc}' => 'u',
        c => c,
    };
    stem(name).to_lowercase().chars().map(fold).collect()
}

/// Concentration read from a file name (`guess_conc`): value and unit key (None when only a number follows a standard word).
pub fn guess_conc(name: &str) -> Option<(f64, Option<String>)> {
    let low = folded(name);
    conc_with_unit(&low)
        .map(|(v, u)| (v, Some(u)))
        .or_else(|| std_number(&low)?.map(|v| (v, None)))
}

/// The number after the standard word has a unit that is not converted (`std_10nM`, `cal1_5ppq`): the name gives no concentration, and
/// the page says why (`unit_not_known` of `mzlab/project.py`).
pub fn unit_not_known(name: &str) -> bool {
    let low = folded(name);
    conc_with_unit(&low).is_none() && std_number(&low) == Some(None)
}

fn conc_with_unit(s: &[char]) -> Option<(f64, String)> {
    // laboratory style: '7_2ppm' = 7.2 ppm (only when a unit follows at once)
    if let Some((i, _, b, _)) = number_pair(s) {
        return unit_at(s, skip_ws(s, b)).map(|(_, u)| (num(&s[i..b]), u));
    }
    for i in (0..s.len()).filter(|&i| lookbehind_ok(s, i)) {
        for e in number_ends(s, i, &['.', ',', 'p']) {
            let mut j = skip_ws(s, e);
            if j < s.len() && (s[j] == '_' || s[j] == '-') {
                j += 1;
            }
            if let Some((_, u)) = unit_at(s, skip_ws(s, j)) {
                return Some((num(&s[i..e]), u));
            }
        }
    }
    None
}

/// `Cal1_10ppb`, `7_2ppm`: where the two numbers start, the end of each and the end of the unit that follows at once.
#[inline(never)]
fn number_pair(s: &[char]) -> Option<(usize, usize, usize, usize)> {
    for i in (0..s.len()).filter(|&i| lookbehind_ok(s, i)) {
        let a = digits(s, i);
        if a == i || a >= s.len() || s[a] != '_' {
            continue;
        }
        let b = digits(s, a + 1);
        if b == a + 1 {
            continue;
        }
        if let Some((e, _)) = unit_at(s, skip_ws(s, b)) {
            return Some((i, a, b, e));
        }
    }
    None
}

/// The concentrations of the names whose first number counts the files, by the place of the name in the list and in the unit of the name: `Cal1_10ppb`,
/// `Cal2_50ppb` and `Cal3_100ppb` are 10, 50 and 100 ppb, while one name alone (`STD_7_2ppm`) is 7.2 ppm. A series is 3 or more names with the same
/// text before the numbers and the same unit, first numbers that follow each other (1, 2, 3), second numbers without a leading zero that only rise or
/// only fall and cover 4 times or more (`series_conc` of `mzlab/project.py`).
pub fn series_conc(names: &[String]) -> Vec<Option<f64>> {
    let low: Vec<Vec<char>> = names.iter().map(|n| folded(n)).collect();
    let mut pairs = Vec::new();
    for (n, s) in low.iter().enumerate() {
        if let Some((i, a, b, e)) = number_pair(s) {
            let zero = b - a > 2 && s[a + 1] == '0';
            pairs.push(Counted {
                head: &s[..i],
                unit: &s[b..e],
                n,
                count: num(&s[i..a]),
                conc: num(&s[a + 1..b]),
                zero,
            });
        }
    }
    let mut out = vec![None; names.len()];
    for x in &pairs {
        out[x.n] = in_series(x, &pairs).then_some(x.conc);
    }
    out
}

/// A name with two numbers before its unit: `Cal1_10ppb`.
struct Counted<'a> {
    head: &'a [char],
    unit: &'a [char],
    n: usize,
    count: f64,
    conc: f64,
    zero: bool,
}

/// Whether `x` is in a series of `all` (`series_conc`): walked from its first name, one count at a time.
#[inline(never)]
fn in_series(x: &Counted, all: &[Counted]) -> bool {
    let mine = || all.iter().filter(|y| y.head == x.head && y.unit == x.unit);
    let at = mine().fold(f64::MAX, |m, y| m.min(y.count));
    let (mut names, mut met, mut first, mut last) = (0.0, 0, 0.0f64, 0.0f64);
    let (mut rises, mut falls) = (true, true);
    loop {
        let mut here = mine().filter(|y| y.count == at + names);
        let Some(y) = here.next() else { break };
        if y.zero || here.any(|z| z.conc != y.conc || z.zero) {
            return false;
        }
        met += mine().filter(|z| z.count == y.count).count();
        if names == 0.0 {
            first = y.conc;
        } else {
            rises &= y.conc > last;
            falls &= y.conc < last;
            if !rises && !falls {
                return false;
            }
        }
        last = y.conc;
        names += 1.0;
    }
    names >= 3.0 && met == mine().count() && first.max(last) >= 4.0 * first.min(last)
}

/// The number after the first standard word that has one: `Some(None)` when a unit that is not converted follows it, or follows the number
/// after it (`std_1_10nM`).
fn std_number(s: &[char]) -> Option<Option<f64>> {
    let skip_seps = |mut j: usize| {
        while j < s.len() && is_sep(s[j]) {
            j += 1;
        }
        j
    };
    for p in after_prefix(s) {
        let Some(e) = std_word_at(s, p) else { continue };
        let j = skip_seps(e);
        let Some(n) = number_end(s, j) else { continue };
        let next = skip_seps(n);
        let foreign = foreign_unit_at(s, next)
            || number_end(s, next).is_some_and(|m| foreign_unit_at(s, skip_seps(m)));
        return Some((!foreign).then(|| num(&s[j..n])));
    }
    None
}

/// (label, time in minutes, type) guessed from a file name: 'blank', 'std_5', 't30', '120min', '2h', '1d'.
pub fn guess_sample(name: &str) -> (String, Option<f64>, &'static str) {
    let (base, kind) = guess_type(name);
    if kind == "blank" || (kind == "standard" && has_standard_word(&base)) {
        return (base, None, kind);
    }
    let low: Vec<char> = base.to_lowercase().chars().collect();
    let s = &low[..];
    // the last number with a written unit or a `t` prefix: `Smp_01_30h_2` is 30 h, a bare `Run_5` has no time
    let mut last = None;
    for p in after_prefix(s) {
        let mut i = p;
        if i < s.len() && s[i] == 't' {
            i += 1;
        }
        for e in number_ends(s, i, if i > p { &['.', ',', 'p'] } else { &['.', ','] }) {
            if let Some(m) = time_tail(s, e) {
                if m.is_empty() && i == p {
                    break;
                }
                let v = num(&s[i..e]);
                last = Some(match m.as_str() {
                    "h" | "ore" => v * 60.0,
                    "d" | "day" | "days" | "gg" | "giorni" | "giorno" => v * 1440.0,
                    _ => v,
                });
                break;
            }
        }
    }
    (base, last, if last.is_some() { "sample" } else { kind })
}

/// The stem of a name and what it is by its words: `blank`, `standard` or `sample` (the time of a sample is read by `guess_sample`).
pub fn guess_type(name: &str) -> (String, &'static str) {
    let base = stem(name);
    let low: Vec<char> = base.to_lowercase().chars().collect();
    let s = &low[..];
    for p in after_prefix(s) {
        for w in ["blank", "blk", "bianco"] {
            if starts(s, p, w) {
                let e = p + w.len();
                if e >= s.len() || is_sep(s[e]) || s[e].is_ascii_digit() {
                    return (base, "blank");
                }
            }
        }
    }
    let t_digit = after_prefix(s)
        .any(|p| p < s.len() && s[p] == 't' && p + 1 < s.len() && s[p + 1].is_ascii_digit());
    if has_std(s) || (guess_conc(name).is_some() && !t_digit) {
        return (base, "standard");
    }
    (base, "sample")
}

/// `\s*(min|m|h|ore|d|days?|gg|giorni|giorno)?(?:[_\-\s]|$)` after the number: the unit text ("" when none), or None when the tail does not fit.
fn time_tail(s: &[char], e: usize) -> Option<String> {
    let term = |j: usize| j >= s.len() || is_sep(s[j]);
    let k = skip_ws(s, e);
    for w in ["min", "m", "h", "ore", "d", "day", "gg", "giorni", "giorno"] {
        if starts(s, k, w) {
            let j = k + w.len();
            if w == "day" && j < s.len() && s[j] == 's' && term(j + 1) {
                return Some("days".into());
            }
            if term(j) {
                return Some(w.to_string());
            }
        }
    }
    if k > e || term(e) {
        return Some(String::new());
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names() {
        assert_eq!(guess_sample("blank_1.mzML").2, "blank");
        assert_eq!(guess_sample("t30.mzML").1, Some(30.0));
        assert_eq!(guess_sample("2h.mzML").1, Some(120.0));
        assert_eq!(
            guess_conc("std_0.5ppm.mzML"),
            Some((0.5, Some("ppm".into())))
        );
        assert_eq!(guess_conc("STD7_2ppm"), Some((7.2, Some("ppm".into()))));
        assert_eq!(guess_conc("std_5"), Some((5.0, None)));
    }
}
