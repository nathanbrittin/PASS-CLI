//! Where in the name each proposed field comes from (`propose_explained`): the span (in characters of the whole name, end excluded) of the word, the
//! time, the series prefix, the written replicate or the concentration that decided it, so the page can highlight it. Only a locating step: it
//! never changes a proposed value, and a field whose part cannot be found has no span.

use super::Sample;

/// The part of the name that decided `field` (`kind`, `blank_kind`, `time`, `series`, `replicate`, `concentration`).
#[derive(Debug, Clone, PartialEq)]
pub struct Position {
    pub field: &'static str,
    pub start: usize,
    pub end: usize,
}

/// One file with what `propose` proposes and why.
#[derive(Debug, Clone, PartialEq)]
pub struct Proposal {
    pub sample: Sample,
    pub positions: Vec<Position>,
}

/// The spans found before the series and the replicates are known.
pub struct Spans {
    ok: bool,
    /// Characters of the folders before the file name: the stem starts here.
    off: usize,
    stem: Vec<char>,
    items: Vec<Position>,
}

const BLANK_WORDS: [&str; 3] = ["blank", "blk", "bianco"];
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

fn push(v: &mut Vec<Position>, field: &'static str, start: usize, end: usize) {
    v.push(Position { field, start, end });
}

/// The first alphanumeric run of `low` equal to one of `words`, or one of them followed by digits only.
fn word_span(low: &[char], words: &[&str]) -> Option<(usize, usize)> {
    let mut i = 0;
    while i < low.len() {
        if !low[i].is_ascii_alphanumeric() {
            i += 1;
            continue;
        }
        let mut e = i;
        while e < low.len() && low[e].is_ascii_alphanumeric() {
            e += 1;
        }
        let tok = &low[i..e];
        // the words are ASCII: their length in bytes is their length in characters
        let hit = words.iter().any(|w| {
            tok.len() >= w.len()
                && tok.iter().zip(w.chars()).all(|(a, b)| *a == b)
                && tok[w.len()..].iter().all(char::is_ascii_digit)
        });
        if hit {
            return Some((i, e));
        }
        i = e;
    }
    None
}

/// The end of the run of ASCII digits that starts at `i`.
pub(super) fn digits(s: &[char], mut i: usize) -> usize {
    while i < s.len() && s[i].is_ascii_digit() {
        i += 1;
    }
    i
}

/// `\d+([.,]\d+)?` from `i`: the end and the value, or None.
fn number(s: &[char], i: usize) -> Option<(usize, f64)> {
    let d = digits(s, i);
    if d == i {
        return None;
    }
    let mut e = d;
    if d < s.len() && (s[d] == '.' || s[d] == ',') && digits(s, d + 1) > d + 1 {
        e = digits(s, d + 1);
    }
    let text: String = s[i..e]
        .iter()
        .map(|c| if *c == ',' { '.' } else { *c })
        .collect();
    text.parse().ok().map(|v| (e, v))
}

/// A unit written after a number (`mg/L`, `ppm`, `ng_mL`): the end of its letters and its key (letters only, `µ` as `u`).
fn unit_after(s: &[char], mut j: usize) -> (usize, String) {
    while j < s.len() && (s[j].is_whitespace() || s[j] == '_' || s[j] == '-') {
        j += 1;
    }
    if let Some(u) = crate::project::unit_at(s, j) {
        return u;
    }
    let mut key = String::new();
    let mut e = j;
    while e < s.len() && (s[e].is_ascii_alphabetic() || matches!(s[e], '/' | 'µ' | 'μ')) {
        if s[e] != '/' {
            key.push(if matches!(s[e], 'µ' | 'μ') {
                'u'
            } else {
                s[e]
            });
        }
        e += 1;
    }
    (e, key)
}

/// The concentration `conc` (with `unit` or without) in the stem: `7_2ppm`, `5 ppm`, `std 5`.
fn conc_span(s: &[char], conc: f64, unit: Option<&str>) -> Option<(usize, usize)> {
    for i in 0..s.len() {
        if !s[i].is_ascii_digit() || (i > 0 && s[i - 1].is_ascii_digit()) {
            continue;
        }
        let Some(u) = unit else { break };
        if let Some((e, v)) = number(s, i) {
            let (ue, key) = unit_after(s, e);
            if (v - conc).abs() < 1e-9 && key == u {
                return Some((i, ue));
            }
        }
        // laboratory style: 7_2ppm
        let a = digits(s, i);
        if a < s.len() && s[a] == '_' {
            let b = digits(s, a + 1);
            let text: String = s[i..a]
                .iter()
                .chain(['.'].iter())
                .chain(&s[a + 1..b])
                .collect();
            if b > a + 1 && text.parse::<f64>().is_ok_and(|v| (v - conc).abs() < 1e-9) {
                let (ue, key) = unit_after(s, b);
                if key == u {
                    return Some((i, ue));
                }
            }
        }
    }
    if unit.is_none() {
        let (_, we) = word_span(s, &STD_WORDS)?;
        let mut j = we;
        while j < s.len() && (s[j] == '_' || s[j] == '-' || s[j].is_whitespace()) {
            j += 1;
        }
        let (e, v) = number(s, j)?;
        return ((v - conc).abs() < 1e-9).then_some((j, e));
    }
    None
}

const INFUSION_WORDS: [&str; 3] = ["infusion", "infusione", "fia"];

/// The word of `name` that gave `kind` (case kept, "" when none is found): the evidence of a role read from a name that has no `Sample` yet.
pub(super) fn role_word(name: &str, kind: &str) -> String {
    let low: Vec<char> = name.to_lowercase().chars().collect();
    let words: &[&str] = match kind {
        "dark" => &super::names::DARK_WORDS,
        "qc" => &["qc"],
        "blank" => &BLANK_WORDS,
        "std" => &STD_WORDS,
        "infusion" => &INFUSION_WORDS,
        "calibration" => &super::names::CAL_WORDS,
        _ => return String::new(),
    };
    // a name with capitals that change length has no span (as in `propose_explained`)
    let chars: Vec<char> = name.chars().collect();
    match word_span(&low, words) {
        Some((a, b)) if low.len() == chars.len() => chars[a..b].iter().collect(),
        _ => String::new(),
    }
}

/// The span that decided the role: its word, or the time for a time zero.
fn kind_span(
    low: &[char],
    stem: (&[char], usize),
    c: &Sample,
    by_time: Option<(usize, usize)>,
) -> Option<(usize, usize)> {
    let words: &[&str] = match c.kind.as_str() {
        "infusion" => &INFUSION_WORDS,
        // a dark word, else the lone `d` the role was read from (in the stem, after a condition)
        "dark" => {
            return word_span(low, &super::names::DARK_WORDS)
                .or_else(|| super::names::lone_d(stem.0).map(|(a, b)| (a + stem.1, b + stem.1)))
        }
        "qc" => &["qc"],
        "blank" => &BLANK_WORDS,
        "calibration" => &super::names::CAL_WORDS,
        "std" => &STD_WORDS,
        "t0" => return by_time,
        _ => return None,
    };
    word_span(low, words)
}

/// The word that gave the kind of blank (`solv…` or `proc…`).
fn blank_span(low: &[char], c: &Sample) -> Option<(usize, usize)> {
    let pre = match c.blank_kind.as_deref() {
        Some("solvent") => "solv",
        Some("wash") => "wash",
        _ => "proc",
    };
    c.blank_kind.as_ref()?;
    let mut i = 0;
    while i < low.len() {
        let mut e = i;
        while e < low.len() && low[e].is_ascii_alphanumeric() {
            e += 1;
        }
        if e > i && low[i..e].iter().collect::<String>().starts_with(pre) {
            return Some((i, e));
        }
        i = e.max(i + 1);
    }
    None
}

/// Characters of the last path component (`/` or `\`).
fn base_len(name: &str) -> usize {
    name.rsplit(['/', '\\'])
        .next()
        .unwrap_or(name)
        .chars()
        .count()
}

/// The spans of the role, the blank kind, the time and the concentration of a file; `time` is the span of the time in the stem.
pub fn of_file(name: &str, c: &Sample, stem: &str, time: Option<(usize, usize)>) -> Spans {
    let chars: Vec<char> = name.chars().collect();
    let low: Vec<char> = name.to_lowercase().chars().collect();
    let stem_c: Vec<char> = stem.chars().collect();
    let stem_low: Vec<char> = stem.to_lowercase().chars().collect();
    let base = base_len(name);
    let ok = low.len() == chars.len() && stem_low.len() == stem_c.len() && base >= stem_c.len();
    let off = chars.len().saturating_sub(base);
    let mut items = Vec::new();
    if !ok {
        return Spans {
            ok,
            off,
            stem: stem_c,
            items,
        };
    }
    let by_time = time.map(|(a, b)| (a + off, b + off));
    if let Some((a, b)) = kind_span(&low, (&stem_low, off), c, by_time) {
        push(&mut items, "kind", a, b);
    }
    if let Some((a, b)) = blank_span(&low, c) {
        push(&mut items, "blank_kind", a, b);
    }
    if let Some((a, b)) = by_time {
        push(&mut items, "time", a, b);
    }
    if let Some(v) = c.conc
        && let Some((a, b)) = conc_span(&stem_low, v, c.unit.as_deref())
    {
        push(&mut items, "concentration", a + off, b + off);
    }
    Spans {
        ok,
        off,
        stem: stem_c,
        items,
    }
}

impl Spans {
    /// The `kind` span of a role word of the user, in place of the built-in one.
    pub(super) fn set_kind(&mut self, start: usize, end: usize) {
        if self.ok {
            self.items.retain(|p| p.field != "kind");
            push(&mut self.items, "kind", start, end);
        }
    }

    /// Adds the series (the prefix of the stem that `c.series` names) and the written replicate (its span in the stem), in the order of the fields.
    pub fn finish(
        mut self,
        c: &Sample,
        written_replicate: Option<(usize, usize)>,
    ) -> Vec<Position> {
        if !self.ok {
            return Vec::new();
        }
        if !c.series.is_empty() {
            let n = c.series.chars().count();
            if n <= self.stem.len() {
                push(&mut self.items, "series", self.off, self.off + n);
            }
        }
        if let Some((a, b)) = written_replicate
            && b <= self.stem.len()
        {
            push(&mut self.items, "replicate", a + self.off, b + self.off);
        }
        const ORDER: [&str; 6] = [
            "kind",
            "blank_kind",
            "time",
            "series",
            "replicate",
            "concentration",
        ];
        let mut v = Vec::with_capacity(self.items.len());
        for f in ORDER {
            v.extend(self.items.iter().filter(|p| p.field == f).cloned());
        }
        v
    }
}

/// `{"samples":<samples/1>,"positions":[[{"field","start","end"}]]}`: one list of spans per file, in the order of the files.
pub fn proposals_json(p: &[Proposal]) -> String {
    let cs: Vec<Sample> = p.iter().map(|x| x.sample.clone()).collect();
    let mut j = crate::json::Out::default();
    j.raw("{\"samples\":")
        .raw(&super::to_json(&cs))
        .raw(",\"positions\":[");
    for (i, x) in p.iter().enumerate() {
        j.raw(if i > 0 { ",[" } else { "[" });
        for (k, q) in x.positions.iter().enumerate() {
            j.raw(if k > 0 { ",{\"field\":" } else { "{\"field\":" })
                .str(q.field)
                .raw(",\"end\":")
                .int(q.end as i64)
                .raw(",\"start\":")
                .int(q.start as i64)
                .raw("}");
        }
        j.raw("]");
    }
    j.raw("]}");
    j.0
}
