//! The one parser of the file names: role, time as written, replicate, series and concentration proposed from a name (`time_confirmed` false).
//! The role and the minutes follow `project::guess_sample` (the same names give the same minutes), plus seconds (`90 s`), the replicate `(2)`,
//! the infusion (`infusion`, `infusione`, `direct-infusion`, `FIA` or an MSn file), the dark control (`dark`, `buio`, `adsorption`) and the series.
//!
//! The time point, as a whole token (start, end, space, `_`, `-` or a parenthesis around it; never inside a word, so `H20`, `80-20`, `blk 90-10` have none):
//! `t0` `T0` `t=0` `t 0` `t30` (minutes), a number with a unit `0h` `3h` `3 h` `3hr` `8hrs` `3 hours` `30min` `30 min` `15 mins` `90s` `1d` `2 days` `1,5h`
//! (units `s sec secs second(s)`, `min mins minute(s)`, `h hr hrs hour(s) ore`, `d day(s) gg giorno giorni`; `m` only after a `t`), `t=3h`, a day written
//! before its number `d1` (only when the name has no other time) and hours with minutes `1 h 30`, `1h30`, `1h 30min`. The LAST one wins (`Smp_01_30h_2` is 30 h).
//! A concentration with a reaction time or reagent suggests a dose. The marker `C0__` alone suggests time zero.
//! A series of bare numbers (`C0` `C2` `C5`) is read from the whole set (`letter_times.rs`). A bare number alone (`Run_5`, `80-20`) is never a time; what is not one of these is no time. The user edits every proposed time.

use super::blank_words::is_blank_name;
use super::json::role_alias;
use super::letter_times::letter_times;
use super::positions::{self, Proposal};
use super::role_words::{set_role, use_of, Hit, RoleWordUse, RoleWords};
use super::time_token::{self, is_sep};
use super::{minutes_per, number_replicates, Sample};
use crate::project::{
    guess_conc, guess_sample as guess_stem, guess_type, has_standard_word, series_conc,
};
use crate::readers::label::without_tie;
use dose::time_of;

#[path = "dose.rs"]
mod dose;
pub use dose::dose_signals;

/// Read the sample name alone, ignoring any tie-break supplied by the reader.
#[inline(never)]
pub(crate) fn guess_sample(name: &str) -> (String, Option<f64>, &'static str) {
    let name = without_tie(name);
    let (stem, time, guess) = guess_stem(&name);
    if guess == "sample" && is_blank_name(&stem.to_lowercase()) {
        return (stem, None, "blank");
    }
    let (guess, time) = dose::adjust(&name, &stem, guess, time);
    (stem, time, guess)
}

pub(super) const CAL_WORDS: [&str; 6] = [
    "cal",
    "calib",
    "calibr",
    "calibrazione",
    "taratura",
    "curva",
];
/// The dark words, with the conditions fused with the dark mark (`H2O2D`, `PMSD`, `BLKD`: the dark matrix blank).
pub(super) const DARK_WORDS: [&str; 15] = [
    "dark",
    "buio",
    "adsorption",
    "control",
    "ctrl",
    // the two words written as one token (`Smp_darkcontrol`): a whole token like the others, never a part of a longer word
    "darkcontrol",
    "darkctrl",
    "controldark",
    "ctrldark",
    "h2o2d",
    "pmsd",
    "blkd",
    "n2d",
    "o2d",
    "aird",
];
const INFUSION_WORDS: [&str; 3] = ["infusion", "infusione", "fia"];

/// The conditions a dark mark can follow, lower case: the irradiated ones and the matrix blank (`sample_id::IRRADIATED`, `BLK`).
const KNOWN_COND: [&str; 7] = ["c", "n2", "o2", "air", "h2o2", "pms", "blk"];

/// The span of a token `d` that follows a known condition in the stem of a name (`MQ_H2O2_D_T30`): the dark mark written apart. Only the stem is read (no
/// folders, no extension: `x.d` is an Agilent dataset) and only after a known condition, so `3 d` (days) and `COND_D` are not dark. A dark control is not a time zero.
#[inline(never)]
pub(super) fn lone_d(stem: &[char]) -> Option<(usize, usize)> {
    let (mut prev, mut i) = (&stem[..0], 0);
    while i < stem.len() {
        if !stem[i].is_ascii_alphanumeric() {
            i += 1;
            continue;
        }
        let e = i + stem[i..]
            .iter()
            .take_while(|c| c.is_ascii_alphanumeric())
            .count();
        let tok = &stem[i..e];
        if tok == ['d']
            && KNOWN_COND
                .iter()
                .any(|k| k.chars().eq(prev.iter().copied()))
        {
            return Some((i, e));
        }
        (prev, i) = (tok, e);
    }
    None
}

/// Suggest a baseline from the file alone. Never infer a clock or confirmation.
fn suggest_phase(c: &mut Sample, low: &str) {
    if has_any(crate::runname::base(low), &["cads"]) {
        c.phase = "adsorbed".into();
    }
}

/// A word of the name with its folders (letters and digits) equal to one of `words`, or one followed by digits only (one pass over the name).
fn has_any(low: &str, words: &[&str]) -> bool {
    low.split(|c: char| !c.is_ascii_alphanumeric()).any(|w| {
        words.iter().any(|word| {
            w == *word
                || (w.starts_with(word) && w[word.len()..].bytes().all(|c| c.is_ascii_digit()))
        })
    })
}

/// The role without the infusion, as `samples/1` gives it: blank, standard or calibration, dark, QC, time zero, sample.
fn base_kind(low: &str, stem: &[char], guess: &str, time_min: Option<f64>) -> &'static str {
    match guess {
        "blank" => "blank",
        "standard" if has_any(low, &CAL_WORDS) => "calibration",
        // `QC_50ppb`: a check of the line, not one of its points
        "standard" if has_any(low, &["qc"]) && !has_standard_word(low) => "qc",
        "standard" => "std",
        _ if has_any(low, &DARK_WORDS) || lone_d(stem).is_some() => "dark",
        _ if has_any(low, &["qc"]) => "qc",
        _ if time_min == Some(0.0) => "t0",
        _ => "sample",
    }
}

/// The role a name gets in the table model of mzlab-feat, which has no infusion role: the one `propose` would give without the infusion words.
pub fn table_kind_of_name(name: &str) -> &'static str {
    let (stem, time, guess) = guess_sample(name);
    let name = &without_tie(name);
    let stem: Vec<char> = stem.to_lowercase().chars().collect();
    base_kind(&name.to_lowercase(), &stem, guess, time)
}

fn kind_of(
    low: &str,
    stem: &[char],
    guess: &str,
    time_min: Option<f64>,
    msn: bool,
) -> &'static str {
    if guess != "blank" && (msn || has_any(low, &INFUSION_WORDS)) {
        return "infusion";
    }
    base_kind(low, stem, guess, time_min)
}

fn blank_kind(low: &str) -> Option<String> {
    let word = |pre: &str| {
        low.split(|c: char| !c.is_ascii_alphanumeric())
            .any(|w| w.starts_with(pre))
    };
    if word("wash") {
        Some("wash".into())
    } else if word("solv") {
        Some("solvent".into())
    } else if word("proc") {
        Some("procedure".into())
    } else {
        None
    }
}

/// The replicate the user wrote in the stem, with its span in characters of the stem and its number: `(2)` at the end, or the word `rep`, `repl` or
/// `replicate` with a number as a whole token (`rep2`, `Rep_02`, `replicate-3`). A bare `R2` stays unread: it is too often a run, a reagent or a row.
pub(super) fn written_replicate_at(stem: &[char]) -> Option<(usize, usize, u32)> {
    let end = stem.iter().rposition(|c| !c.is_whitespace())?;
    if stem[end] == ')'
        && let Some(open) = stem[..end].iter().rposition(|c| *c == '(')
    {
        let d = &stem[open + 1..end];
        let n: Option<u32> = d.iter().collect::<String>().parse().ok();
        if let Some(n) = n.filter(|&n| n >= 1 && d.iter().all(char::is_ascii_digit)) {
            return Some((open, end + 1, n));
        }
    }
    let low: Vec<char> = stem.iter().map(char::to_ascii_lowercase).collect();
    let mut found = None;
    for i in 0..low.len() {
        if i > 0 && !is_sep(low[i - 1]) {
            continue;
        }
        let Some(w) = ["replicate", "repl", "rep"]
            .into_iter()
            .find(|w| low[i..].starts_with(&w.chars().collect::<Vec<_>>()))
        else {
            continue;
        };
        let mut j = i + w.len();
        if j < low.len() && matches!(low[j], '_' | '-' | ' ') {
            j += 1;
        }
        let k = low[j.min(low.len())..]
            .iter()
            .take_while(|c| c.is_ascii_digit())
            .count();
        let after = j + k;
        // one to three digits, then the end of the stem or a separator
        if (1..=3).contains(&k) && (after == low.len() || is_sep(low[after]) || low[after] == '(') {
            let n: u32 = low[j..after].iter().collect::<String>().parse().ok()?;
            if n >= 1 {
                found = Some((i, after, n));
            }
        }
    }
    found
}

/// The text before the time (`X_TiO2_t005min` → `X_TiO2`), in the case of the name.
fn prefix_of(stem: &str, low: &[char], start: usize) -> String {
    let orig: Vec<char> = stem.chars().collect();
    let s = if orig.len() == low.len() {
        &orig[..start]
    } else {
        &low[..start]
    };
    let mut p: String = s.iter().collect();
    while p.ends_with(is_sep) || p.ends_with('(') {
        p.pop();
    }
    p
}

/// The series: the prefix before the time when the timed files have more than one (an empty prefix belongs to every series); a file without
/// a time takes the longest series its name starts with.
fn assign_series(out: &mut [Sample], prefixes: &[Option<String>]) {
    let mut distinct: Vec<&String> = prefixes
        .iter()
        .flatten()
        .filter(|p| !p.is_empty())
        .collect();
    super::keep_first(&mut distinct);
    if distinct.len() <= 1 {
        return;
    }
    for (c, p) in out.iter_mut().zip(prefixes) {
        c.series = match p {
            Some(p) => p.clone(),
            None => {
                let low = guess_sample(&c.file).0.to_lowercase();
                let fits = |s: &&&String| {
                    let s = s.to_lowercase();
                    low.starts_with(&s) && low[s.len()..].chars().next().is_none_or(is_sep)
                };
                distinct
                    .iter()
                    .filter(fits)
                    .max_by_key(|s| s.len())
                    .map_or(String::new(), |s| s.to_string())
            }
        };
    }
}

/// The first word of a stem when it can be a matrix: 2-4 letters followed by more name (`TW` in `TW_PMS_T05`).
fn matrix_word(stem: &str) -> Option<&str> {
    let (w, rest) = stem.split_once(is_sep)?;
    let ok = (2..=4).contains(&w.len()) && w.bytes().all(|c| c.is_ascii_alphabetic());
    (ok && !rest.is_empty()).then_some(w)
}

/// The matrix and the group proposed from the shape `MAT_COND_Tnn`: the first word of the names when at least two different words each start
/// two or more files (`TW`, `MQ`), whatever they are. The group of a timed file is `MAT-COND` (its series without the matrix). Nothing is
/// proposed with a single word: one matrix says nothing the series does not.
fn assign_matrix(out: &mut [Sample]) {
    let words: Vec<Option<String>> = out
        .iter()
        .map(|c| matrix_word(&guess_sample(&c.file).0).map(String::from))
        .collect();
    let mut counts: Vec<(&String, usize)> = Vec::new();
    for w in words.iter().flatten() {
        match counts.iter_mut().find(|(k, _)| *k == w) {
            Some(e) => e.1 += 1,
            None => counts.push((w, 1)),
        }
    }
    counts.retain(|e| e.1 >= 2);
    if counts.len() < 2 {
        return;
    }
    for (c, w) in out.iter_mut().zip(&words) {
        let Some(w) = w.as_ref().filter(|w| counts.iter().any(|e| e.0 == *w)) else {
            continue;
        };
        c.matrix = w.clone();
        let cond = c
            .series
            .get(w.len()..)
            .map(|r| r.trim_start_matches(is_sep));
        if let (true, Some(cond)) = (
            c.series.starts_with(w.as_str()),
            cond.filter(|r| !r.is_empty()),
        ) {
            c.group = format!("{w}-{cond}");
        }
    }
}

/// The role (`propose` names) and the time of one name as `(minutes, start, end)`, the span in characters of the file stem: what `variables` needs.
pub(crate) fn role_and_time(name: &str) -> (&'static str, Option<(f64, usize, usize)>) {
    let (stem, _, guess) = guess_sample(name);
    let name = &without_tie(name);
    let lowc: Vec<char> = stem.to_lowercase().chars().collect();
    let time = (guess == "sample").then(|| time_of(&lowc)).flatten();
    let minutes = time.as_ref().map(|t| t.value * minutes_per(t.unit));
    let kind = kind_of(&name.to_lowercase(), &lowc, guess, minutes, false);
    let keep = kind != "infusion" && kind != "qc";
    let span = time.filter(|_| keep).zip(minutes);
    (kind, span.map(|(t, m)| (m, t.start, t.end)))
}

/// The role (`propose` names) and the minutes of one name, without the series, replicates and positions: what a caller that only classifies a name needs.
pub fn role_and_minutes(name: &str) -> (&'static str, Option<f64>) {
    let (kind, time) = role_and_time(name);
    (kind, time.map(|t| t.0))
}

/// The metadata proposed for `files` (`(name, SHA-256, kind of the file)`, in the order of injection; kind `msn` = an infusion); an infusion and a QC have no time.
pub fn propose(files: &[(String, String, String)]) -> Vec<Sample> {
    explained(files, |_| None).0
}

/// The same as `propose`, each file with the parts of its name that decided its fields (`positions.rs`); the values are the ones of `propose`.
pub fn propose_explained(files: &[(String, String, String)]) -> Vec<Proposal> {
    let (samples, reads, _) = explained(files, |_| None);
    with_positions(samples, reads)
}

/// `propose_explained` with the role words of a lab (`role_words.rs`): a word wins over the built-in role, its span is the `kind` position and
/// each use is logged. The words apply before the series and replicates, which depend on the role.
pub fn propose_explained_with_words(
    files: &[(String, String, String)],
    words: &RoleWords,
) -> (Vec<Proposal>, Vec<RoleWordUse>) {
    let (samples, reads, uses) = explained(files, |n| words.find(n));
    (with_positions(samples, reads), uses)
}

/// `propose` with the role words, and their uses.
pub fn propose_with_words(
    files: &[(String, String, String)],
    words: &RoleWords,
) -> (Vec<Sample>, Vec<RoleWordUse>) {
    let (samples, _, uses) = explained(files, |n| words.find(n));
    (samples, uses)
}

/// Takes away what the name says against a role that comes from the user, not from a word of the name (the empty span of its `Hit`).
fn settle(c: &mut Sample) {
    let unit = c.time_unit.clone();
    match c.kind.as_str() {
        "t0" => c.set_time(Some(0.0), &unit),
        "sample" if c.time_min == Some(0.0) => c.set_time(None, &unit),
        "blank" if c.blank_kind.as_deref() == Some("wash") => c.blank_kind = None,
        _ => {}
    }
}

/// The time the user gave a file, in minutes, over the one of its name (None: it has none). Only a sample and a time zero have one: a sample at 0 is the time zero.
pub fn give_time(c: &mut Sample, minutes: Option<f64>) {
    if matches!(c.kind.as_str(), "sample" | "t0") {
        c.kind = if minutes == Some(0.0) { "t0" } else { "sample" }.into();
        c.set_time(minutes, "min");
    }
}

/// `propose_explained` with the role the user gave each file (`roles`, one per file; empty: the name decides). It wins over the name, and what the name says
/// against it goes: a time zero is at 0 minutes, a sample is not, a blank is no wash.
pub fn propose_with_roles(files: &[(String, String, String)], roles: &[&str]) -> Vec<Proposal> {
    let given = |name: &str| {
        let i = files.iter().position(|f| f.0 == name)?;
        let role = role_alias(roles.get(i)?)?;
        Some(Hit {
            role,
            start: 0,
            end: 0,
        })
    };
    let (samples, reads, _) = explained(files, given);
    with_positions(samples, reads)
}

/// Keep C0__ available to anchor a series. A concentration alone may also belong to that series.
fn plain_names(files: &[(String, String, String)]) -> Vec<Option<Vec<char>>> {
    let of = |(name, _, file_kind): &(String, String, String)| {
        let (stem, _, guess) = guess_sample(name);
        let low: Vec<char> = stem.to_lowercase().chars().collect();
        let all = without_tie(name).to_lowercase();
        let kind = kind_of(&all, &low, guess, None, file_kind == "msn");
        let level = kind == "std" && !has_standard_word(&all);
        ((kind == "sample" || level) && time_token::time_of(&low).is_none()).then_some(low)
    };
    files.iter().map(of).collect()
}

/// What decided the fields of one name, kept for the places of its fields: only the proposals that show them pay for `positions.rs`.
struct Read {
    stem: String,
    /// The spans of the time and of the written replicate in the stem, and the one of the role word in the whole name.
    time: Option<(usize, usize)>,
    replicate: Option<(usize, usize, u32)>,
    word: Option<(usize, usize)>,
}

/// Each sample with the places of its fields in the name.
fn with_positions(samples: Vec<Sample>, reads: Vec<Read>) -> Vec<Proposal> {
    let mut out = Vec::with_capacity(samples.len());
    for (sample, r) in samples.into_iter().zip(reads) {
        let mut sp = positions::of_file(&sample.file, &sample, &r.stem, r.time);
        if let Some((a, b)) = r.word {
            sp.set_kind(a, b);
        }
        let positions = sp.finish(&sample, r.replicate.map(|(a, b, _)| (a, b)));
        out.push(Proposal { sample, positions });
    }
    out
}

/// The one loop of the proposals; `word` is the role word of a name (none for the built-in rules alone, which then compile as before).
fn explained<F: Fn(&str) -> Option<Hit>>(
    files: &[(String, String, String)],
    word: F,
) -> (Vec<Sample>, Vec<Read>, Vec<RoleWordUse>) {
    let mut uses = Vec::new();
    let mut out = Vec::with_capacity(files.len());
    let mut prefixes = Vec::with_capacity(files.len());
    let mut reads = Vec::with_capacity(files.len());
    let mut letters = letter_times(&plain_names(files));
    let bare: Vec<_> = files.iter().map(|f| without_tie(&f.0)).collect();
    let in_series = series_conc(&bare);
    for (i, (name, sha, file_kind)) in files.iter().enumerate() {
        let bare = &bare[i];
        let (stem, _, guess) = guess_sample(name);
        let lowc: Vec<char> = stem.to_lowercase().chars().collect();
        let low = bare.to_lowercase();
        let guess = if letters[i].is_some() {
            "sample"
        } else {
            guess
        };
        let mut time = if guess == "sample" {
            time_of(&lowc)
        } else {
            None
        };
        let letter = letters[i].take().map(|(t, rest)| {
            time = Some(t);
            rest
        });
        let mut c = Sample::new(name, sha, 0);
        suggest_phase(&mut c, &low);
        if let Some(t) = &time {
            c.set_time(Some(t.value), t.unit);
        }
        c.kind = kind_of(&low, &lowc, guess, c.time_min, file_kind == "msn").to_string();
        let hit = word(name);
        if let Some(h) = &hit {
            uses.push(use_of(name, c.role(), h));
            // a name the built-in rules did not read as a sample has no time read yet
            if time.is_none() && matches!(h.role, "sample" | "t0" | "dark") {
                time = time_of(&lowc);
                if let Some(t) = &time {
                    c.set_time(Some(t.value), t.unit);
                }
            }
            set_role(&mut c, h.role);
        }
        if c.kind == "infusion" || c.kind == "qc" {
            c.set_time(None, "min");
            time = None;
        }
        if c.kind == "blank" {
            c.blank_kind = blank_kind(&low);
        }
        if hit.as_ref().is_some_and(|h| h.end == 0) {
            settle(&mut c);
        }
        if let (Some((v, u)), "standard") = (guess_conc(bare), guess) {
            c.conc = Some(in_series[i].unwrap_or(v));
            c.unit = u;
        }
        let at = time.as_ref().map(|t| (t.start, t.end));
        prefixes.push(time.map(|t| letter.unwrap_or_else(|| prefix_of(&stem, &lowc, t.start))));
        reads.push(Read {
            replicate: written_replicate_at(&stem.chars().collect::<Vec<_>>()),
            stem,
            time: at,
            word: hit.map(|h| (h.start, h.end)),
        });
        out.push(c);
    }
    assign_series(&mut out, &prefixes);
    assign_matrix(&mut out);
    number_replicates(&mut out);
    for (c, r) in out.iter_mut().zip(&reads) {
        if let Some((_, _, n)) = r.replicate {
            c.replicate = n;
        }
    }
    (out, reads, uses)
}
