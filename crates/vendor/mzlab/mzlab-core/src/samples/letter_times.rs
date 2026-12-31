//! Sampling times written as bare numbers (`C0`, `C2`, `C5`; `Lamp_0`, `Lamp_10`), however the rest of the name goes on. One name says nothing (`C18` is a column,
//! `C5` can be a level), so the whole set decides: the same text before the number and the same letters after it, three different numbers or more, a zero
//! among them, and not the plain count 0, 1, 2, 3. A name with more text after the number (a copy, a new run) then takes its time from the same place.
//! No list of the marks people add is kept. Like every proposal the times are not confirmed, and the user edits them.

use super::time_token::{after_prefix, is_sep, Time};

/// A double separator distinguishes the explicit zero marker from column labels.
pub(super) fn double_zero(s: &[char]) -> Option<Time> {
    let start = after_prefix(s).find(|&i| s[i..].starts_with(&['c', '0', '_', '_']))?;
    Some(Time {
        value: 0.0,
        unit: "min",
        start,
        end: start + 2,
    })
}

/// Words right before a number that count files or places, and right after it that make it an amount: never minutes.
const COUNTERS: &str = "run inj injection rep repl replicate vial well plate batch lot pos ph mz";
const AMOUNTS: &str = "ppm ppb ppt ug µg mg ng um µm mm nm";

/// A number of a stem that can be a time, and the text around it.
struct Number {
    /// The place of its file in the list.
    file: usize,
    /// The span of the time in the stem: the number with a one-letter mark before it (`c5`).
    start: usize,
    end: usize,
    value: u32,
    /// The text before the number with every other number as `#`, and the letters after it.
    before: Vec<char>,
    after: Vec<char>,
}

/// Whether `word` is one of the words of `list`.
fn listed(word: &[char], list: &str) -> bool {
    list.split(' ').any(|w| w.chars().eq(word.iter().copied()))
}

/// The word right before or right after a number, past the separators.
fn beside(s: &[char], before: bool) -> &[char] {
    let mut a = if before { s.len() } else { 0 };
    let mut b = a;
    if before {
        while a > 0 && is_sep(s[a - 1]) {
            (a, b) = (a - 1, b - 1);
        }
        while a > 0 && s[a - 1].is_alphabetic() {
            a -= 1;
        }
    } else {
        while b < s.len() && is_sep(s[b]) {
            (a, b) = (a + 1, b + 1);
        }
        while b < s.len() && s[b].is_alphabetic() {
            b += 1;
        }
    }
    &s[a..b]
}

fn numbers(file: usize, s: &[char], out: &mut Vec<Number>) {
    let at = |i: usize| s.get(i).copied().unwrap_or(' ');
    let digit = |i: usize| at(i).is_ascii_digit();
    let point = |i: usize| matches!(at(i), '.' | ',');
    let mut i = 0;
    while i < s.len() {
        if !digit(i) {
            i += 1;
            continue;
        }
        let from = i;
        let mut value = 0u32;
        while digit(i) {
            value = value.wrapping_mul(10) + (at(i) as u32 - '0' as u32);
            i += 1;
        }
        // a part of a decimal number (`0.5`, `7,5`) is not read
        let decimal =
            (point(i) && digit(i + 1)) || (from >= 2 && point(from - 1) && digit(from - 2));
        let ends = is_sep(at(i)) || matches!(at(i), '(' | ')');
        if !ends
            || decimal
            || i - from > 4
            || listed(beside(&s[..from], true), COUNTERS)
            || listed(beside(&s[i..], false), AMOUNTS)
        {
            continue;
        }
        let mark = from >= 1
            && at(from - 1).is_alphabetic()
            && (from == 1 || !at(from - 2).is_alphabetic());
        let mut before = Vec::new();
        for &c in &s[..from] {
            if !c.is_ascii_digit() {
                before.push(c);
            } else if before.last() != Some(&'#') {
                before.push('#');
            }
        }
        out.push(Number {
            file,
            start: from - usize::from(mark),
            end: i,
            value,
            before,
            after: s[i..]
                .iter()
                .copied()
                .filter(|c| c.is_alphabetic())
                .collect(),
        });
    }
}

/// The count of different numbers of a series: three or more, a zero among them, and not the plain count. 0: not a series.
fn series_len(set: &[&Number]) -> usize {
    let (mut len, mut top, mut zero) = (0, 0, false);
    for (i, n) in set.iter().enumerate() {
        if !set[..i].iter().any(|m| m.value == n.value) {
            len += 1;
            top = top.max(n.value as usize);
            zero |= n.value == 0;
        }
    }
    if len >= 3 && zero && top + 1 != len {
        len
    } else {
        0
    }
}

/// Whether a name outside a series has its number in the same place: the text before ends the same way and the letters after hold those of the series.
fn same_place(n: &Number, of: &Number) -> bool {
    let start = n.before == of.before
        || (!of.before.is_empty()
            && n.before.ends_with(&of.before)
            && is_sep(n.before[n.before.len() - of.before.len() - 1]));
    let end = if of.after.is_empty() {
        n.after.is_empty()
    } else {
        n.after.windows(of.after.len()).any(|w| w == of.after)
    };
    start && end
}

/// The stem without the time: what names the series.
fn rest(stems: &[Option<Vec<char>>], n: &Number) -> String {
    let s = stems[n.file].as_deref().unwrap_or_default();
    let text: String = s[..n.start].iter().chain(&s[n.end..]).collect();
    text.trim_matches(is_sep).to_string()
}

/// The time of each stem (None: a name to leave alone) that is part of such a set, in minutes, with the rest of its name: what names the series.
pub(super) fn letter_times(stems: &[Option<Vec<char>>]) -> Vec<Option<(Time, String)>> {
    let mut all = Vec::new();
    for (i, s) in stems.iter().enumerate() {
        if let Some(s) = s {
            numbers(i, s, &mut all);
        }
    }
    let exact = |a: &Number, b: &Number| a.before == b.before && a.after == b.after;
    // each series with its first number; the one with the most different times speaks first
    let mut series: Vec<(usize, &Number)> = Vec::new();
    for (i, n) in all.iter().enumerate() {
        if all[..i].iter().any(|m| exact(m, n)) {
            continue;
        }
        let set: Vec<&Number> = all.iter().filter(|m| exact(m, n)).collect();
        let len = series_len(&set);
        if len > 0 {
            let at = series
                .iter()
                .position(|x| x.0 < len)
                .unwrap_or(series.len());
            series.insert(at, (len, n));
        }
    }
    let mut out: Vec<Option<(Time, String)>> = stems.iter().map(|_| None).collect();
    for (_, first) in series {
        let members: Vec<(&Number, String)> = all
            .iter()
            .filter(|n| exact(n, first) || same_place(n, first))
            .map(|n| (n, rest(stems, n)))
            .collect();
        // two experiments with a zero each stay apart; anything else (copies, repeats) is one series under the shortest name
        let own: Vec<bool> = members
            .iter()
            .map(|x| {
                let set: Vec<&Number> =
                    members.iter().filter(|y| y.1 == x.1).map(|y| y.0).collect();
                series_len(&set) > 0
            })
            .collect();
        let mut shortest: Option<usize> = None;
        for (i, x) in members.iter().enumerate() {
            if shortest.is_none_or(|k| (!own[i], x.1.len()) < (!own[k], members[k].1.len())) {
                shortest = Some(i);
            }
        }
        for (i, (n, name)) in members.iter().enumerate() {
            if out[n.file].is_some() {
                continue;
            }
            let time = Time {
                value: f64::from(n.value),
                unit: "min",
                start: n.start,
                end: n.end,
            };
            let k = if own[i] { i } else { shortest.unwrap_or(i) };
            let name = if own[i] { name } else { &members[k].1 };
            out[n.file] = Some((time, name.clone()));
        }
    }
    out
}

#[cfg(test)]
#[path = "letter_times_tests.rs"]
mod tests;
