//! Match the file and sub-sample independently when the table supplies both.
use super::order::{base, stem};
use super::Sample;

type File<'a> = (&'a str, Option<&'a str>);

/// Reserve @ for the separator in report labels, never in the lookup key.
pub(super) fn injection(file: &str, sub: &str) -> String {
    let escape = |s: &str| s.replace('%', "%25").replace('@', "%40");
    if sub.is_empty() {
        escape(file)
    } else {
        format!("{}@{}", escape(file), escape(sub))
    }
}

/// A literal filename and a shortcut spelling the same injection cannot
/// be distinguished without the sub_sample column.
pub(super) fn ambiguous_shortcut(samples: &[&Sample], name: &str) -> bool {
    name.contains('@')
        && samples
            .iter()
            .any(|s| stem(&s.file).eq_ignore_ascii_case(stem(name)))
        && samples.iter().any(|s| {
            !s.sub.is_empty()
                && name
                    .strip_suffix(s.sub.as_str())
                    .and_then(|n| n.strip_suffix('@'))
                    .is_some_and(|file| stem(file).eq_ignore_ascii_case(stem(&s.file)))
        })
}

pub(super) fn match_injections(
    samples: &[&Sample],
    files: &[File<'_>],
) -> (Vec<Option<usize>>, Vec<String>) {
    let mut used = vec![false; files.len()];
    let mut out = vec![None; samples.len()];
    // Resolve file@sub_sample first, even when only its basename or stem matches.
    let plain = samples.iter().all(|s| s.sub.is_empty()) && files.iter().all(|f| f.1.is_none());
    for pass in (if plain { 3 } else { 0 })..6 {
        let same = |&(name, sub): &File<'_>, sample: &Sample| {
            let a = if let Some(sub) = sub {
                if pass >= 3 || sample.sub != sub {
                    return false;
                }
                name
            } else if pass >= 3 {
                name
            } else if sample.sub.is_empty() {
                return false;
            } else {
                let Some(file) = name
                    .strip_suffix(sample.sub.as_str())
                    .and_then(|v| v.strip_suffix('@'))
                else {
                    return false;
                };
                file
            };
            let b = sample.file.as_str();
            match pass % 3 {
                0 => a == b,
                1 => base(a) == base(b),
                _ => stem(a).eq_ignore_ascii_case(stem(b)),
            }
        };
        for (si, s) in samples.iter().enumerate() {
            if out[si].is_some() {
                continue;
            }
            let mut hits = files
                .iter()
                .enumerate()
                .filter(|(fi, f)| !used[*fi] && same(f, s));
            let Some((fi, file)) = hits.next() else {
                continue;
            };
            // A plain container must be unique even among injections already matched by suffix.
            if hits.next().is_none()
                && !samples
                    .iter()
                    .enumerate()
                    .any(|(i, x)| i != si && same(file, x))
            {
                used[fi] = true;
                out[si] = Some(fi);
            }
        }
    }
    let unmatched = files
        .iter()
        .zip(&used)
        .filter(|(_, u)| !**u)
        .map(|(&(name, sub), _)| sub.map_or_else(|| name.to_owned(), |v| injection(name, v)))
        .collect();
    (out, unmatched)
}
