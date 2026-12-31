//! Which sample of `samples/1` each file of `raw profile` is: by SHA-256, then by name. A name that fits several samples or several files decides
//! nothing: the first one could give a file the time of another.

use super::In;
use crate::samples::Sample;

/// The sample of one file.
#[derive(Clone, Copy)]
pub(super) enum Found<'a> {
    One(&'a Sample),
    None,
    /// The name fits several samples, or several files fit the same sample, and no SHA-256 tells them apart.
    Many,
}

fn base(p: &str) -> &str {
    p.rsplit(['/', '\\']).next().unwrap_or(p)
}

/// The only candidate, or `Many`.
fn only<'a>(c: &[(usize, &'a Sample)]) -> Option<(Option<usize>, Found<'a>)> {
    match c {
        [] => None,
        [(i, s)] => Some((Some(*i), Found::One(s))),
        _ => Some((None, Found::Many)),
    }
}

/// The sample of one file and its index: the same bytes, else the same name, else the same last path part. Copies of one file under several names
/// are told apart by the name; a sample whose bytes are another file of the question is not a candidate by name.
fn one<'a>(x: &In, ins: &[In], samples: &'a [Sample]) -> (Option<usize>, Found<'a>) {
    let id = x
        .members
        .get("id")
        .and_then(|v| v.f64())
        .map(|v| v.to_string());
    let inner = x.members.get("name").and_then(|v| v.str());
    let pick = |ok: &dyn Fn(&Sample) -> bool| -> Vec<(usize, &'a Sample)> {
        let all: Vec<_> = samples.iter().enumerate().filter(|(_, s)| ok(s)).collect();
        // one file with several samples: the one that was read
        let mine: Vec<_> = all
            .iter()
            .copied()
            .filter(|(_, s)| [id.as_deref(), inner].contains(&Some(s.sub.as_str())))
            .collect();
        if all.len() > 1 && mine.len() == 1 {
            mine
        } else {
            all
        }
    };
    let (exact, last) = (
        |s: &Sample| s.file == x.file,
        |s: &Sample| base(&s.file) == base(x.file),
    );
    let sha = x.sha256.filter(|h| !h.is_empty());
    let bytes = |s: &Sample| sha.is_some_and(|h| s.sha256.eq_ignore_ascii_case(h));
    let elsewhere = |s: &Sample| {
        !s.sha256.is_empty()
            && ins
                .iter()
                .any(|o| o.sha256.is_some_and(|h| s.sha256.eq_ignore_ascii_case(h)))
    };
    [
        pick(&|s| bytes(s) && exact(s)),
        pick(&|s| bytes(s) && last(s)),
        pick(&bytes),
        pick(&|s| !elsewhere(s) && exact(s)),
        pick(&|s| !elsewhere(s) && last(s)),
    ]
    .iter()
    .find_map(|c| only(c))
    .unwrap_or((None, Found::None))
}

/// The sample of each file, in the order of `ins`; files that fall on the same sample are all `Many`, unless they are the same bytes.
pub(super) fn match_files<'a>(ins: &[In], samples: &'a [Sample]) -> Vec<Found<'a>> {
    let got: Vec<_> = ins.iter().map(|x| one(x, ins, samples)).collect();
    got.iter()
        .enumerate()
        .map(|(i, (k, f))| {
            let shared = k.is_some()
                && got.iter().enumerate().any(|(j, (o, _))| {
                    j != i && o == k && (ins[j].sha256.is_none() || ins[j].sha256 != ins[i].sha256)
                });
            if shared {
                Found::Many
            } else {
                *f
            }
        })
        .collect()
}
