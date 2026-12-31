//! The experiments of a mixed file (`file_parts`): survey, product ions, MRM, the special scan types, the fixed losses and the polarities, each an item
//! of its own with a tag (`name#tag`) and a name.

use crate::idxread::Scan;
use crate::json::round;

/// One experiment of a MIXED file.
#[derive(Debug, Clone)]
pub struct Part {
    pub mode: &'static str, // "ms1" | "ms2" | "mrm"
    pub pol: Option<i8>,
    pub tag: String,
    /// The scan type of the MS2 scans of this part (`PREC`, `NL`, `NG`, `EMC`, `TDF`, `ER`, `LOCK`), `None` for the ordinary ones.
    pub kind: Option<&'static str>,
    /// The MSn level of this part when the file holds product scans of more than one level (MS2 and MS3 apart), `None` otherwise.
    pub level: Option<u8>,
    /// The fixed loss or gain (Da, one decimal) of a neutral-loss or gain part, when all its scans share one.
    pub shift: Option<f64>,
    /// The kind of the MS1 scans of this part, when the file has both kinds in events of their own (`both_kinds`), `None` otherwise.
    pub profile: Option<bool>,
}

/// More fixed losses than this in one file are not experiments of their own.
const MAX_SHIFTS: usize = 32;

/// The fixed losses the scans of a part are split in: one experiment each.
pub(super) fn shifts(sel: &[&Scan]) -> Vec<Option<f64>> {
    let mut v: Vec<Option<f64>> = vec![];
    for l in sel.iter().map(|s| shift_of(s)) {
        if !v.contains(&l) {
            v.push(l);
        }
        if v.len() > MAX_SHIFTS {
            return vec![];
        }
    }
    crate::sortc::slice_by(&mut v, |a, b| a.unwrap_or(0.0).total_cmp(&b.unwrap_or(0.0)));
    // a scan that does not say its loss leaves them all together
    if v.len() > 1 && v.first() == Some(&None) {
        return vec![];
    }
    v
}

pub(crate) fn shift_of(s: &Scan) -> Option<f64> {
    s.fixed_shift().map(|l| round(l, 1))
}

/// The scan types in the order they are listed, with the name shown for each.
pub(super) const KINDS: [(&str, &str); 7] = [
    ("PREC", "Precursor ion"),
    ("NL", "Neutral loss"),
    ("NG", "Neutral gain"),
    ("EMC", "EMC"),
    ("TDF", "TDF"),
    ("ER", "ER"),
    (crate::idxread::LOCK, "Lock mass"),
];

fn kind_name(k: &str) -> &'static str {
    KINDS
        .iter()
        .find(|(c, _)| *c == k)
        .map_or("MS2", |(_, n)| n)
}

/// A Shimadzu single quadrupole can measure the same ions twice per cycle, in a centroid and in a profile event (`shimadzu::load` writes the event in the filter).
/// Their counts are on two scales: one trace of both goes up and down at every scan, so they are two experiments.
fn both_kinds(sel: &[&Scan]) -> bool {
    let first = sel.first().is_some_and(|s| s.profile);
    sel.iter().any(|s| s.profile != first) && sel.iter().all(|s| s.filter.starts_with("Q1 event "))
}

/// The polarities a group of scans is split in: one `None` when the file has a single polarity, else the ones present (positive first).
fn polarities(sel: &[&Scan], split: bool) -> Vec<Option<i8>> {
    if !split {
        return vec![None];
    }
    let mut v: Vec<i8> = sel
        .iter()
        .map(|s| s.polarity)
        .filter(|p| *p == 1 || *p == -1)
        .collect();
    crate::sortc::slice_ord(&mut v);
    v.dedup();
    v.reverse();
    v.into_iter().map(Some).collect()
}

/// The levels the product scans are split in: product scans of two levels (MS2 and MS3) are two experiments; one level keeps one part unnamed by level.
fn product_levels(sel: &[&Scan], level2: bool) -> Vec<Option<u8>> {
    let mut levels: Vec<u8> = sel.iter().map(|s| s.level).collect();
    crate::sortc::slice_ord(&mut levels);
    levels.dedup();
    if level2 && levels.len() > 1 {
        levels.into_iter().map(Some).collect()
    } else {
        vec![None]
    }
}

/// The parts of the scans of one kind: one per fixed loss (only a file with several has the loss in the tag: a single one keeps the plain tag, the
/// one saved projects have), then one per polarity.
fn push_kind(
    parts: &mut Vec<Part>,
    sel: &[&Scan],
    split: bool,
    name: &str,
    part: impl Fn(String, Option<i8>, Option<f64>) -> Part,
) {
    let losses = shifts(sel);
    let many = losses.len() > 1;
    let list = if many {
        losses
    } else {
        vec![losses.first().copied().flatten()]
    };
    for shift in list {
        let sel: Vec<&Scan> = sel
            .iter()
            .copied()
            .filter(|s| !many || shift_of(s) == shift)
            .collect();
        let loss = shift
            .filter(|_| many)
            .map(|l| format!(" {l}"))
            .unwrap_or_default();
        for pol in polarities(&sel, split) {
            let suffix = match (split, pol) {
                (false, _) => "",
                (_, Some(1)) => " pos",
                _ => " neg",
            };
            parts.push(part(format!("{name}{loss}{suffix}"), pol, shift));
        }
    }
}

/// The experiments of a mixed file (survey + product ions, MRM + EPI, positive + negative), or empty when the file has only one.
pub fn file_parts(scans: &[Scan], has_srm: bool) -> Vec<Part> {
    let pols: Vec<i8> = {
        let mut v: Vec<i8> = scans
            .iter()
            .map(|s| s.polarity)
            .filter(|p| *p == 1 || *p == -1)
            .collect();
        crate::sortc::slice_ord(&mut v);
        v.dedup();
        v
    };
    let split = pols.len() > 1;
    let mut parts = vec![];
    for (mode, name, level2) in [("ms1", "MS1", false), ("ms2", "MS2", true)] {
        let sel: Vec<&Scan> = scans
            .iter()
            .filter(|s| (s.level >= 2) == level2 && (level2 || s.level == 1))
            .collect();
        if sel.is_empty() {
            continue;
        }
        for level in product_levels(&sel, level2) {
            let sel: Vec<&Scan> = sel
                .iter()
                .copied()
                .filter(|s| level.is_none_or(|l| s.level == l))
                .collect();
            let lname = level.map(|l| format!("MS{l}"));
            // the ordinary scans first, then one part per scan type present
            let kinds: Vec<Option<&'static str>> = std::iter::once(None)
                .chain(KINDS.iter().map(|(c, _)| Some(*c)))
                .filter(|k| (level2 || k.is_none()) && sel.iter().any(|s| s.kind_name() == *k))
                .collect();
            for kind in kinds {
                let sel: Vec<&Scan> = sel
                    .iter()
                    .copied()
                    .filter(|s| s.kind_name() == kind)
                    .collect();
                let name = kind.or(lname.as_deref()).unwrap_or(name);
                let mut add = |sel: &[&Scan], name: &str, profile: Option<bool>| {
                    push_kind(&mut parts, sel, split, name, |tag, pol, shift| Part {
                        mode,
                        pol,
                        tag,
                        kind,
                        level,
                        shift,
                        profile,
                    });
                };
                if level2 || !both_kinds(&sel) {
                    add(&sel, name, None);
                    continue;
                }
                let (samples, lines): (Vec<&Scan>, Vec<&Scan>) =
                    sel.iter().copied().partition(|s| s.profile);
                add(&lines, name, Some(false));
                add(&samples, &format!("{name} profile"), Some(true));
            }
        }
    }
    if has_srm {
        parts.push(Part {
            mode: "mrm",
            pol: None,
            tag: "MRM".into(),
            kind: None,
            level: None,
            shift: None,
            profile: None,
        });
    }
    if parts.len() > 1 {
        parts
    } else {
        vec![]
    }
}

/// The name shown for a part of a mixed file: Full Scan, DDA (MS2 scans all tied to a precursor survey), MS2 or MRM, with the polarity suffix of the key.
pub fn part_label(part: &Part, scans: &[Scan]) -> String {
    // the same answer as the item's `dda` flag (a DIA or PRM run is tied to its survey too, and is not DDA)
    let (p1, p2): (Vec<&Scan>, Vec<&Scan>) = scans.iter().partition(|s| s.level == 1);
    label_of(part, crate::acquisition::of_file(&p1, &p2).1)
}

/// `part_label` of a file whose `dda` flag is known.
pub(crate) fn label_of(part: &Part, dda: bool) -> String {
    let (name, head) = match part.mode {
        "ms1" => ("Full Scan", "MS1"),
        "mrm" => ("MRM", "MRM"),
        _ if part.kind.is_some() => {
            let code = part.kind.unwrap_or("");
            let rest = part.tag.strip_prefix(code).unwrap_or("");
            // a part of one loss has it in its tag only when the file has others
            return match part.shift {
                Some(l) if !rest.starts_with(&format!(" {l}")) => {
                    format!("{} {l}{rest}", kind_name(code))
                }
                _ => format!("{}{rest}", kind_name(code)),
            };
        }
        _ if part.level.is_some() => {
            let l = format!("MS{}", part.level.unwrap_or(2));
            return format!("{l}{}", part.tag.strip_prefix(l.as_str()).unwrap_or(""));
        }
        _ if dda => ("DDA", "MS2"),
        _ => ("MS2", "MS2"),
    };
    format!("{name}{}", part.tag.strip_prefix(head).unwrap_or(""))
}

pub fn matches(s: &Scan, part: Option<&Part>) -> bool {
    let Some(p) = part else { return true };
    if p.mode == "mrm"
        || (p.pol.is_some_and(|pp| pp != 0) && s.polarity != p.pol.unwrap() && s.polarity != 0)
    {
        return false;
    }
    if p.mode == "ms1" {
        s.level == 1 && p.profile.is_none_or(|k| s.profile == k)
    } else {
        s.level >= 2
            && s.kind_name() == p.kind
            && p.level.is_none_or(|l| s.level == l)
            && p.shift.is_none_or(|l| shift_of(s) == Some(l))
    }
}
