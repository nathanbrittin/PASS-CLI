//! The per-polarity m/z offset spec `+:A,-:B` (`mzcal::Spec::Polar`): one offset (`0`, a number or `auto:MZ[@RT]`) for each polarity, the side
//! in force picked by the polarity asked or, when none is, by the file's MS1 scans (one polarity only; a file with both, or with none known, is
//! `err.mz.offset.polarity`). A side left out is 0. The pick is logged in the evidence (`polarity`, `polarity_from`).

use crate::error::{Error, Result};
use crate::idxread::{Index, ReadAt};
use crate::mzcal::{estimate, Offset, One, Spec};

impl One {
    /// The side as a single spec, for its text.
    pub fn spec(self) -> Spec {
        match self {
            One::Zero => Spec::Zero,
            One::Fixed(d) => Spec::Fixed(d),
            One::Auto { mz, rt } => Spec::Auto { mz, rt },
        }
    }
}

/// `+:A,-:B` (either order, one side may be left out); each side is what `Spec::parse` reads without a polarity. Both sides 0 is `Spec::Zero`.
pub(crate) fn parse(s: &str) -> Result<Spec> {
    let bad = || Error::new("err.mz.offset.spec").with("text", s.to_string());
    let (mut pos, mut neg) = (None, None);
    for part in s.split(',') {
        let (slot, t) = match (part.strip_prefix("+:"), part.strip_prefix("-:")) {
            (Some(t), _) => (&mut pos, t),
            (_, Some(t)) => (&mut neg, t),
            _ => return Err(bad()),
        };
        if slot.is_some() || t.starts_with("+:") || t.starts_with("-:") {
            return Err(bad());
        }
        *slot = Some(match Spec::parse(t)? {
            Spec::Fixed(d) => One::Fixed(d),
            Spec::Auto { mz, rt } => One::Auto { mz, rt },
            _ => One::Zero,
        });
    }
    let (pos, neg) = (pos.unwrap_or_default(), neg.unwrap_or_default());
    if pos == One::Zero && neg == One::Zero {
        return Ok(Spec::Zero);
    }
    Ok(Spec::Polar { pos, neg })
}

/// The polarity of the file's MS1 scans when all of them have one and the same; `None` for both, or for scans with no polarity.
fn file_polarity<R: ReadAt>(idx: &Index<R>) -> Option<i8> {
    let n = |p| {
        idx.section_of(1, p)
            .map_or(0, |si| idx.sections[si].n_scans)
    };
    let (all, plus, minus) = (n(None), n(Some(1)), n(Some(-1)));
    match (all > 0 && plus == all, all > 0 && minus == all) {
        (true, false) => Some(1),
        (false, true) => Some(-1),
        _ => None,
    }
}

/// The offset of the side of polarity `pol` (asked), else of the file's own polarity.
pub(crate) fn resolve<R: ReadAt>(
    idx: &mut Index<R>,
    pol: Option<i8>,
    pos: One,
    neg: One,
) -> Result<Offset> {
    let (p, from) = match pol {
        Some(p @ (1 | -1)) => (p, "asked"),
        _ => match file_polarity(idx) {
            Some(p) => (p, "file"),
            None => {
                return Err(Error::new("err.mz.offset.polarity")
                    .with("spec", Spec::Polar { pos, neg }.to_string()))
            }
        },
    };
    let mut off = match if p > 0 { pos } else { neg } {
        One::Zero => Offset::default(),
        One::Fixed(da) => Offset::fixed(da),
        One::Auto { mz, rt } => estimate(idx, Some(p), mz, rt)?,
    };
    off.side = Some((p, from));
    Ok(off)
}

/// The evidence members of the side taken: `,"polarity":"+","polarity_from":"asked"`; nothing for a spec without polarity.
pub(crate) fn side_json(side: Option<(i8, &'static str)>) -> String {
    side.map_or(String::new(), |(p, from)| {
        format!(",\"polarity\":\"{}\",\"polarity_from\":\"{from}\"", sign(p))
    })
}

/// The tail of the stderr line: `, polarity + from the file`.
pub(crate) fn side_text(side: Option<(i8, &'static str)>) -> String {
    side.map_or(String::new(), |(p, from)| match from {
        "file" => format!(", polarity {} from the file", sign(p)),
        _ => format!(", polarity {}", sign(p)),
    })
}

fn sign(p: i8) -> char {
    if p > 0 {
        '+'
    } else {
        '-'
    }
}
