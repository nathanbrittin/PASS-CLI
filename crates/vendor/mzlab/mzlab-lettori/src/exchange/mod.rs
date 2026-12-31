//! What the readers of the small exchange formats (feature `misc`) share: their refusals, the numbers of a file, a run of one sample (`run`).
pub(crate) mod run;

use mzlab_core::error::Error;

const DAMAGED: &str = "err.file.exchangeDamaged";

/// A file with nothing that can be read; `detail` is for the CLI.
pub fn broken(detail: impl std::fmt::Display) -> Error {
    Error::new(DAMAGED).with("detail", detail)
}

/// `e` with the name of the file, when it is the refusal of `broken`: the message of the page says which file.
pub fn named(e: Error, name: &str) -> Error {
    if e.key == DAMAGED {
        e.with("name", name)
    } else {
        e
    }
}

/// Do the points follow a profile? In one, the highest point has a neighbour on each side, at the same distance and with a good part of its height.
pub(crate) fn looks_profile(x: &[f64], y: &[f32]) -> bool {
    let Some(i) = (0..y.len()).max_by(|&a, &b| y[a].total_cmp(&y[b])) else {
        return false;
    };
    if i == 0 || i + 1 >= y.len() {
        return false;
    }
    let (before, after) = (x[i] - x[i - 1], x[i + 1] - x[i]);
    let near = before.max(after) < 0.3 && (before - after).abs() < 0.2 * before.max(after);
    near && y[i - 1].min(y[i + 1]) > 0.2 * y[i]
}

/// Puts the points in the order of m/z, when they are not.
pub(crate) fn by_mz((x, y): run::Points) -> run::Points {
    if x.windows(2).all(|w| w[0] <= w[1]) {
        return (x, y);
    }
    let mut order: Vec<usize> = (0..x.len()).collect();
    mzlab_core::sortc::slice_by(&mut order, |&a, &b| x[a].total_cmp(&x[b]));
    let at = |v: &[f32]| order.iter().map(|&i| v[i]).collect();
    (order.iter().map(|&i| x[i]).collect(), at(&y))
}
