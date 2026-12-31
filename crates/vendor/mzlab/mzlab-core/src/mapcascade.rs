//! The channel choice of the chromatogram cascade of the RT x m/z map (`api/mapcascade`, `docs/agenti/data-map.md`): from the grid of a map (row =
//! RT, column = m/z cell) the columns with real signal, the highest first. Pure: the route in `maproute.rs` builds the grid and writes the answer.
//! `figure` draws the chosen channels as one SVG (`fig=svg`), the same bytes everywhere.

#[cfg(feature = "cascade-figure")]
pub mod figure;
#[cfg(feature = "cascade-figure")]
pub mod figure_json;

/// One chosen column: its index, the height of its highest row and that row.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pick {
    pub col: usize,
    pub height: f32,
    pub row: usize,
}

/// For each column its highest value and the first row that holds it.
fn column_tops(m: &[f32], nrt: usize, nmz: usize) -> Vec<(f32, usize)> {
    let mut top = vec![(0.0f32, 0usize); nmz];
    for i in 0..nrt {
        for (j, t) in top.iter_mut().enumerate() {
            let v = m[i * nmz + j];
            if v > t.0 {
                *t = (v, i);
            }
        }
    }
    top
}

/// The top `n` columns of the `nrt x nmz` row-major grid `m` by their highest value (the grid is background-free when the caller asked for it): a column
/// must be above zero. Nominal cells (`sep = 0`) can be distinct adjacent channels. On fine grids take local maxima more than `sep` cells apart
/// to count a spread peak only once. Ties go to the lower column. The result is sorted by column (m/z ascending).
pub fn pick(m: &[f32], nrt: usize, nmz: usize, n: usize, sep: usize) -> Vec<Pick> {
    if nrt == 0 || nmz == 0 || m.len() < nrt * nmz {
        return Vec::new();
    }
    let top = column_tops(m, nrt, nmz);
    let h = |j: usize| top[j].0;
    let mut cand = Vec::new();
    let mut j = 0;
    while j < nmz {
        let start = j;
        let height = h(j);
        j += 1;
        // A flat shoulder is not a peak. Compare both ends of a fine-grid plateau.
        while sep != 0 && j < nmz && h(j) == height {
            j += 1;
        }
        if height > 0.0
            && (sep == 0 || ((start == 0 || height > h(start - 1)) && (j == nmz || height > h(j))))
        {
            cand.push(start);
        }
    }
    crate::sortc::slice_by(&mut cand, |&a, &b| h(b).total_cmp(&h(a)).then(a.cmp(&b)));
    let mut out: Vec<Pick> = Vec::new();
    for j in cand {
        if out.len() == n {
            break;
        }
        if out.iter().all(|p| p.col.abs_diff(j) > sep) {
            out.push(Pick {
                col: j,
                height: top[j].0,
                row: top[j].1,
            });
        }
    }
    crate::sortc::slice_by_key(&mut out, |p| p.col);
    out
}

#[cfg(test)]
#[path = "mapcascade_tests.rs"]
mod tests;
