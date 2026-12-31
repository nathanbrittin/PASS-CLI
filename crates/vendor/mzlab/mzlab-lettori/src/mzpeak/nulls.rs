//! Null marking and delta coding of the signal data (mzPeak draft 0.9, "Signal Data Model" and "Chunked Layout"): the arrays are `f64` with `NaN` for a null.
//! Written from the specification text: the flanking zero points of a profile peak are `null` pairs, filled again from the spacing of the neighbours
//! (the second median of the differences) or, for a segment of one point, from the quadratic spacing model stored with the spectrum.

use mzlab_core::sortc::SortC as _;
/// The spacing model `beta0 + beta1 mz + beta2 mz^2` (any number of terms, ascending powers).
fn predict(beta: &[f64], mz: f64) -> f64 {
    beta.iter().rev().fold(0.0, |acc, b| acc * mz + b)
}

/// The median of `v` (sorted in place); the mean of the two middle values for an even count.
fn median(v: &mut [f64]) -> f64 {
    v.sortc_by(f64::total_cmp);
    let n = v.len();
    if n == 0 {
        f64::NAN
    } else if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

/// The second median of the successive differences of `real`: the median of the differences that are at most their median.
fn second_median(real: &[f64]) -> f64 {
    let mut d: Vec<f64> = real.windows(2).map(|w| w[1] - w[0]).collect();
    let m = median(&mut d.clone());
    d.retain(|x| *x <= m);
    median(&mut d)
}

/// The segments between the nulls: `[start, end)` of each run that starts and ends at a null (or at an end of the array). A null belongs to the segment it flanks.
fn segments(a: &[f64]) -> Vec<(usize, usize)> {
    let nulls: Vec<usize> = a
        .iter()
        .enumerate()
        .filter(|(_, v)| v.is_nan())
        .map(|(i, _)| i)
        .collect();
    let n = a.len();
    if nulls.is_empty() {
        return vec![(0, n)];
    }
    let mut cuts = Vec::with_capacity(nulls.len() + 2);
    if nulls[0] != 0 {
        cuts.push(0);
    }
    cuts.extend(&nulls);
    if nulls[nulls.len() - 1] != n - 1 {
        cuts.push(n - 1);
    }
    cuts.chunks(2)
        .map(|p| (p[0], p.get(1).map_or(n, |e| e + 1)))
        .collect()
}

/// Fills the nulls (`NaN`) of `a` in place. Err names what is wrong when a run of nulls cannot be read as flanks of a peak.
pub fn fill(a: &mut [f64], model: &[f64]) -> Result<(), String> {
    if !a.iter().any(|v| v.is_nan()) {
        return Ok(());
    }
    for (s, e) in segments(a) {
        let chunk = &mut a[s..e];
        let real: Vec<f64> = chunk.iter().copied().filter(|v| !v.is_nan()).collect();
        let n = chunk.len();
        match real.len() {
            0 => return Err("a run of nulls with no value between them".into()),
            1 => {
                let dx = predict(model, real[0]);
                if model.is_empty() || !dx.is_finite() {
                    return Err("a lone point between nulls and no spacing model".into());
                }
                match n {
                    2 if chunk[0].is_nan() => chunk[0] = chunk[1] - dx,
                    2 => chunk[1] = chunk[0] + dx,
                    3 => {
                        chunk[0] = chunk[1] - dx;
                        chunk[2] = chunk[1] + dx;
                    }
                    _ => return Err("more than two nulls around a lone point".into()),
                }
            }
            _ => {
                let dx = second_median(&real);
                if chunk[0].is_nan() {
                    chunk[0] = chunk[1] - dx;
                }
                if chunk[n - 1].is_nan() {
                    chunk[n - 1] = chunk[n - 2] + dx;
                }
            }
        }
    }
    if a.iter().any(|v| v.is_nan()) {
        return Err("nulls inside a run of values".into());
    }
    Ok(())
}

/// The coordinates of a chunk from its `chunk_values` (`NaN` = null) and its start, for the basic encoding (`delta` false) and the delta encoding.
/// The start is in front of the values unless the values begin with a lone null (then the chunk itself began with a null and holds it).
pub fn decode_chunk(values: &[f64], start: f64, delta: bool) -> Vec<f64> {
    let mut out = Vec::with_capacity(values.len() + 1);
    let lone_null_first =
        values.first().is_some_and(|v| v.is_nan()) && values.get(1).is_some_and(|v| !v.is_nan());
    let mut last = start;
    if values.first().is_none_or(|v| !v.is_nan()) {
        out.push(start);
    } else if !lone_null_first {
        // the start is real and a null pair follows it
        out.push(start);
        last = f64::NAN;
    } else {
        last = f64::NAN;
    }
    for &v in values {
        if v.is_nan() {
            out.push(v);
            last = v;
        } else if delta && !last.is_nan() {
            last += v;
            out.push(last);
        } else {
            out.push(v);
            last = v;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nulls_are_filled_from_the_spacing_of_their_neighbours() {
        let n = f64::NAN;
        // two peaks: N 10.0 10.1 10.2 N, N 20.0 N (a lone point: model 0.1)
        let mut a = [n, 10.0, 10.1, 10.2, n, n, 20.0, n];
        fill(&mut a, &[0.1]).unwrap();
        let want = [9.9, 10.0, 10.1, 10.2, 10.3, 19.9, 20.0, 20.1];
        a.iter()
            .zip(want)
            .for_each(|(x, w)| assert!((x - w).abs() < 1e-9, "{x} vs {w}"));
    }

    #[test]
    fn a_lone_point_without_a_model_is_an_error() {
        assert!(fill(&mut [f64::NAN, 5.0, f64::NAN], &[]).is_err());
    }

    #[test]
    fn delta_chunks_are_summed_back_and_a_null_pair_restarts_the_sum() {
        let n = f64::NAN;
        assert_eq!(decode_chunk(&[0.5, 0.5], 1.0, true), [1.0, 1.5, 2.0]);
        assert_eq!(decode_chunk(&[0.5, 0.5], 1.0, false), [1.0, 0.5, 0.5]);
        let v = decode_chunk(&[n, n, 7.0, 0.25], 3.0, true);
        assert_eq!(v[0], 3.0);
        assert!(v[1].is_nan() && v[2].is_nan());
        assert_eq!(&v[3..], [7.0, 7.25]);
    }
}
