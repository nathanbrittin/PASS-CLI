//! The run-wise merge of `avvia` against the merge one peak at a time.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::explicit_counter_loop,
    clippy::cast_possible_truncation
)]
use super::*;
use crate::mzidx_spill::Parts;

/// `avvia` one peak at a time: the reference of the run-wise merge.
fn per_peak(groups: &mut [Group], sp: &mut dyn Spill) -> Result<Parts> {
    let mut counts = vec![0u64; NB];
    for g in groups.iter() {
        for (c, &x) in counts.iter_mut().zip(&g.counts) {
            *c += u64::from(x);
        }
    }
    let mut parts = Parts::new(&counts);
    let mut next = vec![0usize; groups.len()];
    loop {
        let mut best: Option<(usize, (f64, f64, u32))> = None;
        for (i, g) in groups.iter().enumerate() {
            if let Some(p) = g.peak(next[i])
                && best.is_none_or(|(_, b)| p.2 < b.2)
            {
                best = Some((i, p));
            }
        }
        let Some((i, (mz, it, pos))) = best else {
            break;
        };
        next[i] += 1;
        if groups[i].f32 {
            parts.push32(sp, (1, pos), &|_| (mz as f32, it as f32))?;
        } else {
            parts.push(sp, (1, pos, groups[i].level == 1), &|_| (mz, it))?;
        }
    }
    Ok(parts)
}
#[test]
fn the_run_merge_writes_the_bytes_of_the_peak_merge() {
    for f32 in [false, true] {
        let mut gs = vec![
            Group::nuovo(1, 1, f32),
            Group::nuovo(2, 1, false),
            Group::nuovo(1, -1, f32),
        ];
        let mut pos = 0u32;
        for s in 0..300u32 {
            let g = &mut gs[(s % 7 % 3) as usize];
            let peaks = 0..(s % 50);
            let scan = Spectrum {
                mz: peaks
                    .clone()
                    .map(|k| 100.0 + f64::from((k * 7919 + s) % 90000) / 100.0)
                    .collect(),
                intensity: peaks.map(|k| k as f32).collect(),
                ..Spectrum::default()
            };
            g.put(true, (&scan, pos), None).unwrap();
            pos += 1;
        }
        let mut a = std::io::Cursor::new(Vec::new());
        let mut pa = per_peak(&mut gs, &mut a).unwrap();
        pa.fine(&mut a).unwrap();
        let mut b = std::io::Cursor::new(Vec::new());
        let mut pb = start(&mut gs, &mut b).unwrap();
        pb.fine(&mut b).unwrap();
        assert!(!a.get_ref().is_empty());
        assert_eq!(a.get_ref(), b.get_ref(), "f32={f32}");
    }
}
