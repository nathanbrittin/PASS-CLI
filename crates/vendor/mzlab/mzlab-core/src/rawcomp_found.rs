//! The counting of `raw companions` (`rawcomp`): the region of M, then per whole mass of the range its correlation with M over the region, its apex shift,
//! its net counts against the sides (Currie L_D), its verdict and every relation that fits. Across files (`across`): the Pearson of the net counts of M and
//! of each bin over the files where M is a peak. The question is `rawcomp`, the JSON `rawcomp_json`.

use crate::massdiff::Rel;
use crate::rawcomp::Ask;
use crate::rawiso_found::{continuous, pearson, scans_of};
use crate::rawxic::{tallest, SMOOTH_HALF, VALLEY_PCT};
use crate::rawxic_judge::{count_stats, judge_filled};

/// One kept bin.
pub(crate) struct Row {
    pub bin: i64,
    pub r: f64,
    pub shift: i64,
    pub net: f64,
    pub sigma: Option<f64>,
    pub l_d: Option<f64>,
    pub z: Option<f64>,
    pub ratio: Option<f64>,
    pub verdict: &'static str,
    pub set: Vec<String>,
}

/// The region of M.
pub(crate) struct Region {
    pub source: &'static str,
    pub lo: f64,
    pub hi: f64,
    pub apex: Option<f64>,
    pub n: usize,
    pub n_side: usize,
}

/// The net counts of M and of every bin of one sample, and whether M is a peak there (the input of `across`).
#[derive(Clone, Debug, Default)]
pub struct Nets {
    pub m_peak: bool,
    pub m_net: f64,
    pub bins: Vec<(i64, f64)>,
    /// The bins kept as `companion` or `weak`, by mass.
    pub kept: Vec<i64>,
}

pub(crate) struct Found {
    pub m_bin: i64,
    pub m_verdict: &'static str,
    pub m_rule: String,
    pub m_net: Option<f64>,
    pub region: Option<Region>,
    pub rows: Vec<Row>,
    /// Bins tested, and bins dropped (under `weak_r`, a shift past the limit, or no net counts).
    pub n_tested: usize,
    pub n_dropped: usize,
    pub flags: Vec<&'static str>,
    pub nets: Nets,
}

/// The ion quantum and the weights of the scans (`Counting::by`).
type By<'a> = (Option<f64>, Option<&'a [f64]>);

/// The scan of the highest value of `y` among `at` (the first one on a tie).
fn apex(y: &[f64], at: &[usize]) -> Option<usize> {
    at.iter().copied().fold(None, |b, i| match b {
        Some(j) if y[j] >= y[i] => Some(j),
        _ => Some(i),
    })
}

/// The net counts of `y` over `inside` against `sides` (ions with a quantum, else intensity units) with sigma, L_D and z when they are counts.
fn net_of(
    y: &[f64],
    inside: &[usize],
    sides: &[usize],
    by: By,
    ask: &Ask,
) -> (f64, Option<(f64, f64, f64)>) {
    match by.0 {
        Some(q) => {
            let c = count_stats(y, inside, sides, (q, by.1), None, &ask.p.x);
            (c.net, Some((c.sigma, c.l_d, c.z)))
        }
        None => {
            let gross: f64 = inside.iter().map(|&i| y[i]).sum();
            let bg = if sides.is_empty() {
                0.0
            } else {
                sides.iter().map(|&i| y[i]).sum::<f64>() / sides.len() as f64
            };
            (gross - bg * inside.len() as f64, None)
        }
    }
}

/// The names of every relation that fits the bin, never one forced; an isotope needs r at or over `iso_min_corr` (an ion at M + 1 that does not
/// follow M is never an isotope).
fn set_of(
    m: i64,
    bin: i64,
    r: f64,
    rels: &[(Rel, &'static str)],
    iso_min_corr: f64,
) -> Vec<String> {
    rels.iter()
        .filter(|(x, _)| x.fits(m, bin))
        .filter(|(x, _)| !x.name.starts_with("isotope_") || r >= iso_min_corr)
        .map(|(x, _)| x.name.clone())
        .collect()
}

/// The scans of the region and of the sides, and the apex scan of M.
struct Scans<'a> {
    inside: &'a [usize],
    sides: &'a [usize],
    m_apex: Option<usize>,
}

/// The net counts of one bin and its row when it is kept: `companion` (r, apex shift and counts pass), `weak` (r over `weak_r`, apex shift within the
/// limit, net > 0), else `None` (dropped).
fn row_of(
    ask: &Ask,
    col: &[f64],
    my: &[f64],
    at: &Scans,
    (m_bin, bin, m_net): (i64, i64, f64),
    rels: &[(Rel, &'static str)],
    by: By,
) -> (f64, Option<Row>) {
    let (net, cs) = net_of(col, at.inside, at.sides, by, ask);
    let r = pearson(col, my, at.inside);
    let shift = apex(col, at.inside)
        .zip(at.m_apex)
        .map(|(a, b)| a as i64 - b as i64);
    let (Some(r), Some(shift)) = (r, shift) else {
        return (net, None);
    };
    let shift_ok = shift.unsigned_abs() as usize <= ask.p.max_shift;
    let significant = cs.map_or(net > 0.0, |(_, l_d, _)| net >= l_d);
    let verdict = if r >= ask.p.min_r && shift_ok && significant {
        "companion"
    } else if r >= ask.p.weak_r && shift_ok && net > 0.0 {
        "weak"
    } else {
        return (net, None);
    };
    let row = Row {
        bin,
        r,
        shift,
        net,
        sigma: cs.map(|c| c.0),
        l_d: cs.map(|c| c.1),
        z: cs.map(|c| c.2),
        ratio: (m_net > 0.0).then(|| net / m_net),
        verdict,
        set: set_of(m_bin, bin, r, rels, ask.p.iso_min_corr),
    };
    (net, Some(row))
}

/// The region of M (its peak, else the window), its scans, those of the sides and the flags it adds to `flags`.
fn region_of(
    ask: &Ask,
    rt: &[f64],
    my: &[f64],
    mut flags: Vec<&'static str>,
) -> (Region, Vec<usize>, Vec<usize>, Vec<&'static str>) {
    let hit = tallest(rt, my, ask.rt.0, ask.rt.1, SMOOTH_HALF, VALLEY_PCT).0;
    let span = hit.as_ref().map_or(ask.rt, |h| (h.start_rt, h.end_rt));
    if hit.is_none() {
        flags.push("no_peak_region");
    }
    let (mut inside, mut sides) = scans_of(rt, span, ask.rt, &ask.p.x);
    let steady = continuous(my, &inside, &sides);
    let (hit, span) = if steady { (None, ask.rt) } else { (hit, span) };
    if steady {
        // an infusion: the sides hold the ion itself, so the whole window is read and nothing is subtracted
        (inside, sides) = (scans_of(rt, ask.rt, ask.rt, &ask.p.x).0, Vec::new());
        flags = vec!["continuous_signal"];
    } else if sides.is_empty() {
        flags.push("no_background");
    }
    let region = Region {
        source: if hit.is_some() { "peak" } else { "window" },
        lo: span.0,
        hi: span.1,
        apex: hit.as_ref().map(|h| h.rt),
        n: inside.len(),
        n_side: sides.len(),
    };
    (region, inside, sides, flags)
}

pub(crate) fn found_of(
    ask: &Ask,
    rt: &[f64],
    y: &[Vec<f64>],
    rels: &[(Rel, &'static str)],
    by: By,
) -> Found {
    let m_bin = ask.mz.round() as i64;
    let mi = (m_bin - ask.lo) as usize;
    let mut f = Found {
        m_bin,
        m_verdict: "no_data",
        m_rule: String::new(),
        m_net: None,
        region: None,
        rows: Vec::new(),
        n_tested: 0,
        n_dropped: 0,
        flags: Vec::new(),
        nets: Nets::default(),
    };
    // M outside the range: its trace was not swept, so it is read on its own column only when inside
    let Some(my) = y.get(mi).filter(|_| m_bin >= ask.lo && m_bin <= ask.hi) else {
        f.flags.push("m_outside_range");
        f.m_rule = "the bin of --mz is outside --mz-range".into();
        return f;
    };
    let j = judge_filled(rt, my, ask.rt, by, &ask.p.x);
    f.m_verdict = j.verdict;
    f.m_rule = j.rule.clone();
    f.flags = j.flags.clone();
    if j.verdict == "no_data" {
        return f;
    }
    let (region, inside, sides, flags) = region_of(ask, rt, my, std::mem::take(&mut f.flags));
    (f.region, f.flags) = (Some(region), flags);
    let (m_net, _) = net_of(my, &inside, &sides, by, ask);
    f.m_net = Some(m_net);
    f.nets.m_peak = j.verdict == "peak";
    f.nets.m_net = m_net;
    let m_apex = apex(my, &inside);
    let at = Scans {
        inside: &inside,
        sides: &sides,
        m_apex,
    };
    for (k, col) in y.iter().enumerate() {
        let bin = ask.lo + k as i64;
        if bin == m_bin {
            continue;
        }
        let (net, row) = row_of(ask, col, my, &at, (m_bin, bin, m_net), rels, by);
        f.nets.bins.push((bin, net));
        f.n_tested += 1;
        match row {
            Some(r) => f.rows.push(r),
            None => f.n_dropped += 1,
        }
    }
    f.nets.kept = f.rows.iter().map(|r| r.bin).collect();
    f
}

/// One bin across files: the files where M is a peak and the bin was counted, and the Pearson of the net counts of the bin and of M over them (at least 3).
pub struct Across {
    pub bin: i64,
    pub n_files: usize,
    pub r: Option<f64>,
}

/// For each bin of `bins` (the kept bins, in order), the Pearson of the net counts of the bin and of M over the files of `nets` where M is a peak.
pub fn across(nets: &[Nets], bins: &[i64]) -> Vec<Across> {
    let peaks: Vec<&Nets> = nets.iter().filter(|n| n.m_peak).collect();
    bins.iter()
        .map(|&b| {
            let (mut a, mut m) = (Vec::new(), Vec::new());
            for n in &peaks {
                if let Some((_, v)) = n.bins.iter().find(|(x, _)| *x == b) {
                    a.push(*v);
                    m.push(n.m_net);
                }
            }
            let at: Vec<usize> = (0..a.len()).collect();
            Across {
                bin: b,
                n_files: a.len(),
                r: pearson(&a, &m, &at),
            }
        })
        .collect()
}
