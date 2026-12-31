//! `spectrum get --deconvolve`: one high-resolution spectrum into isotope clusters with their charge and neutral monoisotopic mass, as the Xtract tool of
//! Xcalibur does. The grouping is the feature table's own (`isogroup::group`, the same steps, tolerance and abundance rule), so a spectrum and a
//! table agree; each cluster then gets its neutral mass, summed intensity, a fit score against the averagine of that mass and the evidence (every
//! peak with its isotope step and its error in ppm). Request `{"mz":[..],"y":[..]}` or `"points"`, plus `PARAMS`; answer `spec-deconv/1`.
//! A unit-resolution spectrum (`"mode":"unit"`) is refused: its isotope steps cannot tell the charge apart.

use crate::error::{Error, Result};
use crate::isofit_json::points;
use crate::isogroup::{averagine_nominal, group, Peaks, Rule, D_13C, ELECTRON_PROTON};
use crate::json::{parse, round, Out};
use crate::smallint::rounded_one;

/// The parameters a request (and `--set` of the CLI) may carry, with their defaults: the highest charge, the m/z tolerance in ppm, the least
/// intensity of a peak in % of the base peak, the least peaks of a cluster, the polarity (`pos`: M = (m/z - H+) x z; `neg`: (m/z + H+) x z).
pub const PARAMS: [(&str, f64); 4] = [
    ("max_charge", 6.0),
    ("tol_ppm", 5.0),
    ("min_rel", 0.5),
    ("min_peaks", 2.0),
];
const OTHER: [&str; 8] = [
    "mz", "y", "points", "mode", "polarity", "format", "pmz", "py",
];

/// The highest m/z read: it bounds the neutral masses (and the averagine cache of the grouping) of a damaged list.
const MAX_MZ: f64 = 100_000.0;

fn bad(name: &str) -> Error {
    Error::new("err.deconv.value").with("name", name.to_string())
}

/// The request: the points, the numeric parameters (with the names given) and the polarity.
struct Req {
    mz: Vec<f64>,
    y: Vec<f64>,
    num: [f64; 4],
    given: Vec<&'static str>,
    neg: bool,
    /// `polarity` was in the request (else the default `pos`): the answer says which.
    neg_given: bool,
    /// `"format":"csv"`: one row per peak (its cluster's columns repeated) instead of `spec-deconv/1`.
    csv: bool,
    /// The profile line (`pmz`, `py`) of the same scan, when given: the answer then also carries `resolution`.
    profile: Option<(Vec<f64>, Vec<f64>)>,
}

fn read(text: &str) -> Result<Req> {
    let v =
        parse(text.as_bytes()).map_err(|_| Error::new("err.deconv.input").with("what", "json"))?;
    for (k, _) in v.entries() {
        if !OTHER.contains(&k.as_str()) && !PARAMS.iter().any(|(n, _)| n == k) {
            return Err(Error::new("err.deconv.param").with("name", k.to_string()));
        }
    }
    let text_of = |k: &str| v.get(k).map(|x| x.str().ok_or_else(|| bad(k))).transpose();
    if text_of("mode")?.unwrap_or("hr") != "hr" {
        return Err(Error::new("err.deconv.unit"));
    }
    let neg_given = v.get("polarity").is_some();
    let neg = match text_of("polarity")?.unwrap_or("pos") {
        "pos" => false,
        "neg" => true,
        _ => return Err(bad("polarity")),
    };
    let csv = match text_of("format")?.unwrap_or("json") {
        "json" => false,
        "csv" => true,
        _ => return Err(bad("format")),
    };
    let line = |k: &str| -> Result<Option<Vec<f64>>> {
        v.get(k)
            .map(|a| {
                a.arr()
                    .iter()
                    .map(|x| x.f64().ok_or_else(|| bad(k)))
                    .collect()
            })
            .transpose()
    };
    let profile = match (line("pmz")?, line("py")?) {
        (Some(a), Some(b)) if a.len() == b.len() => Some((a, b)),
        (None, None) => None,
        _ => return Err(bad("pmz")),
    };
    let (mz, y) = points(&v).map_err(|_| Error::new("err.deconv.input").with("what", "points"))?;
    let (mut num, mut given) = ([0.0; 4], Vec::new());
    for (i, (name, def)) in PARAMS.iter().enumerate() {
        num[i] = match v.get(name) {
            None => *def,
            Some(x) => {
                given.push(*name);
                let n = x
                    .f64()
                    .filter(|n| n.is_finite() && *n >= 0.0)
                    .ok_or_else(|| bad(name))?;
                // charge and peaks are whole numbers, at least 1 (charge at most 50)
                if i != 1 && i != 2 && (n.fract() != 0.0 || n < 1.0 || (i == 0 && n > 50.0)) {
                    return Err(bad(name));
                }
                if i == 1 && (n <= 0.0 || n > 1000.0) {
                    return Err(bad(name));
                }
                n
            }
        };
    }
    Ok(Req {
        mz,
        y,
        num,
        given,
        neg,
        neg_given,
        csv,
        profile,
    })
}

/// One cluster: its peaks (indices into the sorted, kept peaks), charge and monoisotopic peak.
struct Cluster {
    mono: usize,
    z: i32,
    members: Vec<usize>,
}

/// The cosine (0-1) of the observed abundance per isotope step against the averagine of `mass`, over the steps either one holds.
fn score(steps: &[(usize, f64)], mass: f64) -> f64 {
    let top = steps.iter().map(|s| s.0).max().unwrap_or(0);
    let mut exp = averagine_nominal(mass, top + 8);
    let peak = exp.iter().copied().fold(0.0, f64::max);
    // the expected steps above 1 % of its top count too: a missing M+1 lowers the score
    let last = exp
        .iter()
        .rposition(|v| *v >= 0.01 * peak)
        .unwrap_or(0)
        .max(top);
    exp.resize(last + 1, 0.0);
    let mut obs = vec![0.0; last + 1];
    for &(k, y) in steps {
        obs[k] += y;
    }
    let dot: f64 = obs.iter().zip(&exp).map(|(a, b)| a * b).sum();
    let na = obs.iter().map(|a| a * a).sum::<f64>().sqrt();
    let nb = exp.iter().map(|b| b * b).sum::<f64>().sqrt();
    if na > 0.0 && nb > 0.0 {
        dot / (na * nb)
    } else {
        0.0
    }
}

/// `spec-deconv/1` for a request.
pub fn deconvolve_text(request: &str) -> Result<String> {
    let r = read(request)?;
    let [max_charge, tol_ppm, min_rel, min_peaks] = r.num;
    // the peaks kept: above `min_rel` % of the base peak, sorted by m/z (the walk of the grouping is fastest on a sorted list)
    // a point with no usable m/z (not finite, <= 0, above MAX_MZ) or intensity is left out before the base peak is taken
    let ok = |m: f64, y: f64| m.is_finite() && m > 0.0 && m <= MAX_MZ && y.is_finite() && y > 0.0;
    let pts = || r.mz.iter().zip(&r.y).filter(|(m, y)| ok(**m, **y));
    let top = pts().map(|(_, y)| *y).fold(0.0, f64::max);
    let mut keep: Vec<(f64, f64)> = pts()
        .filter(|(_, y)| **y >= top * min_rel / 100.0)
        .map(|(m, y)| (*m, *y))
        .collect();
    crate::sortc::slice_by(&mut keep, |a, b| a.0.total_cmp(&b.0));
    let (mz, y): (Vec<f64>, Vec<f64>) = keep.into_iter().unzip();
    let rt = vec![0.0f32; mz.len()];
    let rule = Rule {
        max_charge: max_charge as i32,
        rt_tol: 1.0,
        tol: tol_ppm,
        legacy_plus2_cap: false,
        neg: r.neg,
    };
    let g = group(
        &Peaks {
            mz: &mz,
            rt: &rt,
            area: &y,
        },
        &rule,
    );
    let mut clusters: Vec<Cluster> = Vec::new();
    for (i, &gid) in g.gid.iter().enumerate() {
        if gid == 0 {
            continue;
        }
        let mono = gid as usize - 1;
        match clusters.iter_mut().find(|c| c.mono == mono) {
            Some(c) => c.members.push(i),
            None => clusters.push(Cluster {
                mono,
                z: g.charge[i] as i32,
                members: vec![i],
            }),
        }
    }
    // the grouping adds a fixed 0.3 mDa to every window: the ppm asked for is the limit of the error written for each peak
    for c in &mut clusters {
        let (m0, z) = (mz[c.mono], c.z as f64);
        c.members.retain(|&i| {
            let want = m0 + ((mz[i] - m0) * z / D_13C).round().max(0.0) * D_13C / z;
            (mz[i] - want).abs() / want * 1e6 <= tol_ppm
        });
    }
    clusters.retain(|c| c.members.len() as f64 >= min_peaks);
    let assigned: usize = clusters.iter().map(|c| c.members.len()).sum();
    let found: Vec<Found> = clusters.iter().map(|c| found(c, &mz, &y, r.neg)).collect();
    if r.csv {
        return Ok(csv(&found));
    }
    let mut o = Out::default();
    o.raw("{\"schema\":\"spec-deconv/1\",\"params\":[");
    write_params(&mut o, &r);
    o.raw(",{\"name\":\"polarity\",\"value\":")
        .str(if r.neg { "neg" } else { "pos" })
        .raw(",\"source\":")
        .str(if r.neg_given { "given" } else { "default" })
        .raw("}],\"n_peaks\":")
        .int(mz.len() as i64);
    o.raw(",\"n_clusters\":")
        .int(clusters.len() as i64)
        .raw(",\"unassigned\":")
        .int((mz.len() - assigned) as i64)
        .raw(",\"clusters\":[");
    write_clusters(&mut o, &found);
    o.raw("]");
    if let Some((pm, py)) = &r.profile {
        write_resolution(&mut o, &mz, pm, py, tol_ppm);
    }
    o.raw(",\"averagine\":").str(AVERAGINE).raw("}");
    Ok(o.0)
}

/// `"resolution"`: one row per kept peak with a width in the profile line, `{"mz", "fwhm", "r"}` (see `specres`).
#[inline(never)]
fn write_resolution(o: &mut Out, mz: &[f64], pm: &[f64], py: &[f64], tol_ppm: f64) {
    o.raw(",\"resolution\":[");
    let mut first = true;
    for &m in mz {
        if let Some((w, res)) = crate::specres::at(pm, py, m, m * tol_ppm * 2e-6) {
            o.raw(if first { "" } else { "," })
                .raw("{\"mz\":")
                .num(round(m, 5));
            o.raw(",\"fwhm\":")
                .num(round(w, 6))
                .raw(",\"r\":")
                .num(round(res, 0))
                .raw("}");
            first = false;
        }
    }
    o.raw("]");
}

/// The given or default value of every parameter, in `params`.
#[inline(never)]
fn write_params(o: &mut Out, r: &Req) {
    for (i, (name, _)) in PARAMS.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" })
            .raw("{\"name\":")
            .str(name)
            .raw(",\"value\":")
            .num(r.num[i]);
        o.raw(",\"source\":")
            .str(if r.given.contains(name) {
                "given"
            } else {
                "default"
            })
            .raw("}");
    }
}

/// The `clusters` array of `spec-deconv/1`.
#[inline(never)]
fn write_clusters(o: &mut Out, found: &[Found]) {
    for (ci, f) in found.iter().enumerate() {
        o.raw(if ci > 0 { "," } else { "" })
            .raw("{\"mono_mz\":")
            .num(f.mono_mz)
            .raw(",\"charge\":")
            .int(f.z as i64);
        o.raw(",\"neutral_mass\":")
            .num(f.mass)
            .raw(",\"intensity\":")
            .num(f.sum)
            .raw(",\"n_peaks\":")
            .int(f.peaks.len() as i64);
        o.raw(",\"score\":").num(f.score).raw(",\"peaks\":[");
        for (j, p) in f.peaks.iter().enumerate() {
            o.raw(if j > 0 { "," } else { "" })
                .raw("{\"mz\":")
                .num(p.0)
                .raw(",\"step\":")
                .int(p.1 as i64);
            o.raw(",\"y\":").num(p.2).raw(",\"ppm\":").num(p.3).raw("}");
        }
        o.raw("]}");
    }
}

const AVERAGINE: &str = "C4.9384 H7.7583 N1.3577 O1.4773 S0.0417 per 111.1254 Da";

/// A cluster as written: monoisotopic m/z, charge, neutral mass, summed intensity, score and its peaks (m/z, step, intensity, ppm), rounded.
struct Found {
    mono_mz: f64,
    z: i32,
    mass: f64,
    sum: f64,
    score: f64,
    peaks: Vec<(f64, usize, f64, f64)>,
}

fn found(c: &Cluster, mz: &[f64], y: &[f64], neg: bool) -> Found {
    let (m0, z) = (mz[c.mono], c.z as f64);
    let mass =
        (m0 + if neg {
            ELECTRON_PROTON
        } else {
            -ELECTRON_PROTON
        }) * z;
    let steps: Vec<(usize, f64)> = c
        .members
        .iter()
        .map(|&i| (((mz[i] - m0) * z / D_13C).round().max(0.0) as usize, y[i]))
        .collect();
    let peaks = c.members.iter().zip(&steps).map(|(&i, &(k, _))| {
        let want = m0 + k as f64 * D_13C / z;
        (
            round(mz[i], 5),
            k,
            rounded_one(y[i]),
            round((mz[i] - want) / want * 1e6, 2),
        )
    });
    Found {
        mono_mz: round(m0, 5),
        z: c.z,
        mass: round(mass, 5),
        sum: round(c.members.iter().map(|&i| y[i]).sum(), 1),
        score: round(score(&steps, mass), 3),
        peaks: peaks.collect(),
    }
}

/// The table: header, one row per peak of every cluster, then the citation line. Decimal point, `\n` line ends.
fn csv(found: &[Found]) -> String {
    let mut t = Out::default();
    t.raw("cluster,mono_mz,charge,neutral_mass,intensity,score,peak_mz,step,peak_intensity,ppm\n");
    for (ci, f) in found.iter().enumerate() {
        for p in &f.peaks {
            t.int(ci as i64 + 1)
                .raw(",")
                .num(f.mono_mz)
                .raw(",")
                .int(f.z as i64)
                .raw(",")
                .num(f.mass)
                .raw(",")
                .num(f.sum)
                .raw(",")
                .num(f.score);
            t.raw(",")
                .num(p.0)
                .raw(",")
                .int(p.1 as i64)
                .raw(",")
                .num(p.2)
                .raw(",")
                .num(p.3)
                .raw("\n");
        }
    }
    t.raw("\n\"")
        .raw(&crate::csv_safe::text_cell(&crate::cite::text()).replace('"', "\"\""))
        .raw("\"\n");
    t.0
}
