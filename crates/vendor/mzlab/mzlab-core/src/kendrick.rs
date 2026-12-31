//! Kendrick mass defect and candidate homologous series. Ported from `kmd-calc.js`.
//! Series are candidate groups that share the mass defect of a repeating unit: one of the common ones or any formula (`unit_of`), at one charge.
//! Evidence includes members, unit step gaps and retention time trends; never a verdict.

use crate::error::{Error, Result};
use crate::json::{parse, Out, Value};
mod units;
pub use units::*;

/// JavaScript Math.round semantics: halves round towards +infinity.
#[inline]
pub fn js_round(x: f64) -> f64 {
    (x + 0.5).floor()
}

/// Kendrick mass, nominal Kendrick mass and KMD of one m/z.
pub fn kendrick(mz: f64, u: &Unit) -> (f64, f64, f64) {
    let km = mz * u.nominal / u.mass;
    let nkm = js_round(km);
    (km, nkm, nkm - km)
}

/// Average ranks for ties.
pub fn ranks(v: &[f64]) -> Vec<f64> {
    let mut idx: Vec<usize> = (0..v.len()).collect();
    crate::sortc::by(&mut idx, |&a, &b| v[a].total_cmp(&v[b]));
    let mut r = vec![0.0; v.len()];
    let mut i = 0;
    while i < idx.len() {
        let mut j = i;
        while j + 1 < idx.len() && v[idx[j + 1]] == v[idx[i]] {
            j += 1;
        }
        for &k in &idx[i..=j] {
            r[k] = (i + j) as f64 / 2.0 + 1.0;
        }
        i = j + 1;
    }
    r
}

/// Spearman rank correlation (average ranks for ties); `None` under 3 points or without variation.
pub fn spearman(x: &[f64], y: &[f64]) -> Option<f64> {
    if x.len() < 3 || x.len() != y.len() {
        return None;
    }
    let (a, b) = (ranks(x), ranks(y));
    let n = a.len() as f64;
    let (ma, mb) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for i in 0..a.len() {
        sab += (a[i] - ma) * (b[i] - mb);
        saa += (a[i] - ma) * (a[i] - ma);
        sbb += (b[i] - mb) * (b[i] - mb);
    }
    (saa > 0.0 && sbb > 0.0).then(|| sab / (saa * sbb).sqrt())
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ion {
    pub mz: f64,
    pub rt: Option<f64>,
}

impl Ion {
    pub fn new(mz: f64, rt: Option<f64>) -> Self {
        Self { mz, rt }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct KmdRow {
    /// Index in the input list.
    pub i: usize,
    pub mz: f64,
    pub rt: Option<f64>,
    pub km: f64,
    pub nkm: f64,
    pub kmd: f64,
    /// 1-based number of the series, when the ion belongs to one.
    pub series: Option<usize>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Series {
    pub n: usize,
    /// Input indexes of the members, by nominal Kendrick mass.
    pub members: Vec<usize>,
    pub kmd: f64,
    pub span_mda: f64,
    pub steps: Vec<f64>,
    pub consecutive: f64,
    pub distinct: usize,
    pub rho: Option<f64>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct KmdOut {
    pub unit: Unit,
    pub charge: usize,
    /// Series left out because their steps are those of a lower charge.
    pub lower_charge: usize,
    pub tol_mda: f64,
    pub min_members: usize,
    pub rows: Vec<KmdRow>,
    pub series: Vec<Series>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct KmdOpts {
    pub unit: Unit,
    /// Charge of the ions of the series: at charge z their m/z differ by unit/z.
    pub charge: usize,
    /// Width of the KMD window of a series, in mDa.
    pub tol_mda: f64,
    /// Distinct nominal Kendrick masses a series needs.
    pub min_members: usize,
}

impl Default for KmdOpts {
    fn default() -> Self {
        KmdOpts {
            unit: units()[0].clone(),
            charge: 1,
            tol_mda: 3.0,
            min_members: 3,
        }
    }
}

/// The series of one window of KMD (`grp` sorted by KMD), or `None` when under `min` distinct nominal masses.
fn series_of(grp: &[usize], rows: &[KmdRow], u: &Unit, n: usize, min: usize) -> Option<Series> {
    let mut nk: Vec<f64> = grp.iter().map(|&k| rows[k].nkm).collect();
    crate::sortc::by(&mut nk, f64::total_cmp);
    nk.dedup();
    if nk.len() < min {
        return None;
    }
    let mut mem = grp.to_vec();
    crate::sortc::by(&mut mem, |&a, &b| {
        rows[a]
            .nkm
            .total_cmp(&rows[b].nkm)
            .then(rows[a].kmd.total_cmp(&rows[b].kmd))
    });
    let steps: Vec<f64> = mem
        .windows(2)
        .filter(|w| rows[w[1]].nkm != rows[w[0]].nkm)
        .map(|w| js_round((rows[w[1]].nkm - rows[w[0]].nkm) / u.nominal))
        .collect();
    let with_rt: Vec<usize> = mem
        .iter()
        .copied()
        .filter(|&k| rows[k].rt.is_some())
        .collect();
    let rho = spearman(
        &with_rt.iter().map(|&k| rows[k].nkm).collect::<Vec<_>>(),
        &with_rt
            .iter()
            .map(|&k| rows[k].rt.unwrap_or(0.0))
            .collect::<Vec<_>>(),
    );
    let kmds: Vec<f64> = grp.iter().map(|&k| rows[k].kmd).collect();
    let (lo, hi) = (
        kmds.iter().copied().fold(f64::INFINITY, f64::min),
        kmds.iter().copied().fold(f64::NEG_INFINITY, f64::max),
    );
    Some(Series {
        n,
        members: mem.iter().map(|&k| rows[k].i).collect(),
        kmd: kmds.iter().sum::<f64>() / kmds.len() as f64,
        span_mda: (hi - lo) * 1000.0,
        consecutive: if steps.is_empty() {
            0.0
        } else {
            steps.iter().filter(|&&s| s == 1.0).count() as f64 / steps.len() as f64
        },
        steps,
        distinct: nk.len(),
        rho,
    })
}

/// The windows of one remainder class (`cls` sorted by KMD) that are a series: a window starts at the lowest free KMD and takes every ion within
/// 2 x tolerance (given with each series); without enough distinct nominal masses it starts again one ion later.
fn windows_of(
    cls: &[usize],
    rows: &[KmdRow],
    u: &Unit,
    width: f64,
    min: usize,
) -> Vec<(f64, Series)> {
    let mut out = Vec::new();
    let mut s = 0;
    while s < cls.len() {
        let mut e = s;
        while e + 1 < cls.len() && rows[cls[e + 1]].kmd - rows[cls[s]].kmd <= width {
            e += 1;
        }
        match series_of(&cls[s..=e], rows, u, 0, min) {
            Some(ser) => {
                out.push((rows[cls[s]].kmd, ser));
                s = e + 1;
            }
            None => s += 1,
        }
    }
    out
}

/// The series of the ions: one remainder class (nominal Kendrick mass modulo the unit's nominal mass) at a time, so the steps of a series are whole
/// units and the window of one class never cuts or skips the ions of another. Numbered by their lowest KMD, then by remainder.
pub fn analyse(ions: &[Ion], o: &KmdOpts) -> KmdOut {
    let u = &o.unit;
    let tol = o.tol_mda.max(0.0) / 1000.0;
    let mut rows: Vec<KmdRow> = ions
        .iter()
        .enumerate()
        .filter(|(_, g)| g.mz.is_finite() && g.mz > 0.0)
        .map(|(i, g)| {
            let (km, nkm, kmd) = kendrick(g.mz * o.charge as f64, u);
            KmdRow {
                i,
                mz: g.mz,
                rt: g.rt,
                km,
                nkm,
                kmd,
                series: None,
            }
        })
        .collect();
    let mut order: Vec<usize> = (0..rows.len()).collect();
    let mut found: Vec<(f64, Series)> = Vec::new();
    let class = |k: usize| rows[k].nkm.rem_euclid(u.nominal);
    crate::sortc::by(&mut order, |&a, &b| {
        class(a)
            .total_cmp(&class(b))
            .then(rows[a].kmd.total_cmp(&rows[b].kmd))
            .then(a.cmp(&b))
    });
    for cls in order.chunk_by(|&a, &b| class(a) == class(b)) {
        found.extend(windows_of(cls, &rows, u, 2.0 * tol, o.min_members));
    }
    let all = found.len();
    found.retain(|(_, s)| steps_fit_charge(s.steps.iter().map(|&x| x as u64), o.charge));
    let lower_charge = all - found.len();
    crate::sortc::slice_by(&mut found, |a, b| a.0.total_cmp(&b.0));
    let mut series: Vec<Series> = Vec::new();
    for (k, (_, mut ser)) in found.into_iter().enumerate() {
        ser.n = k + 1;
        for r in rows.iter_mut().filter(|r| ser.members.contains(&r.i)) {
            r.series = Some(ser.n);
        }
        series.push(ser);
    }
    KmdOut {
        unit: u.clone(),
        charge: o.charge,
        lower_charge,
        tol_mda: o.tol_mda,
        min_members: o.min_members,
        rows,
        series,
    }
}

fn write_id(o: &mut Out, v: Option<&Value>, idx: usize) {
    match v {
        Some(Value::Num(n)) if n.fract() == 0.0 => {
            o.int(*n as i64);
        }
        Some(Value::Num(n)) => {
            o.num(*n);
        }
        Some(Value::Str(s)) => {
            o.str(s);
        }
        _ => {
            o.int(idx as i64);
        }
    }
}

fn write_unit(o: &mut Out, u: &Unit) {
    o.raw("\"id\":")
        .str(&u.id)
        .raw(",\"mass\":")
        .num(u.mass)
        .raw(",\"nominal\":")
        .num(u.nominal);
}

/// The window, the members and, above 1, the charge of the run.
fn write_opts(o: &mut Out, tol_mda: f64, min_members: usize, charge: usize) {
    o.raw(",\"tolMDa\":")
        .num(tol_mda)
        .raw(",\"minMembers\":")
        .int(min_members as i64);
    if charge > 1 {
        o.raw(",\"charge\":").int(charge as i64);
    }
}

fn write_ion(o: &mut Out, x: &KmdRow, ids: &[Option<Value>]) {
    o.raw("{\"i\":").int(x.i as i64).raw(",\"id\":");
    write_id(o, ids.get(x.i).and_then(|v| v.as_ref()), x.i);
    o.raw(",\"mz\":").num(x.mz).raw(",\"rt\":").opt(x.rt);
}

fn write_series(o: &mut Out, series: &[Series]) {
    o.raw(",\"series\":[");
    for (i, s) in series.iter().enumerate() {
        let members: Vec<String> = s.members.iter().map(|m| m.to_string()).collect();
        let steps: Vec<String> = s.steps.iter().map(|&x| (x as i64).to_string()).collect();
        o.raw(if i > 0 { "," } else { "" })
            .raw("{\"n\":")
            .int(s.n as i64)
            .raw(",\"members\":[")
            .raw(&members.join(","))
            .raw("],\"kmd\":")
            .num(s.kmd)
            .raw(",\"spanMDa\":")
            .num(s.span_mda)
            .raw(",\"steps\":[")
            .raw(&steps.join(","))
            .raw("],\"consecutive\":")
            .num(s.consecutive)
            .raw(",\"distinct\":")
            .int(s.distinct as i64)
            .raw(",\"rho\":")
            .opt(s.rho)
            .raw("}");
    }
    o.raw("]");
}

pub fn write_kmd_with_ids(r: &KmdOut, ids: &[Option<Value>]) -> String {
    let mut o = Out::default();
    o.raw("{\"schema\":\"stat/1\",\"unit\":{");
    write_unit(&mut o, &r.unit);
    o.raw("}");
    write_opts(&mut o, r.tol_mda, r.min_members, r.charge);
    if r.charge > 1 {
        o.raw(",\"lowerCharge\":").int(r.lower_charge as i64);
    }
    o.raw(",\"rows\":[");
    for (i, x) in r.rows.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" });
        write_ion(&mut o, x, ids);
        for (k, n) in [("km", x.km), ("nkm", x.nkm), ("kmd", x.kmd)] {
            o.raw(",\"").raw(k).raw("\":").num(n);
        }
        o.raw(",\"series\":")
            .opt(x.series.map(|s| s as f64))
            .raw("}");
    }
    o.raw("]");
    write_series(&mut o, &r.series);
    o.raw("}");
    o.0
}

/// The answer of `unit: "all"`: the ions once, then every common unit with its series. A series whose ions are all in a longer series of another unit
/// (every second member of a CF2 series read as C2F4) is counted in `contained` and not listed.
fn all_units_json(ions: &[Ion], opts: &KmdOpts, ids: &[Option<Value>]) -> String {
    let mut runs: Vec<KmdOut> = common_units()
        .into_iter()
        .map(|unit| {
            analyse(
                ions,
                &KmdOpts {
                    unit,
                    ..opts.clone()
                },
            )
        })
        .collect();
    let sets: Vec<&[usize]> = runs
        .iter()
        .flat_map(|r| r.series.iter().map(|s| s.members.as_slice()))
        .collect();
    let mut gone = contained(&sets).into_iter();
    let mut o = Out::default();
    o.raw("{\"schema\":\"stat/1\",\"unit\":{\"id\":")
        .str(ALL)
        .raw("}");
    write_opts(&mut o, opts.tol_mda, opts.min_members, opts.charge);
    o.raw(",\"rows\":[");
    for (i, x) in runs.first().map_or(&[][..], |r| &r.rows).iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" });
        write_ion(&mut o, x, ids);
        o.raw("}");
    }
    o.raw("],\"units\":[");
    for (i, r) in runs.iter_mut().enumerate() {
        let before = r.series.len();
        r.series.retain(|_| gone.next() != Some(true));
        let dropped = before - r.series.len();
        for (k, s) in r.series.iter_mut().enumerate() {
            s.n = k + 1;
        }
        o.raw(if i > 0 { ",{" } else { "{" });
        write_unit(&mut o, &r.unit);
        o.raw(",\"contained\":").int(dropped as i64);
        write_series(&mut o, &r.series);
        o.raw("}");
    }
    o.raw("]}");
    o.0
}

/// Parses the JSON body of a Kendrick request: `{"features": [{id, mz, rt}], unit, charge, tol_mda/tolMDa, min_members/minMembers}`.
/// `unit` is a formula or `all` (every common unit).
pub fn kendrick_json(input: &str) -> Result<String> {
    let v = parse(input.as_bytes())?;
    let raw = v
        .get("features")
        .ok_or_else(|| Error::new("error.badStatInput"))?
        .arr();
    let mut ions = Vec::with_capacity(raw.len());
    let mut ids = Vec::with_capacity(raw.len());
    for f in raw {
        let mz = f.get("mz").and_then(Value::f64).unwrap_or(f64::NAN);
        let rt = f.get("rt").and_then(Value::f64);
        ions.push(Ion { mz, rt });
        ids.push(f.get("id").cloned());
    }
    let defaults = KmdOpts::default();
    let all = v.get("unit").and_then(Value::str) == Some(ALL);
    let unit = match v.get("unit") {
        None => defaults.unit,
        Some(_) if all => defaults.unit,
        Some(value) => unit_of(value.str().unwrap_or(""))?,
    };
    let charge = match v.get("charge") {
        None => defaults.charge,
        Some(Value::Num(n)) if n.fract() == 0.0 && (1.0..=MAX_CHARGE).contains(n) => *n as usize,
        _ => return Err(Error::new("err.stat.kmd.charge").with("max", MAX_CHARGE)),
    };
    let tol_mda = match v.get("tolMDa").or_else(|| v.get("tol_mda")) {
        None => defaults.tol_mda,
        Some(Value::Num(n)) if n.is_finite() && *n >= 0.0 => *n,
        _ => return Err(Error::new("err.stat.kmd.tolerance")),
    };
    // Keep the same range on native hosts and wasm32 before casting to usize.
    let min_members = match v.get("minMembers").or_else(|| v.get("min_members")) {
        None => defaults.min_members,
        Some(Value::Num(n)) if *n >= 2.0 && *n == (*n as u32) as f64 => *n as usize,
        _ => return Err(Error::new("err.stat.kmd.members")),
    };
    let opts = KmdOpts {
        unit,
        charge,
        tol_mda,
        min_members,
    };
    if all {
        return Ok(all_units_json(&ions, &opts, &ids));
    }
    let out = analyse(&ions, &opts);
    Ok(write_kmd_with_ids(&out, &ids))
}

/// Route handler: returns Ok(JSON) or Err(error JSON with error, error_key, params).
pub fn kendrick_route(body: &str) -> std::result::Result<String, String> {
    kendrick_json(body).map_err(|e| {
        let mut out = Out::default();
        out.raw("{\"error\":")
            .str(e.key)
            .raw(",")
            .raw(&e.to_json()[1..]);
        out.0
    })
}
