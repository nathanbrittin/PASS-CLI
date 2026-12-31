//! The candidates of `compose`: the hits of the grid that pass the filters (parent, atoms of the adduct, double bonds, nitrogen rule, chosen rules),
//! sorted as numpy sorts them (`np.unique(axis=0)`, then `np.lexsort`).

use super::{
    base_of, grid, lookup, sym_mass, Ion, Opts, Ranges, ATOMIC_NUMBER, DBEQ, RATIO_RULES, RULES,
    VALENCE,
};
use crate::elements::{mass_of, Formula};

/// Counts by base element (isotopes folded in) into `out`, in the order of `bases`; `slot[i]` is the position in `bases` of the base of symbol `i`.
fn fold_into(row: &[i64], slot: &[usize], out: &mut [i64]) {
    out.fill(0);
    for (v, &k) in row.iter().zip(slot) {
        out[k] += *v;
    }
}

/// What `broken` needs about the base elements, looked up once instead of by name for every candidate.
struct RuleCtx {
    c: Option<usize>,
    ratio_at: [Option<usize>; 8],
    valence: Vec<i64>,
}

impl RuleCtx {
    fn new(bases: &[&str]) -> Self {
        let pos = |s: &str| bases.iter().position(|b| *b == s);
        let mut ratio_at = [None; 8];
        for (slot, (_, sym, _, _)) in ratio_at.iter_mut().zip(&RATIO_RULES) {
            *slot = pos(sym);
        }
        RuleCtx {
            c: pos("C"),
            ratio_at,
            valence: bases
                .iter()
                .map(|b| lookup(&VALENCE, b).unwrap_or(0))
                .collect(),
        }
    }
}

/// A grid hit that passed the filters: its row in the flat `xs`, the mass error, the double-bond count and the rules it fails (bitmask in `RULES` order).
pub(super) struct Cand {
    at: usize,
    e: f64,
    pub r_db: f64,
    pub failed: u16,
}

/// The candidates, closest mass first.
pub(super) struct Found {
    /// C, H, then the other elements in grid order: the columns of a row.
    pub syms: Vec<String>,
    /// Atoms the adduct adds, by column.
    pub added: Vec<i64>,
    pub cands: Vec<Cand>,
    xs: Vec<i64>,
}

impl Found {
    pub fn row(&self, c: &Cand) -> &[i64] {
        row(&self.xs, self.syms.len(), c)
    }
}

fn row<'a>(xs: &'a [i64], ns: usize, c: &Cand) -> &'a [i64] {
    &xs[c.at..c.at + ns]
}

/// Which rules a row BREAKS as a bitmask in the order of `RULES`.
fn broken_mask(form: &[i64], ctx: &RuleCtx, r_db: f64, half_ok: bool) -> u16 {
    let at = |i: Option<usize>| i.map_or(0, |i| form[i]);
    let c = at(ctx.c);
    let mut out = 0u16;
    if c > 0 {
        let inv_c = 1.0 / c as f64;
        for (i, (_, _, lo, hi)) in RATIO_RULES.iter().enumerate() {
            let ratio = at(ctx.ratio_at[i]) as f64 * inv_c;
            if ratio < lo - 1e-12 || ratio > hi + 1e-12 {
                out |= 1 << i;
            }
        }
    }
    let whole = (r_db - r_db.round_ties_even()).abs() < 1e-6
        || (half_ok && (r_db - r_db.floor() - 0.5).abs() < 1e-6);
    if r_db < 0.0 || !whole {
        out |= 1 << 8;
    }
    let (mut tot, mut n_atoms, mut vmax) = (0i64, 0i64, 0i64);
    for (&v, &n) in ctx.valence.iter().zip(form) {
        tot += v * n;
        n_atoms += n;
        if n > 0 && v > vmax {
            vmax = v;
        }
    }
    if n_atoms > 0 && !(tot % 2 == 0 && tot >= 2 * vmax && tot >= 2 * (n_atoms - 1)) {
        out |= 1 << 9;
    }
    out
}

/// The filters of one request, with the scratch rows they fill for every candidate.
struct Filter<'a> {
    o: &'a Opts<'a>,
    ion: &'a Ion,
    added: &'a [i64],
    slot: Vec<usize>,
    db: Vec<f64>,
    atomic: Vec<i64>,
    par_max: Option<Vec<i64>>,
    ctx: RuleCtx,
    half_ok: bool,
    refused_mask: u16,
    b: Vec<i64>,
    bn: Vec<i64>,
    nn: Vec<i64>,
}

impl<'a> Filter<'a> {
    fn new(
        o: &'a Opts<'a>,
        ion: &'a Ion,
        syms: &[String],
        added: &'a [i64],
        par: Option<&Formula>,
    ) -> Self {
        let base: Vec<&str> = syms.iter().map(|s| base_of(s)).collect();
        let mut bases: Vec<&str> = base.clone();
        crate::sortc::ord(&mut bases);
        bases.dedup();
        let par_max = par.map(|p| {
            let of = |bb: &&str| {
                p.iter()
                    .filter(|(e, _)| base_of(e) == *bb)
                    .map(|(_, c)| *c as i64)
                    .sum()
            };
            bases.iter().map(of).collect()
        });
        let mut refused_mask = 0u16;
        for rn in &o.rules {
            if let Some(i) = RULES.iter().position(|r| r == rn) {
                refused_mask |= 1 << i;
            }
        }
        Filter {
            o,
            ion,
            added,
            slot: base
                .iter()
                .map(|b| bases.iter().position(|x| x == b).unwrap())
                .collect(),
            db: bases
                .iter()
                .map(|b| lookup(&DBEQ, b).unwrap_or(0.0))
                .collect(),
            atomic: bases
                .iter()
                .map(|b| lookup(&ATOMIC_NUMBER, b).unwrap_or(0))
                .collect(),
            par_max,
            ctx: RuleCtx::new(&bases),
            half_ok: o.ion == "[M]+" || o.ion == "[M]-",
            refused_mask,
            b: vec![0; bases.len()],
            bn: vec![0; bases.len()],
            nn: vec![0; syms.len()],
        }
    }

    /// The double-bond count of the row `x` and the rules it breaks, or `None` when a filter drops it.
    fn keep(&mut self, x: &[i64]) -> Option<(f64, u16)> {
        let o = self.o;
        if x.iter().sum::<i64>() <= 0 {
            return None;
        }
        fold_into(x, &self.slot, &mut self.b);
        if let Some(pm) = &self.par_max
            && self.b.iter().zip(pm).any(|(n, m)| n > m)
        {
            return None;
        }
        let form = if self.ion.add.is_empty() {
            &self.b
        } else {
            for ((v, d), out) in x.iter().zip(self.added).zip(self.nn.iter_mut()) {
                let nv = v - d;
                if nv < 0 {
                    return None;
                }
                *out = nv;
            }
            fold_into(&self.nn, &self.slot, &mut self.bn);
            &self.bn
        };
        let mut r_db = 1.0;
        for (&d, &n) in self.db.iter().zip(form.iter()) {
            r_db += n as f64 * d;
        }
        if !(r_db >= o.rdb.0 && r_db <= o.rdb.1) {
            return None;
        }
        if o.nitrogen != "none" {
            let n_e: i64 = self
                .atomic
                .iter()
                .zip(&self.b)
                .map(|(a, n)| a * n)
                .sum::<i64>()
                - self.ion.z as i64;
            let odd = n_e.rem_euclid(2) == 1;
            if (o.nitrogen == "even") == odd {
                return None;
            }
        }
        let failed = broken_mask(form, &self.ctx, r_db, self.half_ok);
        (failed & self.refused_mask == 0).then_some((r_db, failed))
    }
}

/// The formulas of `els` with the mass of the ion that pass the filters of `o`.
pub(super) fn find(o: &Opts, ion: &Ion, els: &Ranges, par: Option<&Formula>) -> Found {
    let get = |s: &str| els.iter().find(|(e, _)| e == s).map(|(_, r)| *r);
    let mh = mass_of("H").unwrap();
    let t = ion.t;
    let others: Vec<&(String, (i64, i64))> =
        els.iter().filter(|(s, _)| s != "C" && s != "H").collect();
    let masses: Vec<f64> = others.iter().map(|(s, _)| sym_mass(s)).collect();
    let ranges: Vec<(i64, i64)> = others.iter().map(|(_, r)| *r).collect();
    let no = others.len();
    let mut syms: Vec<String> = Vec::with_capacity(2 + no);
    syms.push("C".into());
    syms.push("H".into());
    syms.extend(others.iter().map(|(s, _)| s.clone()));
    let added: Vec<i64> = syms
        .iter()
        .map(|k| ion.add.iter().find(|(e, _)| e == k).map_or(0, |(_, n)| *n))
        .collect();
    let mut filter = Filter::new(o, ion, &syms, &added, par);
    let mut scratch = vec![0i64; 2 + no];
    let (mut xs, mut cands): (Vec<i64>, Vec<Cand>) = (vec![], vec![]);
    grid::hits_each(
        &grid::Walk {
            t,
            tol_da: ion.tol_da,
            mh,
            c: get("C").unwrap_or((0, (t / 12.0).floor() as i64)),
            h: get("H").unwrap_or((0, ((t / mh).floor() as i64).saturating_add(1))),
            ranges: &ranges,
            masses: &masses,
        },
        !o.uncut,
        |cm, h, e, cur| {
            scratch[0] = cm;
            scratch[1] = h;
            scratch[2..].copy_from_slice(cur);
            if let Some((r_db, failed)) = filter.keep(&scratch) {
                let at = xs.len();
                xs.extend_from_slice(&scratch);
                cands.push(Cand {
                    at,
                    e,
                    r_db,
                    failed,
                });
            }
        },
    );
    drop(filter);
    let row = |c: &Cand| row(&xs, 2 + no, c);
    // np.unique(axis=0): rows in lexicographic order, the first of equal rows kept
    crate::sortc::slice_by(&mut cands, |p, q| row(p).cmp(row(q)));
    cands.dedup_by(|b, a| row(a) == row(b));
    // np.lexsort((nfail, |E|)): by |E|, then by the rules broken; stable
    crate::sortc::slice_by(&mut cands, |p, q| {
        p.e.abs()
            .total_cmp(&q.e.abs())
            .then(p.failed.count_ones().cmp(&q.failed.count_ones()))
    });
    Found {
        syms,
        added,
        cands,
        xs,
    }
}
