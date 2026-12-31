//! The precursor part of the header of an MSn spectrum: what the scan table keeps of its parent, its window and its path.

use super::*;

/// What the precursor elements of an MSn header say of the immediate precursor.
#[derive(Default)]
pub(super) struct Msn {
    pub(super) prec: Option<f64>,
    pub(super) iso: Option<(f64, f64)>,
    pub(super) act: Option<String>,
    pub(super) pint: Option<f64>,
    pub(super) path: Option<Vec<(f64, String, f64)>>,
    pub(super) ce: Option<f64>,
    pub(super) charge: Option<i64>,
    pub(super) precs: Vec<Prec>,
}

impl Rows {
    /// The precursor part of the header of an MSn spectrum.
    pub(super) fn msn(&mut self, sh: &spechead::Head, level: u8, filt: &str) -> Msn {
        let mut m = Msn {
            path: filter_path(filt),
            ..Msn::default()
        };
        for st in &sh.precursors {
            let rf = st.refer.as_deref().map(|r| self.shared(&esc(r)));
            m.precs.push(precursor_of(st, rf));
        }
        if m.precs.is_empty() && (sh.terms.has("MS:1000744") || sh.terms.has("MS:1000827")) {
            // a selected ion or a target written outside a <precursor>
            m.precs.push(precursor_of(&Stage::loose(&sh.terms), None));
        }
        if m.precs.is_empty()
            && let Some(fixed) = sh.products.first()
            && kind_of(|a| sh.terms.has(a), filt) == Some("PREC")
        {
            // Q1 is scanned: the one mass the scan holds is the product Q3 stays on, and the table keeps it where other scans have their precursor
            m.precs.push(precursor_of(fixed, None));
        }
        if m.precs.is_empty() && matches!(kind_of(|a| sh.terms.has(a), filt), Some("NL" | "NG")) {
            // the loss of a `.wiff` and of its mzML; msconvert writes it as the selected ion, so it already stands here
            m.prec = sh
                .terms
                .user(crate::wiff::modes::LOSS_PARAM)
                .and_then(float);
        }
        // the parent of an MS3+ is its immediate precursor, not the first one listed (which may be the MS1)
        let mut immediate_ref = None;
        if let Some(e) = immediate(&m.precs, &m.path, level, &self.level_of) {
            immediate_ref = e.refer.clone().filter(|r| !r.is_empty());
            m.prec = e.selected.or(e.target);
            if let Some(t) = e.target.or(m.prec) {
                let lo = match (e.lo, e.target) {
                    (Some(lo), Some(tg)) => tg - lo,
                    _ => 0.5,
                };
                let hi = match (e.hi, e.target) {
                    (Some(hi), Some(tg)) => hi - tg,
                    _ => 0.5,
                };
                m.iso = Some((t - lo, t + hi));
            }
            m.act = e.act.map(String::from);
            m.pint = e.pint;
            m.ce = e.ce;
            m.charge = e.charge;
        }
        if m.act.is_none() {
            m.act = match &m.path {
                Some(p) => Some(p[p.len() - 1].1.clone()),
                None => activation_in_filter(filt),
            };
        }
        if m.path.is_none() && level > 2 {
            // an MS2 has its path in its precursor (`Scan::stages`): the table of a long run does not repeat it
            let apart = sh
                .terms
                .user(crate::wiff::modes::PARENT_PARAM)
                .and_then(float);
            m.path = stages::listed(&m.precs, apart, level, &self.level_of);
        }
        if let Some(r) = parent_ref(&m.precs, immediate_ref, level) {
            self.refs.push((self.rows.len(), r));
        }
        m
    }
}

/// The scan an MSn row points to as its parent: for MS3+ the ref of the immediate precursor, else (and for MS2) the first ref listed.
fn parent_ref(precs: &[Prec], immediate_ref: Option<Arc<str>>, level: u8) -> Option<Arc<str>> {
    immediate_ref.filter(|_| level > 2).or_else(|| {
        precs
            .iter()
            .find_map(|e| e.refer.clone().filter(|r| !r.is_empty()))
    })
}
