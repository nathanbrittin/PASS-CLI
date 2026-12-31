//! The rules of `fragrules/1` evaluated on the graph `msn-graph/1` (by the formula alone, or with the products the structure expects): which rule
//! explains the loss of an arc, the even-electron check, the trap cut-off, composite and stepped losses, `after` chains. Evidence with its reason and source, never a verdict.
//! Used by `graph_json` (so by the `.wasm` module and the command line) when the option `rules` is on.

use super::candidates::{atom, Elementi};
use super::formulas::addotto;
use super::rules::{table, Activation, Globali, Rule, Table, Tipo};
use super::{Graph, Options};
use crate::elements::{fmt, mass, parse_formula, ELECTRON};

/// Version of the key `rules`.
pub const VERSION: u32 = 1;
/// The fragments of a trap CID are stable above q / this factor of the precursor m/z (the Mathieu limit of the stable ions).
const Q_LIMIT: f64 = 0.908;

/// The parameters of the rules: the q of the trap cut-off and the tolerance of a loss against a rule, in mDa.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RuleParams {
    pub cutoff_q: f64,
    pub toll_mda: f64,
}

impl Default for RuleParams {
    fn default() -> Self {
        let g: &Globali = &table().globali;
        RuleParams {
            cutoff_q: g.trap_cutoff_q,
            toll_mda: g.loss_tolerance_mda,
        }
    }
}

/// A rule that explains the loss of an arc.
#[derive(Debug, Clone, PartialEq)]
pub struct Applicata {
    pub id: &'static str,
    pub formula: String,
    pub massa: f64,
    /// Observed Δ m/z minus the exact mass of the rule, in mDa.
    pub mda_error: f64,
    pub radical: bool,
    pub priorita: u8,
    pub energy: &'static str,
    pub perche: &'static str,
    pub refs: Vec<&'static str>,
}

/// The evaluation of one arc, in the order of `g.edges`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct EdgeVal {
    pub rules: Vec<Applicata>,
    /// Two rules whose losses add up to this one (beam-type activation, the intermediate step is not observed): their ids.
    pub composta: Vec<(&'static str, &'static str)>,
    /// A spectrum of the arc is a sum of energies: no breakdown curve is read from it.
    pub stepped: bool,
    /// `warn.msngrafo.*` keys of the arc.
    pub warnings: Vec<&'static str>,
}

/// A rule whose product would fall below the trap cut-off of the spectrum of node `node`: it cannot be observed there.
#[derive(Debug, Clone, PartialEq)]
pub struct Unobservable {
    pub node: usize,
    pub rule: &'static str,
    pub mz: f64,
    pub threshold: f64,
}

/// A rule of kind `ion` that a node of the graph matches by m/z.
#[derive(Debug, Clone, PartialEq)]
pub struct RuleIon {
    pub node: usize,
    pub regola: &'static str,
    pub errore_mda: f64,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Evaluation {
    pub addotto: Option<&'static str>,
    pub edges: Vec<EdgeVal>,
    pub ions: Vec<RuleIon>,
    pub non_osservabili: Vec<Unobservable>,
    pub explained: usize,
    pub without_rule: usize,
    /// Share of the intensity of the arcs (their most intense observation) that a rule explains.
    pub explained_intensity: f64,
}

/// The adduct of the ion of the root as typed; `None` for the ion itself or when the options give no formula.
pub(super) fn root_adduct(o: &Options, pol: i8) -> Option<&'static str> {
    addotto(o.formula.as_deref()?, pol)
}

/// What a rule expects of the structure of the user: the product it gives (a neutral loss, or an ion when `ione`) with its formula. The structure
/// side computes them (`mzlab_feat::chem::rules::attese`); the core only matches them against the graph.
#[derive(Debug, Clone, PartialEq)]
pub struct Expectation {
    pub rule: String,
    pub formula: String,
    pub ione: bool,
}

/// A rule with the formula of its product (the table's own, or the one the structure gave) and the mass of that formula.
struct Cand {
    r: &'static Rule,
    formula: String,
    massa: f64,
}

/// The parameters and inputs every evaluation of an arc needs.
struct Ctx<'a> {
    t: &'static Table,
    g: &'a Graph,
    add: Option<&'a str>,
    p: &'a RuleParams,
    attese: &'a [Expectation],
}

fn cand(r: &'static Rule, formula: &str) -> Option<Cand> {
    let f = parse_formula(formula).ok()?;
    Some(Cand {
        r,
        formula: fmt(&f),
        massa: mass(&f),
    })
}

/// The rules of the polarity and of the adduct (`radice`: the ion is the one of the root) whose product is a loss or an ion (`tipo`): those the
/// formula alone decides (with the formula of the table) and those the structure expects (`attese`, with the formula it gave).
fn applicabili(c: &Ctx, pol: i8, root: bool, tipo: Tipo) -> Vec<Cand> {
    let ok = |r: &Rule| {
        (r.polarita == 0 || r.polarita == pol)
            && (r.ions.is_empty() || (root && c.add.is_some_and(|a| r.ions.iter().any(|i| i == a))))
    };
    let mut v: Vec<Cand> =
        c.t.rules
            .iter()
            .filter(|r| r.tipo == tipo && !r.structure_law() && ok(r))
            .filter_map(|r| cand(r, &r.formula))
            .collect();
    for a in c.attese.iter().filter(|a| a.ione == (tipo == Tipo::Ion)) {
        if let Some(r) = c.t.rules.iter().find(|r| r.id == a.rule).filter(|r| ok(r)) {
            v.extend(cand(r, &a.formula));
        }
    }
    v
}

/// The loss vectors (in the elements of `e`) of the loss rules that hold from an ion of the root or of a fragment: the evidence `regola` of
/// a candidate formula.
pub(super) fn loss_vectors(
    e: &Elementi,
    pol: i8,
    addotto: Option<&str>,
    root: bool,
) -> Vec<Vec<u32>> {
    table()
        .rules
        .iter()
        .filter(|r| {
            r.tipo == Tipo::Loss
                && r.formula_only()
                && (r.polarita == 0 || r.polarita == pol)
                && (r.ions.is_empty()
                    || (root && addotto.is_some_and(|a| r.ions.iter().any(|i| i == a))))
        })
        .filter_map(|r| e.conta(&parse_formula(&r.formula).ok()?))
        .collect()
}

fn attivazioni(g: &Graph, i: usize) -> Vec<Activation> {
    let mut v: Vec<Activation> = g.edges[i]
        .misure
        .iter()
        .map(|m| activation_type(&m.att))
        .collect();
    v.dedup();
    v
}

/// `CID` is the trap type (cut-off), anything else (`HCD`, ...) the beam type.
fn activation_type(att: &str) -> Activation {
    if att.eq_ignore_ascii_case("CID") {
        Activation::CidTrap
    } else {
        Activation::Beam
    }
}

fn compatible(r: &Rule, att: &[Activation]) -> bool {
    r.activation == Activation::Both || att.is_empty() || att.contains(&r.activation)
}

/// A neutral loss with an odd number of electrons.
pub(super) fn radicale(formula: &str) -> bool {
    let Ok(f) = parse_formula(formula) else {
        return false;
    };
    let z: u64 = f.iter().map(|(e, n)| u64::from(atom(e).0) * n).sum();
    z % 2 == 1
}

fn applicata(c: &Cand, delta: f64) -> Applicata {
    let r = c.r;
    Applicata {
        id: &r.id,
        formula: c.formula.clone(),
        massa: c.massa,
        mda_error: (delta - c.massa) * 1000.0,
        radical: r.radicale || radicale(&c.formula),
        priorita: r.priorita,
        energy: &r.energia,
        perche: &r.perche,
        refs: r.refs.iter().map(|x| x.key.as_str()).collect(),
    }
}

/// The loss of the arc `i` matches the rule: the same formula when the arc has one, else the same mass within the tolerance.
fn coincide(g: &Graph, i: usize, c: &Cand, toll: f64) -> bool {
    let a = &g.edges[i];
    match &a.formula {
        Some((f, _)) => parse_formula(f).is_ok_and(|p| fmt(&p) == c.formula),
        None => (a.perdita - c.massa).abs() <= toll / 1000.0,
    }
}

/// The rule `r` follows another: it holds only when an arc into the precursor of arc `i` is explained by a rule of its `after`.
fn after(c: &Ctx, prev: Option<&[EdgeVal]>, i: usize, r: &Rule) -> bool {
    r.after.is_empty()
        || prev.is_some_and(|pv| {
            c.g.edges.iter().enumerate().any(|(j, x)| {
                x.to == c.g.edges[i].from
                    && pv[j]
                        .rules
                        .iter()
                        .any(|y| r.after.iter().any(|id| id == y.id))
            })
        })
}

fn score_edge(c: &Ctx, i: usize, prev: Option<&[EdgeVal]>) -> EdgeVal {
    let (g, glob) = (c.g, &c.t.globali);
    let a = &g.edges[i];
    let att = attivazioni(g, i);
    let root = g.radici.contains(&a.from);
    let regole: Vec<Applicata> = applicabili(c, g.polarita, root, Tipo::Loss)
        .iter()
        .filter(|x| {
            compatible(x.r, &att) && after(c, prev, i, x.r) && coincide(g, i, x, c.p.toll_mda)
        })
        .map(|x| applicata(x, a.perdita))
        .collect();
    let beam = att.contains(&Activation::Beam);
    let composta = if regole.is_empty() && glob.beam_composite && beam {
        composte(c, i, root)
    } else {
        vec![]
    };
    let mut avvisi = vec![];
    let from_even = g.nodes[a.from]
        .formula
        .as_ref()
        .and_then(|f| {
            f.candidates
                .iter()
                .find(|c| Some(&c.formula) == f.choice.as_ref())
        })
        .is_some_and(|c| c.even);
    let formula = a.formula.as_ref().map(|(f, _)| f.as_str());
    if glob.even_electron
        && from_even
        && formula.is_some_and(radicale)
        && !regole.iter().any(|r| r.radical)
    {
        avvisi.push("warn.msngrafo.radicalLoss");
    }
    EdgeVal {
        rules: regole,
        composta,
        stepped: glob.stepped_sum && a.misure.iter().any(|m| m.ce.is_nan()),
        warnings: avvisi,
    }
}

/// The pairs of loss rules (the second one on the product) whose masses add up to the loss of the arc.
fn composte(c: &Ctx, i: usize, root: bool) -> Vec<(&'static str, &'static str)> {
    let att = [Activation::Beam];
    let semplici = |radice: bool| -> Vec<Cand> {
        applicabili(c, c.g.polarita, radice, Tipo::Loss)
            .into_iter()
            .filter(|x| compatible(x.r, &att) && x.r.after.is_empty())
            .collect()
    };
    let (firsts, seconds) = (semplici(root), semplici(false));
    let mut v = vec![];
    for r1 in &firsts {
        for r2 in &seconds {
            if (c.g.edges[i].perdita - r1.massa - r2.massa).abs() <= c.p.toll_mda / 1000.0 {
                v.push((&r1.r.id[..], &r2.r.id[..]));
            }
        }
    }
    v
}

/// The product of every loss rule from each precursor of a trap CID spectrum below `q / 0.908` of its m/z: not observable there.
fn below_threshold(c: &Ctx) -> Vec<Unobservable> {
    let g = c.g;
    let mut v: Vec<Unobservable> = vec![];
    for s in g
        .spettri
        .iter()
        .filter(|s| activation_type(&s.att) == Activation::CidTrap)
    {
        let Some(n) = s.precursore else { continue };
        let mz = g.nodes[n].mz;
        let soglia = c.p.cutoff_q / Q_LIMIT * mz;
        for r in applicabili(c, g.polarita, g.radici.contains(&n), Tipo::Loss)
            .iter()
            .filter(|x| x.r.activation != Activation::Beam && x.r.after.is_empty())
        {
            let product = mz - r.massa;
            if product < soglia && !v.iter().any(|x| x.node == n && x.rule == r.r.id) {
                v.push(Unobservable {
                    node: n,
                    rule: &r.r.id,
                    mz: product,
                    threshold: soglia,
                });
            }
        }
    }
    v
}

/// The nodes that are the ion of an `ion` rule (a sodium adduct that leaves as Na+, a tropylium or an acylium of the structure).
fn rule_ions(c: &Ctx) -> Vec<RuleIon> {
    let g = c.g;
    let mut v = vec![];
    if g.radici.is_empty() {
        return v;
    }
    for r in applicabili(c, g.polarita, true, Tipo::Ion) {
        let mz = r.massa - g.polarita as f64 * ELECTRON;
        for (n, x) in g.nodes.iter().enumerate() {
            let giu = (x.mz - mz) * 1000.0;
            let gia = v
                .iter()
                .any(|y: &RuleIon| y.node == n && y.regola == r.r.id);
            if giu.abs() <= c.p.toll_mda && !gia {
                v.push(RuleIon {
                    node: n,
                    regola: &r.r.id,
                    errore_mda: giu,
                });
            }
        }
    }
    v
}

/// The rules of the table on the graph; the arcs are in the order of `g.edges`.
pub fn valuta(g: &Graph, o: &Options, p: &RuleParams) -> Evaluation {
    evaluate_with(table(), g, o, p)
}

/// `valuta` with another table (the tests read one of their own).
pub(super) fn evaluate_with(
    t: &'static Table,
    g: &Graph,
    o: &Options,
    p: &RuleParams,
) -> Evaluation {
    let add = root_adduct(o, g.polarita);
    let c = Ctx {
        t,
        g,
        add,
        p,
        attese: &o.attese,
    };
    // a second pass lets a rule that follows another (`after`) see the arcs the first one explained
    let mut arcs: Vec<EdgeVal> = (0..g.edges.len())
        .map(|i| score_edge(&c, i, None))
        .collect();
    arcs = (0..g.edges.len())
        .map(|i| score_edge(&c, i, Some(&arcs)))
        .collect();
    let forza = |i: usize| g.edges[i].misure.iter().map(|m| m.rel).fold(0.0, f64::max);
    let (mut whole, mut spiegata) = (0.0, 0.0);
    let mut spiegati = 0;
    for (i, a) in arcs.iter().enumerate() {
        whole += forza(i);
        if !a.rules.is_empty() || !a.composta.is_empty() {
            spiegati += 1;
            spiegata += forza(i);
        }
    }
    for (i, a) in arcs.iter_mut().enumerate() {
        let node_threshold = |n: usize| {
            g.spettri.iter().any(|s| {
                s.precursore == Some(g.edges[i].from)
                    && activation_type(&s.att) == Activation::CidTrap
                    && g.nodes[n].mz < p.cutoff_q / Q_LIMIT * g.nodes[g.edges[i].from].mz
            })
        };
        if node_threshold(g.edges[i].to) {
            a.warnings.push("warn.msngrafo.belowCutoff");
        }
    }
    Evaluation {
        addotto: add,
        without_rule: arcs.len() - spiegati,
        explained: spiegati,
        explained_intensity: if whole > 0.0 { spiegata / whole } else { 0.0 },
        ions: rule_ions(&c),
        non_osservabili: below_threshold(&c),
        edges: arcs,
    }
}
