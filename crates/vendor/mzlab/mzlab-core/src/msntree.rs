//! Tree of the fragmentation paths of an MSn file (`mzlab/chem/msntree.py`): one node per path, its consensus spectrum, the exact precursor
//! read from the parent node and the formulas (a node is a sub-formula of its parent). Candidates, never a verdict.
//! The spectra come through a callback, so the same code serves the browser, the desktop app and the tests.

use crate::composition::{compose, Opts, Ranges};
use crate::elements::MASS;
use crate::error::{Error, Result};
use crate::json::{self, fmt_g, round, Out, Value};
use crate::msntree_build::{consensus, tree_of, Grouping, Node as TreeNode};

const MAX_SCANS: usize = 60;
const MAX_PEAKS: usize = 120;
const ROOT_ELEMENTS: [(&str, i64, i64); 5] = [
    ("C", 0, 60),
    ("H", 0, 120),
    ("N", 0, 10),
    ("O", 0, 12),
    ("S", 0, 3),
];
const ROOT_RULES: [&str; 6] = ["HC", "NC", "OC", "SC", "LEWIS", "SENIOR"];

/// What the tree needs of a scan: its place in the file, level, polarity and fragmentation path (m/z, activation, collision energy).
#[derive(Debug, Clone)]
pub struct TreeScan {
    pub index: usize,
    pub level: u8,
    pub polarity: i8,
    pub path: Vec<(f64, String, f64)>,
}

/// `([A-Z][a-z]?)(\d*)` found anywhere, counts added per element in the order of first appearance.
fn parse(f: &str) -> Ranges {
    let c: Vec<char> = f.chars().collect();
    let mut d: Vec<(String, (i64, i64))> = vec![];
    let mut i = 0;
    while i < c.len() {
        if c[i].is_ascii_uppercase() {
            let mut el = c[i].to_string();
            i += 1;
            if i < c.len() && c[i].is_ascii_lowercase() {
                el.push(c[i]);
                i += 1;
            }
            let a = i;
            while i < c.len() && c[i].is_ascii_digit() {
                i += 1;
            }
            let n: i64 = if i > a {
                c[a..i].iter().collect::<String>().parse().unwrap_or(1)
            } else {
                1
            };
            match d.iter_mut().find(|(e, _)| *e == el) {
                Some(x) => x.1 .1 += n,
                None => d.push((el, (0, n))),
            }
        } else {
            i += 1;
        }
    }
    d
}

/// `re.fullmatch(r"([A-Z][a-z]?\d*)+", f)`.
fn valid(f: &str) -> bool {
    let c: Vec<char> = f.chars().collect();
    let mut i = 0;
    let mut groups = 0;
    while i < c.len() {
        if !c[i].is_ascii_uppercase() {
            return false;
        }
        i += 1;
        if i < c.len() && c[i].is_ascii_lowercase() {
            i += 1;
        }
        while i < c.len() && c[i].is_ascii_digit() {
            i += 1;
        }
        groups += 1;
    }
    groups > 0
}

struct Consensus {
    mz: Vec<f64>,
    rel: Vec<f64>,
}

/// The best candidate for an exact m/z: (formula, error in ppm), or None when there is none or the request is not valid.
fn best(
    mz: f64,
    ion: &str,
    parent: Option<&str>,
    elements: &Ranges,
    ppm: f64,
    rules: &[&str],
) -> Option<(String, f64)> {
    let o = Opts {
        elements: Some(elements.clone()),
        ion,
        tol: ppm,
        rdb: (-0.5, 100.0),
        parent,
        rules: rules.iter().map(|s| s.to_string()).collect(),
        max_results: 1,
        ..Default::default()
    };
    let v = json::parse(compose(mz, &o).ok()?.as_bytes()).ok()?;
    let r = v.get("results")?.at(0)?;
    Some((
        r.get("formula")?.str()?.to_string(),
        r.get("delta_ppm")?.f64()?,
    ))
}

/// A peak of a node: m/z, percent of the highest, its sub-formula with the error in ppm, and whether it cannot come from the precursor.
type Peak = (f64, f64, Option<String>, Option<f64>, bool);

struct Node {
    parent: Option<usize>,
    path: Vec<(f64, String, f64)>,
    label: String,
    level: usize,
    scans: usize,
    prec: Option<f64>,
    formula: Option<String>,
    ppm: Option<f64>,
    n_peaks: usize,
    empty: bool,
    peaks: Vec<Peak>,
}

/// What the formulas of every node share: the ion, the formula the user gave and the tolerance.
struct Search<'a> {
    ion: &'static str,
    formula: Option<&'a str>,
    ppm: f64,
    root_elements: Ranges,
}

impl Search<'_> {
    /// The formula of a node at `prec`: a part of the formula of its parent (for a root, of the one given), or free within the root elements.
    fn node_formula(&self, prec: f64, parent: Option<&Node>) -> Option<(String, f64)> {
        let within = match parent {
            Some(n) => n.formula.as_deref(),
            None => self.formula,
        };
        match within {
            Some(f) => best(prec, self.ion, within, &parse(f), self.ppm, &[]),
            None => best(
                prec,
                self.ion,
                None,
                &self.root_elements,
                self.ppm,
                &ROOT_RULES,
            ),
        }
    }

    /// The `MAX_PEAKS` highest peaks of a consensus spectrum, by m/z, each with its sub-formula of `form`.
    fn peaks(&self, c: &Consensus, prec: Option<f64>, form: Option<&str>) -> Vec<Peak> {
        let mut top: Vec<usize> = (0..c.mz.len()).collect();
        crate::sortc::slice_by(&mut top, |&a, &b| c.rel[b].total_cmp(&c.rel[a]));
        top.truncate(MAX_PEAKS);
        crate::sortc::slice_by(&mut top, |&a, &b| c.mz[a].total_cmp(&c.mz[b]));
        let mx = if c.rel.is_empty() {
            1.0
        } else {
            c.rel.iter().copied().fold(f64::NEG_INFINITY, f64::max)
        };
        let peak = |j: usize| {
            let cand = form
                .filter(|_| c.rel[j] >= 0.02 * mx)
                .and_then(|f| best(c.mz[j], self.ion, Some(f), &parse(f), self.ppm, &[]));
            let heavy = prec.is_some_and(|p| c.mz[j] > p + 1.5);
            let contam = heavy || (form.is_some() && c.rel[j] >= 0.05 * mx && cand.is_none());
            let (formula, ppm) = cand.unzip();
            (
                round(c.mz[j], 5),
                round(c.rel[j] / mx * 100.0, 1),
                formula,
                ppm,
                contam,
            )
        };
        top.into_iter().map(peak).collect()
    }

    /// The formulas the root could have, when the user gave none.
    fn root_candidates(&self, prec: Option<f64>) -> Vec<String> {
        let Some(p) = prec.filter(|p| *p != 0.0 && self.formula.is_none()) else {
            return vec![];
        };
        let o = Opts {
            elements: Some(self.root_elements.clone()),
            ion: self.ion,
            tol: self.ppm,
            rdb: (-0.5, 100.0),
            rules: ROOT_RULES.iter().map(|s| s.to_string()).collect(),
            max_results: 8,
            ..Default::default()
        };
        let found = compose(p, &o)
            .ok()
            .and_then(|s| json::parse(s.as_bytes()).ok());
        let Some(v) = found else { return vec![] };
        let results = v.get("results").map(Value::arr).unwrap_or(&[]);
        results
            .iter()
            .filter_map(|r| r.get("formula")?.str().map(String::from))
            .collect()
    }
}

/// The exact precursor: the highest peak of the parent spectrum within 0.5 of the nominal m/z.
fn exact_precursor(c: &Consensus, nominal: f64) -> Option<f64> {
    let mut bi: Option<usize> = None;
    for (i, m) in c.mz.iter().enumerate() {
        if (m - nominal).abs() <= 0.5 && bi.is_none_or(|b| c.rel[i] > c.rel[b]) {
            bi = Some(i);
        }
    }
    bi.map(|i| c.mz[i])
}

fn known_formula(f: &str) -> bool {
    let known = |e: &str| MASS.iter().any(|(m, _)| *m == e);
    valid(f) && parse(f).iter().all(|(e, _)| known(e))
}

/// The node of the tree step `tn`: its precursor read in the consensus of the generation before, its formula inside the parent's, its annotated peaks.
fn node_of(
    search: &Search,
    tn: &TreeNode,
    path: &[(f64, String, f64)],
    c: &Consensus,
    source: Option<&Consensus>,
    parent: Option<&Node>,
) -> Node {
    let prec = source.and_then(|c| exact_precursor(c, tn.key.last().unwrap().0));
    let (form, form_ppm) = prec
        .filter(|p| *p != 0.0)
        .and_then(|p| search.node_formula(p, parent))
        .unzip();
    let peaks = search.peaks(c, prec, form.as_deref());
    let real = peaks
        .iter()
        .filter(|p| p.2.is_some() && p.1 >= 5.0 && prec.is_none_or(|pr| p.0 < pr - 0.5))
        .count();
    let label = path
        .iter()
        .map(|(m, a, ce)| format!("{}@{}{}", fmt_g(*m), a.to_lowercase(), fmt_g(*ce)))
        .collect::<Vec<_>>()
        .join(" > ");
    Node {
        parent: tn.parent,
        path: path.to_vec(),
        label,
        level: tn.key.len() + 1,
        scans: tn.scans.len(),
        prec: prec.map(|p| round(p, 5)),
        formula: form,
        ppm: form_ppm,
        n_peaks: c.mz.len(),
        empty: real < 2,
        peaks,
    }
}

fn write_tree(ion: &str, nodes: &[Node], given: bool, cands: &[String]) -> String {
    let mut o = Out::default();
    o.raw("{\"ion\":")
        .str(ion)
        .raw(",\"n_nodes\":")
        .int(nodes.len() as i64)
        .raw(",\"nodes\":[");
    for (i, n) in nodes.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" });
        write_node(&mut o, i, n);
    }
    o.raw("],\"formula_given\":")
        .raw(if given { "true" } else { "false" })
        .raw(",\"root_candidates\":[");
    for (i, c) in cands.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" }).str(c);
    }
    o.raw("]}");
    o.0
}

/// The tree as the JSON of `/api/msntree`. `scans` are all the scans of the file; `read(i)` gives the m/z and intensities of scan `i`.
pub fn msn_tree<F: FnMut(usize) -> Result<(Vec<f64>, Vec<f64>)>>(
    scans: &[TreeScan],
    mut read: F,
    formula: Option<&str>,
    ppm: f64,
) -> Result<String> {
    let formula = formula.filter(|f| !f.is_empty());
    if let Some(f) = formula.filter(|f| !known_formula(f)) {
        return Err(Error::new("err.tree.formula").with("formula", f));
    }
    // nodes and parents from the one builder of the tree (`msntree_build`): a node without the generation before hangs from the nearest ancestor
    let tree = tree_of(
        scans.iter().map(|s| (s.level, Some(&s.path[..]))),
        &Grouping::default(),
    );
    if tree.nodes.is_empty() {
        return Err(Error::new("err.tree.noPath"));
    }
    if tree.nodes.iter().all(|n| n.key.len() < 2) {
        return Err(Error::new("err.tree.needStages"));
    }
    if tree.nodes.len() > 400 {
        return Err(Error::new("err.tree.tooMany").with("n", tree.nodes.len()));
    }
    let pol = scans
        .iter()
        .map(|s| s.polarity)
        .find(|p| *p != 0)
        .unwrap_or(1);
    let search = Search {
        ion: if pol >= 0 { "[M]+" } else { "[M]-" },
        formula,
        ppm,
        root_elements: ROOT_ELEMENTS
            .iter()
            .map(|(s, a, b)| (s.to_string(), (*a, *b)))
            .collect(),
    };
    let mut cons_of = |idx: &[usize]| -> Result<Consensus> {
        let spectra = idx
            .iter()
            .take(MAX_SCANS)
            .map(|&i| read(scans[i].index))
            .collect::<Result<Vec<_>>>()?;
        let (mz, rel, _) = consensus(&spectra, 5.0, 0.5, 0.0);
        Ok(Consensus { mz, rel })
    };
    let mut cons: Vec<Consensus> = vec![];
    for n in &tree.nodes {
        cons.push(cons_of(&n.scans)?);
    }
    let ms1c = if tree.ms1.is_empty() {
        None
    } else {
        Some(cons_of(&tree.ms1)?)
    };
    let mut nodes: Vec<Node> = vec![];
    for (tn, c) in tree.nodes.iter().zip(&cons) {
        let source = match tn.parent {
            Some(q) => Some(&cons[q]),
            None => ms1c.as_ref(),
        };
        let parent = tn.parent.map(|q| &nodes[q]);
        let path = &scans[tn.scans[0]].path;
        nodes.push(node_of(&search, tn, path, c, source, parent));
    }
    let cands = search.root_candidates(nodes.first().and_then(|n| n.prec));
    Ok(write_tree(search.ion, &nodes, formula.is_some(), &cands))
}

fn write_node(o: &mut Out, i: usize, n: &Node) {
    o.raw("{\"id\":").int(i as i64).raw(",\"parent\":");
    match n.parent {
        Some(p) => o.int(p as i64),
        None => o.raw("null"),
    };
    o.raw(",\"path\":[");
    for (j, (m, a, ce)) in n.path.iter().enumerate() {
        o.raw(if j > 0 { "," } else { "" })
            .raw("[")
            .num(*m)
            .raw(",")
            .str(a)
            .raw(",")
            .num(*ce)
            .raw("]");
    }
    o.raw("],\"label\":")
        .str(&n.label)
        .raw(",\"level\":")
        .int(n.level as i64)
        .raw(",\"scans\":")
        .int(n.scans as i64)
        .raw(",\"prec\":")
        .opt(n.prec)
        .raw(",\"formula\":");
    match &n.formula {
        Some(f) => o.str(f),
        None => o.raw("null"),
    };
    o.raw(",\"ppm\":")
        .opt(n.ppm)
        .raw(",\"n_peaks\":")
        .int(n.n_peaks as i64)
        .raw(",\"empty\":")
        .raw(if n.empty { "true" } else { "false" })
        .raw(",\"peaks\":[");
    for (j, (m, r, f, p, c)) in n.peaks.iter().enumerate() {
        o.raw(if j > 0 { "," } else { "" })
            .raw("{\"mz\":")
            .num(*m)
            .raw(",\"rel\":")
            .num(*r)
            .raw(",\"formula\":");
        match f {
            Some(f) => o.str(f),
            None => o.raw("null"),
        };
        o.raw(",\"ppm\":")
            .opt(*p)
            .raw(",\"contam\":")
            .raw(if *c { "true" } else { "false" })
            .raw("}");
    }
    o.raw("]}");
}

#[cfg(test)]
mod dda_tests;
