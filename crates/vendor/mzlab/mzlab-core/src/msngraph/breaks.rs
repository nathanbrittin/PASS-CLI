//! The bond breaks of the structure of the user that explain the ions of an `msn-graph/1` (key `breaks`): per node the sets of atoms (one or
//! two bonds cut, a few hydrogens moved) whose m/z is the node's, per arc whether the child's set lies inside the parent's, per spectrum the
//! share of the intensity so explained. Hypotheses with their evidence, never an assignment. The calculation is `mzlab_feat::chem::breaks`
//! (it needs the structure); here the types and the JSON, used by `mzlab-cli msn graph --breaks` and the `.wasm` `msngrafo`.

use crate::json::{round, Out};

/// Version of the `breaks` key.
pub const VERSION: u32 = 1;

/// One set of atoms of the structure that gives the m/z of a node.
#[derive(Debug, Clone, PartialEq)]
pub struct Hypothesis {
    /// Indices of the bonds cut (empty = the whole molecule).
    pub bonds: Vec<usize>,
    /// Heavy atoms of the piece (0-based, as in the SMILES), ascending.
    pub piece: Vec<usize>,
    /// Neutral formula of the piece with the hydrogens of the cuts and of the transfer.
    pub formula: String,
    /// Hydrogens moved beyond the plain cleavage (−2..2); 0 = the plain one.
    pub h: i8,
    pub theoretical_mz: f64,
    pub ppm: f64,
}

/// The hypotheses of one node (at most `max_ipotesi` kept, `n` counts all).
#[derive(Debug, Clone, PartialEq)]
pub struct NodeBreak {
    pub node: usize,
    pub n: usize,
    pub ipotesi: Vec<Hypothesis>,
}

/// An arc and whether a hypothesis of its child lies inside a hypothesis of its parent.
#[derive(Debug, Clone, PartialEq)]
pub struct EdgeBreak {
    pub from: usize,
    pub a: usize,
    pub spiegato: bool,
}

/// The intensity of one spectrum (% of its base peak, summed) and the part of it on explained arcs.
#[derive(Debug, Clone, PartialEq)]
pub struct SpectrumBreak {
    pub tree: String,
    pub explained: f64,
    pub total: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Breaks {
    pub smiles: String,
    pub ppm: f64,
    pub h_max: u8,
    pub max_bonds: u8,
    pub atoms: usize,
    pub legami: usize,
    pub warnings: Vec<&'static str>,
    pub nodes: Vec<NodeBreak>,
    pub edges: Vec<EdgeBreak>,
    pub spettri: Vec<SpectrumBreak>,
}

impl Breaks {
    /// Arcs explained, arcs, and the explained share of the total intensity (%).
    pub fn counts(&self) -> (usize, usize, f64) {
        let sp = self.edges.iter().filter(|a| a.spiegato).count();
        let (s, t) = self
            .spettri
            .iter()
            .fold((0.0, 0.0), |(s, t), x| (s + x.explained, t + x.total));
        (
            sp,
            self.edges.len(),
            if t > 0.0 { 100.0 * s / t } else { 0.0 },
        )
    }
}

/// The value of the key `breaks` (see `docs/schemi/msn-graph-1.json`): keys in a fixed order, rounded numbers.
pub fn breaks_json(r: &Breaks) -> String {
    let (sp, tot, int) = r.counts();
    let mut o = Out::default();
    o.raw("{\"version\":")
        .int(VERSION as i64)
        .raw(",\"smiles\":")
        .str(&r.smiles)
        .raw(",\"ppm\":")
        .num(r.ppm)
        .raw(",\"h_max\":")
        .int(r.h_max as i64)
        .raw(",\"max_bonds\":")
        .int(r.max_bonds as i64)
        .raw(",\"atoms\":")
        .int(r.atoms as i64)
        .raw(",\"bonds\":")
        .int(r.legami as i64)
        .raw(",\"warnings\":[");
    for (i, a) in r.warnings.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" }).str(a);
    }
    o.raw("],\"counts\":{\"explained_edges\":")
        .int(sp as i64)
        .raw(",\"edges\":")
        .int(tot as i64)
        .raw(",\"explained_intensity\":")
        .num(crate::smallint::rounded_one(int))
        .raw("},\"nodes\":[");
    for (i, n) in r.nodes.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" })
            .raw("{\"node\":")
            .str(&format!("n{}", n.node))
            .raw(",\"n\":")
            .int(n.n as i64)
            .raw(",\"hypotheses\":[");
        for (k, h) in n.ipotesi.iter().enumerate() {
            o.raw(if k > 0 { "," } else { "" }).raw("{\"bonds\":");
            o.indices(&h.bonds);
            o.raw(",\"piece\":");
            o.indices(&h.piece);
            o.raw(",\"formula\":")
                .str(&h.formula)
                .raw(",\"h\":")
                .int(h.h as i64)
                .raw(",\"theoretical_mz\":")
                .num(round(h.theoretical_mz, 5))
                .raw(",\"ppm\":")
                .num(round(h.ppm, 2))
                .raw("}");
        }
        o.raw("]}");
    }
    o.raw("],\"edges\":[");
    for (i, a) in r.edges.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" })
            .raw("{\"from\":")
            .str(&format!("n{}", a.from))
            .raw(",\"to\":")
            .str(&format!("n{}", a.a))
            .raw(",\"explained\":")
            .raw(if a.spiegato { "true" } else { "false" })
            .raw("}");
    }
    o.raw("],\"spectra\":[");
    for (i, s) in r.spettri.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" })
            .raw("{\"tree\":")
            .str(&s.tree)
            .raw(",\"explained\":")
            .num(crate::smallint::rounded_one(s.explained))
            .raw(",\"total\":")
            .num(crate::smallint::rounded_one(s.total))
            .raw("}");
    }
    o.raw("]}");
    o.0
}

/// `grafo` (the text of an `msn-graph/1`) with the key `breaks` added at the end; the text of a graph without it does not change.
pub fn with_breaks(graph: &str, r: &Breaks) -> String {
    super::view::with_key(graph, "breaks", &breaks_json(r))
}
