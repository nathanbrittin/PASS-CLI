//! The fragmentation graph of an MSn infusion (`msn-graph/1`, `docs/agenti/msn-graph.md`): the nodes of the precursor tree (`msntree_build`) and
//! their consensus spectra become ONE graph of ions, a node per ion seen at any level, energy or path, an arc per precursor → fragment
//! observed in the spectrum of that precursor, with the neutral loss. A DAG ordered by m/z, never a verdict: with the formula of the ion
//! of the root given by the user, each fragment gets the sub-formulas within the window of ppm (`formule`), and the others leave the graph.

mod annotate;
mod breaks;
mod candidates;
mod export;
mod formulas;
mod from_peaks;
mod interpret;
mod json;
mod layout;
mod layout_radial;
mod lib_export;
mod library;
mod loss_groups;
mod merge;
mod read;
mod root;
mod route;
mod rules;
mod rules_evaluate;
mod rules_json;
mod search;
mod search_step;
mod structures;
mod tables;
mod view;

pub use breaks::{
    breaks_json, with_breaks, Breaks, EdgeBreak, Hypothesis, NodeBreak, SpectrumBreak,
};
pub use export::{esporta, from_export_request, Format};
pub use formulas::{ion_is_valid, named_adduct, with_adduct};
pub use from_peaks::graph_from_peaks;
pub use interpret::{
    interpreta, interpretation_json, known_losses, with_interpretation, EdgeInterp, EdgeLoss,
    KnownLoss, PPM as PPM_PERDITA,
};
pub use json::json;
pub use lib_export::{export_text, Format as LibFormato};
pub use library::aggiungi;
pub use loss_groups::with_loss_groups;
pub use read::{read, ReadDone};
pub use root::{root_candidates, RootCandidate};
pub use route::{from_request, graph_json, graph_json_with_tree};
pub use rules::{
    read_table, table as tabella_regole, Activation, DirectFragment, Rule, Table, Tipo,
};
pub use rules_evaluate::{valuta as valuta_regole, Evaluation, Expectation, RuleParams};
pub use rules_json::{rules_json, with_rules};
pub use search::{cerca, options_from_request as opzioni_cerca, Options as OpzioniCerca};
pub use search_step::{step_search, STEP_TOL_DA};
pub use structures::{
    structures_json, with_all_structures, with_structures, Cut, ExplainedPeak, StructureCandidate,
    Structures, StructuresInput,
};
pub use tables::{library_text, table_text};
pub use view::completa;

use crate::error::{Error, Result};
use crate::json::Value;
use crate::msntree_build::Tree;

/// The newest `msn-graph/N` this engine reads.
pub const MAX_VERSION: u32 = 1;

/// The version of the graph `v`: 1. A newer one is `error.newerFormat {kind: msn graph, version}` (opened by a newer program, never rewritten),
/// anything else `err.msngrafo.badGraph`.
pub fn version(v: &Value) -> Result<u32> {
    let f = v.get("schema").and_then(Value::str).unwrap_or_default();
    let n: u32 = f
        .strip_prefix("msn-graph/")
        .and_then(|n| n.parse().ok())
        .filter(|n| *n >= 1)
        .ok_or_else(|| Error::new("err.msngrafo.badGraph"))?;
    if n > MAX_VERSION {
        return Err(Error::new("error.newerFormat")
            .with("kind", "msn-graph")
            .with("version", n));
    }
    Ok(n)
}

/// The options of the graph; every one but `budget` is written in the JSON so that a graph can be rebuilt.
#[derive(Debug, Clone, PartialEq)]
pub struct Options {
    /// Tolerance of the merging of the peaks, in ppm of the m/z.
    pub ppm: f64,
    /// The smallest tolerance in Da (low m/z, where a few ppm are less than the scatter of the peaks).
    pub da_min: f64,
    /// Peaks below this % of the base peak of their spectrum stay out of the graph.
    pub min_rel: f64,
    /// At most this many peaks per spectrum (the most intense).
    pub max_picchi: usize,
    /// `false`: the M+1 peaks of the fragments are left out (counted); `true`: nodes with `isotopo_di`.
    pub isotopi: bool,
    /// Only the spectra whose last stage has this activation (`cid`, `hcd`, ...; case ignored); `None` = all.
    pub activation: Option<String>,
    /// The ion of the root as typed (`C8H11N4O2+`, `C8H10N4O2+H`, `C8H10N4O2 [M+H]+`); `None` = masses only.
    pub formula: Option<String>,
    /// The structure of the molecule, only written back in the JSON (the page draws the fragments on it).
    pub smiles: Option<String>,
    /// The 2D structure of the molecule as a molfile, only written back in the JSON (the drawings of the root and of the fragments start from it).
    pub molfile: Option<String>,
    /// A sub-formula is a candidate of a fragment within this many ppm of its m/z.
    pub ppm_formula: f64,
    /// Below this m/z the window may widen to `ppm_basso`, for a candidate with at least `prove_min` evidences.
    pub mz_low: f64,
    pub ppm_low: f64,
    pub evidence_min: usize,
    /// Formulas chosen by the user among the candidates: (m/z of the node, formula of the ion).
    pub choices: Vec<(f64, String)>,
    /// The rules of `fragrules/1` (key `rules` and the evidence `regola` of the candidates); `None` = off.
    pub regole: Option<RuleParams>,
    /// What the structure of the user expects of the rules (`mzlab_feat::chem::rules::attese`); empty = no structure given.
    pub attese: Vec<Expectation>,
    /// Bytes the spectra of one consensus may hold while they are read (`read`); over it the graph ends in `error.memoryBudget` (phase `msnGraph`),
    /// never in a trap. `usize::MAX`: no limit. Not in the JSON: the same graph whatever the budget it fits in.
    pub budget: usize,
    /// Keep the acquisition tree, the scan table and the index identity in `Graph::kept`, for the opt-in key `loss_groups`. Not in the JSON.
    pub retain_source: bool,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            ppm: 5.0,
            da_min: 0.002,
            min_rel: 2.0,
            max_picchi: 120,
            isotopi: false,
            activation: None,
            formula: None,
            smiles: None,
            molfile: None,
            ppm_formula: 10.0,
            mz_low: 150.0,
            ppm_low: 20.0,
            evidence_min: 1,
            choices: vec![],
            regole: None,
            attese: vec![],
            budget: usize::MAX,
            retain_source: false,
        }
    }
}

impl Options {
    /// The tolerance in Da at this m/z.
    pub fn tol(&self, mz: f64) -> f64 {
        (self.ppm * mz * 1e-6).max(self.da_min)
    }
}

/// A consensus spectrum (any intensity scale: the graph uses % of its base peak).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Spettro {
    pub mz: Vec<f64>,
    pub rel: Vec<f64>,
}

/// What the graph is made of: the tree of the precursors, the consensus of its MS1 (the root ions) and of each of its nodes, in the order
/// of `tree.nodes`.
pub struct Input<'a> {
    pub tree: &'a Tree,
    pub ms1: Option<&'a Spettro>,
    pub spettri: &'a [Spettro],
    /// Width of the isolation window (Da) of each node of the tree, `None` when the file does not say; an empty slice = none known.
    pub widths: &'a [Option<f64>],
    /// 1 or -1 (written as it is).
    pub polarita: i8,
}

/// One spectrum in which an arc is seen: the node of the tree that gave it.
#[derive(Debug, Clone, PartialEq)]
pub struct Measure {
    /// `Nodo::id` of the tree (the filter `msn:<id>` of the routes).
    pub tree: String,
    /// MS level of the spectrum.
    pub level: u8,
    pub att: String,
    /// `NaN` when the energies are merged in the tree.
    pub ce: f64,
    pub n_scans: usize,
    /// % of the base peak of that spectrum (0 for an isolated precursor not found there).
    pub rel: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Edge {
    pub from: usize,
    pub to: usize,
    /// m/z of `from` minus m/z of `to`.
    pub perdita: f64,
    /// Known neutral losses within the tolerance (formulas, «compatible with», never assigned).
    pub compatibili: Vec<&'static str>,
    /// The loss between the chosen formulas of the two nodes and its error in ppm of the m/z of `from`, when both have one.
    pub formula: Option<(String, f64)>,
    /// The arc is a step of a path that was isolated (`to` is the precursor of a child of the spectrum).
    pub isolamento: bool,
    pub misure: Vec<Measure>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct GNode {
    /// Intensity-weighted mean of the peaks (the precursors when it is only isolated, never seen above `min_rel`).
    pub mz: f64,
    /// Largest distance of an observation from `mz`, in ppm.
    pub dev_ppm: f64,
    /// MS level of the first spectrum in which it is seen (1 = a root ion of the MS1).
    pub level: u8,
    /// The nodes of the tree whose precursor it is (sorted); empty = only observed.
    pub tree: Vec<String>,
    /// Number of spectra with the peak.
    pub observations: usize,
    pub rel_max: f64,
    pub isotope_of: Option<usize>,
    /// The M+1 of its most intense observation, % of it.
    pub m1: Option<f64>,
    /// Its own isolation window (Da), when it is isolated and the file says.
    pub width: Option<f64>,
    /// The narrowest window on the path to the spectrum of its most intense observation: below `NARROW` its M+1 is not expected there.
    pub upstream: Option<f64>,
    /// With a formula: the peaks of its spectra that no sub-formula explains (their nodes left the graph).
    pub unexplained: Option<Unexplained>,
    /// Column and row of the drawing.
    pub pos: (usize, usize),
    pub formula: Option<NodeFormula>,
}

/// The unexplained peaks of the spectra of a node: how many, and the 3 most intense (m/z, % of the base peak).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Unexplained {
    pub n: usize,
    pub peaks: Vec<(f64, f64)>,
}

/// One spectrum of the tree as the graph uses it: its peaks (after `min_rel`, `max_picchi`, heavy and isotope peaks) and the node of each,
/// `None` when it left the graph (no sub-formula of the root): the clean spectrum is the peaks with a node.
#[derive(Debug, Clone, PartialEq)]
pub struct SpettroG {
    /// `Nodo::id` of the tree.
    pub tree: String,
    pub level: u8,
    pub att: String,
    pub ce: f64,
    /// The node of its precursor.
    pub precursore: Option<usize>,
    pub width: Option<f64>,
    /// (m/z in this spectrum, % of its base peak, node).
    pub picchi: Vec<(f64, f64, Option<usize>)>,
}

/// A window narrower than this does not take the M+1 of a singly charged ion (±1.00336 Da around its centre).
pub const NARROW: f64 = 2.0 * crate::elements::C13_STEP;

/// A sub-formula of the ion of the root that explains a node.
#[derive(Debug, Clone, PartialEq)]
pub struct Candidate {
    pub formula: String,
    pub theoretical_mz: f64,
    /// Error of the m/z of the node from `mz_teorico`.
    pub ppm: f64,
    pub dbe: f64,
    pub even: bool,
    /// The window it is in: `ppm_formula`, or `ppm_basso` with its evidences.
    pub window: f64,
    /// `perdita`, `isotopi`, `msn`: why a candidate of the wide window counts.
    pub prove: Vec<&'static str>,
}

/// The formulas of a node: the candidates, never a proposal; a choice only when there is one candidate or the user made it.
#[derive(Debug, Clone, PartialEq)]
pub struct NodeFormula {
    /// By |ppm|, then Hill order.
    pub candidates: Vec<Candidate>,
    pub choice: Option<String>,
    /// `radice`, `unica` or `utente` (with a choice).
    pub provenance: Option<&'static str>,
}

/// The ion of the root: its formula, and how far the node of the graph is from it.
#[derive(Debug, Clone, PartialEq)]
pub struct Ione {
    pub formula: String,
    pub theoretical_mz: f64,
    pub mz_observed: f64,
    pub ppm: f64,
}

/// A note on one node of the tree (`warn.msngrafo.*`).
#[derive(Debug, Clone, PartialEq)]
pub struct Warning {
    pub key: &'static str,
    /// Node of the tree (empty when the note is about the graph).
    pub tree: String,
    /// Node of the graph the note is about.
    pub node: Option<usize>,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Counts {
    pub pesanti: usize,
    pub isotopi: usize,
    pub deboli: usize,
    /// Nodes with no sub-formula of the root in their window (only with a formula).
    pub formula: usize,
}

/// The graph: nodes in the order (level, m/z), arcs in the order (from, to).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Graph {
    pub nodes: Vec<GNode>,
    pub edges: Vec<Edge>,
    pub radici: Vec<usize>,
    pub polarita: i8,
    pub scartati: Counts,
    pub avvisi: Vec<Warning>,
    pub ione: Option<Ione>,
    /// Formulas for the root when the options gave none.
    pub candidati_radice: Vec<RootCandidate>,
    pub spettri: Vec<SpettroG>,
    /// What the opt-in key `loss_groups` checks the arcs against; `None` unless `Options::retain_source` asked for it.
    pub kept: Option<Box<Kept>>,
}

/// The acquisition behind a graph: its tree, the scan table the tree indexes and the SHA-256 of the `.mzidx` they came from.
#[derive(Debug, Clone)]
pub struct Kept {
    pub tree: Tree,
    /// One entry per scan of the table, in its order.
    pub scans: Vec<ScanFacts>,
    pub sha256_idx: String,
}

/// The three facts of a scan the checks of a loss path need (the table itself is not kept: a row holds text and paths).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ScanFacts {
    pub level: u8,
    pub polarity: i8,
    pub charge: Option<i64>,
}

impl From<&crate::idxread::Scan> for ScanFacts {
    fn from(s: &crate::idxread::Scan) -> Self {
        ScanFacts {
            level: s.level,
            polarity: s.polarity,
            charge: s.charge,
        }
    }
}

/// Two kept sources are the same when they are the same index and the same tree.
impl PartialEq for Kept {
    fn eq(&self, other: &Self) -> bool {
        self.sha256_idx == other.sha256_idx && self.tree == other.tree
    }
}

/// Losses a chemist expects in ESI CID/HCD, even-electron first; matched by mass only.
pub(crate) const LOSSES: [(&str, f64); 16] = [
    ("H2", 2.01565),
    ("CH4", 16.0313),
    ("NH3", 17.02655),
    ("H2O", 18.010565),
    ("HCN", 27.010899),
    ("CO", 27.994915),
    ("C2H4", 28.0313),
    ("CH2O", 30.010565),
    ("CH5N", 31.042199),
    ("CH4O", 32.026215),
    ("H2S", 33.987721),
    ("C2H2O", 42.010565),
    ("C3H6", 42.04695),
    ("CO2", 43.989829),
    ("CH2O2", 46.005479),
    ("SO2", 63.961901),
];

/// The graph of the tree and its spectra (`spettri[i]` = consensus of `tree.nodes[i]`).
pub fn build(ing: &Input, o: &Options) -> Graph {
    let mut g = merge::merge(ing, o);
    formulas::assign(&mut g, o);
    g.candidati_radice = root_candidates(&g, o);
    layout::posa(&mut g);
    g
}

#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_decoys;
#[cfg(test)]
mod tests_formulas;
#[cfg(test)]
mod tests_interpret;
#[cfg(test)]
mod tests_rules;
#[cfg(test)]
mod tests_rules_structure;
#[cfg(test)]
mod tests_search;
#[cfg(test)]
mod tests_selection;
#[cfg(test)]
mod tests_view;

#[cfg(test)]
mod tests_loss_hints;
