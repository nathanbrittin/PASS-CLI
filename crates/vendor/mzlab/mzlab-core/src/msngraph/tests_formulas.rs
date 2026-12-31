use super::tests::{edge, find, graph_with, ion, shifted_graph, Strumento};
use super::*;

/// The fragments of the synthetic infusion (`tests::sintetico`) and their formulas.
const FRAGMENTS: [&str; 7] = [
    "C6H8N3O", "C5H8N3", "C5H6N3O", "C5H5N2O", "C4H7N2", "C3H5N2", "C2H4N",
];

fn con(formula: &str) -> Options {
    Options {
        formula: Some(formula.into()),
        ..Options::default()
    }
}

fn f(g: &Graph, i: usize) -> &NodeFormula {
    g.nodes[i].formula.as_ref().expect("a formula")
}

/// The node whose candidates include `formula` (the m/z may be shifted).
fn node(g: &Graph, formula: &str) -> Option<usize> {
    g.nodes.iter().position(|n| {
        n.formula
            .as_ref()
            .is_some_and(|x| x.candidates.iter().any(|c| c.formula == formula))
    })
}

fn keys(g: &Graph) -> Vec<(&str, Option<usize>)> {
    g.avvisi.iter().map(|a| (a.key, a.node)).collect()
}

fn root(g: &Graph) -> usize {
    g.nodes
        .iter()
        .position(|n| {
            n.formula
                .as_ref()
                .is_some_and(|x| x.provenance == Some("root"))
        })
        .unwrap()
}

#[test]
fn every_fragment_gets_its_sub_formula() {
    let o = Options {
        smiles: Some("CN1C=NC2=C1C(=O)N(C(=O)N2C)C".into()),
        ..con("C8H10N4O2+H")
    };
    let (g, j) = shifted_graph(&o, &[0, 1, 2, 3], false, 0.0);
    let ione = g.ione.as_ref().unwrap();
    assert_eq!(ione.formula, "C8H11N4O2");
    assert!(ione.ppm.abs() < 0.01);
    let r = f(&g, find(&g, "C8H11N4O2"));
    assert_eq!(
        (r.choice.as_deref(), r.provenance),
        (Some("C8H11N4O2"), Some("root"))
    );
    assert_eq!(r.candidates[0].dbe, 5.5);
    for x in FRAGMENTS {
        let n = f(&g, find(&g, x));
        assert_eq!(
            (n.choice.as_deref(), n.provenance),
            (Some(x), Some("single")),
            "{n:?}"
        );
        let c = &n.candidates[0];
        assert!(c.even && c.ppm.abs() < 0.01 && c.window == 10.0 && c.prove.is_empty());
    }
    assert_eq!(g.nodes.len(), 8);
    assert_eq!(g.scartati.formula, 0);
    assert!(keys(&g).is_empty(), "{:?}", g.avvisi);
    // the M+1 of the 138 is in its spectrum
    assert!((g.nodes[find(&g, "C6H8N3O")].m1.unwrap() - 7.0).abs() < 1e-9);
    // the losses: a known one under its usual name, the others in Hill order
    let loss = |a: &str, b: &str| edge(&g, a, b).unwrap().formula.clone().unwrap().0;
    assert_eq!(loss("C6H8N3O", "C5H8N3"), "CO");
    assert_eq!(loss("C5H8N3", "C4H7N2"), "HCN");
    assert_eq!(loss("C8H11N4O2", "C6H8N3O"), "C2H3NO");
    let v = crate::json::parse(j.as_bytes()).unwrap();
    assert_eq!(
        v.get("ion").unwrap().get("formula").unwrap().str(),
        Some("C8H11N4O2")
    );
    assert_eq!(
        v.get("options").unwrap().get("smiles").unwrap().str(),
        o.smiles.as_deref()
    );
}

#[test]
fn the_ion_can_be_typed_in_several_ways() {
    let base = shifted_graph(&con("C8H11N4O2+"), &[0, 1, 2, 3], false, 0.0).0;
    for t in [
        "C8H11N4O2",
        "C8H11N4O2 [M]+",
        "C8H10N4O2 [M+H]+",
        "C8H10N4O2+H",
    ] {
        let g = shifted_graph(&con(t), &[0, 1, 2, 3], false, 0.0).0;
        assert_eq!(g, base, "{t}");
    }
}

#[test]
fn a_neutral_formula_takes_the_adduct_and_an_ion_keeps_its_own() {
    for (formula, adduct, want) in [
        ("C8H10N4O2", "[M+Na]+", "C8H10N4O2 [M+Na]+"),
        (" C8H10N4O2 ", " +H ", "C8H10N4O2 +H"),
        ("C7[13C]H10N4O2", "[M+H]+", "C7[13C]H10N4O2 [M+H]+"),
        ("C8H10N4O2", "unknown_option", "C8H10N4O2 unknown_option"),
        ("C8H10N4O2", "", "C8H10N4O2"),
        ("C8H11N4O2+", "[M+Na]+", "C8H11N4O2+"),
        ("C8H9N4O2-", "[M+H]+", "C8H9N4O2-"),
        ("C8H10N4O2+Na", "[M+H]+", "C8H10N4O2+Na"),
        ("C8H11N4O2 [M]+", "[M+H]+", "C8H11N4O2 [M]+"),
        (" ", "[M+H]+", ""),
    ] {
        assert_eq!(with_adduct(formula, adduct), want);
    }
    // the unknown adduct is refused with a warning, never read as part of the formula
    let g = shifted_graph(
        &con(&with_adduct("C8H10N4O2", "unknown_option")),
        &[0, 1, 2, 3],
        false,
        0.0,
    )
    .0;
    assert_eq!(keys(&g), vec![("warn.msngrafo.badFormula", None)]);
}

#[test]
fn an_ion_of_the_other_polarity_or_unreadable_is_noted() {
    for (t, k) in [
        ("C8H10N4O2 [M-H]-", "warn.msngrafo.polarity"),
        ("C8H11N4O2-", "warn.msngrafo.polarity"),
        ("C8Xx", "warn.msngrafo.badFormula"),
        ("C9H13N4O2", "warn.msngrafo.rootMissing"),
    ] {
        let g = shifted_graph(&con(t), &[0, 1, 2, 3], false, 0.0).0;
        assert_eq!(keys(&g), vec![(k, None)], "{t}");
        assert!(g.nodes.iter().all(|n| n.formula.is_none()) && g.nodes.len() == 8);
    }
}

#[test]
fn below_mz_150_a_wider_window_needs_an_evidence() {
    // every m/z off by 15 ppm: out of the 10 ppm window, inside the 20 ppm one below m/z 150
    let (g, _) = shifted_graph(&con("C8H11N4O2"), &[0, 1, 2, 3], false, 15.0);
    assert_eq!(
        keys(&g),
        vec![("warn.msngrafo.rootMissing", Some(root(&g)))]
    );
    let evidence = |x: &str| {
        let n = f(&g, node(&g, x).unwrap_or_else(|| panic!("{x}")));
        let c = &n.candidates[0];
        assert!((c.ppm - 15.0).abs() < 0.1 && c.window == 20.0, "{c:?}");
        c.prove.clone()
    };
    // the 138 by its M+1, the 110 and the 83 by a known loss (CO, HCN)
    assert_eq!(evidence("C6H8N3O"), vec!["isotopes"]);
    assert_eq!(evidence("C5H8N3"), vec!["loss"]);
    assert_eq!(evidence("C4H7N2"), vec!["loss"]);
    // no evidence for the others: they leave the graph...
    for x in ["C5H6N3O", "C5H5N2O", "C3H5N2", "C2H4N"] {
        assert!(node(&g, x).is_none(), "{x}");
    }
    // ...but the shifted 124 is within 10 ppm of another sub-formula of the root: a candidate, not an identification
    let n124 = f(&g, node(&g, "C7H8O2").unwrap());
    assert!(n124.candidates[0].ppm.abs() < 10.0 && n124.candidates[0].prove.is_empty());
    assert_eq!((g.nodes.len(), g.scartati.formula), (5, 3));
    // two evidences asked: a candidate of the wide window needs both
    let o = Options {
        evidence_min: 2,
        ..con("C8H11N4O2")
    };
    let (g, _) = shifted_graph(&o, &[0, 1, 2, 3], false, 15.0);
    assert!(node(&g, "C6H8N3O").is_none());
    for n in g
        .nodes
        .iter()
        .filter_map(|n| n.formula.as_ref())
        .filter(|n| n.provenance != Some("root"))
    {
        assert!(
            n.candidates
                .iter()
                .all(|c| c.ppm.abs() <= 10.0 || c.prove.len() >= 2),
            "{n:?}"
        );
    }
}

#[test]
fn an_isolated_precursor_left_unexplained_is_noted() {
    // the 138 is isolated: out of every window, it leaves the graph with a note on its nodes of the tree
    let o = Options {
        ppm_formula: 3.0,
        ppm_low: 3.0,
        ..con("C8H11N4O2")
    };
    let (g, _) = shifted_graph(&o, &[0, 1, 2, 3], false, 15.0);
    let removed: Vec<(&str, &str)> = g.avvisi.iter().map(|a| (a.key, a.tree.as_str())).collect();
    let expected = [
        ("warn.msngrafo.isolatedUnexplained", "195@cid30>138@cid30"),
        ("warn.msngrafo.isolatedUnexplained", "195@cid30>138@hcd45"),
    ];
    assert!(expected.iter().all(|x| removed.contains(x)), "{removed:?}");
    assert!(node(&g, "C6H8N3O").is_none());
}

#[test]
fn most_intensity_unexplained_is_noted_on_the_graph_only_then() {
    let note = |g: &Graph| {
        g.avvisi
            .iter()
            .any(|a| a.key == "warn.msngrafo.mostUnexplained")
    };
    let (good, _) = shifted_graph(&con("C8H11N4O2"), &[0, 1, 2, 3], false, 0.0);
    assert!(!note(&good), "{:?}", good.avvisi);
    // fragments 15 ppm off with a 3 ppm window: none has a candidate
    let narrow = Options {
        ppm_formula: 3.0,
        ppm_low: 3.0,
        ..con("C8H11N4O2")
    };
    let (bad, _) = shifted_graph(&narrow, &[0, 1, 2, 3], false, 15.0);
    assert!(note(&bad), "{:?} {:?}", bad.avvisi, bad.scartati);
}

#[test]
fn several_candidates_are_listed_by_ppm_and_none_is_chosen() {
    let o = Options {
        ppm_formula: 300.0,
        ppm_low: 300.0,
        ..con("C8H11N4O2")
    };
    let (g, _) = shifted_graph(&o, &[0, 1, 2, 3], false, 0.0);
    let n = f(&g, find(&g, "C6H8N3O"));
    assert!(
        n.candidates.len() >= 2 && n.choice.is_none() && n.provenance.is_none(),
        "{n:?}"
    );
    assert_eq!(n.candidates[0].formula, "C6H8N3O");
    assert!(n.candidates.iter().any(|c| c.formula == "C5H6N4O"));
    assert!(n
        .candidates
        .windows(2)
        .all(|w| w[0].ppm.abs() <= w[1].ppm.abs()));
    // every candidate is under a candidate of each precursor
    let e = super::candidates::elementi(&crate::elements::parse_formula("C8H11N4O2").unwrap(), 1);
    let count = |s: &str| {
        e.conta(&crate::elements::parse_formula(s).unwrap())
            .unwrap()
    };
    for a in &g.edges {
        for c in &f(&g, a.to).candidates {
            let above = &f(&g, a.from).candidates;
            let ok = above
                .iter()
                .any(|q| super::candidates::below(&count(&c.formula), &count(&q.formula)));
            assert!(ok, "{} under {:?}", c.formula, above);
        }
    }
    // with no choice, no formula of the losses
    assert!(edge(&g, "C8H11N4O2", "C6H8N3O").unwrap().formula.is_none());
}

#[test]
fn the_choice_of_the_user_wins_and_conflicts_are_noted() {
    let o = Options {
        choices: vec![
            (ion("C5H8N3"), "C5H8N3".into()),
            (ion("C4H7N2"), "C4H5NO".into()),
            (ion("C2H4N"), "C2H4Cl".into()),
        ],
        ..con("C8H11N4O2")
    };
    let (g, j) = shifted_graph(&o, &[0, 1, 2, 3], false, 0.0);
    assert_eq!(f(&g, find(&g, "C5H8N3")).provenance, Some("user"));
    let k = find(&g, "C4H7N2");
    assert_eq!(f(&g, k).choice.as_deref(), Some("C4H5NO"));
    assert!(edge(&g, "C5H8N3", "C4H7N2").unwrap().formula.is_none());
    assert_eq!(
        keys(&g),
        vec![
            ("warn.msngrafo.userConflict", Some(k)),
            ("warn.msngrafo.userConflict", Some(find(&g, "C2H4N"))),
        ]
    );
    // the choices are in the JSON, so the graph can be rebuilt
    let v = crate::json::parse(j.as_bytes()).unwrap();
    assert_eq!(
        v.get("options").unwrap().get("pick").unwrap().arr().len(),
        3
    );
}

#[test]
fn a_negative_infusion_is_read_the_same_way() {
    let neg = Strumento {
        negativo: true,
        ..Strumento::default()
    };
    for t in [
        "C8H11N4O2-",
        "C8H12N4O2 [M-H]-",
        "C8H12N4O2-H",
        "C6H8N4 [M+CH3COO]-",
        "C6H8N4+CH3COO",
    ] {
        let (g, _) = graph_with(&con(t), &[0, 1, 2, 3], false, 0.0, &neg);
        let ione = g
            .ione
            .as_ref()
            .unwrap_or_else(|| panic!("{t}: {:?}", g.avvisi));
        assert_eq!((g.polarita, ione.formula.as_str()), (-1, "C8H11N4O2"));
        // the electron is added, not taken: the anions are 2 electrons above the cations
        assert!(ione.ppm.abs() < 0.01, "{t}: {}", ione.ppm);
        for x in FRAGMENTS {
            let n = f(&g, node(&g, x).unwrap_or_else(|| panic!("{t}: {x}")));
            assert!(n.candidates[0].ppm.abs() < 0.01 && n.choice.as_deref() == Some(x));
        }
        assert!(keys(&g).is_empty(), "{t}: {:?}", g.avvisi);
    }
    // a positive adduct on a negative file
    let (g, _) = graph_with(&con("C8H10N4O2 [M+H]+"), &[0, 1, 2, 3], false, 0.0, &neg);
    assert_eq!(keys(&g), vec![("warn.msngrafo.polarity", None)]);
}

#[test]
fn behind_a_narrow_window_the_isotopes_are_no_evidence() {
    // 15 ppm off (the wide window): the 138 has only its M+1 as evidence
    let narrow = Strumento {
        width: Some(1.0),
        ..Strumento::default()
    };
    let (g, j) = graph_with(&con("C8H11N4O2"), &[0, 1, 2, 3], false, 15.0, &narrow);
    assert!(node(&g, "C6H8N3O").is_none());
    let r = root(&g);
    assert_eq!(g.nodes[r].width, Some(1.0));
    let n124 = &g.nodes[node(&g, "C7H8O2").unwrap()];
    assert_eq!(n124.upstream, Some(1.0));
    let v = crate::json::parse(j.as_bytes()).unwrap();
    let iso = |i: usize| {
        v.get("nodes").unwrap().arr()[i]
            .get("isolation")
            .unwrap()
            .get("narrow")
            .unwrap()
            .clone()
    };
    assert_eq!(
        iso(node(&g, "C7H8O2").unwrap()),
        crate::json::Value::Bool(true)
    );
    // a window that takes the M+1: the evidence counts
    let wide = Strumento {
        width: Some(3.0),
        ..Strumento::default()
    };
    let (g, _) = graph_with(&con("C8H11N4O2"), &[0, 1, 2, 3], false, 15.0, &wide);
    let n = f(&g, node(&g, "C6H8N3O").unwrap());
    assert_eq!(n.candidates[0].prove, vec!["isotopes"]);
}

#[test]
fn the_unexplained_peaks_are_counted_on_their_precursor() {
    let (g, _) = shifted_graph(&con("C8H11N4O2"), &[0, 1, 2, 3], false, 15.0);
    let ns = |x: &str| g.nodes[node(&g, x).unwrap()].unexplained.clone().unwrap();
    // the 138 lost the 109 of its MS3; the 110 lost the 69 and the 42 of its MS4, the stronger first
    assert_eq!(ns("C6H8N3O").n, 1);
    let n110 = ns("C5H8N3");
    assert_eq!((n110.n, n110.peaks.len()), (2, 2));
    assert!(n110.peaks[0].1 >= n110.peaks[1].1);
    assert!(g.nodes[root(&g)].unexplained.is_none());
    // in the spectra a peak with no node is an unexplained one: the clean spectrum is the others
    let ms4 = g
        .spettri
        .iter()
        .find(|s| s.tree == "195@cid30>138@cid30>110@cid35")
        .unwrap();
    assert_eq!(ms4.picchi.iter().filter(|p| p.2.is_none()).count(), 2);
    assert_eq!(ms4.precursore, node(&g, "C5H8N3"));
    // without a formula every peak has its node
    let (g0, _) = shifted_graph(&Options::default(), &[0, 1, 2, 3], false, 15.0);
    assert_eq!(g0.spettri.len(), 4);
    assert!(g0
        .spettri
        .iter()
        .all(|s| s.picchi.iter().all(|p| p.2.is_some())));
}

/// The formulas of the graph of one MS2 whose root and fragments are `ions` (each `C8H11N4O2`, the root first), with DBE and parity.
fn labelled(root: &str, fragments: &[&str]) -> Vec<Option<(String, f64, bool)>> {
    let mz = |f: &str| {
        crate::elements::mass(&crate::elements::parse_formula(f).unwrap())
            - crate::elements::ELECTRON
    };
    let peaks: Vec<(f64, f64)> = fragments.iter().map(|f| (mz(f), 100.0)).collect();
    let g = from_peaks::graph_from_peaks(
        (mz(root), 1),
        ("HCD", 30.0),
        &peaks,
        &con(&format!("{root}+")),
    );
    fragments
        .iter()
        .map(|f| {
            let n = g.nodes.iter().find(|n| (n.mz - mz(f)).abs() < 1e-4)?;
            let c = n.formula.as_ref()?.candidates.first()?;
            Some((c.formula.clone(), c.dbe, c.even))
        })
        .collect()
}

#[test]
fn the_fragments_of_a_labelled_ion_have_their_formula_dbe_and_parity() {
    // caffeine with three 13CH3: the same fragments as the unlabelled one, with the DBE of their unlabelled twins
    let got = labelled("[13C]3C5H11N4O2", &["[13C]2C4H8N3O", "[13C]C4H7N2"]);
    let want = |f: &str, d: f64| Some((f.to_string(), d, true));
    assert_eq!(got, [want("C4H8[13C]2N3O", 4.5), want("C4H7[13C]N2", 3.5)]);
    let got = labelled("C8H8D3N4O2", &["C6H5D3N3O", "C5H4D3N2"]);
    assert_eq!(
        got[0].as_ref().map(|x| (x.1, x.2)),
        Some((4.5, true)),
        "{got:?}"
    );
}

#[cfg(feature = "ms2annot")]
#[test]
fn the_dbe_of_an_annotated_labelled_ion_is_that_of_its_unlabelled_twin() {
    use crate::composition::annot::{even_electron, twice_dbe};
    let f = |t: &str| crate::elements::parse_formula(t).unwrap();
    // C6H8N3O+ and C5H7N2+ of caffeine: DBE 4.5 and 3.5
    for (ion, twice) in [("[13C]2C4H8N3O", 9), ("[13C]C4H7N2", 7), ("C5H4D3N2", 7)] {
        assert_eq!(twice_dbe(&f(ion)), Some(twice), "{ion}");
        assert_eq!(even_electron(&f(ion), 1), Some(true), "{ion}");
    }
}
