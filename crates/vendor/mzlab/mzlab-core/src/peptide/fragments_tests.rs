use super::tests::{mass, read};
use super::*;

fn fragments(text: &str, series: Series, losses: bool) -> (usize, Vec<Fragment>) {
    let p = read(text);
    let forms = p.forms().unwrap();
    let o = FragmentOpts {
        series: vec![series],
        max_charge: 1,
        losses,
    };
    (forms.len(), p.fragments(&forms, &o).unwrap())
}

#[test]
fn a_fragment_says_which_forms_give_it() {
    let (n, y) = fragments("AS[Phospho#g]GT[#g]K", Series::Y, false);
    let of = |k: usize| {
        y.iter()
            .filter(|f| f.number == k)
            .map(|f| f.forms.clone())
            .collect::<Vec<_>>()
    };
    assert_eq!(n, 2);
    assert_eq!(of(1), [vec![0, 1]], "K alone: the same in both");
    assert_eq!(of(2), [vec![0], vec![1]], "TK tells the two sites apart");
    assert_eq!(of(4), [vec![0, 1]]);
}

#[test]
fn bonds_that_give_no_fragment() {
    let (_, c) = fragments("AGPK", Series::C, false);
    assert_eq!(
        c.iter().map(|f| f.number).collect::<Vec<_>>(),
        [1, 3],
        "no c before proline"
    );
    let (_, b) = fragments("A(?GGE)K", Series::B, false);
    assert_eq!(
        b.iter().map(|f| f.number).collect::<Vec<_>>(),
        [1, 4],
        "no cut where the order is unknown"
    );
    // lost before the backbone breaks: in the molecule, in no fragment
    let (_, with) = fragments("{Hex}ASK", Series::B, false);
    let (_, without) = fragments("ASK", Series::B, false);
    assert_eq!(with, without);
    assert!((mass("{Hex}ASK") - mass("ASK") - 162.052_824).abs() < 1e-5);
    assert!(fragments("K", Series::B, false).1.is_empty());
}

#[test]
fn losses_follow_what_the_fragment_holds() {
    let (_, b) = fragments("AS[Phospho]GK", Series::B, true);
    let of = |k: usize| {
        b.iter()
            .filter(|f| f.number == k)
            .map(|f| f.loss)
            .collect::<Vec<_>>()
    };
    assert_eq!(of(1), [None]);
    assert_eq!(
        of(2),
        [None, Some("H3O4P")],
        "the modified serine gives no water of its own"
    );
    let (_, y) = fragments("AY[Phospho]M[Oxidation]SR", Series::Y, true);
    let of = |k: usize| {
        y.iter()
            .filter(|f| f.number == k)
            .map(|f| f.loss)
            .collect::<Vec<_>>()
    };
    assert_eq!(
        of(1),
        [None, Some("H2O"), Some("NH3")],
        "the water of the free acid"
    );
    assert_eq!(
        of(4),
        [None, Some("CH4OS"), Some("H2O"), Some("NH3")],
        "phosphotyrosine keeps its phosphate"
    );
    let (_, y) = fragments("AGK-[Amidated]", Series::Y, true);
    assert!(
        y.iter().all(|f| f.loss != Some("H2O")),
        "an amide has no acid water"
    );
}

/// The atoms of a mass written as a number are unknown, not absent: the CO an a ion loses can be among them.
#[test]
fn a_gap_can_lose_the_atoms_it_may_hold() {
    let (_, a) = fragments("X[+99.5]SK", Series::A, true);
    let (_, b) = fragments("X[+99.5]SK", Series::B, false);
    assert!((b[0].mz - a[0].mz - 27.994915).abs() < 1e-5);
    let p = read("X[+20.5]SK");
    let o = FragmentOpts {
        series: vec![Series::A],
        ..FragmentOpts::default()
    };
    let e = p.fragments(&p.forms().unwrap(), &o).unwrap_err();
    assert_eq!(e.key, "err.peptide.negative", "a mass under 28 has no CO");
}
