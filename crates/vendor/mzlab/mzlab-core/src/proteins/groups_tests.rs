//! Which proteins a list of peptides proves, on invented lists where the answer is known.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::{infer, Evidence, Inference};

/// Peptides as (proteins, score), targets.
fn targets(list: &[(&[u32], f64)]) -> Vec<Evidence> {
    let one = |(proteins, score): &(&[u32], f64)| Evidence {
        proteins: proteins.to_vec(),
        score: *score,
        decoy: false,
    };
    list.iter().map(one).collect()
}

fn members(found: &Inference) -> Vec<Vec<u32>> {
    found.groups.iter().map(|g| g.members.clone()).collect()
}

#[test]
fn proteins_with_the_same_peptides_are_one_group() {
    let found = infer(&targets(&[(&[1, 4], 50.0), (&[1, 4], 40.0), (&[2], 30.0)]));
    assert_eq!(members(&found), [vec![1, 4], vec![2]]);
    assert!(found.explained.is_empty());
    let first = &found.groups[0];
    assert_eq!(
        (first.peptides.len(), first.own.len(), first.only),
        (2, 2, 2)
    );
}

#[test]
fn a_protein_with_a_part_of_the_peptides_is_listed_beside_the_group() {
    let found = infer(&targets(&[
        (&[1], 50.0),
        (&[1, 2], 40.0),
        (&[1, 2, 3], 20.0),
    ]));
    assert_eq!(members(&found), [vec![1]]);
    let explained: Vec<_> = (found.explained.iter())
        .map(|e| (e.members.clone(), e.by.clone(), e.whole))
        .collect();
    assert_eq!(
        explained,
        [(vec![2], vec![0], true), (vec![3], vec![0], true)]
    );
    // all three peptides are its own, but one alone is in no other protein
    assert_eq!((found.groups[0].own.len(), found.groups[0].only), (3, 1));
}

#[test]
fn a_protein_that_two_groups_explain_together_is_not_proved() {
    let list = [
        (&[1u32][..], 50.0),
        (&[1, 2], 45.0),
        (&[2, 3], 40.0),
        (&[3], 35.0),
    ];
    let found = infer(&targets(&list));
    assert_eq!(members(&found), [vec![1], vec![3]]);
    let e = &found.explained[0];
    assert_eq!(
        (&e.members[..], &e.by[..], e.whole),
        (&[2][..], &[0, 1][..], false)
    );
}

#[test]
fn a_ring_of_shared_peptides_is_explained_by_the_fewest_proteins() {
    // four proteins, each peptide in two of them: two proteins are enough
    let ring = [
        (&[1u32, 2][..], 50.0),
        (&[2, 3], 40.0),
        (&[3, 4], 30.0),
        (&[1, 4], 20.0),
    ];
    let found = infer(&targets(&ring));
    assert_eq!(found.groups.len(), 2);
    assert_eq!(found.explained.len(), 2);
    let mut seen: Vec<usize> = found
        .groups
        .iter()
        .flat_map(|g| g.peptides.clone())
        .collect();
    crate::sortc::slice_ord(&mut seen);
    assert_eq!(seen, [0, 1, 2, 3]);
    assert!(found.groups.iter().all(|g| !g.own.is_empty()));
}

#[test]
fn a_group_is_judged_by_the_best_peptide_of_its_own() {
    // the best peptide is shared: it cannot prove either
    let found = infer(&targets(&[(&[1, 2], 90.0), (&[1], 20.0), (&[2], 30.0)]));
    assert_eq!(members(&found), [vec![2], vec![1]]);
    let scores: Vec<f64> = found.groups.iter().map(|g| g.score).collect();
    assert_eq!(scores, [30.0, 20.0]);
    assert!(found
        .groups
        .iter()
        .all(|g| g.own.len() == 1 && g.peptides.len() == 2));
}

#[test]
fn a_group_competes_with_its_own_decoy() {
    let mut list = targets(&[(&[1], 50.0), (&[2], 40.0), (&[3], 10.0), (&[4], 12.0)]);
    for (protein, score) in [(3, 30.0), (4, 12.0), (1, 5.0)] {
        list.push(Evidence {
            proteins: vec![protein],
            score,
            decoy: true,
        });
    }
    let found = infer(&list);
    let q = |protein: u32, decoy: bool| {
        let mut all = found.groups.iter();
        all.find(|g| g.members == [protein] && g.decoy == decoy)
            .unwrap()
            .q
    };
    // (0 decoys + 1) / 2 for both
    assert_eq!((q(1, false), q(2, false)), (Some(0.5), Some(0.5)));
    // beaten by its decoy, and at the same score the decoy wins too
    assert_eq!((q(3, false), q(4, false)), (None, None));
    assert!(q(3, true).is_some() && q(4, true).is_some());
    // the decoy of a protein found with a better score does not count
    assert_eq!(q(1, true), None);
}

#[test]
fn a_decoy_never_joins_a_target() {
    let mut list = targets(&[(&[1, 2], 50.0)]);
    list.push(Evidence {
        decoy: true,
        ..list[0].clone()
    });
    let found = infer(&list);
    assert_eq!(found.groups.len(), 2);
    assert_ne!(found.groups[0].decoy, found.groups[1].decoy);
    assert_eq!(infer(&[]), Inference::default());
}

#[test]
fn groups_with_one_peptide_of_their_own_have_an_error_rate_of_their_own() {
    let mut list = targets(&[
        (&[1], 50.0),
        (&[1], 30.0),
        (&[2], 45.0),
        (&[2], 25.0),
        (&[3], 40.0),
        (&[4], 20.0),
    ]);
    list.push(Evidence {
        proteins: vec![5],
        score: 35.0,
        decoy: true,
    });
    let found = infer(&list);
    let q = |protein: u32| {
        let mut all = found.groups.iter();
        all.find(|g| g.members == [protein]).unwrap().q
    };
    // two peptides each: (0 decoys + 1) / 2, whatever one-peptide decoys score
    assert_eq!((q(1), q(2)), (Some(0.5), Some(0.5)));
    // one each: (0 + 1) / 1 above the decoy, (1 + 1) / 2 below it
    assert_eq!((q(3), q(4)), (Some(1.0), Some(1.0)));
}
