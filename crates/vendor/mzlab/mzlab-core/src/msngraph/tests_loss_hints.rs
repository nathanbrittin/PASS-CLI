use super::{tabella_regole, Activation, DirectFragment};

fn hints(
    parent: &str,
    fragment: &str,
    adduct: &str,
    z: i8,
    activation: Activation,
) -> Vec<&'static str> {
    let ion = DirectFragment {
        precursor: parent,
        product: fragment,
        adduct,
        product_charge: z,
        activation,
    };
    tabella_regole()
        .loss_hints(&ion)
        .into_iter()
        .map(|r| r.id.as_str())
        .collect()
}

#[test]
fn adduct_loss_is_distinct_from_competing_structural_explanations() {
    let ammonia = |a| hints("C3H10NO", "C3H7O", a, 1, Activation::Beam);
    assert_eq!(ammonia("[M+H]+"), ["loss_nh3_amide", "loss_nh3_amine"]);
    assert_eq!(ammonia("[M+NH4]+"), ["loss_nh3_ammonium_adduct"]);
    assert!(ammonia("[M-H]-").is_empty());
    assert!(ammonia("unknown").is_empty());
}

#[test]
fn common_losses_retain_alternatives_and_require_balanced_formulas() {
    assert_eq!(
        hints("C3H7O3", "C3H5O2", "[M+H]+", 1, Activation::CidTrap),
        ["loss_h2o_acid_pos", "loss_h2o_alcohol"]
    );
    assert_eq!(
        hints("C4H5O3", "C3H5O", "[M-H]-", -1, Activation::Beam),
        ["loss_co2_carboxylate", "loss_co2_ring_neg"]
    );
    for product in ["18", "C3H5O2N", "C3H5O4", "C3H7O3", ""] {
        assert!(hints("C3H7O3", product, "[M+H]+", 1, Activation::Beam).is_empty());
    }
}

#[test]
fn trap_only_evidence_does_not_transfer_to_beam_cid() {
    let ring = |activation| hints("C7H5O4", "C4H5O2", "[M-H]-", -1, activation);
    assert!(ring(Activation::CidTrap).contains(&"loss_c3o2_ring_neg"));
    assert!(ring(Activation::Beam).is_empty());
}

#[test]
fn linked_co_requires_a_supported_preceding_loss() {
    let first = DirectFragment {
        precursor: "C3H8NO",
        product: "C3H5O",
        adduct: "[M+H]+",
        product_charge: 1,
        activation: Activation::Beam,
    };
    let mut second = DirectFragment {
        precursor: "H5C3O",
        product: "C2H5",
        adduct: "[M+H]+",
        product_charge: 1,
        activation: Activation::CidTrap,
    };
    let t = tabella_regole();
    assert!(t.loss_hints(&second).is_empty());
    let rows = t.sequential_loss_hints(&first, &second);
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0].0.id, "loss_co_acylium");
    assert_eq!(rows[0].1.len(), 1);
    assert_eq!(rows[0].1[0].id, "loss_nh3_amide");
    second.product_charge = -1;
    assert!(t.sequential_loss_hints(&first, &second).is_empty());
    second.product_charge = 1;
    second.adduct = "[M+NH4]+";
    assert!(t.sequential_loss_hints(&first, &second).is_empty());
    let salt = DirectFragment {
        adduct: "[M+NH4]+",
        ..first
    };
    assert!(!t.loss_hints(&salt).is_empty());
    assert!(t.sequential_loss_hints(&salt, &second).is_empty());
    second.adduct = first.adduct;
    for (start, end) in [("C4H5O", "C3H5"), ("C3H5O", "C2H6"), ("C3H5O", "29")] {
        second.precursor = start;
        second.product = end;
        assert!(t.sequential_loss_hints(&first, &second).is_empty());
    }
}
