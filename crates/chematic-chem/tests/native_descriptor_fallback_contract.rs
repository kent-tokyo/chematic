//! Descriptors whose RDKit-model port refuses an input (here a hypervalent
//! centre) fall back to the native typing. These contracts pin that the
//! native paths stay finite and internally consistent.

use chematic_chem::descriptors::{logp_and_mr, logp_crippen_per_atom, mr_per_atom};
use chematic_chem::gasteiger::gasteiger_charges;
use chematic_chem::vsa::{slogp_vsa, smr_vsa};

fn mol(smiles: &str) -> chematic_core::Molecule {
    chematic_smiles::parse(smiles).unwrap_or_else(|e| panic!("{smiles}: {e:?}"))
}

/// Inputs the RDKit-model port rejects (pentavalent carbon / nitrogen), each
/// carrying a graph hydrogen or a heteroatom environment of interest.
const NATIVE_ONLY: &[&str] = &[
    "[H]C(C)(C)(C)C",
    "[H]OC(C)(C)(C)(C)C",
    "[H]OC(=O)C(C)(C)(C)(C)C",
    "[H]ON=CC(C)(C)(C)(C)C",
    "[H]Oc1ccccc1C(C)(C)(C)(C)C",
    "[H]N(C)C(C)(C)(C)(C)C",
    "[H][H].CC(C)(C)(C)C",
    "[H].CC(C)(C)(C)C",
    "[H]O[Si](C)(C)(C)(C)C",
    "[H]c1ccoc1C(C)(C)(C)(C)C",
    "CS(=O)(=O)C(C)(C)(C)(C)C",
    "CS(=O)C(C)(C)(C)(C)C",
    "C[Be]C(C)(C)(C)(C)C",
    "C=[Be].CC(C)(C)(C)C",
    "C=[Mg].CC(C)(C)(C)C",
    "CS(=O)(=O)(=O)C",
    "CS(=O)(=O)(C)(C)C",
];

#[test]
fn crippen_native_fallback_stays_consistent() {
    for smiles in NATIVE_ONLY {
        let m = mol(smiles);
        let logp = logp_crippen_per_atom(&m);
        let mr = mr_per_atom(&m);
        assert_eq!(logp.len(), m.atom_count(), "{smiles}");
        assert_eq!(mr.len(), m.atom_count(), "{smiles}");
        let (total_logp, total_mr) = logp_and_mr(&m);
        assert!(total_logp.is_finite() && total_mr.is_finite(), "{smiles}");
        assert!(
            slogp_vsa(&m)
                .iter()
                .chain(&smr_vsa(&m))
                .all(|v| v.is_finite()),
            "{smiles}"
        );
    }
}

#[test]
fn crippen_graph_hydrogen_on_a_hypervalent_parent_folds_into_its_parent() {
    // The per-atom API folds a graph hydrogen into its parent's slot.
    let attached = logp_crippen_per_atom(&mol("[H]C(C)(C)(C)C"));
    assert_eq!(attached[0], 0.0, "{attached:?}");
    let detached = logp_crippen_per_atom(&mol("[H].CC(C)(C)(C)C"));
    assert!(detached.iter().all(|v| v.is_finite()), "{detached:?}");
}

#[test]
fn gasteiger_native_fallback_covers_sulfur_oxides_and_light_metals() {
    for smiles in NATIVE_ONLY {
        let m = mol(smiles);
        assert_eq!(gasteiger_charges(&m).len(), m.atom_count(), "{smiles}");
    }
}

#[test]
fn stereocenter_counts_fall_back_to_cip_potential_centers() {
    use chematic_chem::descriptors::{num_stereocenters, num_unspecified_stereocenters};
    let m = mol("C[C@H](O)C(F)(Cl)(Br)(I)C");
    let total = num_stereocenters(&m);
    let unspecified = num_unspecified_stereocenters(&m);
    assert!(unspecified <= total, "{unspecified} > {total}");
    for smiles in NATIVE_ONLY {
        let m = mol(smiles);
        assert!(
            num_unspecified_stereocenters(&m) <= num_stereocenters(&m),
            "{smiles}"
        );
    }
}

#[test]
fn cns_mpo_tpsa_shoulders_and_empty_volume() {
    use chematic_chem::descriptors::cns_mpo_score;
    // TPSA in the 90–120 shoulder and above the 120 cut-off.
    for smiles in ["NC(=O)c1ccc(O)c(O)c1O", "OC1C(O)C(O)C(O)C(O)C1OP(=O)(O)O"] {
        let score = cns_mpo_score(&mol(smiles));
        assert!((0.0..=6.0).contains(&score), "{smiles}: {score}");
    }
    let empty = chematic_core::MoleculeBuilder::new().build();
    assert_eq!(chematic_chem::topo_descriptors::vabc(&empty), 0.0);
    assert_eq!(chematic_chem::topo_descriptors::schultz_mti(&empty), 0);
    assert_eq!(chematic_chem::topo_descriptors::gutman_mti(&empty), 0);
    let with_h = chematic_chem::topo_descriptors::labute_asa(&mol("[H]OC"));
    let implicit = chematic_chem::topo_descriptors::labute_asa(&mol("OC"));
    assert!((with_h - implicit).abs() < 1e-9, "{with_h} vs {implicit}");
}
