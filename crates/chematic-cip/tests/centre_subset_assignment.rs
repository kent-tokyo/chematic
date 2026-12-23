//! `assign_cip_accurate_for` labels its centres as the full assignment does.

use chematic_cip::{CipBudget, assign_cip_accurate_experimental, assign_cip_accurate_for};

#[test]
fn centre_subset_labels_match_the_full_assignment() {
    for smiles in [
        "N[C@@H](C)C(=O)O",
        "C[C@H](O)[C@@H](O)C",
        "O[C@]1(C)CC[C@H](F)CC1",
    ] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let full = assign_cip_accurate_experimental(&mol, CipBudget::default_budget()).unwrap();
        assert!(!full.assignments.is_empty(), "{smiles}");
        for (atom, label) in &full.assignments {
            let only =
                assign_cip_accurate_for(&mol, CipBudget::default_budget(), &[*atom]).unwrap();
            assert_eq!(only.assignments, [(*atom, *label)], "{smiles}");
        }
    }
}
