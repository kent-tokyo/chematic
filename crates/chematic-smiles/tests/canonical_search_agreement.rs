//! The orbit-pruned canonical search and the unpruned tree give one string.

use chematic_smiles::canonical::orbit_search_and_exhaustive;

#[test]
fn pruned_and_exhaustive_searches_agree_on_symmetric_molecules() {
    for smiles in [
        "c1ccccc1",
        "C1CC1",
        "CC(C)(C)C",
        "C12C3C4C1C5C2C3C45",
        "OC(=O)c1ccc(C(=O)O)cc1",
        "[Na+].[Na+].[O-]C(=O)C([O-])=O",
    ] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let (pruned, exhaustive) =
            orbit_search_and_exhaustive(&mol, 100_000).expect("tree fits the budget");
        assert_eq!(pruned, exhaustive, "{smiles}");
    }
}

#[test]
fn empty_molecules_and_exhausted_budgets_give_no_answer() {
    let empty = chematic_core::MoleculeBuilder::new().build();
    assert!(orbit_search_and_exhaustive(&empty, 100).is_none());
    let cubane = chematic_smiles::parse("C12C3C4C1C5C2C3C45").unwrap();
    assert!(orbit_search_and_exhaustive(&cubane, 1).is_none());
}
