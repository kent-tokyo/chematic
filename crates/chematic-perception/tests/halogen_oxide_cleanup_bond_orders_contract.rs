//! RDKit's halogen-oxide clean-up only rewrites a halogen whose oxygen
//! bonds sum to an odd valence of 3, 5 or 7 including a double bond; triple
//! and quadruple bonds count with their own orders.

use chematic_perception::rdkit_sanitize_cleanup_needed;

fn needed(smiles: &str) -> bool {
    rdkit_sanitize_cleanup_needed(&chematic_smiles::parse_template(smiles).unwrap())
}

#[test]
fn unusual_halogen_oxygen_bond_orders_are_counted() {
    // 2 + 3 = 5 with a double bond: a clean-up candidate.
    assert!(needed("O=[Cl]#O"));
    // 4 + 1 = 5 but no double bond.
    assert!(!needed("O$[Cl]O"));
}
