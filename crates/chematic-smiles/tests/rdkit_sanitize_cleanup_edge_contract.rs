//! RDKit-model sanitization clean-ups: phosphorus oxides beside a P=C/P=N
//! double bond, hypervalent atoms single-bonded to several metals, and chiral
//! atoms that carry several explicit hydrogens.
use chematic_smiles::{parse, rdkit_canonical_smiles, rdkit_cleanup_canonical_smiles};

fn both(smiles: &str) -> [Result<String, String>; 2] {
    let mol = parse(smiles).unwrap();
    [
        rdkit_canonical_smiles(&mol).map_err(|e| e.to_string()),
        rdkit_cleanup_canonical_smiles(&mol).map_err(|e| e.to_string()),
    ]
}

#[test]
fn pentavalent_phosphorus_oxide_beside_a_double_bond_is_charge_separated() {
    for (input, expected) in [
        ("CC=P(=O)C", "CC=[P+](C)[O-]"),
        ("CN=P(=O)C", "CN=[P+](C)[O-]"),
        ("O=N(=O)[Cu]", "O=[N+]([O-])[Cu]"),
    ] {
        for out in both(input) {
            assert_eq!(out.unwrap(), expected, "{input}");
        }
    }
    for out in both("C=P(=O)(C)C") {
        assert!(out.unwrap_err().contains("Explicit valence"));
    }
}

#[test]
fn hypervalent_atoms_bonded_to_several_metals_are_ranked_then_checked() {
    for input in [
        "CN(C)(C)([Fe])[Co]",
        "CN(C)(C)([Fe])[Fe]",
        "CN(C)(C)([Fe]C)[Co]",
        "CN(C)(C)([Fe]->N)[Co]",
    ] {
        for out in both(input) {
            assert!(out.unwrap_err().contains("Explicit valence"), "{input}");
        }
    }
}

#[test]
fn chirality_on_atoms_with_several_hydrogens_is_dropped() {
    for (input, expected) in [
        ("[C@H2](F)Cl", "FCCl"),
        ("[C@@H]([H])(F)Cl", "FCCl"),
        ("F[C@H3]", "CF"),
    ] {
        for out in both(input) {
            assert_eq!(out.unwrap(), expected, "{input}");
        }
    }
}
