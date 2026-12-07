//! RDKit 2026.09.3 aromatic atoms for exocyclic heteroatom donor cases.
use chematic_perception::apply_aromaticity_rdkit_parity_experimental;
use chematic_smiles::parse;

#[test]
fn exocyclic_heteroatoms_match_rdkit_aromatic_atoms() {
    let cases: &[(&str, &[u32])] = &[
        ("CN1C=CC=CC1=[Se]", &[1, 2, 3, 4, 5, 6]),
        ("CN1C2=CC=CC=C2SC1=[Se]", &[1, 2, 3, 4, 5, 6, 7, 8, 9]),
        ("CN1C=CC=CC1=[Te]", &[1, 2, 3, 4, 5, 6]),
        ("CN1C=CC=CC1=S", &[1, 2, 3, 4, 5, 6]),
        ("CN1C=CC=CC1=O", &[1, 2, 3, 4, 5, 6]),
    ];
    for &(smiles, expected) in cases {
        let molecule = parse(smiles).unwrap();
        let view = apply_aromaticity_rdkit_parity_experimental(&molecule).unwrap();
        let actual: Vec<_> = view
            .atoms()
            .filter_map(|(i, atom)| atom.aromatic.then_some(i.0))
            .collect();
        assert_eq!(actual, expected, "{smiles}");
    }
}
