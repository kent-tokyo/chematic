use chematic_smiles::{SmilesError, parse, rdkit_smiles};

#[test]
fn branched_and_conflicting_alkene_markers_follow_rdkit() {
    // Canonical references generated independently with RDKit 2025.09.3.
    let cases = [
        (r"F/C(Cl)=C(/Br)\I", r"F/C(Cl)=C(/Br)I"),
        (r"F/C(/Cl)=C(/Br)\I", r"F/C(Cl)=C(/Br)I"),
        (r"F/C=C/C=C/F", r"F/C=C/C=C/F"),
        (r"C1/C=C/C=C/1", "C1=CCC=C1"),
    ];
    for (input, expected) in cases {
        let molecule = parse(input).unwrap();
        assert_eq!(
            rdkit_smiles(&molecule, &Default::default()).unwrap(),
            expected,
            "{input}"
        );
    }
    // RDKit reads these with a warning and drops the contradictory E/Z.
    for (input, atom) in [(r"F/C(\Cl)=C(/Br)\I", 1), (r"F/C(Cl)=C(/Br)/C=C(/Cl)\F", 3)] {
        assert_eq!(
            parse(input).err(),
            Some(SmilesError::ConflictingBondDirections { atom }),
            "{input}"
        );
    }
}
