use chematic_smiles::{parse, rdkit_mol_view};

#[test]
fn component_views_reindex_bonds_and_recompute_ring_membership() {
    let molecule = parse("C1CCCCC1.CCO").unwrap();
    let view = rdkit_mol_view(&molecule).unwrap();
    let components = view.fragments();
    assert_eq!(components, vec![vec![0, 1, 2, 3, 4, 5], vec![6, 7, 8]]);
    let ring = view.fragment(&components[0]).unwrap();
    assert_eq!((ring.num_atoms(), ring.num_bonds()), (6, 6));
    assert_eq!(ring.atom_rings.len(), 1);
    assert_eq!(ring.bond_rings.len(), 1);
    assert_eq!(ring.atom_rings[0].len(), 6);
    assert_eq!(ring.bond_rings[0].len(), 6);
    let chain = view.fragment(&components[1]).unwrap();
    assert_eq!((chain.num_atoms(), chain.num_bonds()), (3, 2));
    assert!(chain.atom_rings.is_empty());
    assert!(chain.bond_between(0, 1).is_some());
    assert!(chain.bond_between(1, 2).is_some());
    assert_eq!((view.num_atoms(), view.num_bonds()), (9, 8));
}

#[test]
fn component_rings_match_the_standalone_molecule() {
    // A fragment's ring order feeds ETKDG's flat-ring torsions, so it must be
    // the sorted relevant cycles of the standalone molecule (RDKit re-runs
    // ring perception on each `getMolFrags` piece). Before this, salts such
    // as this one embedded differently from their fragments (RDKit.js 10k
    // multi-fragment rows: 77/136 seeded ETKDG matches, now 136/136).
    let salt = "COC1=CC=C(CN(CCN(C)C)C2=CC=CC=N2)C=C1.OC(=O)C=CC(O)=O";
    let base = "COC1=CC=C(CN(CCN(C)C)C2=CC=CC=N2)C=C1";
    let fused = "c1ccc2ccccc2c1.C1CC2CCC1C2";
    for (whole, first) in [(salt, base), (fused, "c1ccc2ccccc2c1")] {
        let view = rdkit_mol_view(&parse(whole).unwrap()).unwrap();
        let piece = view.fragment(&view.fragments()[0]).unwrap();
        let alone = rdkit_mol_view(&parse(first).unwrap()).unwrap();
        assert_eq!(piece.atom_rings, alone.atom_rings, "{whole}");
        assert_eq!(piece.bond_rings, alone.bond_rings, "{whole}");
    }
}
