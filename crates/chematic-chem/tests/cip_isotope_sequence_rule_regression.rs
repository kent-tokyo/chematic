use chematic_chem::{CipMode, assign_cip_with_mode};
use chematic_core::{AtomIdx, CipCode};

#[test]
fn direct_isotope_priority_precedes_remote_pseudoasymmetry() {
    // At atoms 18 and 23 the two carbon branches are constitutionally tied until
    // the directly labelled 200-C atom is reached. Sequence Rule 2 therefore
    // resolves the branch order before Rule 5 pseudoasymmetry is considered.
    let smiles =
        "C/C(=C\\C1=CC=C(C2=CC=CC=C2)C=C1)C(=O)N[C@H]1[C@@H](O)[C@H](O)[C@H](O)[C@H](O)[200C@H]1O";
    let mol =
        chematic_smiles::rdkit_parsed_molecule(&chematic_smiles::parse(smiles).unwrap()).unwrap();
    let assignment = assign_cip_with_mode(&mol, CipMode::Accurate).unwrap();
    assert_eq!(assignment.get(AtomIdx(18)), Some(CipCode::S));
    assert_eq!(assignment.get(AtomIdx(23)), Some(CipCode::S));
}

fn accurate_label(smiles: &str, atom: u32) -> Option<CipCode> {
    let mol =
        chematic_smiles::rdkit_parsed_molecule(&chematic_smiles::parse(smiles).unwrap()).unwrap();
    assign_cip_with_mode(&mol, CipMode::Accurate)
        .unwrap()
        .get(AtomIdx(atom))
}

#[test]
fn light_ring_isotope_next_to_a_duplicate_follows_rdkit_rule_2() {
    // RDKit's Rule 2 gives a bond-order duplicate and a natural carbon equal
    // mass, but puts a labelled light carbon (C-3, C-11, ...) above the
    // duplicate though below natural carbon. On a benzene ring the labelled
    // ortho carbon meets the other ring's duplicate in RDKit's shallow walk,
    // so the labelled ring ranks higher; at the para position it meets a
    // natural carbon and ranks lower. RDKit 2026.09.3 labels, all checked.
    for (smiles, label) in [
        ("F[C@H](c1ccccc1)c1cccc[3cH]1", CipCode::R),
        ("F[C@H](c1ccccc1)c1[3cH]cccc1", CipCode::R),
        ("F[C@H](c1ccccc1)c1cccc[2cH]1", CipCode::R),
        ("F[C@H](c1ccccc1)c1[11cH]cccc1", CipCode::R),
        ("F[C@H](c1ccccc1)C1=[11CH]C=CC=C1", CipCode::R),
        ("F[C@H](c1ccccc1)c1cc[3cH]cc1", CipCode::S),
        ("F[C@H](c1ccccc1)c1cccc[13cH]1", CipCode::R),
    ] {
        assert_eq!(accurate_label(smiles, 1), Some(label), "{smiles}");
    }
}
