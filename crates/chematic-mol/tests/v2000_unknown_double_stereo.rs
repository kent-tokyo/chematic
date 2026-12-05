//! Explicit V2000 "either" stereo must survive 2D, 3D and V3000 writing.
use chematic_core::BondIdx;
use chematic_mol::{
    read_mol_v3000_with_diagnostics, read_mol_with_diagnostics, write_mol_v3000_with_conformer,
    write_mol_with_conformer, write_mol_with_coords,
};

const UNKNOWN: &str = include_str!("fixtures/rdkit_unknown_alkene_3d_v2000.mol");
const DEFINED: &str = include_str!("fixtures/rdkit_defined_alkene_3d_v2000.mol");

#[test]
fn explicit_unknown_is_preserved_by_readers_and_writers() {
    let read = read_mol_with_diagnostics(UNKNOWN).unwrap();
    let double = BondIdx(1);
    assert!(read.mol.bond_stereo_is_unspecified(double));
    let conformation = read.conformer.as_ref().unwrap();
    let written_3d = write_mol_with_conformer(&read.mol, &read.metadata, conformation);
    let written_2d = write_mol_with_coords(&read.mol, &read.metadata, &read.coords);
    for block in [&written_3d, &written_2d] {
        let bond_line = block.lines().nth(4 + 6 + 1).unwrap();
        assert_eq!(&bond_line[9..12], "  3", "{bond_line}");
        assert!(
            read_mol_with_diagnostics(block)
                .unwrap()
                .mol
                .bond_stereo_is_unspecified(double)
        );
    }
    let v3000 = write_mol_v3000_with_conformer(&read.mol, &read.metadata, conformation);
    assert!(v3000.contains("M  V30 2 2 2 3 CFG=2"), "{v3000}");
    assert!(
        read_mol_v3000_with_diagnostics(&v3000)
            .unwrap()
            .mol
            .bond_stereo_is_unspecified(double)
    );
    let reread = read_mol_v3000_with_diagnostics(&v3000).unwrap();
    let back = write_mol_with_conformer(
        &reread.mol,
        &reread.metadata,
        reread.conformer.as_ref().unwrap(),
    );
    assert_eq!(&back.lines().nth(4 + 6 + 1).unwrap()[9..12], "  3");
}

#[test]
fn defined_double_bond_is_not_marked_unknown() {
    let read = read_mol_with_diagnostics(DEFINED).unwrap();
    let double = BondIdx(1);
    assert!(!read.mol.bond_stereo_is_unspecified(double));
    let written =
        write_mol_with_conformer(&read.mol, &read.metadata, read.conformer.as_ref().unwrap());
    assert_eq!(&written.lines().nth(4 + 6 + 1).unwrap()[9..12], "  0");
}

#[test]
fn unknown_double_stereo_survives_2d_tetrahedral_depiction() {
    let input = include_str!("fixtures/rdkit_unknown_alkene_chiral_3d_v2000.mol");
    let read = read_mol_with_diagnostics(input).unwrap();
    let bond = BondIdx(3);
    assert!(read.mol.bond_stereo_is_unspecified(bond));
    assert!(
        read.mol
            .atoms()
            .any(|(_, atom)| atom.chirality.is_tetrahedral())
    );
    let block = write_mol_with_coords(&read.mol, &read.metadata, &read.coords);
    let back = read_mol_with_diagnostics(&block).unwrap();
    assert!(back.mol.bond_stereo_is_unspecified(bond));
}
