//! Writing on caller coordinates must not turn an unspecified double bond into
//! a drawn E/Z configuration (RDKit issues 9356 and 9586).

use chematic_mol::{MolMetadata, write_mol_v3000_with_stereo_report, write_mol_with_stereo_report};

const COORDS: [(f64, f64); 4] = [(0.0, 0.0), (1.3, 0.75), (2.6, 0.0), (3.9, 0.75)];

#[test]
fn unspecified_double_bond_is_written_either() {
    let mol = chematic_smiles::parse("CC=CC").unwrap();
    let meta = MolMetadata::default();
    let v2000 = write_mol_with_stereo_report(&mol, &meta, &COORDS).0;
    assert!(v2000.contains("  2  3  2  3\n"), "{v2000}");
    let v3000 = write_mol_v3000_with_stereo_report(&mol, &meta, &COORDS).0;
    assert!(v3000.contains("M  V30 2 2 2 3 CFG=2\n"), "{v3000}");
}

#[test]
fn zero_coordinates_and_specified_bonds_are_not_marked() {
    let meta = MolMetadata::default();
    let mol = chematic_smiles::parse("CC=CC").unwrap();
    assert!(
        write_mol_with_stereo_report(&mol, &meta, &[])
            .0
            .contains("  2  3  2  0\n")
    );
    let trans = chematic_smiles::parse("C/C=C/C").unwrap();
    assert!(
        !write_mol_v3000_with_stereo_report(&trans, &meta, &COORDS)
            .0
            .contains("CFG=2")
    );
}
