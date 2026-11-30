//! V2000 `M  RAD` fixes the hydrogens of radical atoms, as the V3000 `RAD=`
//! attribute does. Found on RDKit/Indigo test files (Marvin `radicals.sdf`).

use chematic_mol::{read_mol_v3000_with_diagnostics, read_mol_with_diagnostics, write_mol_v3000};

const CYCLOPENTYL: &str = "\n  Mrv0541 09131213532D\n\n  5  5  0  0  0  0            999 V2000\n   -1.6843    0.5305    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -2.2035   -0.1106    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -1.7542   -0.8025    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.9573   -0.5889    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.9141    0.2349    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0  0  0  0\n  1  5  1  0  0  0  0\n  2  3  1  0  0  0  0\n  3  4  1  0  0  0  0\n  4  5  1  0  0  0  0\nM  RAD  1   1   2\nM  END\n";

#[test]
fn v2000_doublet_radical_keeps_one_hydrogen() {
    let mol = read_mol_with_diagnostics(CYCLOPENTYL).unwrap().mol;
    assert_eq!(mol.atom(chematic_core::AtomIdx(0)).hydrogen_count, Some(1));
    assert_eq!(
        chematic_smiles::canonical_smiles(&mol),
        chematic_smiles::canonical_smiles(&chematic_smiles::parse("[CH]1CCCC1").unwrap())
    );
    // The V3000 writer carries it on, and the V3000 reader reads it back.
    let v3 = write_mol_v3000(&mol, &Default::default(), &[]);
    let back = read_mol_v3000_with_diagnostics(&v3)
        .unwrap_or_else(|e| panic!("{e}\n{v3}"))
        .mol;
    assert_eq!(
        back.atom(chematic_core::AtomIdx(0)).hydrogen_count,
        Some(1),
        "{v3}"
    );
}

#[test]
fn v2000_triplet_radical_and_explicit_valence() {
    let triplet = CYCLOPENTYL.replace("M  RAD  1   1   2", "M  RAD  1   1   3");
    let mol = read_mol_with_diagnostics(&triplet).unwrap().mol;
    assert_eq!(mol.atom(chematic_core::AtomIdx(0)).hydrogen_count, Some(0));
    // An explicit valence field already fixes the hydrogens; RAD leaves it.
    let valence = CYCLOPENTYL.replacen(
        "C   0  0  0  0  0  0  0  0  0  0  0  0",
        "C   0  0  0  0  0  4  0  0  0  0  0  0",
        1,
    );
    let mol = read_mol_with_diagnostics(&valence).unwrap().mol;
    assert_eq!(mol.atom(chematic_core::AtomIdx(0)).hydrogen_count, Some(2));
}
