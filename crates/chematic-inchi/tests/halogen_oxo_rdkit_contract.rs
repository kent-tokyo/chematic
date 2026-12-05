//! RDKit 2026.09.3 parses neutral halogen oxo groups into charge-separated
//! forms before passing the molecule to the standard InChI generator.
#![cfg(feature = "native-inchi")]

use chematic_inchi::standard_inchi;
use chematic_smiles::parse;

#[test]
fn halogen_oxo_inchi_matches_rdkit() {
    for (smiles, expected) in [
        ("OCl=O", "InChI=1S/ClHO2/c2-1-3/h2H"),
        ("OCl(=O)=O", "InChI=1S/ClHO3/c2-1(3)4/h2H"),
        ("OCl(=O)(=O)=O", "InChI=1S/ClHO4/c2-1(3,4)5/h(H,2,3,4,5)"),
        ("OBr=O", "InChI=1S/BrHO2/c2-1-3/h2H"),
        ("OBr(=O)=O", "InChI=1S/BrHO3/c2-1(3)4/h2H"),
        ("OBr(=O)(=O)=O", "InChI=1S/BrHO4/c2-1(3,4)5/h2H"),
        ("OI=O", "InChI=1S/HIO2/c2-1-3/h2H"),
        ("OI(=O)=O", "InChI=1S/HIO3/c2-1(3)4/h2H"),
        ("OI(=O)(=O)=O", "InChI=1S/HIO4/c2-1(3,4)5/h2H"),
        ("[O-]Cl=O", "InChI=1S/ClO2/c2-1-3/q-1"),
        ("[O-]Br(=O)=O", "InChI=1S/BrO3/c2-1(3)4/q-1"),
        ("[Na+].[O-]Cl(=O)=O", "InChI=1S/ClO3.Na/c2-1(3)4;/q-1;+1"),
        ("[18O]=ClO", "InChI=1S/ClHO2/c2-1-3/h2H/i3+2"),
        ("OCl", "InChI=1S/ClHO/c1-2/h2H"),
    ] {
        let mol = parse(smiles).unwrap();
        let got = standard_inchi(&mol).unwrap();
        assert_eq!(got, expected, "{smiles}");
    }
}

#[test]
fn equivalent_oxo_spellings_agree_without_mutating_the_molecule() {
    for (neutral, charged) in [
        ("OCl=O", "[O-][Cl+]O"),
        ("OCl(=O)=O", "[O-][Cl+2]([O-])O"),
        ("OBr(=O)=O", "[O-][Br+2]([O-])O"),
        ("OI(=O)(=O)=O", "[O-][I+3]([O-])([O-])O"),
        ("OCl(=O)(=O)=O", "[O-][Cl+3]([O-])([O-])O"),
    ] {
        let mol = parse(neutral).unwrap();
        let before_atoms: Vec<_> = mol.atoms().map(|(_, a)| a.charge).collect();
        let before_bonds: Vec<_> = mol.bonds().map(|(_, b)| b.order).collect();
        let actual = standard_inchi(&mol).unwrap();
        assert_eq!(
            actual,
            standard_inchi(&parse(charged).unwrap()).unwrap(),
            "{neutral}"
        );
        assert_eq!(
            before_atoms,
            mol.atoms().map(|(_, a)| a.charge).collect::<Vec<_>>()
        );
        assert_eq!(
            before_bonds,
            mol.bonds().map(|(_, b)| b.order).collect::<Vec<_>>()
        );
    }
}
