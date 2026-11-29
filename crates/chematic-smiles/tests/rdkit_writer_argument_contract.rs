//! Argument and edge contracts for the RDKit-port SMILES writers:
//! `rootedAtAtom` bounds, fragment selections and empty molecules.

use chematic_smiles::{
    RdkitSmilesError, RdkitSmilesParams, parse, rdkit_cx_smiles, rdkit_fragment_smiles,
    rdkit_smiles,
};

fn mol(smiles: &str) -> chematic_core::Molecule {
    parse(smiles).unwrap_or_else(|e| panic!("{smiles}: {e:?}"))
}

fn rooted(atom: usize) -> RdkitSmilesParams {
    RdkitSmilesParams {
        rooted_at_atom: Some(atom),
        ..RdkitSmilesParams::default()
    }
}

fn unsupported(result: Result<String, RdkitSmilesError>) -> String {
    match result {
        Err(RdkitSmilesError::Unsupported(msg)) => msg,
        other => panic!("expected Unsupported, got {other:?}"),
    }
}

#[test]
fn rooted_at_atom_past_the_molecule_is_rejected() {
    let m = mol("CCO");
    assert!(unsupported(rdkit_smiles(&m, &rooted(3))).contains("rootedAtAtom must be less than"));
    assert_eq!(rdkit_smiles(&m, &rooted(2)).unwrap(), "OCC");
}

#[test]
fn fragment_selection_arguments_are_validated() {
    let m = mol("CCO.N");
    let p = RdkitSmilesParams::default();
    assert!(unsupported(rdkit_fragment_smiles(&m, &[], None, &p)).contains("no atoms"));
    assert!(unsupported(rdkit_fragment_smiles(&m, &[0], None, &rooted(9))).contains("less than"));
    assert!(
        unsupported(rdkit_fragment_smiles(&m, &[0, 1], None, &rooted(2)))
            .contains("not found in atomsToUse")
    );
    assert!(unsupported(rdkit_fragment_smiles(&m, &[0, 9], None, &p)).contains("out of range"));
    assert!(
        unsupported(rdkit_fragment_smiles(&m, &[0, 1], Some(&[7]), &p))
            .contains("bond index out of range")
    );
    assert_eq!(
        rdkit_fragment_smiles(&m, &[0, 1], Some(&[0]), &p).unwrap(),
        "CC"
    );
}

#[test]
fn empty_molecule_writes_empty_cx_smiles() {
    let empty = chematic_core::MoleculeBuilder::new().build();
    assert_eq!(
        rdkit_cx_smiles(&empty, &RdkitSmilesParams::default()).unwrap(),
        ""
    );
}
