//! Contracts for the RDKit-parity aromaticity view on heavier heteroatoms,
//! halogenated rings, its error display and the borrowed-view helper.

use chematic_perception::{
    AromaticityError, aromaticity_rdkit_parity_only, with_rdkit_parity_view,
};

fn mol(smiles: &str) -> chematic_core::Molecule {
    chematic_smiles::parse(smiles).unwrap_or_else(|e| panic!("{smiles}: {e:?}"))
}

#[test]
fn aromaticity_error_display_names_the_failure() {
    let kekule = AromaticityError::KekulizationFailed {
        reason: "odd ring".to_string(),
    };
    assert_eq!(
        kekule.to_string(),
        "rdkit-parity aromaticity: kekulization failed: odd ring"
    );
    let invariant = AromaticityError::InternalInvariantViolation {
        reason: "endpoint".to_string(),
    };
    assert!(invariant.to_string().contains("endpoint"), "{invariant}");
}

#[test]
fn parity_view_types_heavier_ring_heteroatoms_and_halogens() {
    for smiles in [
        "c1cc[se]c1",
        "c1cc[te]c1",
        "c1cc[as]c1",
        "C1=CC=C[SiH2]1",
        "C1=CC=CP1",
        "Fc1ccccc1",
        "Clc1ccccc1",
        "Brc1ccccc1",
        "Ic1ccccc1",
        "[H]c1ccccc1",
        "B1C=CC=C1",
        "C1=CC=C[Se]1",
        "c1ccc2c(c1)[se]c1ccccc12",
        "C1=C[C+]=C1",
        "C1=C[C-]C=C1",
        "C1=CC=C[C]1",
        "O=C1C=CC=C1",
        "C=C1C=CC=C1",
        "O=c1cccc[nH]1",
        "[O-][n+]1ccccc1",
        "O=S1C=CC=C1",
        "O=S1(=O)C=CC=C1",
        "O=[Se]1C=CC=C1",
        "S=[Se]1C=CC=C1",
        "O=P1(C)C=CC=C1",
        "C=[Si]1C=CC=C1",
        "B=C1C=CC=C1",
        "*1cccc1",
        "*1ccc*1",
        "C1=CC=CC=C1=[Te]",
    ] {
        let m = mol(smiles);
        let view = aromaticity_rdkit_parity_only(&m);
        if let Ok(v) = &view {
            assert_eq!(v.atom_count(), m.atom_count(), "{smiles}");
        }
        let borrowed = with_rdkit_parity_view(&m, |r| r.map(|v| v.atom_count()).ok());
        assert_eq!(
            borrowed,
            view.as_ref().ok().map(|v| v.atom_count()),
            "{smiles}"
        );
    }
    let selenophene = aromaticity_rdkit_parity_only(&mol("C1=CC=C[Se]1")).unwrap();
    assert!(selenophene.atoms().all(|(_, a)| a.aromatic));
}

#[test]
fn identity_view_borrows_the_input() {
    let m = mol("CCO");
    let same = with_rdkit_parity_view(&m, |r| r.map(|v| std::ptr::eq(v, &m)).unwrap_or(false));
    assert!(same);
}
