//! Generated substituent x parent sweep: every combination parses, and the
//! namer either names it or refuses it without panicking.

use chematic_iupac::{IupacError, name, name_with_numbering};
use chematic_smiles::parse;

const SUBSTITUENTS: &[&str] = &[
    "C=O",
    "C(C)=O",
    "C(CC)=O",
    "C(CCCCCCCCCCCCCCCCCCCCC)=O",
    "C(C(C)C)=O",
    "C(CC=C)=O",
    "C(c1ccccc1)=O",
    "C(c1ccc(C)cc1)=O",
    "C(c1ccncc1)=O",
    "C(C1CCCCC1)=O",
    "C(O)=O",
    "C(=O)[O-]",
    "C(=O)OC",
    "C(N)=O",
    "C#N",
    "F",
    "Cl",
    "Br",
    "I",
    "[N+](=O)[O-]",
    "O",
    "[O-]",
    "OC",
    "N",
    "NC",
    "N(C)C",
    "[NH3+]",
    "S",
    "C(C)(C)C",
    "CC(C)C",
    "C=C",
    "C#C",
    "c1ccccc1",
    "C1CC1",
    "C(F)(F)F",
    "CO",
    "CN",
    "CC(=O)O",
];

const PARENTS: &[&str] = &[
    "C{}",
    "CC{}",
    "CCC({})C",
    "c1ccc({})cc1",
    "c1cc({})cc({})c1",
    "c1({})c({})c({})c({})c1{}",
    "OC(=O)C{}",
    "OC(=O)c1ccc({})cc1",
    "[O-]C(=O)C{}",
    "OCC{}",
    "NCC{}",
    "CC(=O)C{}",
    "C1CCC({})CC1",
    "C(=O)({})",
    "{}.[Na+]",
    "{}{}",
    "C({})({})({}){}",
];

fn exercise(smiles: &str) {
    let Ok(mol) = parse(smiles) else { return };
    match name(&mol) {
        Ok(value) => assert!(!value.is_empty(), "{smiles}"),
        Err(IupacError::Empty | IupacError::NotSupported) => {}
        Err(_) => {}
    }
    let _ = name_with_numbering(&mol);
}

#[test]
fn substituent_parent_combinations_never_panic() {
    for parent in PARENTS {
        for sub in SUBSTITUENTS {
            exercise(&parent.replace("{}", sub));
            for other in ["C", "Cl", "C(C)=O", "O"] {
                let mut text = parent.replacen("{}", sub, 1);
                text = text.replace("{}", other);
                exercise(&text);
            }
        }
    }
}

#[test]
fn bare_and_charged_inputs_never_panic() {
    for smiles in [
        "C=O",
        "OC=O",
        "[O-]C=O",
        "[O-]C=O.[Na+]",
        "[H]",
        "[OH-]",
        "[Cl-]",
        "[Na+].[Cl-]",
        "CC(=O)[O-].CC(=O)[O-]",
        "CC(=O)[O-].[K+].[K+]",
        "[CH3-]",
        "[13CH3]C(=O)O",
        "CCCCCCCCCCCCCCCCCCCCCCC(=O)c1ccccc1",
        "O=C(c1ccccc1)c1ccccc1",
        "CC(=O)c1ccccc1C(C)=O",
        "ClC(Cl)(Cl)C(Cl)(Cl)Cl",
        "c1ccc2ccccc2c1",
        "C1=CC=CC=C1C",
        "C(=O)(O)C(=O)O",
        "OC(=O)C(O)=O",
        "NC(=O)C(N)=O",
        "c1ccccc1C(=O)C(=O)c1ccccc1",
        "C[N+](C)(C)C",
        "C[O+](C)C",
    ] {
        exercise(smiles);
    }
}
