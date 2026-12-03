//! Accurate CIP on two centre kinds RDKit's `rdCIPLabeler` (2026.09.3)
//! labels and the accurate engine used to leave unresolved:
//!
//! - a P/As centre with a hydrogen and a lone pair (`C[P@H]CC`), acyclic or
//!   in a saturated ring: the hydrogen is a real ligand and the lone pair the
//!   priority-zero phantom;
//! - an acyclic P centre whose two ester branches are enantiomorphic, which
//!   rule 5 labels `r`/`s`.
//!
//! Expected labels are RDKit 2026.09.3 `rdCIPLabeler.AssignCIPLabels` on
//! `Chem.MolFromSmiles`.

use chematic_chem::{CipMode, assign_cip_with_mode};
use chematic_core::CipCode;
use chematic_smiles::{parse, rdkit_parsed_molecule};

fn accurate_on_rdkit_model(smiles: &str, atom: u32) -> Option<CipCode> {
    let mol = parse(smiles).expect("parses");
    let mol = rdkit_parsed_molecule(&mol).unwrap_or(mol);
    assign_cip_with_mode(&mol, CipMode::Accurate)
        .expect("accurate CIP")
        .assignments
        .iter()
        .find(|(i, _)| i.0 == atom)
        .map(|&(_, c)| c)
}

const CASES: &[(&str, u32, CipCode)] = &[
    ("C[P@H]CC", 1, CipCode::R),
    ("C[P@@H]c1ccccc1", 1, CipCode::S),
    ("[P@@H](CC)C", 0, CipCode::R),
    ("C[As@H]CC", 1, CipCode::R),
    ("C[C@H]1CC[P@H]C1", 4, CipCode::R),
    ("C1[P@@H]CC[C@@H]1C", 1, CipCode::R),
    ("CCN1CC[As@H]1", 5, CipCode::R),
    ("C[C@@H]1CCCCn2c1nc1c(c2=O)C[P@@H]CC1", 14, CipCode::R),
    (
        "CC(C)C[C@@H](C)O[P@](=S)(S)O[C@@H](C)CC(C)C",
        7,
        CipCode::LowerR,
    ),
    (
        "CC(C)C[C@@H](C)O[P@@](=S)(S)O[C@@H](C)CC(C)C",
        7,
        CipCode::LowerS,
    ),
    (
        "O=[P@](O)(OC[C@H](Br)CBr)OC[C@@H](Br)CBr",
        1,
        CipCode::LowerS,
    ),
    (
        "CCCC[C@@H](CC)CO[P@H](=O)OC[C@@H](CC)CCCC",
        9,
        CipCode::LowerR,
    ),
];

#[test]
fn phosphorus_hydrogen_and_pseudoasymmetric_centres_match_rdkit() {
    for &(smiles, atom, want) in CASES {
        assert_eq!(
            accurate_on_rdkit_model(smiles, atom),
            Some(want),
            "{smiles}"
        );
    }
}
