//! Accurate CIP on molecules with dative bonds, as RDKit 2026.09.3
//! `rdCIPLabeler.AssignCIPLabels` labels them after `Chem.MolFromSmiles`:
//!
//! - a dative bond does not close a ring, so a double bond whose only small
//!   ring runs through it keeps its E/Z;
//! - a tagged carbon with four heavy neighbours (one dative, or a metal RDKit
//!   makes dative) and a hydrogen has the heavy neighbours as its ligands,
//!   in written order with the tag unchanged (`F[C@H](Cl)(Br)->C` is labelled
//!   as `F[C@](Cl)(Br)C`).

use chematic_chem::{CipMode, assign_accurate_cip_with_double_bond_labels, assign_cip_with_mode};
use chematic_core::CipCode;
use chematic_smiles::{parse, rdkit_parsed_molecule};

fn rdkit_model(smiles: &str) -> chematic_core::Molecule {
    let mol = parse(smiles).expect("parses");
    rdkit_parsed_molecule(&mol).unwrap_or(mol)
}

fn atom_labels(smiles: &str) -> Vec<(u32, CipCode)> {
    let mut out: Vec<_> = assign_cip_with_mode(&rdkit_model(smiles), CipMode::Accurate)
        .expect("accurate CIP")
        .assignments
        .iter()
        .map(|&(i, c)| (i.0, c))
        .collect();
    out.sort_by_key(|&(i, _)| i);
    out
}

#[test]
fn dative_bonds_do_not_close_small_rings_for_e_z() {
    let mol = rdkit_model("CC[C@@H]1CCN(C)C2=C/C3=N\\C(O)=C/C(->[C@H]3C=C21)C(F)(F)F");
    let (_, bonds) = assign_accurate_cip_with_double_bond_labels(&mol).expect("accurate CIP");
    let mut labels: Vec<_> = bonds
        .iter()
        .map(|&(b, code)| {
            let bond = mol.bond(b);
            let (x, y) = (
                bond.atom1.0.min(bond.atom2.0),
                bond.atom1.0.max(bond.atom2.0),
            );
            (x, y, code.as_str())
        })
        .collect();
    labels.sort_unstable();
    assert_eq!(labels, [(9, 10, "Z"), (11, 13, "E")]);
}

#[test]
fn five_position_centres_with_a_dative_or_metal_ligand_match_rdkit() {
    let cases: &[(&str, &[(u32, CipCode)])] = &[
        ("F[C@H](->C(C)C)(Cl)Br", &[(1, CipCode::R)]),
        ("F[C@H](Cl)(->C(C)C)Br", &[(1, CipCode::S)]),
        ("[C@H](F)(Cl)(->C(C)C)Br", &[(0, CipCode::S)]),
        ("F[C@H](Cl)(Br)->C(C)C", &[(1, CipCode::R)]),
        ("F[C@H](Cl)(Br)[Mg]", &[(1, CipCode::S)]),
        ("F[C@H](Cl)([Mg])Br", &[(1, CipCode::R)]),
        ("F[C@H](Cl)(Br)->[Mg]", &[(1, CipCode::S)]),
        ("OCCO[C@H]1(->C2=NCCN2)COc2ccccc2O1", &[(4, CipCode::S)]),
        // Two methyl ligands tie: no label.
        ("C[C@H](->C)(O)CC", &[]),
    ];
    for &(smiles, want) in cases {
        assert_eq!(atom_labels(smiles), want, "{smiles}");
    }
}
