//! CCD stereo modes: labels and coordinates of templates built from SMILES
//! with known CIP labels must reproduce those labels, and disagreements must
//! be caught.

use std::collections::BTreeMap;

use chematic_chem::{add_hydrogens, assign_cip};
use chematic_core::{BondOrder, Molecule};
use chematic_mol::{
    CcdAtom, CcdBond, CcdComponent, CcdCoordinates, CcdError, CcdStereoMode, CcdStereoStatus,
};

const CASES: &[&str] = &[
    "N[C@@H](C)C(=O)O",
    "N[C@H](C)C(=O)O",
    "C[C@H](O)[C@@H](N)C(=O)O",
    "F[C@](Cl)(Br)I",
    "C/C=C/C(=O)O",
    r"C/C=C\C(=O)O",
    r"C/C=C/C=C\C",
    "C[S@](=O)CC",
    "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
    "C[C@@H]1CC[C@H](C)CC1",
    r"F/C=C(\Cl)[C@H](C)O",
];

/// Labels by atom ID (`A3`) or double bond (`A1=A2`), lower-cased.
fn labels(mol: &Molecule) -> BTreeMap<String, String> {
    assign_cip(mol)
        .assignments
        .into_iter()
        .map(|(atom, code)| {
            let code = format!("{code:?}")
                .replace("LowerR", "r")
                .replace("LowerS", "s");
            let key = match code.as_str() {
                "E" | "Z" => {
                    let (other, _) = mol
                        .neighbors(atom)
                        .find(|&(_, b)| mol.bond(b).order == BondOrder::Double)
                        .unwrap();
                    format!("A{}=A{}", atom.0, other.0)
                }
                _ => format!("A{}", atom.0),
            };
            (key, code)
        })
        .collect()
}

/// A CCD template of `smiles` with embedded coordinates and CIP labels.
fn template(smiles: &str) -> (CcdComponent, BTreeMap<String, String>) {
    let mol = add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
    let coords = chematic_3d::embed_or_dreiding(&mol).coords;
    let expected = labels(&mol);
    let atoms = mol
        .atoms()
        .map(|(i, atom)| {
            let p = coords.get(i);
            CcdAtom {
                atom_id: format!("A{}", i.0),
                element: atom.element.symbol().to_string(),
                isotope: atom.isotope,
                charge: Some(atom.charge),
                aromatic: atom.aromatic,
                stereo_config: Some(
                    expected
                        .get(&format!("A{}", i.0))
                        .cloned()
                        .map_or_else(|| "N".into(), |c| c.to_ascii_uppercase()),
                ),
                model_coordinates: None,
                ideal_coordinates: Some([p.x, p.y, p.z]),
                extra_fields: BTreeMap::new(),
            }
        })
        .collect();
    let bonds = mol
        .bonds()
        .map(|(_, bond)| {
            let (a, b) = (bond.atom1.0, bond.atom2.0);
            let label = expected
                .get(&format!("A{a}=A{b}"))
                .or_else(|| expected.get(&format!("A{b}=A{a}")));
            CcdBond {
                atom_id_1: format!("A{a}"),
                atom_id_2: format!("A{b}"),
                value_order: match bond.order {
                    BondOrder::Double => "DOUB",
                    BondOrder::Triple => "TRIP",
                    _ => "SING",
                }
                .into(),
                aromatic: bond.order == BondOrder::Aromatic,
                stereo_config: Some(label.cloned().unwrap_or_else(|| "N".into())),
                extra_fields: BTreeMap::new(),
            }
        })
        .collect();
    let component = CcdComponent {
        component_id: "TST".into(),
        atoms,
        bonds,
        unhandled_tags: Vec::new(),
    };
    (component, expected)
}

#[test]
fn every_mode_reproduces_the_labels() {
    for smiles in CASES {
        let (component, expected) = template(smiles);
        assert!(!expected.is_empty(), "{smiles}");
        for mode in [
            CcdStereoMode::Coordinates,
            CcdStereoMode::CoordinatesChecked,
            CcdStereoMode::Declared,
            CcdStereoMode::StrictConsensus,
        ] {
            let result = component
                .to_molecule_with_stereo(mode, CcdCoordinates::Ideal)
                .unwrap_or_else(|e| panic!("{smiles} {mode:?}: {e}"));
            assert_eq!(labels(&result.molecule), expected, "{smiles} {mode:?}");
        }
    }
}

#[test]
fn every_flipped_label_is_detected() {
    for smiles in CASES {
        let (component, expected) = template(smiles);
        let flip = |label: &mut Option<String>| {
            let new = match label.as_deref() {
                Some("R") => "S",
                Some("S") => "R",
                Some("E") => "Z",
                Some("Z") => "E",
                _ => return false,
            };
            *label = Some(new.into());
            true
        };
        let mut flipped = Vec::new();
        for i in 0..component.atoms.len() {
            let mut bad = component.clone();
            if flip(&mut bad.atoms[i].stereo_config) {
                flipped.push(bad);
            }
        }
        for i in 0..component.bonds.len() {
            let mut bad = component.clone();
            if flip(&mut bad.bonds[i].stereo_config) {
                flipped.push(bad);
            }
        }
        assert_eq!(flipped.len(), expected.len(), "{smiles}");
        for bad in flipped {
            assert!(matches!(
                bad.to_molecule_with_stereo(CcdStereoMode::StrictConsensus, CcdCoordinates::Ideal),
                Err(CcdError::StereoConflict { .. })
            ));
            let checked = bad
                .to_molecule_with_stereo(CcdStereoMode::CoordinatesChecked, CcdCoordinates::Ideal)
                .unwrap();
            assert!(
                checked
                    .checks
                    .iter()
                    .any(|c| c.status == CcdStereoStatus::Conflict),
                "{smiles}"
            );
            assert_eq!(labels(&checked.molecule), expected, "{smiles}");
        }
    }
}

#[test]
fn missing_coordinates_are_an_error_except_for_declared() {
    let (mut component, _) = template(CASES[0]);
    component.atoms[0].ideal_coordinates = None;
    assert!(matches!(
        component.to_molecule_with_stereo(CcdStereoMode::Coordinates, CcdCoordinates::Ideal),
        Err(CcdError::MissingCoordinates { .. })
    ));
    assert!(
        component
            .to_molecule_with_stereo(CcdStereoMode::Declared, CcdCoordinates::Ideal)
            .is_ok()
    );
}

/// Alanine as a hand-written dictionary block, declared `S`.
#[test]
fn a_parsed_dictionary_block_agrees_with_its_label() {
    let text =
        include_str!("../../../scripts/validation/isomer_truth/tests/fixtures/mini_components.cif");
    let block = text.split("\ndata_").next().unwrap();
    let component = chematic_mol::parse_ccd_component(block).unwrap();
    let result = component
        .to_molecule_with_stereo(CcdStereoMode::StrictConsensus, CcdCoordinates::Ideal)
        .unwrap();
    assert_eq!(result.checks.len(), 1);
    assert_eq!(result.checks[0].atom_ids, ["C2"]);
    assert_eq!(result.checks[0].assigned.as_deref(), Some("S"));
}

#[test]
fn strict_consensus_leaves_undeclared_sites_unspecified() {
    let (mut component, expected) = template("N[C@@H](C)C(=O)O");
    for atom in &mut component.atoms {
        atom.stereo_config = Some("N".into());
    }
    let strict = component
        .to_molecule_with_stereo(CcdStereoMode::StrictConsensus, CcdCoordinates::Ideal)
        .unwrap();
    assert!(labels(&strict.molecule).is_empty());
    assert_eq!(strict.checks.len(), expected.len());
    assert!(
        strict
            .checks
            .iter()
            .all(|c| c.status == CcdStereoStatus::Undeclared && c.assigned.is_none())
    );
}

/// Moving the coordinates keeps every label. A mirror image flips R/S, which
/// strict consensus then reports, and keeps E/Z.
#[test]
fn rigid_motions_keep_labels_and_mirrors_flip_only_centres() {
    for (smiles, mirrored_conflicts) in [("F[C@](Cl)(Br)I", true), ("C/C=C/C", false)] {
        let (component, expected) = template(smiles);
        let moved = |sign: f64| {
            let mut copy = component.clone();
            for atom in &mut copy.atoms {
                let [x, y, z] = atom.ideal_coordinates.unwrap();
                // An axis cycle (a proper rotation), a mirror when `sign` is
                // -1, and a shift.
                atom.ideal_coordinates = Some([sign * y + 3.0, z - 2.0, x + 1.0]);
            }
            copy.to_molecule_with_stereo(CcdStereoMode::StrictConsensus, CcdCoordinates::Ideal)
        };
        assert_eq!(labels(&moved(1.0).unwrap().molecule), expected, "{smiles}");
        match moved(-1.0) {
            Err(CcdError::StereoConflict { .. }) => assert!(mirrored_conflicts, "{smiles}"),
            Ok(result) => {
                assert!(!mirrored_conflicts, "{smiles}");
                assert_eq!(labels(&result.molecule), expected, "{smiles}");
            }
            Err(other) => panic!("{smiles}: {other}"),
        }
    }
}
