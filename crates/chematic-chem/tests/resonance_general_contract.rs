//! `enumerate_resonance` against structures recorded from RDKit 2026.09.3
//! `ResonanceMolSupplier` (same order, charges and bond orders).

use chematic_chem::{ResonanceError, ResonanceOptions, ResonanceStatus, enumerate_resonance};
use chematic_core::{BondOrder, Molecule, implicit_hcount};

type Structure = (Vec<i8>, Vec<u8>);

fn parse(smiles: &str) -> Molecule {
    chematic_smiles::parse(smiles).unwrap()
}

fn describe(molecule: &Molecule) -> Structure {
    let charges = molecule.atoms().map(|(_, a)| a.charge).collect();
    let orders = molecule
        .rdkit_bond_order()
        .into_iter()
        .map(|b| match molecule.bond(b).order {
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            _ => 1,
        })
        .collect();
    (charges, orders)
}

fn hydrogens(molecule: &Molecule) -> Vec<u8> {
    molecule
        .atoms()
        .map(|(i, _)| implicit_hcount(molecule, i))
        .collect()
}

fn check(smiles: &str, options: ResonanceOptions, expected: &[(&[i8], &[u8])]) {
    let input = parse(smiles);
    let result = enumerate_resonance(&input, &options).unwrap();
    assert_eq!(result.status(), ResonanceStatus::Complete, "{smiles}");
    let got: Vec<Structure> = result.iter().map(|m| describe(&m)).collect();
    let want: Vec<Structure> = expected
        .iter()
        .map(|(c, o)| (c.to_vec(), o.to_vec()))
        .collect();
    assert_eq!(got, want, "{smiles}");
    for structure in result.iter() {
        assert_eq!(hydrogens(&structure), hydrogens(&input), "{smiles}");
        assert_eq!(structure.atom_count(), input.atom_count(), "{smiles}");
    }
}

#[test]
fn anion_cation_and_charge_separated_systems() {
    let default = ResonanceOptions::default();
    check(
        "CC(=O)[O-]",
        default,
        &[(&[0, 0, -1, 0], &[1, 1, 2]), (&[0, 0, 0, -1], &[1, 2, 1])],
    );
    check(
        "NC(N)=[NH2+]",
        default,
        &[
            (&[1, 0, 0, 0], &[2, 1, 1]),
            (&[0, 0, 1, 0], &[1, 2, 1]),
            (&[0, 0, 0, 1], &[1, 1, 2]),
        ],
    );
    check(
        "[N-]=[N+]=N",
        default,
        &[
            (&[-1, 1, 0], &[2, 2]),
            (&[0, 1, -1], &[3, 1]),
            (&[-2, 1, 1], &[1, 3]),
        ],
    );
    check(
        "C=CC=C[CH2+]",
        default,
        &[
            (&[1, 0, 0, 0, 0], &[1, 2, 1, 2]),
            (&[0, 0, 1, 0, 0], &[2, 1, 1, 2]),
            (&[0, 0, 0, 0, 1], &[2, 1, 2, 1]),
        ],
    );
    check("C=CC=O", default, &[(&[0, 0, 0, 0], &[2, 1, 2])]);
}

#[test]
fn kekule_forms_are_listed_only_on_request() {
    let smiles = "O=C([O-])c1ccccc1";
    let default = ResonanceOptions::default();
    assert_eq!(
        enumerate_resonance(&parse(smiles), &default).unwrap().len(),
        2
    );
    let all = ResonanceOptions {
        kekule_all: true,
        ..default
    };
    check(
        smiles,
        all,
        &[
            (&[-1, 0, 0, 0, 0, 0, 0, 0, 0], &[1, 2, 1, 2, 1, 2, 1, 2, 1]),
            (&[-1, 0, 0, 0, 0, 0, 0, 0, 0], &[1, 2, 1, 1, 2, 1, 2, 1, 2]),
            (&[0, 0, -1, 0, 0, 0, 0, 0, 0], &[2, 1, 1, 2, 1, 2, 1, 2, 1]),
            (&[0, 0, -1, 0, 0, 0, 0, 0, 0], &[2, 1, 1, 1, 2, 1, 2, 1, 2]),
        ],
    );
}

#[test]
fn independent_systems_combine_and_limits_are_reported() {
    let molecule = parse("[O-]C(=O)CC(=O)[O-]");
    let full = enumerate_resonance(&molecule, &ResonanceOptions::default()).unwrap();
    assert_eq!(full.conjugated_system_count(), 2);
    assert_eq!(full.len(), 4);
    assert!(full.get(4).is_none());

    let capped = enumerate_resonance(
        &molecule,
        &ResonanceOptions {
            max_structures: 3,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(capped.len(), 3);
    assert_eq!(capped.status(), ResonanceStatus::StructureLimit);

    let stopped = enumerate_resonance(
        &molecule,
        &ResonanceOptions {
            max_steps: 1,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(stopped.status(), ResonanceStatus::StepLimit);
}

#[test]
fn moved_stereo_bonds_are_reported() {
    let result =
        enumerate_resonance(&parse(r"C/C=C/C=C/[CH2+]"), &ResonanceOptions::default()).unwrap();
    // Only the input drawing keeps both double bonds where they were written.
    let kept = (0..result.len())
        .filter(|&i| !result.changes_stereo_bond(i))
        .count();
    assert!(result.len() > 1);
    assert_eq!(kept, 1);
}

#[test]
fn unsupported_input_is_an_error() {
    let default = ResonanceOptions::default();
    let error = |smiles: &str, options: &ResonanceOptions| {
        enumerate_resonance(&parse(smiles), options).err()
    };
    assert!(matches!(
        error("C*", &default),
        Some(ResonanceError::QueryAtom { .. })
    ));
    assert!(matches!(
        error(
            "CC",
            &ResonanceOptions {
                max_structures: 0,
                ..default
            }
        ),
        Some(ResonanceError::InvalidLimit { .. })
    ));
}
