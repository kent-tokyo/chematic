//! Stereo a V2000 CTAB gets from its 3D coordinates alone, against RDKit
//! 2026.09.3 `Chem.MolFromMolBlock` on the same block (embedded by RDKit's
//! ETKDG, seed 7, no parity or wedge markers).

use chematic_core::{AtomIdx, Chirality};
use chematic_mol::mol2000::read_mol_with_diagnostics;
use chematic_smiles::{canonical_smiles, parse, rdkit_canonical_smiles};

fn read(block: &str) -> chematic_core::Molecule {
    read_mol_with_diagnostics(block).unwrap().mol
}

/// RDKit's canonical SMILES once its reader has removed the hydrogens.
fn rdkit_smiles_of(mol: &chematic_core::Molecule) -> String {
    let mut mol = mol.clone();
    let hydrogens: Vec<AtomIdx> = mol
        .atoms()
        .filter(|(_, atom)| atom.element == chematic_core::Element::H)
        .map(|(idx, _)| idx)
        .collect();
    for idx in hydrogens {
        mol.set_hydrogen_count(idx, Some(0));
    }
    let heavy = chematic_smiles::rdkit_hydrogen_suppressed(&mol).unwrap();
    rdkit_canonical_smiles(&parse(&canonical_smiles(&heavy)).unwrap()).unwrap()
}

/// A centre whose hydrogen leans across the plane of its heavy neighbours
/// takes its configuration from the first three neighbours, as RDKit does
/// (RDKit: `C/N=C(/C)O[C@@H](C)CN`).
#[test]
fn a_distorted_centre_follows_its_first_three_neighbours() {
    let mol = read(include_str!(
        "fixtures/rdkit_3d_stereo/distorted_centre.mol"
    ));
    assert_eq!(rdkit_smiles_of(&mol), "C/N=C(/C)O[C@@H](C)CN");
}

/// The four bridgeheads of a 1-substituted adamantane are stereocentres
/// together (RDKit: `N[C@]12C[C@H]3C[C@H](C[C@H](C3)C1)C2`).
#[test]
fn adamantane_bridgeheads_are_read_from_coordinates() {
    let mol = read(include_str!("fixtures/rdkit_3d_stereo/adamantylamine.mol"));
    for centre in [1, 3, 5, 7] {
        assert_ne!(
            mol.atom(AtomIdx(centre)).chirality,
            Chirality::None,
            "atom {centre}"
        );
    }
    assert_eq!(
        rdkit_smiles_of(&mol),
        "N[C@]12C[C@H]3C[C@H](C[C@H](C3)C1)C2"
    );
}

/// An ordinary ring amine inverts, so RDKit gives it no configuration;
/// the ring carbon next to it keeps one
/// (RDKit: `CN1CCC[C@H]1CN1CCN(Cc2ccncc2)CC1`).
#[test]
fn a_ring_amine_gets_no_configuration() {
    let mol = read(include_str!("fixtures/rdkit_3d_stereo/ring_amine.mol"));
    assert_eq!(mol.atom(AtomIdx(1)).chirality, Chirality::None);
    assert_ne!(mol.atom(AtomIdx(5)).chirality, Chirality::None);
    assert_eq!(rdkit_smiles_of(&mol), "CN1CCC[C@H]1CN1CCN(Cc2ccncc2)CC1");
}

/// A ring sulfite's sulfur is a lone-pair centre RDKit reads from the
/// coordinates (RDKit: `C[C@H]1CO[S@@](=O)O1`).
#[test]
fn a_ring_sulfite_sulfur_is_read_from_coordinates() {
    let mol = read(include_str!("fixtures/rdkit_3d_stereo/cyclic_sulfite.mol"));
    assert!(mol.atom(AtomIdx(1)).chirality.is_tetrahedral());
    assert_eq!(rdkit_smiles_of(&mol), "C[C@H]1CO[S@@](=O)O1");
}

/// Square-planar, trigonal-bipyramidal and octahedral centres get RDKit's
/// non-tetrahedral tags from trans pairs of neighbours, with the
/// permutation RDKit gives the same block (neighbours in bond order).
#[test]
fn metal_centres_get_rdkit_non_tetrahedral_tags() {
    for (fixture, expected) in [
        (
            include_str!("fixtures/rdkit_3d_stereo/square_planar_pt.mol"),
            Chirality::SquarePlanar(chematic_core::SquarePlanarPermutation::SP1),
        ),
        (
            include_str!("fixtures/rdkit_3d_stereo/trigonal_bipyramidal_pt.mol"),
            Chirality::TrigonalBipyramidal(1),
        ),
        (
            include_str!("fixtures/rdkit_3d_stereo/octahedral_fe.mol"),
            Chirality::Octahedral(2),
        ),
    ] {
        let mol = read(fixture);
        let metal = AtomIdx(1);
        assert_eq!(mol.atom(metal).chirality, expected);
        let bond_order: Vec<u32> = mol.neighbors(metal).map(|(n, _)| n.0).collect();
        assert_eq!(
            mol.stereo_neighbor_order(metal),
            Some(bond_order.as_slice())
        );
    }
}
