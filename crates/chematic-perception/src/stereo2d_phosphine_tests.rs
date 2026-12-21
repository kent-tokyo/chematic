use super::*;
use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};

#[test]
fn phosphine_wedge_does_not_distinguish_identical_ligands() {
    for isotope in [None, Some(13)] {
        let mut builder = MoleculeBuilder::new();
        let p = builder.add_atom(Atom::new(Element::P));
        let c1 = builder.add_atom(Atom::new(Element::C));
        let mut other = Atom::new(Element::C);
        other.isotope = isotope;
        let c2 = builder.add_atom(other);
        let f = builder.add_atom(Atom::new(Element::F));
        builder.add_bond(p, c1, BondOrder::Up).unwrap();
        builder.add_bond(p, c2, BondOrder::Single).unwrap();
        builder.add_bond(p, f, BondOrder::Single).unwrap();
        let mut mol = builder.build();
        let diagnostics = apply_ctab_local_parity_from_wedges_with_diagnostics(
            &mut mol,
            &[(0.0, 0.0), (1.0, 0.0), (-0.5, 1.0), (-0.5, -1.0)],
        );
        if isotope.is_some() {
            assert!(diagnostics.is_empty());
            assert!(mol.atom(p).chirality.is_tetrahedral());
            assert_eq!(mol.stereo_neighbor_order(p).unwrap().len(), 3);
        } else {
            assert_eq!(mol.atom(p).chirality, Chirality::None);
            assert_eq!(
                diagnostics[0].reason,
                StereoRejectionReason::UnsupportedCoordination
            );
        }
    }
}

#[test]
fn explicit_ordinary_hydrogen_does_not_make_methyl_groups_different() {
    for isotope in [None, Some(2)] {
        let mut builder = MoleculeBuilder::new();
        let p = builder.add_atom(Atom::new(Element::P));
        let c1 = builder.add_atom(Atom::new(Element::C));
        let c2 = builder.add_atom(Atom::new(Element::C));
        let f = builder.add_atom(Atom::new(Element::F));
        let mut hydrogen = Atom::new(Element::H);
        hydrogen.isotope = isotope;
        let h = builder.add_atom(hydrogen);
        builder.add_bond(p, c1, BondOrder::Up).unwrap();
        builder.add_bond(p, c2, BondOrder::Single).unwrap();
        builder.add_bond(p, f, BondOrder::Single).unwrap();
        builder.add_bond(c2, h, BondOrder::Single).unwrap();
        let mut mol = builder.build();
        let diagnostics = apply_ctab_local_parity_from_wedges_with_diagnostics(
            &mut mol,
            &[
                (0.0, 0.0),
                (1.0, 0.0),
                (-0.5, 1.0),
                (-0.5, -1.0),
                (-1.0, 1.5),
            ],
        );
        if isotope.is_some() {
            assert!(diagnostics.is_empty());
            assert!(mol.atom(p).chirality.is_tetrahedral());
        } else {
            assert_eq!(mol.atom(p).chirality, Chirality::None);
            assert!(diagnostics.iter().any(|d| d.atom == p));
        }
    }
}

#[test]
fn unknown_phosphine_bond_prevents_wedge_assignment() {
    let mut builder = MoleculeBuilder::new();
    let p = builder.add_atom(Atom::new(Element::P));
    let c = builder.add_atom(Atom::new(Element::C));
    let f = builder.add_atom(Atom::new(Element::F));
    let cl = builder.add_atom(Atom::new(Element::CL));
    builder.add_bond(p, c, BondOrder::Up).unwrap();
    let unknown = builder.add_bond(p, f, BondOrder::Single).unwrap();
    builder.add_bond(p, cl, BondOrder::Single).unwrap();
    let mut mol = builder.build();
    mol.set_bond_stereo_unspecified(unknown);
    let diagnostics = apply_ctab_local_parity_from_wedges_with_diagnostics(
        &mut mol,
        &[(0.0, 0.0), (1.0, 0.0), (-0.5, 1.0), (-0.5, -1.0)],
    );
    assert_eq!(mol.atom(p).chirality, Chirality::None);
    assert_eq!(
        diagnostics[0].reason,
        StereoRejectionReason::UnsupportedCoordination
    );
}

#[test]
fn phosphine_lone_pair_requires_neutral_single_bonded_phosphorus() {
    for (charge, bond_order) in [(1, BondOrder::Single), (0, BondOrder::Double)] {
        let mut builder = MoleculeBuilder::new();
        let mut atom = Atom::new(Element::P);
        atom.charge = charge;
        let p = builder.add_atom(atom);
        let c = builder.add_atom(Atom::new(Element::C));
        let f = builder.add_atom(Atom::new(Element::F));
        let cl = builder.add_atom(Atom::new(Element::CL));
        builder.add_bond(p, c, BondOrder::Up).unwrap();
        builder.add_bond(p, f, bond_order).unwrap();
        builder.add_bond(p, cl, BondOrder::Single).unwrap();
        let mol = builder.build();
        assert!(!is_stereogenic_phosphine_lone_pair(&mol, p, &[c, f, cl]));
    }
}

#[test]
fn dense_phosphine_graph_abstains_when_ligand_work_is_bounded() {
    let mut builder = MoleculeBuilder::new();
    let p = builder.add_atom(Atom::new(Element::P));
    let atoms: Vec<_> = (0..9)
        .map(|_| builder.add_atom(Atom::new(Element::C)))
        .collect();
    for (i, &atom) in atoms.iter().take(3).enumerate() {
        builder
            .add_bond(
                p,
                atom,
                if i == 0 {
                    BondOrder::Up
                } else {
                    BondOrder::Single
                },
            )
            .unwrap();
    }
    for i in 0..atoms.len() {
        for j in i + 1..atoms.len() {
            builder
                .add_bond(atoms[i], atoms[j], BondOrder::Single)
                .unwrap();
        }
    }
    let mut mol = builder.build();
    assert_eq!(
        crate::stereo_validation::bounded_substituent_signatures_distinct(
            &mol,
            p,
            &atoms[..3],
            32_768,
        ),
        None
    );
    let mut coords = vec![(0.0, 0.0); mol.atom_count()];
    coords[atoms[0].0 as usize] = (1.0, 0.0);
    coords[atoms[1].0 as usize] = (-0.5, 1.0);
    coords[atoms[2].0 as usize] = (-0.5, -1.0);
    let diagnostics = apply_ctab_local_parity_from_wedges_with_diagnostics(&mut mol, &coords);
    assert_eq!(mol.atom(p).chirality, Chirality::None);
    assert!(
        diagnostics
            .iter()
            .any(|d| d.atom == p && d.reason == StereoRejectionReason::UnsupportedCoordination)
    );
}
