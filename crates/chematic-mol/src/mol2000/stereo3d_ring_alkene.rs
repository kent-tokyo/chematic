//! Bridgeheads whose ring arms are distinguished by specified alkene stereo.
use super::*;
use chematic_core::CipCode;

/// For a 3D ring system with at least two specified ring alkenes, try each
/// otherwise unassigned carbon bridgehead separately. Geometry proposes a
/// parity; the accurate CIP engine must independently resolve its ligands.
/// Errors, unresolved ties, and degenerate geometry never produce a tag.
pub(super) fn perceive_ring_alkene_bridgeheads(mol: &mut Molecule, coords: &Coords3D) {
    if mol
        .bonds()
        .filter(|(_, bond)| bond.order == BondOrder::Double)
        .take(2)
        .count()
        < 2
    {
        return;
    }
    let ring = chematic_perception::ring_bond_flags(mol);
    let specified: Vec<_> = mol
        .bonds()
        .filter(|(idx, bond)| {
            ring[idx.0 as usize]
                && bond.order == BondOrder::Double
                && !mol.bond_stereo_is_unspecified(*idx)
                && [bond.atom1, bond.atom2].into_iter().all(|end| {
                    mol.neighbors(end)
                        .any(|(_, b)| b != *idx && mol.bond_direction(b).is_some())
                })
        })
        .map(|(_, bond)| bond.atom1)
        .collect();
    if specified.len() < 2 {
        return;
    }
    let labels = super::stereo3d_ring::ring_component_labels(mol, &ring);
    let candidates: Vec<_> = mol
        .atoms()
        .filter(|(idx, atom)| {
            atom.element == Element::C
                && atom.charge == 0
                && !atom.aromatic
                && atom.chirality == Chirality::None
                && mol.degree(*idx) == 3
                && chematic_core::implicit_hcount(mol, *idx) == 1
                && mol
                    .neighbors(*idx)
                    .all(|(_, b)| ring[b.0 as usize] && mol.bond(b).order == BondOrder::Single)
                && specified
                    .iter()
                    .filter(|&&atom| labels[atom.0 as usize] == labels[idx.0 as usize])
                    .take(2)
                    .count()
                    == 2
        })
        .map(|(idx, _)| idx)
        .collect();
    for idx in candidates {
        let mut order: Vec<_> = mol.neighbors(idx).map(|(n, _)| n.0).collect();
        order.push(STEREO_H_SENTINEL);
        let Some(chirality) = tetrahedral_chirality_from_3d(&order, idx, coords) else {
            continue;
        };
        let mut trial = mol.clone();
        trial.set_stereo_neighbor_order(idx, order.clone());
        trial.set_chirality(idx, chirality);
        let resolved =
            chematic_chem::cip::assign_cip_with_mode(&trial, chematic_chem::cip::CipMode::Accurate)
                .is_ok_and(|result| {
                    result.assignments.iter().any(|&(atom, code)| {
                        atom == idx
                            && matches!(
                                code,
                                CipCode::R | CipCode::S | CipCode::LowerR | CipCode::LowerS
                            )
                    })
                });
        if resolved {
            mol.set_stereo_neighbor_order(idx, order);
            mol.set_chirality(idx, chirality);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unmarked_ring_alkenes_do_not_authorize_bridgehead_assignment() {
        let input = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/fixtures/cipvs-3d-alkene/VS293-orig.mol"
        ));
        let (mut mol, _, xyz) = crate::parse_mol_with_coords_3d(input).unwrap();
        let coords = Coords3D {
            points: xyz
                .into_iter()
                .map(|(x, y, z)| Point3::new(x, y, z))
                .collect(),
        };
        let center = AtomIdx(13);
        assert!(mol.atom(center).chirality.is_tetrahedral());
        mol.set_chirality(center, Chirality::None);
        mol.clear_stereo_neighbor_order(center);
        let bonds: Vec<_> = mol.bonds().map(|(i, _)| i).collect();
        for bond in bonds {
            mol.clear_bond_direction(bond);
        }
        perceive_ring_alkene_bridgeheads(&mut mol, &coords);
        assert_eq!(mol.atom(center).chirality, Chirality::None);
    }
}
