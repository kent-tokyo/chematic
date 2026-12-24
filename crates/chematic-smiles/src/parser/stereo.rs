//! Parse-time ligand positions for stereocenters, including vacant sites.

use chematic_core::{
    Atom, AtomIdx, BondOrder, Chirality, Element, Molecule, STEREO_H_SENTINEL,
    STEREO_VACANT_SENTINEL,
};

use super::{Parser, StereoEntry};

/// Retain one or two unoccupied non-tetrahedral coordination sites.
/// RDKit places these sites immediately after the incoming ligand (or first
/// when the center starts a component) when interpreting a SMILES tag. More
/// incomplete centers retain their previous ligand-order representation.
pub(super) fn retain_vacant_sites(molecule: &mut Molecule, tagged_atoms: &[AtomIdx]) {
    for &center in tagged_atoms {
        let Some((class, _)) = molecule.atom(center).chirality.nontetrahedral() else {
            continue;
        };
        let Some(order) = molecule.stereo_neighbor_order(center) else {
            continue;
        };
        let missing = class
            .max_nbors()
            .saturating_sub(order.len().saturating_sub(1));
        if missing == 0 || missing > 2 {
            let order = order
                .iter()
                .copied()
                .filter(|&id| id != STEREO_VACANT_SENTINEL)
                .collect();
            molecule.set_stereo_neighbor_order(center, order);
        } else if missing == 2
            && let Some(position) = order.iter().position(|&id| id == STEREO_VACANT_SENTINEL)
        {
            let mut order = order.to_vec();
            order.splice(
                position..position,
                std::iter::repeat_n(STEREO_VACANT_SENTINEL, missing - 1),
            );
            molecule.set_stereo_neighbor_order(center, order);
        }
    }
}

/// Record the virtual ligand of a charge-separated sulfoxide. Like the
/// sulfur lone pair in a Molfile stereo frame, it uses the virtual-H sentinel.
/// It takes the first SMILES slot at a component root, otherwise the slot
/// after the incoming atom. Keep it ahead of ring digits and branches.
pub(super) fn retain_charged_sulfoxide_lone_pairs(
    molecule: &mut Molecule,
    tagged_atoms: &[AtomIdx],
) {
    for &center in tagged_atoms {
        let sulfur = molecule.atom(center);
        if sulfur.element != Element::S || sulfur.charge != 1 || !sulfur.chirality.is_tetrahedral()
        {
            continue;
        }
        let Some(order) = molecule.stereo_neighbor_order(center) else {
            continue;
        };
        if order.len() != 3 || molecule.degree(center) != 3 {
            continue;
        }
        if is_charged_sulfoxide(molecule, center) {
            let mut order = order.to_vec();
            // The lone pair is the second ligand, also when the centre is
            // written first (`[S@+]([O-])(C)CC`); with one ring-closure digit
            // RDKit reads the opposite tag (`CC1COCC[S@+]1[O-]`), which taking
            // the lone pair first instead is.
            let slot = usize::from(molecule.smiles_ring_closure_count(center) != 1);
            order.insert(slot, STEREO_H_SENTINEL);
            molecule.set_stereo_neighbor_order(center, order);
        }
    }
}

/// `[S+]([O-])(C)C` with single bonds: its stored neighbour order has the
/// lone pair as a fourth, hydrogen-like ligand.
pub(crate) fn is_charged_sulfoxide(molecule: &Molecule, center: AtomIdx) -> bool {
    let atom = molecule.atom(center);
    let single = |(_, bond)| {
        matches!(
            molecule.bond(bond).order,
            BondOrder::Single | BondOrder::Up | BondOrder::Down
        )
    };
    atom.element == Element::S
        && atom.charge == 1
        && molecule.degree(center) == 3
        && molecule.neighbors(center).all(single)
        && molecule
            .neighbors(center)
            .filter(|&(ligand, _)| molecule.atom(ligand).element == Element::C)
            .count()
            == 2
        && molecule.neighbors(center).any(|(ligand, _)| {
            let oxygen = molecule.atom(ligand);
            oxygen.element == Element::O && oxygen.charge == -1 && molecule.degree(ligand) == 1
        })
}

impl Parser<'_> {
    /// Start a stereo record for `atom_idx` if `atom` has chirality.
    pub(super) fn begin_stereo_if_chiral(
        atom: &Atom,
        atom_idx: AtomIdx,
        from_atom: Option<AtomIdx>,
        current_stereo: &mut Option<(AtomIdx, Vec<StereoEntry>)>,
    ) {
        if atom.chirality == Chirality::None {
            return;
        }
        let mut entries: Vec<StereoEntry> = Vec::new();
        if let Some(prev) = from_atom {
            entries.push(StereoEntry::Atom(prev));
        }
        if atom.chirality.nontetrahedral().is_some() {
            entries.push(StereoEntry::Vacant);
        }
        if atom.hydrogen_count.is_some_and(|h| h > 0) {
            entries.push(StereoEntry::ImplicitH);
        }
        *current_stereo = Some((atom_idx, entries));
    }
}
