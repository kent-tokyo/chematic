//! Bond, angle, out-of-plane and torsion term builders.

use super::*;

pub(super) type BondAdjacency = Vec<Vec<(usize, usize)>>;

pub(super) fn rdkit_adjacency(mol: &Molecule) -> (Vec<chematic_core::BondIdx>, BondAdjacency) {
    let order = rdkit_bond_order_with_added_hs(mol);
    let mut adjacency = vec![Vec::new(); mol.atom_count()];
    for &bond_index in &order {
        let bond = mol.bond(bond_index);
        let (first, second) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        adjacency[first].push((second, bond_index.0 as usize));
        adjacency[second].push((first, bond_index.0 as usize));
    }
    (order, adjacency)
}

pub(super) fn mmff_bond_terms(
    mol: &Molecule,
    order: &[chematic_core::BondIdx],
    parts: &PreparedParts,
) -> Vec<(usize, usize, f64, f64)> {
    let parameters: FxHashMap<(usize, usize), (f64, f64)> = parts
        .bonds
        .iter()
        .map(|&(i, j, r0, kb)| ((i.min(j), i.max(j)), (r0, kb)))
        .collect();
    order
        .iter()
        .filter_map(|&bond_index| {
            let bond = mol.bond(bond_index);
            let (i, j) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
            parameters
                .get(&(i.min(j), i.max(j)))
                .map(|&(r0, kb)| (i, j, r0, kb))
        })
        .collect()
}

pub(super) fn mmff_oop_terms(
    adjacency: &BondAdjacency,
    parts: &PreparedParts,
    types: &[u8],
    mmffs: bool,
) -> Vec<(usize, usize, usize, usize, f64)> {
    let parameters: FxHashMap<usize, f64> = parts.oops.iter().copied().collect();
    let mut terms = Vec::new();
    for center in 0..adjacency.len() {
        if adjacency[center].len() != 3 {
            continue;
        }
        let Some(&base_koop) = parameters.get(&center) else {
            continue;
        };
        let koop = if mmffs {
            let Some(value) = crate::mmff94_energy::mmff94s_oop(
                types[center],
                types[adjacency[center][0].0],
                types[adjacency[center][1].0],
                types[adjacency[center][2].0],
            ) else {
                continue;
            };
            value
        } else {
            base_koop
        };
        let idx = [
            adjacency[center][0].0,
            center,
            adjacency[center][1].0,
            adjacency[center][2].0,
        ];
        for permutation in [[0, 1, 2, 3], [0, 1, 3, 2], [2, 1, 3, 0]] {
            terms.push((
                idx[permutation[0]],
                idx[permutation[1]],
                idx[permutation[2]],
                idx[permutation[3]],
                koop,
            ));
        }
    }
    terms
}

pub(super) fn mmff_torsion_terms(
    mol: &Molecule,
    view: &Molecule,
    adjacency: &BondAdjacency,
    parts: &PreparedParts,
    types: &[u8],
    mmffs: bool,
) -> Vec<(usize, usize, usize, usize, f64, f64, f64)> {
    let parameters: FxHashMap<(usize, usize, usize, usize), (f64, f64, f64)> = parts
        .torsions
        .iter()
        .flat_map(|&(i, j, k, l, v1, v2, v3)| {
            [((i, j, k, l), (v1, v2, v3)), ((l, k, j, i), (v1, v2, v3))]
        })
        .collect();
    let torsion_end = |atom: usize| {
        adjacency[atom].len() > 1
            && !adjacency[atom].iter().any(|&(_, bond)| {
                mol.bond(chematic_core::BondIdx(bond as u32)).order == BondOrder::Triple
            })
    };
    let sp2_or_sp3 = |atom: usize| {
        let idx = AtomIdx(atom as u32);
        // RDKit treats these stereo-tagged atoms as SP2D, SP3D or SP3D2,
        // none of which is eligible as a central MMFF torsion atom.
        !matches!(
            view.atom(idx).chirality,
            chematic_core::Chirality::SquarePlanar(_)
                | chematic_core::Chirality::SquarePlanarUnnumbered
                | chematic_core::Chirality::TrigonalBipyramidal(_)
                | chematic_core::Chirality::Octahedral(_)
        ) && matches!(
            chematic_smarts::rdkit_hybridization(view, idx),
            Some(2) | Some(3)
        )
    };
    let mut terms = Vec::new();
    let mut seen = FxHashSet::default();
    for j in 0..adjacency.len() {
        if !torsion_end(j) {
            continue;
        }
        for &(k, central_bond) in &adjacency[j] {
            if !torsion_end(k)
                || !seen.insert((j.min(k), j.max(k)))
                || !(sp2_or_sp3(j) && sp2_or_sp3(k))
            {
                continue;
            }
            add_mmff_torsions_for_bond(
                &mut terms,
                view,
                adjacency,
                &parameters,
                types,
                mmffs,
                j,
                k,
                central_bond,
            );
        }
    }
    terms
}

#[allow(clippy::too_many_arguments)]
pub(super) fn add_mmff_torsions_for_bond(
    terms: &mut Vec<(usize, usize, usize, usize, f64, f64, f64)>,
    view: &Molecule,
    adjacency: &BondAdjacency,
    parameters: &FxHashMap<(usize, usize, usize, usize), (f64, f64, f64)>,
    types: &[u8],
    mmffs: bool,
    j: usize,
    k: usize,
    central_bond: usize,
) {
    for &(i, first_bond) in &adjacency[j] {
        if first_bond == central_bond {
            continue;
        }
        for &(l, second_bond) in &adjacency[k] {
            if second_bond == central_bond || second_bond == first_bond || l == i {
                continue;
            }
            if mmffs {
                if let Some(parameter) = crate::mmff94_minimizer::mmff_torsion_term_params_variant(
                    view, i, j, k, l, types, true,
                ) {
                    terms.push((i, j, k, l, parameter.v1, parameter.v2, parameter.v3));
                }
            } else if let Some(&(v1, v2, v3)) = parameters.get(&(i, j, k, l)) {
                terms.push((i, j, k, l, v1, v2, v3));
            }
        }
    }
}
