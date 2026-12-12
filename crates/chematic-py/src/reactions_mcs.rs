//! Shared helpers of the Python `find_mcs*` entry points.

use super::*;

/// Comparison modes for `find_mcs_with_comparison_checked`; the strings were
/// validated by `build_mcs_config`.
pub(super) fn mcs_comparisons(
    atom_compare: &str,
    bond_compare: &str,
) -> (
    chematic_smarts::McsAtomComparison,
    chematic_smarts::McsBondComparison,
) {
    use chematic_smarts::{McsAtomComparison as A, McsBondComparison as B};
    let atom = match atom_compare {
        "any_heavy_atom" => A::AnyHeavyAtom,
        "rdkit_any_heavy_atom" => A::RdkitAnyHeavyAtom,
        "any" => A::Any,
        "isotopes" => A::Isotopes,
        _ => A::Elements,
    };
    let bond = match bond_compare {
        "order" => B::Order,
        "any" => B::Any,
        _ => B::OrderExact,
    };
    (atom, bond)
}

/// RDKit FMCS options shared by the `find_mcs*` entry points.
pub(super) fn mcs_rdkit_options(
    threshold: f64,
    match_valences: bool,
    ring_compare: &str,
    seed_smarts: Option<&str>,
    rdkit_view: bool,
) -> PyResult<chematic_smarts::McsRdkitOptions> {
    use chematic_smarts::McsRingCompare as R;
    let ring_compare = match ring_compare {
        "ignore" => R::IgnoreRingFusion,
        "permissive" => R::PermissiveRingFusion,
        "strict" => R::StrictRingFusion,
        other => {
            return Err(PyValueError::new_err(format!(
                "invalid ring_compare {other:?}: expected \"ignore\", \"permissive\", or \"strict\""
            )));
        }
    };
    let mut options = chematic_smarts::McsRdkitOptions::new()
        .with_threshold(threshold)
        .with_match_valences(match_valences)
        .with_ring_compare(ring_compare)
        .with_rdkit_view(rdkit_view);
    if let Some(seed) = seed_smarts {
        options = options.with_seed_smarts(seed);
    }
    Ok(options)
}

pub(super) fn find_mcs_resolved(
    refs: &[&chematic_core::Molecule],
    config: &chematic_smarts::McsConfig,
    objective: chematic_smarts::McsObjective,
    atom_compare: &str,
    bond_compare: &str,
    options: &chematic_smarts::McsRdkitOptions,
) -> PyResult<chematic_smarts::McsOutcome> {
    let (atom, bond) = mcs_comparisons(atom_compare, bond_compare);
    chematic_smarts::find_mcs_with_options_checked(refs, config, objective, atom, bond, options)
        .map_err(|error| PyValueError::new_err(error.to_string()))
}

/// Build a full `McsConfig` from the individual keyword arguments shared by
/// [`find_mcs`] and [`find_mcs_checked`] -- kept as one function so the two
/// entry points can never silently drift apart on how a given argument set
/// maps to `McsConfig`.
#[allow(clippy::too_many_arguments)]
pub(super) fn build_mcs_config(
    match_bonds: bool,
    min_atoms: usize,
    timeout_ms: Option<u64>,
    ring_matches_ring_only: bool,
    complete_rings_only: bool,
    atom_compare: &str,
    bond_compare: &str,
    match_chiral_tag: bool,
    match_charge: bool,
    match_isotope: bool,
    maximize_bonds: bool,
) -> PyResult<chematic_smarts::McsConfig> {
    use chematic_smarts::{AtomCompare, BondCompare, McsConfig};

    let atom_compare = match atom_compare {
        "elements" => AtomCompare::Elements,
        "any_heavy_atom" => AtomCompare::AnyHeavyAtom,
        "rdkit_any_heavy_atom" => AtomCompare::AnyHeavyAtom,
        "any" => AtomCompare::Any,
        // Resolved by `mcs_comparisons`; the McsConfig field is overridden.
        "isotopes" => AtomCompare::Elements,
        other => {
            return Err(PyValueError::new_err(format!(
                "invalid atom_compare {other:?}: expected \"elements\", \"any_heavy_atom\", \"rdkit_any_heavy_atom\", \"any\", or \"isotopes\""
            )));
        }
    };
    let bond_compare = match bond_compare {
        "order_or_aromatic" => BondCompare::OrderOrAromatic,
        "order" => BondCompare::OrderOrAromatic,
        "any" => BondCompare::Any,
        other => {
            return Err(PyValueError::new_err(format!(
                "invalid bond_compare {other:?}: expected \"order_or_aromatic\", \"order\", or \"any\""
            )));
        }
    };
    Ok(McsConfig {
        match_bonds,
        min_atoms,
        timeout_ms,
        ring_matches_ring_only,
        complete_rings_only,
        atom_compare,
        bond_compare,
        match_chiral_tag,
        match_charge,
        match_isotope,
        maximize_bonds,
        // A caller-set timeout is the search bound, as in RDKit `FindMCS`:
        // the default node cap would otherwise stop hard pairs with a
        // resource-limit error long before the timeout. An explicit
        // `max_search_nodes` still applies (callers set it afterwards).
        max_search_nodes: if timeout_ms.is_some() {
            None
        } else {
            McsConfig::default().max_search_nodes
        },
        ..McsConfig::default()
    })
}

/// Reconstruct a concrete `Mol` from a `QueryMolecule` produced by MCS search
/// by selecting the first input's observed atom and bond alternatives --
/// `None` when the query has no atoms (no common substructure).
pub(super) fn qmol_to_mol(qmol: &chematic_smarts::QueryMolecule) -> Option<Mol> {
    use chematic_core::{Atom, AtomIdx, BondOrder, Chirality, MoleculeBuilder, STEREO_H_SENTINEL};
    use chematic_smarts::{BondPrimitive, BondQuery};

    if qmol.atoms.is_empty() {
        return None;
    }

    // Choose the first input's bond order when MCS produced an observed-order OR.
    fn first_bond_order(q: &BondQuery) -> BondOrder {
        match q {
            BondQuery::Primitive(BondPrimitive::Double) => BondOrder::Double,
            BondQuery::Primitive(BondPrimitive::Triple) => BondOrder::Triple,
            BondQuery::Primitive(BondPrimitive::Aromatic) => BondOrder::Aromatic,
            BondQuery::Or(lhs, _) | BondQuery::And(lhs, _) => first_bond_order(lhs),
            _ => BondOrder::Single,
        }
    }

    // `build_query`/`molecule_to_query` never encode aromaticity as a per-atom
    // constraint (matches RDKit's own `CompareElements` representation) -- it's
    // carried entirely by the aromatic bond queries, so an atom is aromatic here
    // iff at least one of its query bonds is `BondPrimitive::Aromatic`.
    let mut aromatic_atoms = vec![false; qmol.atoms.len()];
    for (atom_idx, neighbors) in qmol.adj.iter().enumerate() {
        for (bond_idx, neighbor_idx) in neighbors {
            if first_bond_order(&qmol.bonds[*bond_idx].query) == BondOrder::Aromatic {
                aromatic_atoms[atom_idx] = true;
                aromatic_atoms[*neighbor_idx] = true;
            }
        }
    }

    let mut builder = MoleculeBuilder::new();
    let mut stereo_centers = Vec::new();
    for (idx, qa) in qmol.atoms.iter().enumerate() {
        let mut atom = Atom::wildcard();
        apply_atom_query(&mut atom, &qa.query);
        atom.aromatic = aromatic_atoms[idx];
        let neighbors = &qmol.adj[idx];
        let bracket_h = atom.hydrogen_count == Some(1);
        // A SMARTS tag can describe presence or orientation on an incomplete
        // frame. A concrete atom needs all four ligands, including bracket H.
        if atom.chirality.is_tetrahedral()
            && !atom.wildcard
            && matches!((neighbors.len(), bracket_h), (4, false) | (3, true))
        {
            let mut order: Vec<_> = neighbors.iter().map(|&(_, n)| n as u32).collect();
            if bracket_h {
                // Match the stored adjacency convention in MCS query construction.
                let h_position = usize::from(neighbors[0].1 < idx);
                order.insert(h_position, STEREO_H_SENTINEL);
            }
            atom.hydrogen_count = Some(u8::from(bracket_h));
            let center = builder.add_atom(atom);
            builder.set_stereo_neighbor_order(center, order);
            stereo_centers.push(center);
        } else {
            atom.chirality = Chirality::None;
            if bracket_h {
                atom.hydrogen_count = None;
            }
            builder.add_atom(atom);
        }
    }
    for (atom_idx, neighbors) in qmol.adj.iter().enumerate() {
        for (bond_idx, neighbor_idx) in neighbors {
            if atom_idx < *neighbor_idx {
                let order = first_bond_order(&qmol.bonds[*bond_idx].query);
                let _ = builder.add_bond(
                    AtomIdx(atom_idx as u32),
                    AtomIdx(*neighbor_idx as u32),
                    order,
                );
            }
        }
    }
    let mut mol = builder.build();
    retain_projectable_stereo(&mut mol, &stereo_centers);

    Some(Mol {
        num_rings_cache: Default::default(),
        inner: Arc::new(mol),
        props: Default::default(),
    })
}

// MCS emits a concrete element (or the first observed element in an OR)
// or an isotope-only wildcard, with any extra constraints in conjunctions.
fn apply_atom_query(atom: &mut chematic_core::Atom, query: &chematic_smarts::AtomQuery) {
    use chematic_core::{Chirality, Element};
    use chematic_smarts::{AtomPrimitive, AtomQuery};

    match query {
        AtomQuery::Primitive(AtomPrimitive::AtomicNum(number)) => {
            if let Some(element) = Element::from_atomic_number(*number) {
                atom.element = element;
                atom.wildcard = false;
                atom.hydrogen_count = None;
            }
        }
        AtomQuery::Primitive(AtomPrimitive::Charge(charge)) => atom.charge = *charge,
        AtomQuery::Primitive(AtomPrimitive::Isotope(mass)) => {
            atom.isotope = (*mass != 0).then_some(*mass);
        }
        AtomQuery::Primitive(AtomPrimitive::Chirality(1)) => {
            atom.chirality = Chirality::CounterClockwise;
        }
        AtomQuery::Primitive(AtomPrimitive::Chirality(2)) => atom.chirality = Chirality::Clockwise,
        AtomQuery::Primitive(AtomPrimitive::HCount(1)) if !atom.wildcard => {
            atom.hydrogen_count = Some(1);
        }
        AtomQuery::And(lhs, rhs) => {
            apply_atom_query(atom, lhs);
            apply_atom_query(atom, rhs);
        }
        AtomQuery::Or(lhs, _) => apply_atom_query(atom, lhs),
        _ => {}
    }
}

fn retain_projectable_stereo(
    mol: &mut chematic_core::Molecule,
    stereo_centers: &[chematic_core::AtomIdx],
) {
    use chematic_chem::{CipMode, assign_cip_with_mode};
    use chematic_core::{AtomIdx, Chirality, CipCode, Molecule, validate_valence};

    fn clear_projected_stereo(mol: &mut Molecule, center: AtomIdx) {
        mol.set_chirality(center, Chirality::None);
        mol.clear_stereo_neighbor_order(center);
        mol.set_hydrogen_count(center, None);
    }

    if stereo_centers.is_empty() {
        return;
    }

    // Dropped charge or isotope constraints can invalidate the valence or
    // make two previously distinct ligands equivalent in the result.
    for error in validate_valence(mol) {
        if mol.atom(error.atom).chirality.is_tetrahedral() {
            clear_projected_stereo(mol, error.atom);
        }
    }
    let cip = assign_cip_with_mode(mol, CipMode::Accurate).ok();
    for &center in stereo_centers {
        let code = cip.as_ref().and_then(|labels| labels.get(center));
        if !matches!(
            code,
            Some(CipCode::R | CipCode::S | CipCode::LowerR | CipCode::LowerS)
        ) {
            clear_projected_stereo(mol, center);
        }
    }
}
