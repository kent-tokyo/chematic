//! Maximum common substructure bindings.

use super::mcs_helpers::{build_mcs_config, find_mcs_resolved, mcs_rdkit_options, qmol_to_mol};
use super::*;

/// RDKit `FindMCS` maximizes bonds first (`maximizeBonds=True`); the
/// atom-first objective is kept as an opt-in.
fn mcs_objective(bond_count_first: bool) -> chematic_smarts::McsObjective {
    if bond_count_first {
        chematic_smarts::McsObjective::BondCount
    } else {
        chematic_smarts::McsObjective::AtomCount
    }
}

/// Find the Maximum Common Substructure (MCS) of a list of molecules.
///
/// Returns the MCS as a Mol, or ``None`` when there is no common substructure.
/// If ``timeout_ms`` is reached before the search finishes, returns the best
/// result found so far -- indistinguishable here from an exhaustive result;
/// use [`find_mcs_checked`] when that distinction matters.
///
///     mcs = chematic.find_mcs([mol1, mol2])
///     if mcs: print(mcs.smiles)
///
///     # Ring-aware scaffold extraction
///     scaffold = chematic.find_mcs(mols, ring_matches_ring_only=True, complete_rings_only=True)
///
///     # Ignore element identity, match any heavy atom (scaffold hopping)
///     core = chematic.find_mcs(mols, atom_compare="any_heavy_atom")
#[pyfunction]
#[pyo3(signature = (
    mols,
    match_bonds=true,
    min_atoms=1,
    timeout_ms=None,
    ring_matches_ring_only=false,
    complete_rings_only=false,
    atom_compare="elements",
    bond_compare="order",
    match_chiral_tag=false,
    match_charge=false,
    match_isotope=false,
    maximize_bonds=true,
    *,
    threshold=1.0,
    match_valences=false,
    ring_compare="ignore",
    seed_smarts=None,
    bond_count_first=true,
))]
#[allow(clippy::too_many_arguments)]
pub(super) fn find_mcs(
    mols: Vec<Mol>,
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
    threshold: f64,
    match_valences: bool,
    ring_compare: &str,
    seed_smarts: Option<&str>,
    bond_count_first: bool,
) -> PyResult<Option<Mol>> {
    let options = mcs_rdkit_options(threshold, match_valences, ring_compare, seed_smarts, false)?;
    let config = build_mcs_config(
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
    )?;
    let refs: Vec<&chematic_core::Molecule> = mols.iter().map(|m| m.inner.as_ref()).collect();
    let qmol = find_mcs_resolved(
        &refs,
        &config,
        mcs_objective(bond_count_first),
        atom_compare,
        bond_compare,
        &options,
    )?
    .into_query();
    Ok(qmol_to_mol(&qmol))
}

/// Like [`find_mcs`], but also reports whether ``timeout_ms`` was reached
/// before the search finished exhaustively.
///
/// Returns a tuple ``(mcs, was_timed_out)``: ``mcs`` is the MCS as a Mol (or
/// ``None`` if there is no common substructure), and ``was_timed_out`` is
/// ``True`` if the deadline stopped the search before proving ``mcs``
/// optimal.  A search-node or input-size limit raises a typed
/// ``ChematicInputError(category="resource_limit", code="mcs_resource_limit")``
/// instead of being reported as ``was_timed_out=False``.
///
///     mcs, timed_out = chematic.find_mcs_checked(mols, timeout_ms=500)
///     if timed_out:
///         print("warning: MCS may not be optimal")
#[pyfunction]
#[pyo3(signature = (
    mols,
    match_bonds=true,
    min_atoms=1,
    timeout_ms=None,
    ring_matches_ring_only=false,
    complete_rings_only=false,
    atom_compare="elements",
    bond_compare="order",
    match_chiral_tag=false,
    match_charge=false,
    match_isotope=false,
    maximize_bonds=true,
    max_search_nodes=None,
    *,
    threshold=1.0,
    match_valences=false,
    ring_compare="ignore",
    seed_smarts=None,
    bond_count_first=true,
))]
#[allow(clippy::too_many_arguments)]
pub(super) fn find_mcs_checked(
    mols: Vec<Mol>,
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
    max_search_nodes: Option<usize>,
    threshold: f64,
    match_valences: bool,
    ring_compare: &str,
    seed_smarts: Option<&str>,
    bond_count_first: bool,
) -> PyResult<(Option<Mol>, bool)> {
    let options = mcs_rdkit_options(threshold, match_valences, ring_compare, seed_smarts, false)?;
    let mut config = build_mcs_config(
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
    )?;
    if let Some(limit) = max_search_nodes {
        config.max_search_nodes = Some(limit);
    }
    let refs: Vec<&chematic_core::Molecule> = mols.iter().map(|m| m.inner.as_ref()).collect();
    let outcome = find_mcs_resolved(
        &refs,
        &config,
        mcs_objective(bond_count_first),
        atom_compare,
        bond_compare,
        &options,
    )?;
    match outcome {
        chematic_smarts::McsOutcome::Exhaustive(qmol) => Ok((qmol_to_mol(&qmol), false)),
        chematic_smarts::McsOutcome::TimedOut(qmol) => Ok((qmol_to_mol(&qmol), true)),
        chematic_smarts::McsOutcome::ResourceLimited(_) => Err(crate::errors::input_error(
            "resource_limit",
            "mcs_resource_limit",
            "mcs",
            "MCS search reached its configured resource limit before proving the result optimal"
                .to_string(),
        )),
    }
}

/// Return the actual MCS query as SMARTS, preserving observed atom and bond
/// alternatives. The status distinguishes a partial timeout result.
///
/// Optional charge and isotope predicates are preserved for re-search.
/// `rdkit_view=True` searches RDKit-parity aromatic and cleanup views without
/// mutating the inputs. The query describes those prepared views; aromaticity
/// errors are raised and view preparation is outside `timeout_ms`.
/// `bond_count_first` (default) is the bond-first objective of RDKit FMCS
/// (`maximizeBonds=True`); `False` maximizes atoms first.
/// `match_chiral_tag` retains absolute tetrahedral orientation with at least
/// three common bonds and chirality presence on smaller frames.
/// Non-tetrahedral and relative stereo raise a serialization error.
/// RDKit FMCS options: `threshold` (fraction of inputs that must contain the
/// MCS), `match_valences`, `ring_compare` (`"ignore"`, `"permissive"`,
/// `"strict"` ring fusion) and `seed_smarts` (a fragment the MCS must contain,
/// ignored when not common to every input).
#[pyfunction]
#[pyo3(signature = (
    mols,
    match_bonds=true,
    min_atoms=1,
    timeout_ms=None,
    ring_matches_ring_only=false,
    complete_rings_only=false,
    atom_compare="elements",
    bond_compare="order",
    maximize_bonds=true,
    max_search_nodes=None,
    *,
    match_charge=false,
    match_isotope=false,
    bond_count_first=true,
    match_chiral_tag=false,
    rdkit_view=false,
    threshold=1.0,
    match_valences=false,
    ring_compare="ignore",
    seed_smarts=None,
))]
#[allow(clippy::too_many_arguments)]
pub(super) fn find_mcs_smarts_checked(
    mols: Vec<Mol>,
    match_bonds: bool,
    min_atoms: usize,
    timeout_ms: Option<u64>,
    ring_matches_ring_only: bool,
    complete_rings_only: bool,
    atom_compare: &str,
    bond_compare: &str,
    maximize_bonds: bool,
    max_search_nodes: Option<usize>,
    match_charge: bool,
    match_isotope: bool,
    bond_count_first: bool,
    match_chiral_tag: bool,
    rdkit_view: bool,
    threshold: f64,
    match_valences: bool,
    ring_compare: &str,
    seed_smarts: Option<&str>,
) -> PyResult<(Option<String>, bool)> {
    let options = mcs_rdkit_options(
        threshold,
        match_valences,
        ring_compare,
        seed_smarts,
        rdkit_view,
    )?;
    let mut config = build_mcs_config(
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
    )?;
    if let Some(limit) = max_search_nodes {
        config.max_search_nodes = Some(limit);
    }
    let refs: Vec<&chematic_core::Molecule> = mols.iter().map(|m| m.inner.as_ref()).collect();
    let objective = mcs_objective(bond_count_first);
    let outcome = find_mcs_resolved(
        &refs,
        &config,
        objective,
        atom_compare,
        bond_compare,
        &options,
    )?;
    let timed_out = outcome.was_timed_out();
    if outcome.was_resource_limited() {
        return Err(crate::errors::input_error(
            "resource_limit",
            "mcs_resource_limit",
            "mcs",
            "MCS search reached its configured resource limit before proving the result optimal"
                .to_string(),
        ));
    }
    let query = outcome.into_query();
    if query.atoms.is_empty() {
        return Ok((None, timed_out));
    }
    let smarts = chematic_smarts::mcs_query_to_smarts(&query)
        .map_err(|error| PyValueError::new_err(error.to_string()))?;
    Ok((Some(smarts), timed_out))
}
