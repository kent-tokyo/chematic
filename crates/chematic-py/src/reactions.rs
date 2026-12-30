//! Reaction (SMIRKS/MMP/BRICS/MCS), enumeration, and reaction-metric bindings.

use crate::Mol;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::sync::Arc;

#[path = "reactions_mcs.rs"]
mod mcs_helpers;
#[cfg(test)]
use mcs_helpers::qmol_to_mol;

#[path = "reactions/checked.rs"]
mod checked;
use checked::*;
#[path = "reactions/mcs.rs"]
mod mcs;
use mcs::*;

fn rejection_diagnostics_to_python<'py>(
    py: Python<'py>,
    diagnostics: Vec<Vec<chematic_rxn::ProductSanitizationDiagnostic>>,
) -> PyResult<Vec<Vec<Bound<'py, PyDict>>>> {
    diagnostics
        .into_iter()
        .map(|set| {
            set.into_iter()
                .map(|product| {
                    let item = PyDict::new(py);
                    item.set_item("product_index", product.product_index)?;
                    item.set_item("accepted", product.accepted)?;
                    item.set_item("reason", product.reason.map(|reason| reason.reason_code()))?;
                    let atoms: Vec<Bound<'py, PyDict>> = product
                        .atoms
                        .into_iter()
                        .map(|atom| {
                            let detail = PyDict::new(py);
                            detail.set_item("atom_index", atom.atom.0)?;
                            detail.set_item("atom_map", atom.template_map)?;
                            detail.set_item("element", atom.element.symbol())?;
                            detail.set_item(
                                "explicit_hydrogen_count",
                                atom.explicit_hydrogen_count,
                            )?;
                            detail.set_item("observed_valence", atom.observed_valence)?;
                            detail.set_item("max_allowed_valence", atom.max_allowed_valence)?;
                            Ok(detail)
                        })
                        .collect::<PyResult<_>>()?;
                    item.set_item("atoms", atoms)?;
                    Ok(item)
                })
                .collect()
        })
        .collect()
}

/// Test whether a reaction SMARTS pattern matches a reaction SMILES.
///
/// ``smarts``: reaction SMARTS (e.g. ``"[OH:1]>>[O-:1]"``).
/// ``reaction_smiles``: reaction SMILES in ``"R>>P"`` or ``"R>A>P"`` format.
///
///     ok = chematic.reaction_smarts_match("[OH]>>[O-]", "CCO>>CC[O-]")

#[pyfunction]
fn reaction_smarts_match(smarts: &str, reaction_smiles: &str) -> PyResult<bool> {
    let query = chematic_rxn::parse_reaction_query(smarts)
        .map_err(|e| PyValueError::new_err(format!("invalid reaction SMARTS: {e}")))?;
    let rxn = chematic_rxn::parse_reaction(reaction_smiles)
        .map_err(|e| PyValueError::new_err(format!("invalid reaction SMILES: {e}")))?;
    Ok(chematic_rxn::has_reaction_substructure_match(&rxn, &query))
}

/// Find all Matched Molecular Pairs (MMP) in a list of SMILES strings.
///
/// Returns a list of dicts, each with keys:
///   ``mol_a``, ``mol_b`` (canonical SMILES), ``core`` (shared scaffold),
///   ``fragment_a``, ``fragment_b`` (substituent SMILES containing ``[*]``).
///
/// Uses BRICS single-bond cuts. Pairs are deduplicated.
///
///     pairs = chematic.find_mmp(["c1ccccc1", "Cc1ccccc1", "Nc1ccccc1"])
///     for p in pairs:
///         print(f"{p['fragment_a']} → {p['fragment_b']} on {p['core']}")
#[pyfunction]
fn find_mmp<'py>(smiles: Vec<String>, py: Python<'py>) -> PyResult<Vec<Bound<'py, PyDict>>> {
    let mols: Vec<chematic_core::Molecule> = smiles
        .iter()
        .filter_map(|s| chematic_smiles::parse(s).ok())
        .collect();
    let refs: Vec<&chematic_core::Molecule> = mols.iter().collect();
    chematic_chem::find_mmp(&refs)
        .into_iter()
        .map(|pair| {
            let d = PyDict::new(py);
            d.set_item("mol_a", &pair.mol_a)?;
            d.set_item("mol_b", &pair.mol_b)?;
            d.set_item("core", &pair.core)?;
            d.set_item("fragment_a", &pair.fragment_a)?;
            d.set_item("fragment_b", &pair.fragment_b)?;
            Ok(d)
        })
        .collect()
}

/// R-group decomposition — split molecules into a scaffold core and variable R-groups.
///
/// ``scaffold_smarts``: SMARTS pattern defining the common scaffold.
/// ``mols``: list of :class:`Mol` objects to decompose.
///
/// Returns a list of dicts (one per input molecule), or ``None`` when the scaffold
/// does not match a particular molecule.  Each dict contains:
///   ``mol_idx``   (int)  — index in the input list,
///   ``core``      (str)  — scaffold SMILES with ``[*]`` at attachment points,
///   ``R1``, ``R2``, … (str) — SMILES for each R-group (``[*]`` marks attachment).
///
///     mols = [chematic.from_smiles(s) for s in ["CCc1ccccc1", "CCCc1ccccc1"]]
///     results = chematic.rgroup_decompose("c1ccccc1", mols)
///     # [{"mol_idx": 0, "core": "...", "R1": "[*]CC"}, ...]
#[pyfunction]
fn rgroup_decompose<'py>(
    scaffold_smarts: &str,
    mols: Vec<Mol>,
    py: Python<'py>,
) -> PyResult<Vec<Option<Bound<'py, PyDict>>>> {
    let refs: Vec<&chematic_core::Molecule> = mols.iter().map(|m| m.inner.as_ref()).collect();
    let results = chematic_chem::rgroup_decompose(scaffold_smarts, &refs)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    results
        .into_iter()
        .map(|opt| match opt {
            None => Ok(None),
            Some(r) => {
                let d = PyDict::new(py);
                d.set_item("mol_idx", r.mol_idx)?;
                d.set_item("core", &r.core_smiles)?;
                for (k, v) in &r.r_groups {
                    d.set_item(format!("R{k}"), v)?;
                }
                Ok(Some(d))
            }
        })
        .collect()
}

/// Label-stable R-group decomposition using mapped core attachment points.
///
/// This bounded RDKit-style surface accepts terminal mapped wildcards such as
/// ``c1cc([*:1])ccc1[*:2]`` and mapped core atoms such as
/// ``[c:1]1ccccc1``. Output wildcard atoms retain the corresponding map
/// number, so rows can be joined safely by ``R1``, ``R2``, and so on.
#[pyfunction]
fn rgroup_decompose_labeled<'py>(
    scaffold_smarts: &str,
    mols: Vec<Mol>,
    py: Python<'py>,
) -> PyResult<Vec<Option<Bound<'py, PyDict>>>> {
    let refs: Vec<&chematic_core::Molecule> = mols.iter().map(|m| m.inner.as_ref()).collect();
    let results = chematic_chem::rgroup_decompose_labeled(scaffold_smarts, &refs)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    labeled_rgroup_rows_to_python(results, py)
}

fn labeled_rgroup_rows_to_python<'py>(
    results: Vec<Option<chematic_chem::LabeledRGroupResult>>,
    py: Python<'py>,
) -> PyResult<Vec<Option<Bound<'py, PyDict>>>> {
    results
        .into_iter()
        .map(|opt| match opt {
            None => Ok(None),
            Some(r) => {
                let d = PyDict::new(py);
                d.set_item("mol_idx", r.mol_idx)?;
                d.set_item("Core", &r.core_smiles)?;
                for (label, value) in &r.r_groups {
                    d.set_item(format!("R{label}"), value)?;
                }
                Ok(Some(d))
            }
        })
        .collect()
}

/// Label-stable R-group decomposition returned as table columns.
///
/// The result mirrors RDKit's ``GetRGroupsAsColumns(asSmiles=True)`` shape:
/// ``Core`` and every discovered ``R<n>`` label map to a list parallel to the
/// input molecules. Missing core matches or substituents are represented by
/// ``None`` rather than silently dropping rows.
#[pyfunction]
fn rgroup_decompose_columns<'py>(
    scaffold_smarts: &str,
    mols: Vec<Mol>,
    py: Python<'py>,
) -> PyResult<Bound<'py, PyDict>> {
    let refs: Vec<&chematic_core::Molecule> = mols.iter().map(|m| m.inner.as_ref()).collect();
    let results = chematic_chem::rgroup_decompose_labeled(scaffold_smarts, &refs)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    labeled_rgroup_columns_to_python(results, py)
}

fn labeled_rgroup_columns_to_python<'py>(
    results: Vec<Option<chematic_chem::LabeledRGroupResult>>,
    py: Python<'py>,
) -> PyResult<Bound<'py, PyDict>> {
    let labels: std::collections::BTreeSet<u16> = results
        .iter()
        .flatten()
        .flat_map(|row| row.r_groups.keys().copied())
        .collect();

    let columns = PyDict::new(py);
    let core: Vec<Option<&str>> = results
        .iter()
        .map(|row| row.as_ref().map(|r| r.core_smiles.as_str()))
        .collect();
    columns.set_item("Core", core)?;
    for label in labels {
        let values: Vec<Option<&str>> = results
            .iter()
            .map(|row| {
                row.as_ref()
                    .and_then(|r| r.r_groups.get(&label).map(String::as_str))
            })
            .collect();
        columns.set_item(format!("R{label}"), values)?;
    }
    Ok(columns)
}

/// A parsed R-group core for repeated decomposition of molecule batches.
///
/// The prepared form has the same labelled output contract as
/// :func:`rgroup_decompose_labeled`, while avoiding repeated SMARTS parsing.
#[pyclass(name = "PreparedRGroupCore")]
struct PyPreparedRGroupCore {
    inner: chematic_chem::PreparedRGroupCore,
}

#[pymethods]
impl PyPreparedRGroupCore {
    #[new]
    fn new(scaffold_smarts: &str) -> PyResult<Self> {
        let inner = chematic_chem::PreparedRGroupCore::new(scaffold_smarts)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(Self { inner })
    }

    /// Return labelled rows parallel to the input molecules.
    fn decompose_labeled<'py>(
        &self,
        mols: Vec<Mol>,
        py: Python<'py>,
    ) -> PyResult<Vec<Option<Bound<'py, PyDict>>>> {
        let refs: Vec<&chematic_core::Molecule> = mols.iter().map(|m| m.inner.as_ref()).collect();
        let results = self
            .inner
            .decompose_labeled(&refs)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        labeled_rgroup_rows_to_python(results, py)
    }

    /// Return ``Core`` and ``R<n>`` columns parallel to the input molecules.
    fn decompose_columns<'py>(
        &self,
        mols: Vec<Mol>,
        py: Python<'py>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let refs: Vec<&chematic_core::Molecule> = mols.iter().map(|m| m.inner.as_ref()).collect();
        let results = self
            .inner
            .decompose_labeled(&refs)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        labeled_rgroup_columns_to_python(results, py)
    }
}

/// Detect activity cliffs in a set of molecules with known activity values.
///
/// An activity cliff is a structurally similar pair with a large activity difference —
/// a classic signal of SAR sensitivity. Common in MolScore and mol-eval type analyses.
///
/// ``mols``: list of :class:`Mol` objects.
/// ``activities``: list of floats (one per mol), e.g. pIC50 values.
/// ``sim_threshold``: minimum ECFP4 Tanimoto similarity to consider a pair (default 0.65).
/// ``cliff_delta``: minimum ``|activity_i − activity_j|`` to be a cliff (default 2.0).
///
/// Returns a list of dicts sorted by similarity descending, each containing:
///   ``mol_a_idx`` (int), ``mol_b_idx`` (int), ``similarity`` (float), ``activity_delta`` (float).
///
///     mols = [chematic.from_smiles(s) for s in ["c1ccccc1", "Cc1ccccc1"]]
///     cliffs = chematic.activity_cliffs(mols, [5.0, 8.5], sim_threshold=0.0, cliff_delta=2.0)
///     # [{"mol_a_idx": 0, "mol_b_idx": 1, "similarity": 0.xx, "activity_delta": 3.5}]
#[pyfunction]
#[pyo3(signature = (mols, activities, sim_threshold = 0.65, cliff_delta = 2.0))]
fn activity_cliffs<'py>(
    mols: Vec<Mol>,
    activities: Vec<f64>,
    sim_threshold: f32,
    cliff_delta: f64,
    py: Python<'py>,
) -> PyResult<Vec<Bound<'py, PyDict>>> {
    if mols.len() != activities.len() {
        return Err(PyValueError::new_err(format!(
            "mols and activities must have the same length (got {} and {})",
            mols.len(),
            activities.len()
        )));
    }
    let refs: Vec<&chematic_core::Molecule> = mols.iter().map(|m| m.inner.as_ref()).collect();
    let cliffs = chematic_chem::activity_cliffs(&refs, &activities, sim_threshold, cliff_delta);
    cliffs
        .into_iter()
        .map(|c| {
            let d = PyDict::new(py);
            d.set_item("mol_a_idx", c.mol_a_idx)?;
            d.set_item("mol_b_idx", c.mol_b_idx)?;
            d.set_item("similarity", c.similarity)?;
            d.set_item("activity_delta", c.activity_delta)?;
            Ok(d)
        })
        .collect()
}

/// Identify the reaction center: bonds broken/formed and atoms changed.
///
/// Returns a dict with keys:
///   ``broken_bonds`` (list of ``[i, j]`` atom index pairs),
///   ``formed_bonds`` (list of ``[i, j]`` atom index pairs),
///   ``changed_atoms`` (list of atom indices).
///
/// Atom indices use reactant-side numbering.
///
///     rc = chematic.find_reaction_center("CC(=O)Cl.[NH3]>>CC(=O)N.HCl")
///     print("broken:", rc["broken_bonds"])
///     print("formed:", rc["formed_bonds"])
#[pyfunction]
fn find_reaction_center<'py>(
    reaction_smiles: &str,
    py: Python<'py>,
) -> PyResult<Bound<'py, PyDict>> {
    let rxn = chematic_rxn::parse_reaction(reaction_smiles)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let center = chematic_rxn::find_reaction_center(&rxn);
    let d = PyDict::new(py);
    let broken: Vec<[usize; 2]> = center
        .broken_bonds
        .iter()
        .map(|(a, b)| [a.0 as usize, b.0 as usize])
        .collect();
    let formed: Vec<[usize; 2]> = center
        .formed_bonds
        .iter()
        .map(|(a, b)| [a.0 as usize, b.0 as usize])
        .collect();
    let changed: Vec<usize> = center.changed_atoms.iter().map(|a| a.0 as usize).collect();
    d.set_item("broken_bonds", broken)?;
    d.set_item("formed_bonds", formed)?;
    d.set_item("changed_atoms", changed)?;
    Ok(d)
}

/// E-factor (Environmental Factor) — waste-to-product mass ratio.
///
/// E-factor = waste_mass / product_mass.  Lower is greener.
/// Fine chemicals typically E=5–50; pharmaceuticals E=25–100.
///
///     ef = chematic.e_factor(waste_kg=90.0, product_kg=10.0)  # → 9.0
#[pyfunction]
fn e_factor(waste_mass: f64, product_mass: f64) -> f64 {
    chematic_rxn::e_factor(waste_mass, product_mass)
}

/// Process Mass Intensity (PMI) — total mass used per unit product mass.
///
/// PMI = (sum of all input masses) / product_mass. Lower is greener.
///
///     pmi = chematic.pmi_rxn([solvent_kg, reagent1_kg, reagent2_kg], product_kg)
#[pyfunction]
fn pmi_rxn(all_masses: Vec<f64>, product_mass: f64) -> f64 {
    chematic_rxn::pmi_rxn(&all_masses, product_mass)
}

/// Reaction Mass Efficiency (RME) — fraction of reactant mass in the product.
///
/// RME = product_mass / sum(reactant_masses). Range [0, 1].
///
///     rme = chematic.reaction_mass_efficiency([reactant1_g, reactant2_g], product_g)
#[pyfunction]
fn reaction_mass_efficiency(reactant_masses: Vec<f64>, product_mass: f64) -> f64 {
    chematic_rxn::reaction_mass_efficiency(&reactant_masses, product_mass)
}

/// Compute atom economy of a reaction (green chemistry metric).
///
/// A value of 100% means all atoms in reactants appear in the product.
///
///     ae = chematic.atom_economy("CC(=O)Cl.[NH3]>>CC(=O)N.HCl")
#[pyfunction]
fn atom_economy(reaction_smiles: &str) -> PyResult<f64> {
    let rxn = chematic_rxn::parse_reaction(reaction_smiles)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(chematic_rxn::atom_economy(&rxn))
}

/// Check whether a reaction SMILES is atom-balanced.
///
/// Returns a dict with keys:
///   ``balanced`` (bool), ``diff`` (list of str describing imbalances).
///
///     result = chematic.balance_check("C+O>>CO")
///     print(result["balanced"], result["diff"])
#[pyfunction]
fn balance_check<'py>(reaction_smiles: &str, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
    let rxn = chematic_rxn::parse_reaction(reaction_smiles)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let result = chematic_rxn::balance_check(&rxn);
    let d = PyDict::new(py);
    d.set_item("balanced", result.balanced)?;
    d.set_item("diff", result.diff())?;
    Ok(d)
}

/// Enumerate a combinatorial library from a SMIRKS template and fragment sets.
///
/// Args:
///     smirks: Reaction SMIRKS template (e.g. ``"[C:1]Cl.[N:2]>>[C:1][N:2]"``).
///     fragment_sets: List of SMILES lists — one list per reactant slot.
///                    All combinations across sets are generated.
///     max_size: Maximum library size (default 1_000_000).
///
/// Returns a list of product SMILES strings.
///
///     products = chematic.enumerate_library(
///         "[C:1]C(=O)Cl.[N:2]>>[C:1]C(=O)[N:2]",
///         [["c1ccccc1", "CC"], ["N", "CN"]],
///     )
#[pyfunction]
#[pyo3(signature = (smirks, fragment_sets, max_size = 1_000_000))]
fn enumerate_library(
    smirks: &str,
    fragment_sets: Vec<Vec<String>>,
    max_size: usize,
) -> PyResult<Vec<String>> {
    let parsed_sets: Vec<Vec<chematic_core::Molecule>> = fragment_sets
        .iter()
        .map(|set| {
            set.iter()
                .filter_map(|s| chematic_smiles::parse(s).ok())
                .collect()
        })
        .collect();
    let config = chematic_rxn::LibraryConfig {
        skip_failures: true,
        max_size: Some(max_size),
    };
    chematic_rxn::enumerate_library(smirks, parsed_sets, &config)
        .map(|mols| mols.iter().map(chematic_smiles::canonical_smiles).collect())
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Enumerate a 2-fragment combinatorial library (scaffold × building block).
///
/// Convenience alternative to ``enumerate_library(smirks, [scaffolds, building_blocks])``.
/// The most common combinatorial chemistry pattern: one scaffold set reacted with one
/// building-block set to produce all pairwise products.
///
///     products = chematic.enumerate_library_2way(
///         "[C:1]C(=O)Cl.[N:2]>>[C:1]C(=O)[N:2]",
///         scaffolds=["c1ccccc1C(=O)Cl", "CC(=O)Cl"],
///         building_blocks=["N", "CN"],
///     )
#[pyfunction]
#[pyo3(signature = (smirks, scaffolds, building_blocks, max_size = 1_000_000))]
fn enumerate_library_2way(
    smirks: &str,
    scaffolds: Vec<String>,
    building_blocks: Vec<String>,
    max_size: usize,
) -> PyResult<Vec<String>> {
    let parse_smiles_set = |set: Vec<String>| -> Vec<chematic_core::Molecule> {
        set.iter()
            .filter_map(|s| chematic_smiles::parse(s).ok())
            .collect()
    };
    let config = chematic_rxn::LibraryConfig {
        skip_failures: true,
        max_size: Some(max_size),
    };
    chematic_rxn::enumerate_library_2way(
        smirks,
        parse_smiles_set(scaffolds),
        parse_smiles_set(building_blocks),
        &config,
    )
    .map(|mols| mols.iter().map(chematic_smiles::canonical_smiles).collect())
    .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Enumerate a 3-fragment combinatorial library (scaffold × R1 × R2).
///
/// Convenience alternative to ``enumerate_library(smirks, [scaffolds, r1_set, r2_set])``.
/// Covers the common scaffold-decoration pattern with two variable positions.
///
///     products = chematic.enumerate_library_3way(
///         "[C:1]C(=O)Cl.[N:2]>>[C:1]C(=O)[N:2]",
///         scaffolds=["CC(=O)Cl"],
///         r1_set=["N", "CN"],
///         r2_set=["c1ccccc1", "CC"],
///     )
#[pyfunction]
#[pyo3(signature = (smirks, scaffolds, r1_set, r2_set, max_size = 1_000_000))]
fn enumerate_library_3way(
    smirks: &str,
    scaffolds: Vec<String>,
    r1_set: Vec<String>,
    r2_set: Vec<String>,
    max_size: usize,
) -> PyResult<Vec<String>> {
    let parse_smiles_set = |set: Vec<String>| -> Vec<chematic_core::Molecule> {
        set.iter()
            .filter_map(|s| chematic_smiles::parse(s).ok())
            .collect()
    };
    let config = chematic_rxn::LibraryConfig {
        skip_failures: true,
        max_size: Some(max_size),
    };
    chematic_rxn::enumerate_library_3way(
        smirks,
        parse_smiles_set(scaffolds),
        parse_smiles_set(r1_set),
        parse_smiles_set(r2_set),
        &config,
    )
    .map(|mols| mols.iter().map(chematic_smiles::canonical_smiles).collect())
    .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Compute Tanimoto similarity between two reaction SMILES using reaction fingerprints.
///
/// Parses both reaction SMILES, computes reaction fingerprints, and returns
/// the Tanimoto coefficient.
///
///     sim = chematic.tanimoto_reaction_fp("CC>>CO", "c1ccccc1>>c1ccccc1N")
///
/// Raises ``ValueError`` on invalid reaction SMILES.
#[pyfunction]
fn tanimoto_reaction_fp(rxn1: &str, rxn2: &str) -> PyResult<f64> {
    let r1 =
        chematic_rxn::parse_reaction(rxn1).map_err(|e| PyValueError::new_err(e.to_string()))?;
    let r2 =
        chematic_rxn::parse_reaction(rxn2).map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(chematic_fp::tanimoto_reaction_fp(&r1, &r2))
}

/// Check whether a reaction SMILES matches a reaction SMARTS pattern.
///
/// Returns ``True`` if the reaction matches the query pattern, ``False`` otherwise.
/// Equivalent to ``chematic.reaction_smarts_match`` but returns a simple bool
/// via SMARTS-based pattern matching rather than substructure query.
///
///     matched = chematic.query_reaction("CC>>CO", "[C:1]>>[C:1]O")
///
/// Raises ``ValueError`` on invalid reaction SMILES or SMARTS.
#[pyfunction]
fn query_reaction(reaction_smiles: &str, smarts: &str) -> PyResult<bool> {
    let rxn = chematic_rxn::parse_reaction(reaction_smiles)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let result = chematic_rxn::query_reaction(&rxn, smarts)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(result.is_complete_match)
}

/// Query a list of reaction SMILES against a single SMARTS pattern.
///
/// Returns a dict:
///   - ``total`` (int): total reactions processed
///   - ``matching`` (int): reactions that matched
///   - ``match_pct`` (float): match percentage (0–100)
///   - ``matches`` (list[(int, bool)]): per-reaction results as (original_index, matched)
///
/// Invalid SMILES are silently skipped (their indices will not appear in ``matches``).
///
/// Raises ``ValueError`` on invalid SMARTS.
///
///     rxns = ["CC>>CO", "CCCC>>CCCCO", "c1ccccc1>>c1ccccc1N"]
///     r = chematic.batch_query_reactions(rxns, "[C:1]>>[C:1]O")
///     print(r["matching"], "/", r["total"])
#[pyfunction]
fn batch_query_reactions<'py>(
    reactions: Vec<String>,
    smarts: &str,
    py: Python<'py>,
) -> PyResult<Bound<'py, PyDict>> {
    let mut valid: Vec<chematic_rxn::Reaction> = Vec::new();
    let mut original_indices: Vec<usize> = Vec::new();
    for (i, s) in reactions.iter().enumerate() {
        if let Ok(rxn) = chematic_rxn::parse_reaction(s) {
            valid.push(rxn);
            original_indices.push(i);
        }
    }
    let result = chematic_rxn::batch_query_reactions(&valid, smarts)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    // Remap indices from filtered slice back to original input indices
    let matches: Vec<(usize, bool)> = result
        .matches
        .iter()
        .map(|&(idx, matched)| (original_indices[idx], matched))
        .collect();
    let d = PyDict::new(py);
    d.set_item("total", result.total_reactions)?;
    d.set_item("matching", result.matching_reactions)?;
    d.set_item("match_pct", result.match_percentage)?;
    d.set_item("matches", matches)?;
    Ok(d)
}

/// Render a reaction SMILES as an SVG diagram.
///
/// Returns an SVG string showing reactants → products with an arrow and
/// the agents (``reactants>agents>products``) drawn smaller above it, like
/// RDKit's ``Draw.ReactionToImage(rxn)``. With atom maps, each product is
/// drawn with its kept atoms where its main reactant has them.
///
/// Keyword options: ``show_agents`` (default ``True``), ``show_atom_maps``
/// (write map numbers), ``highlight_by_reactant`` (RDKit's
/// ``highlightByReactant``), ``reactant_colors`` (CSS colors, cycled),
/// ``highlight_reaction_center`` (bonds broken, formed or changed and their
/// atoms, from the maps), ``reaction_center_color``, ``align_products``
/// (default ``True``), ``dark``, ``kekulize`` and ``background``.
///
///     svg = chematic.reaction_svg("CC(=O)Cl.[NH3]>>CC(=O)N.HCl")
///     with open("reaction.svg", "w") as f:
///         f.write(svg)
///
/// Raises ``ValueError`` on invalid reaction SMILES.
#[pyfunction]
#[pyo3(signature = (
    reaction_smiles,
    *,
    show_agents = true,
    show_atom_maps = false,
    highlight_by_reactant = false,
    reactant_colors = None,
    highlight_reaction_center = false,
    reaction_center_color = None,
    align_products = true,
    dark = false,
    kekulize = false,
    background = None,
))]
#[allow(clippy::too_many_arguments)]
fn reaction_svg(
    reaction_smiles: &str,
    show_agents: bool,
    show_atom_maps: bool,
    highlight_by_reactant: bool,
    reactant_colors: Option<Vec<String>>,
    highlight_reaction_center: bool,
    reaction_center_color: Option<String>,
    align_products: bool,
    dark: bool,
    kekulize: bool,
    background: Option<String>,
) -> PyResult<String> {
    let rxn = chematic_rxn::parse_reaction(reaction_smiles)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let defaults = chematic_depict::ReactionDrawOptions::default();
    let options = chematic_depict::ReactionDrawOptions {
        render: chematic_depict::RenderOptions {
            dark,
            kekulize,
            background: background.unwrap_or(defaults.render.background.clone()),
            ..chematic_depict::RenderOptions::default()
        },
        show_agents,
        show_atom_maps,
        highlight_by_reactant,
        reactant_colors: reactant_colors.unwrap_or_default(),
        highlight_reaction_center,
        reaction_center_color: reaction_center_color.unwrap_or(defaults.reaction_center_color),
        align_products,
        ..defaults
    };
    Ok(chematic_depict::depict_reaction_svg_with(
        &rxn,
        &options,
        &chematic_mol::stereo_depiction::depiction_with_stereo,
        &restereo,
    ))
}

/// A product's stereo redrawn on new coordinates (wedges chosen for them).
fn restereo(
    mol: &chematic_core::Molecule,
    layout: &chematic_depict::Layout,
) -> Option<chematic_core::Molecule> {
    chematic_mol::stereo_depiction::with_stereo_depiction_on(mol, layout, |d, _| Some(d.clone()))
}

/// 2D coordinates of each reaction component, as :func:`reaction_svg`
/// draws them (RDKit's ``Compute2DCoordsForReaction``, but with each
/// product drawn like its mapped reactant when ``align_products``).
///
/// Returns ``{"reactants": [...], "agents": [...], "products": [...]}``,
/// each a list with one ``[(x, y), ...]`` per molecule, in
/// :meth:`Mol.depict_data` units (y down).
///
/// Raises ``ValueError`` on invalid reaction SMILES.
#[pyfunction]
#[pyo3(signature = (reaction_smiles, *, align_products = true))]
fn reaction_coords<'py>(
    py: Python<'py>,
    reaction_smiles: &str,
    align_products: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let rxn = chematic_rxn::parse_reaction(reaction_smiles)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let l = chematic_depict::reaction_layouts(
        &rxn,
        align_products,
        &chematic_mol::stereo_depiction::depiction_with_stereo,
        &restereo,
    );
    let xy = |ls: &[chematic_depict::Layout]| -> Vec<Vec<(f64, f64)>> {
        ls.iter()
            .map(|l| l.coords.iter().map(|p| (p.x, p.y)).collect())
            .collect()
    };
    let d = PyDict::new(py);
    d.set_item("reactants", xy(&l.reactants))?;
    d.set_item("agents", xy(&l.agents))?;
    d.set_item("products", xy(&l.products))?;
    Ok(d)
}

/// Compute scaffold network statistics across a molecule library.
///
/// Returns a dict with three parallel lists:
///   - ``scaffolds``: canonical SMILES of each unique scaffold
///   - ``counts``: how many input molecules contain each scaffold
///   - ``parents``: index of the parent (simpler) scaffold, or ``None`` for root
///
/// Invalid SMILES are silently skipped.
///
///     result = chematic.scaffold_network_counts(smiles_list)
///     for smi, n in zip(result["scaffolds"], result["counts"]):
///         print(smi, n)
#[pyfunction]
fn scaffold_network_counts<'py>(
    smiles: Vec<String>,
    py: Python<'py>,
) -> PyResult<Bound<'py, PyDict>> {
    let mols: Vec<chematic_core::Molecule> = smiles
        .iter()
        .filter_map(|s| chematic_smiles::parse(s).ok())
        .collect();
    let net = chematic_chem::scaffold_network_with_counts(&mols);
    let scaffolds: Vec<String> = net
        .scaffolds
        .iter()
        .map(chematic_smiles::canonical_smiles)
        .collect();
    let d = PyDict::new(py);
    d.set_item("scaffolds", scaffolds)?;
    d.set_item("counts", net.counts)?;
    d.set_item("parents", net.parents)?;
    Ok(d)
}

/// Largest reactant (atom count, explicit H atoms included) the reaction
/// functions accept. Bounds matching work on untrusted input; 1,000 covers
/// explicit-H peptides and macrolides (it was 300, which refused 2 of the 400
/// BioTransformer corpus reactants with explicit H, #734).
const MAX_REACTANT_ATOMS: usize = 1_000;

/// Apply a SMIRKS reaction template to a list of reactant molecules.
///
/// Returns a list of product sets; each set is a list of Mol.
/// Raises ``ValueError`` on SMIRKS parse failure or reactant count mismatch.
///
/// **Stereochemistry**: when the reactant template contains ``@``/``@@`` stereo
/// descriptors, only reactant molecules whose chiral centres match the template
/// configuration are accepted (parity-aware comparison, SMILES write-order
/// independent). Templates without stereo descriptors match both enantiomers.
/// Product ``/`` and ``\\`` bonds define E/Z explicitly; a product double bond
/// with substituents at both ends but no direction markers removes carried E/Z
/// after all reactants are assembled, independent of reactant order.
///
///     products = chematic.run_smirks("[OH:1]>>[O-:1]", [mol])
///     # → [[product_mol], ...]
///
///     # Stereo-selective: only L-amino acids match this template
///     l_products = chematic.run_smirks("[N:1][C@@H:2](C)C(=O)O>>[N:1].[C@@H:2](C)C(=O)O", [mol])
#[pyfunction]
fn run_smirks(smirks: &str, reactants: Vec<Mol>) -> PyResult<Vec<Vec<Mol>>> {
    for mol in &reactants {
        if mol.inner.atom_count() > MAX_REACTANT_ATOMS {
            return Err(PyValueError::new_err(
                "reactant too large for run_smirks (max 1000 atoms, explicit H atoms included)",
            ));
        }
    }
    let refs: Vec<&chematic_core::Molecule> = reactants.iter().map(|m| m.inner.as_ref()).collect();
    chematic_rxn::run_reactants(smirks, &refs)
        .map(|sets| {
            sets.into_iter()
                .map(|set| set.into_iter().map(Mol::bare).collect())
                .collect()
        })
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

// ---------------------------------------------------------------------------
// Module definition
// ---------------------------------------------------------------------------

// ---------------------------------------------------------------------------
// Register
// ---------------------------------------------------------------------------

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyPreparedRGroupCore>()?;
    register_pyfunctions!(
        m,
        reaction_smarts_match,
        find_mmp,
        rgroup_decompose,
        rgroup_decompose_labeled,
        rgroup_decompose_columns,
        activity_cliffs,
        find_reaction_center,
        e_factor,
        pmi_rxn,
        reaction_mass_efficiency,
        atom_economy,
        balance_check,
        enumerate_library,
        enumerate_library_2way,
        enumerate_library_3way,
        tanimoto_reaction_fp,
        query_reaction,
        batch_query_reactions,
        reaction_svg,
        reaction_coords,
        scaffold_network_counts,
        run_smirks,
        run_smirks_checked,
        run_smirks_strict,
        find_mcs,
        find_mcs_checked,
        find_mcs_smarts_checked,
    )
}

#[cfg(test)]
mod mcs_projection_tests {
    use super::*;

    #[test]
    fn concrete_mcs_projection_uses_first_input_alternative() {
        for (first, second, atom_compare, bond_compare) in [
            (
                "NO",
                "CO",
                chematic_smarts::AtomCompare::Any,
                chematic_smarts::BondCompare::OrderOrAromatic,
            ),
            (
                "CO",
                "NO",
                chematic_smarts::AtomCompare::Any,
                chematic_smarts::BondCompare::OrderOrAromatic,
            ),
            (
                "C=N",
                "CN",
                chematic_smarts::AtomCompare::Elements,
                chematic_smarts::BondCompare::Any,
            ),
            (
                "CN",
                "C=N",
                chematic_smarts::AtomCompare::Elements,
                chematic_smarts::BondCompare::Any,
            ),
        ] {
            let left = chematic_smiles::parse(first).unwrap();
            let right = chematic_smiles::parse(second).unwrap();
            let config = chematic_smarts::McsConfig {
                atom_compare,
                bond_compare,
                ..Default::default()
            };
            let query = chematic_smarts::find_mcs_order_exact_checked(&[&left, &right], &config)
                .into_query();
            let projected = qmol_to_mol(&query).unwrap();
            assert_eq!(
                chematic_smiles::canonical_smiles(projected.inner.as_ref()),
                chematic_smiles::canonical_smiles(&left),
                "{first} versus {second}"
            );
        }
    }
}
