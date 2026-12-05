//! Reaction (SMIRKS/MMP/BRICS/MCS), enumeration, and reaction-metric bindings.

use crate::Mol;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::sync::Arc;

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
/// Returns an SVG string showing reactants → products with an arrow.
/// Equivalent to RDKit's ``Draw.ReactionToImage(rxn)``.
///
///     svg = chematic.reaction_svg("CC(=O)Cl.[NH3]>>CC(=O)N.HCl")
///     with open("reaction.svg", "w") as f:
///         f.write(svg)
///
/// Raises ``ValueError`` on invalid reaction SMILES.
#[pyfunction]
fn reaction_svg(reaction_smiles: &str) -> PyResult<String> {
    let rxn = chematic_rxn::parse_reaction(reaction_smiles)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(chematic_depict::depict_reaction_svg_prepared(
        &rxn,
        &chematic_depict::RenderOptions::default(),
        &chematic_mol::stereo_depiction::depiction_with_stereo,
    ))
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

/// Apply a SMIRKS while preserving every terminal outcome and typed reason.
///
/// ``rdkit_compat=True`` follows RDKit 2026.03.6 reaction semantics: reactant
/// ``@``/``@@`` do not restrict matching, and product tetrahedral tags follow
/// RDKit's inversion flags and bond orders (retain, invert, create, destroy,
/// and RDKit's raw tag copy when the neighbours cannot be traced). It returns
/// ``typed_unsupported`` when a product's stereo depends on a reactant bond
/// order the molecule does not record (``ambiguous_stereo_bond_order``) or
/// the native E/Z check rejected a match RDKit would accept
/// (``ez_reactant_template_semantics``).
/// ``product_atom_sources[set][product][atom]`` is ``(reactant_index,
/// reactant_atom_index)`` or ``None`` for a newly created product atom.
/// ``product_template_maps`` has the same nesting and contains each output
/// atom's template map label or ``None``. These align with the returned
/// product molecules' atom indices. With ``rdkit_compat=True``,
/// ``rejected_products`` lists the valence-rejected product sets as RDKit's
/// ``RunReactants`` returns them, each product paired with whether RDKit's
/// sanitization would accept it, and atoms carried over from a reactant
/// keep its atom map numbers (as RDKit copies them). This option does not
/// change :func:`run_smirks` semantics. ``rejection_diagnostics`` is aligned
/// with those sets and reports a stable ``valence``, ``aromaticity``,
/// ``kekulization`` or ``unknown`` reason plus bounded atom-level context.
struct CheckedReactionRefusal {
    status: &'static str,
    reason: &'static str,
    detail: String,
}

type CheckedReactionRun = (
    chematic_rxn::TracedReactionTransformReport,
    Vec<Vec<(chematic_rxn::TracedProduct, bool)>>,
    Vec<Vec<chematic_rxn::ProductSanitizationDiagnostic>>,
);

fn transform_error_refusal(error: chematic_rxn::TransformError) -> CheckedReactionRefusal {
    let reason = match &error {
        chematic_rxn::TransformError::ResourceLimit { .. } => "resource_limit",
        chematic_rxn::TransformError::ReactantCountMismatch { .. } => "reactant_count_mismatch",
        chematic_rxn::TransformError::SmirksParse(_) => "smirks_parse",
    };
    CheckedReactionRefusal {
        status: "typed_refusal",
        reason,
        detail: error.to_string(),
    }
}

fn execute_checked_reaction(
    smirks: &str,
    reactants: &[&chematic_core::Molecule],
    rdkit_compat: bool,
) -> Result<CheckedReactionRun, CheckedReactionRefusal> {
    let limits = chematic_rxn::ReactionTransformLimits::default();
    if rdkit_compat {
        return match chematic_rxn::run_reactants_traced_rdkit_2026_03_6_detailed(
            smirks, reactants, &limits,
        ) {
            Ok(chematic_rxn::RdkitDetailedProfileOutcome::Report(report)) => Ok((
                report.report,
                report.rejected_products,
                report.rejection_diagnostics,
            )),
            Ok(chematic_rxn::RdkitDetailedProfileOutcome::Unsupported(unsupported)) => {
                Err(CheckedReactionRefusal {
                    status: "typed_unsupported",
                    reason: unsupported.reason_code(),
                    detail:
                        "RDKit 2026.03.6 reaction semantics cannot be reproduced for this input"
                            .to_string(),
                })
            }
            Err(error) => Err(transform_error_refusal(error)),
        };
    }
    chematic_rxn::PreparedReaction::shared(smirks)
        .and_then(|prepared| {
            prepared.run_reactants_traced_with_rejection_diagnostics(reactants, &limits)
        })
        .map(|detailed| (detailed.report, Vec::new(), detailed.rejection_diagnostics))
        .map_err(transform_error_refusal)
}

fn set_checked_refusal(
    result: &Bound<'_, PyDict>,
    refusal: CheckedReactionRefusal,
) -> PyResult<()> {
    result.set_item("status", refusal.status)?;
    result.set_item("reason", refusal.reason)?;
    result.set_item("detail", refusal.detail)?;
    result.set_item("products", Vec::<Vec<Mol>>::new())?;
    result.set_item(
        "product_atom_sources",
        Vec::<Vec<Vec<Option<(usize, u32)>>>>::new(),
    )?;
    result.set_item("product_template_maps", Vec::<Vec<Vec<Option<u16>>>>::new())?;
    result.set_item("rejected_products", Vec::<Vec<(Mol, bool)>>::new())?;
    result.set_item(
        "rejection_diagnostics",
        Vec::<Vec<Bound<'_, PyDict>>>::new(),
    )?;
    result.set_item("accepted_matches", 0)?;
    result.set_item("applied_products", 0)?;
    result.set_item("valence_rejected_matches", 0)?;
    result.set_item("truncated_matches", false)?;
    Ok(())
}

#[pyfunction(signature = (smirks, reactants, rdkit_compat = false))]
fn run_smirks_checked<'py>(
    smirks: &str,
    reactants: Vec<Mol>,
    rdkit_compat: bool,
    py: Python<'py>,
) -> PyResult<Bound<'py, PyDict>> {
    let result = PyDict::new(py);
    if reactants
        .iter()
        .any(|mol| mol.inner.atom_count() > MAX_REACTANT_ATOMS)
    {
        set_checked_refusal(
            &result,
            CheckedReactionRefusal {
                status: "typed_refusal",
                reason: "reactant_too_large",
                detail: "max 1000 atoms per reactant, explicit H atoms included".to_string(),
            },
        )?;
        return Ok(result);
    }
    let refs: Vec<&chematic_core::Molecule> = reactants.iter().map(|m| m.inner.as_ref()).collect();
    let (report, rejected_products, rejection_diagnostics) =
        match execute_checked_reaction(smirks, &refs, rdkit_compat) {
            Ok(report) => report,
            Err(refusal) => {
                set_checked_refusal(&result, refusal)?;
                return Ok(result);
            }
        };
    set_checked_report_fields(
        py,
        &result,
        &report,
        rejected_products,
        rejection_diagnostics,
    )?;
    let (products, sources, maps) = traced_products_to_python(report.products);
    result.set_item("products", products)?;
    result.set_item("product_atom_sources", sources)?;
    result.set_item("product_template_maps", maps)?;
    Ok(result)
}

fn set_checked_report_fields(
    py: Python<'_>,
    result: &Bound<'_, PyDict>,
    report: &chematic_rxn::TracedReactionTransformReport,
    rejected_products: Vec<Vec<(chematic_rxn::TracedProduct, bool)>>,
    rejection_diagnostics: Vec<Vec<chematic_rxn::ProductSanitizationDiagnostic>>,
) -> PyResult<()> {
    let diagnostics = report.diagnostics;
    let rejected = rejected_products
        .into_iter()
        .map(|set| {
            set.into_iter()
                .map(|(product, accepted)| (Mol::bare(product.molecule), accepted))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    result.set_item("rejected_products", rejected)?;
    result.set_item(
        "rejection_diagnostics",
        rejection_diagnostics_to_python(py, rejection_diagnostics)?,
    )?;
    let status = if diagnostics.valence_rejected_matches > 0 || diagnostics.truncated_matches {
        if report.products.is_empty() {
            "typed_refusal"
        } else {
            "partial_products"
        }
    } else if report.products.is_empty() {
        "no_match"
    } else {
        "products"
    };
    result.set_item("status", status)?;
    result.set_item(
        "reason",
        if diagnostics.truncated_matches {
            Some("truncated_matches")
        } else if diagnostics.valence_rejected_matches > 0 {
            Some("product_valence")
        } else {
            None
        },
    )?;
    result.set_item("detail", Option::<String>::None)?;
    result.set_item("accepted_matches", diagnostics.accepted_matches)?;
    result.set_item("applied_products", diagnostics.applied_products)?;
    result.set_item(
        "valence_rejected_matches",
        diagnostics.valence_rejected_matches,
    )?;
    result.set_item("truncated_matches", diagnostics.truncated_matches)?;
    Ok(())
}

type PythonTracedProducts = (
    Vec<Vec<Mol>>,
    Vec<Vec<Vec<Option<(usize, u32)>>>>,
    Vec<Vec<Vec<Option<u16>>>>,
);

fn traced_products_to_python(
    report_products: Vec<Vec<chematic_rxn::TracedProduct>>,
) -> PythonTracedProducts {
    let mut products = Vec::with_capacity(report_products.len());
    let mut product_atom_sources = Vec::with_capacity(report_products.len());
    let mut product_template_maps = Vec::with_capacity(report_products.len());
    for set in report_products {
        let mut product_set = Vec::with_capacity(set.len());
        let mut source_set = Vec::with_capacity(set.len());
        let mut map_set = Vec::with_capacity(set.len());
        for traced in set {
            let sources = traced
                .atom_sources
                .into_iter()
                .map(|source| source.map(|s| (s.reactant, s.atom.0)))
                .collect::<Vec<_>>();
            map_set.push(traced.template_maps);
            source_set.push(sources);
            product_set.push(Mol::bare(traced.molecule));
        }
        products.push(product_set);
        product_atom_sources.push(source_set);
        product_template_maps.push(map_set);
    }
    (products, product_atom_sources, product_template_maps)
}

/// Apply a SMIRKS reaction template to a list of reactant molecules (strict mode).
///
/// Like :func:`run_smirks` but **does not carry substituents** into products.
/// Only atoms explicitly mapped in the product template are included.
/// Stereo filtering behaviour is identical to :func:`run_smirks`.
///
///     products = chematic.run_smirks_strict("[N:1][C:2]>>[N:1].[C:2]", [mol])
///     # → only the mapped N and C atoms; no R-groups attached
#[pyfunction]
fn run_smirks_strict(smirks: &str, reactants: Vec<Mol>) -> PyResult<Vec<Vec<Mol>>> {
    for mol in &reactants {
        if mol.inner.atom_count() > MAX_REACTANT_ATOMS {
            return Err(PyValueError::new_err(
                "reactant too large for run_smirks_strict (max 1000 atoms, explicit H atoms included)",
            ));
        }
    }
    let refs: Vec<&chematic_core::Molecule> = reactants.iter().map(|m| m.inner.as_ref()).collect();
    chematic_rxn::run_reactants_strict(smirks, &refs)
        .map(|sets| {
            sets.into_iter()
                .map(|set| set.into_iter().map(Mol::bare).collect())
                .collect()
        })
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Build a full `McsConfig` from the individual keyword arguments shared by
/// [`find_mcs`] and [`find_mcs_checked`] -- kept as one function so the two
/// entry points can never silently drift apart on how a given argument set
/// maps to `McsConfig`.
/// Comparison modes for `find_mcs_with_comparison_checked`; the strings were
/// validated by `build_mcs_config`.
fn mcs_comparisons(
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

fn find_mcs_resolved(
    refs: &[&chematic_core::Molecule],
    config: &chematic_smarts::McsConfig,
    objective: chematic_smarts::McsObjective,
    atom_compare: &str,
    bond_compare: &str,
) -> chematic_smarts::McsOutcome {
    let (atom, bond) = mcs_comparisons(atom_compare, bond_compare);
    chematic_smarts::find_mcs_with_comparison_checked(refs, config, objective, atom, bond)
}

#[allow(clippy::too_many_arguments)]
fn build_mcs_config(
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
        ..McsConfig::default()
    })
}

/// Reconstruct a concrete `Mol` from a `QueryMolecule` produced by MCS search
/// by selecting the first input's observed atom and bond alternatives --
/// `None` when the query has no atoms (no common substructure).
fn qmol_to_mol(qmol: &chematic_smarts::QueryMolecule) -> Option<Mol> {
    use chematic_core::{Atom, AtomIdx, BondOrder, Element, MoleculeBuilder};
    use chematic_smarts::{AtomPrimitive, AtomQuery, BondPrimitive, BondQuery};

    if qmol.atoms.is_empty() {
        return None;
    }

    fn extract_atomic_num(q: &AtomQuery) -> Option<u8> {
        match q {
            AtomQuery::Primitive(AtomPrimitive::AtomicNum(n)) => Some(*n),
            AtomQuery::And(lhs, rhs) => extract_atomic_num(lhs).or_else(|| extract_atomic_num(rhs)),
            AtomQuery::Or(lhs, _) => extract_atomic_num(lhs),
            _ => None,
        }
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
    for (idx, qa) in qmol.atoms.iter().enumerate() {
        let number = extract_atomic_num(&qa.query);
        let mut atom = if let AtomQuery::Primitive(AtomPrimitive::Isotope(mass)) = &qa.query {
            // atom_compare="isotopes": `[N*]`, any element with label N.
            let mut atom = Atom::wildcard();
            atom.isotope = (*mass != 0).then_some(*mass);
            atom
        } else if number == Some(0) {
            Atom::wildcard()
        } else {
            Atom::new(
                number
                    .and_then(Element::from_atomic_number)
                    .unwrap_or(Element::C),
            )
        };
        atom.aromatic = aromatic_atoms[idx];
        builder.add_atom(atom);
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
    Some(Mol {
        num_rings_cache: Default::default(),
        inner: Arc::new(builder.build()),
        props: Default::default(),
    })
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
    bond_compare="order_or_aromatic",
    match_chiral_tag=false,
    match_charge=false,
    match_isotope=false,
    maximize_bonds=true,
))]
#[allow(clippy::too_many_arguments)]
fn find_mcs(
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
) -> PyResult<Option<Mol>> {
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
        chematic_smarts::McsObjective::AtomCount,
        atom_compare,
        bond_compare,
    )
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
    bond_compare="order_or_aromatic",
    match_chiral_tag=false,
    match_charge=false,
    match_isotope=false,
    maximize_bonds=true,
    max_search_nodes=None,
))]
#[allow(clippy::too_many_arguments)]
fn find_mcs_checked(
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
) -> PyResult<(Option<Mol>, bool)> {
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
        chematic_smarts::McsObjective::AtomCount,
        atom_compare,
        bond_compare,
    );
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
/// Set `bond_count_first` for the bond-first objective used by RDKit FMCS.
/// `match_chiral_tag` retains absolute tetrahedral orientation with at least
/// three common bonds and chirality presence on smaller frames.
/// Non-tetrahedral and relative stereo raise a serialization error.
#[pyfunction]
#[pyo3(signature = (
    mols,
    match_bonds=true,
    min_atoms=1,
    timeout_ms=None,
    ring_matches_ring_only=false,
    complete_rings_only=false,
    atom_compare="elements",
    bond_compare="order_or_aromatic",
    maximize_bonds=true,
    max_search_nodes=None,
    *,
    match_charge=false,
    match_isotope=false,
    bond_count_first=false,
    match_chiral_tag=false,
    rdkit_view=false,
))]
#[allow(clippy::too_many_arguments)]
fn find_mcs_smarts_checked(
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
) -> PyResult<(Option<String>, bool)> {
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
    let objective = if bond_count_first {
        chematic_smarts::McsObjective::BondCount
    } else {
        chematic_smarts::McsObjective::AtomCount
    };
    let outcome = if rdkit_view {
        let (atom, bond) = mcs_comparisons(atom_compare, bond_compare);
        chematic_smarts::find_mcs_with_rdkit_view_checked(&refs, &config, objective, atom, bond)
            .map_err(|error| PyValueError::new_err(error.to_string()))?
    } else {
        find_mcs_resolved(&refs, &config, objective, atom_compare, bond_compare)
    };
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
            let query = chematic_smarts::find_mcs_with_config(&[&left, &right], &config);
            let projected = qmol_to_mol(&query).unwrap();
            assert_eq!(
                chematic_smiles::canonical_smiles(projected.inner.as_ref()),
                chematic_smiles::canonical_smiles(&left),
                "{first} versus {second}"
            );
        }
    }
}
