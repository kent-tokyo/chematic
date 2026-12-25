//! Reaction text, nearest neighbours and SMILES table functions.

use super::*;

/// Normalize and re-serialize a reaction SMILES.
///
/// Parses the reaction SMILES and writes it back in canonical form.
/// Useful for standardizing reaction data before storing or comparing.
///
///     canon = chematic.write_reaction("CC(=O)Cl.[NH3]>>CC(=O)N.HCl")
#[pyfunction]
pub(super) fn write_reaction(reaction_smiles: &str) -> PyResult<String> {
    let rxn = chematic_rxn::parse_reaction(reaction_smiles)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(chematic_rxn::write_reaction(&rxn))
}

///
/// atom_economy = MW(desired products) / MW(all reactants) × 100.
/// Parse a MDL RXN V2000 or V3000 file and return the reaction SMILES.
///
/// A `$RXN V3000` header selects the V3000 reader. When a component carries
/// enhanced stereo groups (V3000 only), the result is reaction CXSMILES with
/// `a`/`&n`/`on` atom groups.
///
/// Raises ``ValueError`` on parse failure.
///
///     rxn_smiles = chematic.from_rxn_file(text)
///     ae = chematic.atom_economy(rxn_smiles)
#[pyfunction]
pub(super) fn from_rxn_file(text: &str) -> PyResult<String> {
    let rxn =
        chematic_mol::parse_rxn_file(text).map_err(|e| PyValueError::new_err(e.to_string()))?;
    let has_groups = rxn
        .reactants
        .iter()
        .chain(&rxn.agents)
        .chain(&rxn.products)
        .any(|mol| !mol.stereo_groups().is_empty());
    if has_groups {
        return chematic_rxn::write_reaction_cxsmiles(&rxn, false)
            .map_err(|e| PyValueError::new_err(e.to_string()));
    }
    Ok(chematic_rxn::write_reaction(&rxn))
}

/// Convert a reaction SMILES string to MDL RXN V2000 or V3000.
/// By default, use V2000 unless a reactant or product map exceeds 999.
///
/// With ``v3000=True`` the input may be reaction CXSMILES with enhanced
/// stereo atom groups; agents are written to an ``AGENT`` section and stereo
/// is kept as wedge bonds, 2D geometry and V3000 stereo collections.
///
/// Raises ``ValueError`` on invalid reaction SMILES.
///
///     block = chematic.to_rxn_file("CC(=O)Cl.[NH3]>>CC(=O)N.HCl")
#[pyfunction]
#[pyo3(signature = (reaction_smiles, v3000 = false))]
pub(super) fn to_rxn_file(reaction_smiles: &str, v3000: bool) -> PyResult<String> {
    if v3000 {
        let rxn = chematic_rxn::parse_reaction_cxsmiles(reaction_smiles)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        return Ok(chematic_mol::write_rxn_v3000(&rxn));
    }
    let rxn = chematic_rxn::parse_reaction(reaction_smiles)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(chematic_mol::write_rxn_file(&rxn))
}

/// Parse an MDL RXN V2000 file into the typed, loss-aware reaction-document
/// JSON contract shared with the WASM/Node bindings.
#[pyfunction]
pub(super) fn from_rxn_document_json(text: &str) -> PyResult<String> {
    let document =
        chematic_mol::parse_rxn_document(text).map_err(|e| PyValueError::new_err(e.to_string()))?;
    serde_json::to_string(&document).map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Write typed reaction-document JSON as MDL RXN V2000.
///
/// Rich fields with no RXN V2000 representation raise ``ValueError`` instead
/// of being silently discarded.
#[pyfunction]
pub(super) fn to_rxn_document_json(document_json: &str) -> PyResult<String> {
    let document = chematic_rxn::ReactionDocument::from_json_str(document_json)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_mol::write_rxn_document(&document).map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Find top-K nearest neighbors from precomputed fingerprint byte arrays.
///
/// More efficient than :func:`top_k_similar_fp` when the same ``db_fps`` list is
/// reused across multiple queries (fingerprints computed only once).
/// A fingerprint length mismatch raises ``ValueError``. Two all-zero
/// fingerprints compare as identical (1.0), matching the Rust API.
/// Zero-score candidates remain eligible, with ties ordered by input index.
///
///     db_fps = [mol.ecfp4() for mol in library]   # compute once
///     for query in queries:
///         hits = chematic.nearest_neighbors_from_fp(query.ecfp4(), db_fps, k=10)
///         for idx, score in hits:
///             print(library_smiles[idx], score)
#[pyfunction]
#[pyo3(signature = (query_fp, db_fps, k = 10))]
pub(super) fn nearest_neighbors_from_fp(
    query_fp: &[u8],
    db_fps: Vec<Bound<'_, PyAny>>,
    k: usize,
) -> PyResult<Vec<(usize, f64)>> {
    if k == 0 || db_fps.is_empty() {
        return Ok(Vec::new());
    }
    let db_fps = crate::fingerprint_similarity::fp_list(db_fps, "db_fps")?;
    let db_fps: Vec<&[u8]> = db_fps.iter().map(|f| f.as_slice()).collect();

    let query_popcount = crate::fingerprint_similarity::popcount(query_fp);
    let mut scores: Vec<(usize, f64)> = db_fps
        .iter()
        .enumerate()
        .map(|(index, fp)| {
            crate::fingerprint_similarity::tanimoto_bytes_with_counts(
                query_fp,
                fp,
                query_popcount,
                crate::fingerprint_similarity::popcount(fp),
            )
            .map(|score| (index, score))
            .map_err(|error| {
                PyValueError::new_err(format!(
                    "fingerprint length mismatch at db_fps[{index}]: {error}"
                ))
            })
        })
        .collect::<PyResult<_>>()?;
    scores.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    scores.truncate(k);
    Ok(scores)
}

/// Parse a ``.smi`` file (tab/space-separated SMILES + name) into (Mol, name) pairs.
///
/// Each line is ``SMILES[<tab>name]``. Lines with invalid SMILES are silently skipped.
/// Resource-limit failures are raised as ``ValueError`` rather than skipped.
/// Comment lines starting with ``#`` and blank lines are ignored.
/// Equivalent to RDKit's ``Chem.SmilesMolSupplier``.
///
///     records = chematic.parse_smi_file(open("library.smi").read())
///     for mol, name in records:
///         print(name, mol.mw)
#[pyfunction]
pub(super) fn parse_smi_file(content: &str) -> PyResult<Vec<(Mol, String)>> {
    let mut records = Vec::new();
    for result in chematic_smiles::parse_smi_file(content) {
        let (mol, name) = match result {
            Ok(record) => record,
            Err(chematic_smiles::SmilesError::ResourceLimit {
                resource,
                actual,
                limit,
            }) => {
                return Err(PyValueError::new_err(format!(
                    "SMILES {resource} exceeds limit {limit} (got {actual})"
                )));
            }
            Err(_) => continue,
        };
        records.push({
            (
                Mol {
                    num_rings_cache: Default::default(),
                    inner: Arc::new(mol),
                    props: Default::default(),
                },
                name,
            )
        });
    }
    Ok(records)
}

/// Write (Mol, name) pairs to ``.smi`` format.
///
/// Output format: ``SMILES<TAB>name<NEWLINE>`` per record (name omitted if empty).
/// Equivalent to RDKit's ``Chem.SmilesWriter``.
///
///     text = chematic.write_smi_file([(mol1, "cpd1"), (mol2, "cpd2")])
///     with open("output.smi", "w") as f:
///         f.write(text)
#[pyfunction]
pub(super) fn write_smi_file(records: Vec<(Mol, String)>) -> PyResult<String> {
    const MAX_RECORDS: usize = 100_000;
    const MAX_OUTPUT_BYTES: usize = 16 * 1024 * 1024;
    if records.len() > MAX_RECORDS {
        return Err(PyValueError::new_err(format!(
            "SMILES output exceeds maximum record count ({})",
            MAX_RECORDS
        )));
    }
    let mut out = String::new();
    for (mol, name) in &records {
        let smiles = chematic_smiles::canonical_smiles(&mol.inner);
        let line_bytes = smiles
            .len()
            .checked_add(name.len())
            .and_then(|n| n.checked_add(if name.is_empty() { 1 } else { 2 }))
            .ok_or_else(|| PyValueError::new_err("SMILES output size overflow"))?;
        if out
            .len()
            .checked_add(line_bytes)
            .is_none_or(|size| size > MAX_OUTPUT_BYTES)
        {
            return Err(PyValueError::new_err(format!(
                "SMILES output exceeds maximum size ({} bytes)",
                MAX_OUTPUT_BYTES
            )));
        }
        if name.is_empty() {
            out.push_str(&smiles);
        } else {
            out.push_str(&smiles);
            out.push('\t');
            out.push_str(name);
        }
        out.push('\n');
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// Register
// ---------------------------------------------------------------------------
