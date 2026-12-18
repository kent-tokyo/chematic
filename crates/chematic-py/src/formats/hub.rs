use super::*;
use pyo3::types::PyList;

fn hub_options(
    all_frames: bool,
    perceive_bonds: bool,
    bond_tolerance: Option<f64>,
    pdb_explicit_connectivity: bool,
) -> PyResult<chematic_mol::HubOptions> {
    if bond_tolerance.is_some_and(|value| !value.is_finite()) {
        return Err(PyValueError::new_err("bond_tolerance must be finite"));
    }
    let defaults = chematic_mol::HubOptions::default();
    Ok(chematic_mol::HubOptions {
        frames: if all_frames {
            chematic_mol::HubFrames::All
        } else {
            chematic_mol::HubFrames::Last
        },
        perceive_bonds,
        bond_tolerance: bond_tolerance.unwrap_or(defaults.bond_tolerance),
        pdb_explicit_connectivity,
        ..defaults
    })
}

/// Convert text between any two registered formats (Open Babel IDs such as
/// `xyz`, `sdf`, `pdb`, `g09`, `orca`, `nwo`, `tmol`; see `formats()`).
/// `input_format="auto"` detects it from `file_name` and the content.
/// `bond_tolerance` is the finite offset in Å added to the covalent-radius
/// sum during coordinate-based bond inference; None uses the default 0.40 Å.
/// With `pdb_explicit_connectivity=True`, use only PDB CONECT bonds under
/// the strict single-model profile; unlisted pairs remain unbonded.
/// `total_charge` sets the net charge of every structure read (overriding
/// any charge the file records), so that bond perception from coordinates
/// can place formal charges, e.g. `total_charge=1` for a pyridinium XYZ.
#[pyfunction]
#[pyo3(signature = (text, input_format, output_format, *, file_name=None, all_frames=false, perceive_bonds=true, bond_tolerance=None, pdb_explicit_connectivity=false, total_charge=None))]
#[allow(clippy::too_many_arguments)]
pub(super) fn convert(
    text: &Bound<'_, PyAny>,
    input_format: &str,
    output_format: &str,
    file_name: Option<&str>,
    all_frames: bool,
    perceive_bonds: bool,
    bond_tolerance: Option<f64>,
    pdb_explicit_connectivity: bool,
    total_charge: Option<i32>,
) -> PyResult<String> {
    let options = hub_options(
        all_frames,
        perceive_bonds,
        bond_tolerance,
        pdb_explicit_connectivity,
    )?;
    // A binary file (ChemDraw CDX) as `bytes`: read it as it is. The text
    // API takes it base64-encoded, and binary output stays base64.
    if let Ok(bytes) = text.cast::<pyo3::types::PyBytes>()
        && chematic_mol::hub_format(input_format).is_some_and(|f| f.id == "cdx")
    {
        let structures = chematic_mol::hub_read_bytes(input_format, bytes.as_bytes(), &options)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        return chematic_mol::hub_write(output_format, &structures, &options)
            .map_err(|e| PyValueError::new_err(e.to_string()));
    }
    let text = serialized_text(text)?;
    let input = if input_format.eq_ignore_ascii_case("auto") {
        chematic_mol::hub_detect_format(file_name, text)
            .ok_or_else(|| PyValueError::new_err("could not detect the input format"))?
    } else {
        input_format
    };
    let Some(q) = total_charge else {
        return chematic_mol::hub_convert(text, input, output_format, &options)
            .map_err(|e| PyValueError::new_err(e.to_string()));
    };
    let mut structures = chematic_mol::hub_read(input, text, &options)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    for s in &mut structures {
        s.charge = Some(q);
    }
    chematic_mol::hub_write(output_format, &structures, &options)
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Generate a screened 3D MOL2 from one SMILES and check chematic's MOL2 read-back.
///
/// The geometry and in-process read-back checks do not establish how every
/// external reader will interpret the output. Unsupported cases raise ValueError.
#[pyfunction]
#[pyo3(signature = (smiles, *, random_seed=42, max_seeds=2))]
pub(super) fn smiles_to_mol2_3d_checked(
    #[pyo3(from_py_with = serialized_text)] smiles: &str,
    random_seed: i32,
    max_seeds: usize,
) -> PyResult<String> {
    chematic_mol::hub_smiles_to_mol2_3d_checked(smiles, random_seed, max_seeds)
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Convert to MOL2 and return the text with selected source-graph risks.
/// This is not an exhaustive record of metadata lost during parsing or writing.
#[pyfunction]
#[pyo3(signature = (text, input_format, *, file_name=None, all_frames=false, perceive_bonds=true, bond_tolerance=None, pdb_explicit_connectivity=false))]
#[allow(clippy::too_many_arguments)]
pub(super) fn convert_to_mol2_with_report<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
    input_format: &str,
    file_name: Option<&str>,
    all_frames: bool,
    perceive_bonds: bool,
    bond_tolerance: Option<f64>,
    pdb_explicit_connectivity: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let input = if input_format.eq_ignore_ascii_case("auto") {
        chematic_mol::hub_detect_format(file_name, text)
            .ok_or_else(|| PyValueError::new_err("could not detect the input format"))?
    } else {
        input_format
    };
    let options = hub_options(
        all_frames,
        perceive_bonds,
        bond_tolerance,
        pdb_explicit_connectivity,
    )?;
    let report = chematic_mol::hub_convert_to_mol2_with_report(text, input, &options)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let json = serde_json::to_string(&report).map_err(|e| PyValueError::new_err(e.to_string()))?;
    materials::json_loads(py, &json)
}

/// Convert to MOL2, reading every record back before returning it.
///
/// Each record keeps the ordinary MOL2 text when it reads back to the source
/// identity, else uses a screened 3D MOL2 conformer, else (when
/// `allow_mol_fallback`) a checked 2D V2000 MOL block. The returned dict has
/// `text` (the MOL2 file, or None unless every record is MOL2), `records`
/// (per record: `format`, `method`, `text`, `expected_identity`,
/// `plain_mol2_identity`, `plain_mol2_preserved`, `reason`) and the counts
/// `mol2_records`, `mol_records`, `refused_records` and `plain_mol2_losses`.
/// The checks use chematic's readers; other readers can still differ.
#[pyfunction]
#[pyo3(signature = (text, input_format, *, file_name=None, random_seed=42, max_seeds=2, allow_mol_fallback=true, all_frames=false, perceive_bonds=true, bond_tolerance=None, pdb_explicit_connectivity=false))]
#[allow(clippy::too_many_arguments)]
pub(super) fn convert_to_mol2_checked<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
    input_format: &str,
    file_name: Option<&str>,
    random_seed: i32,
    max_seeds: usize,
    allow_mol_fallback: bool,
    all_frames: bool,
    perceive_bonds: bool,
    bond_tolerance: Option<f64>,
    pdb_explicit_connectivity: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let input = if input_format.eq_ignore_ascii_case("auto") {
        chematic_mol::hub_detect_format(file_name, text)
            .ok_or_else(|| PyValueError::new_err("could not detect the input format"))?
    } else {
        input_format
    };
    let options = hub_options(
        all_frames,
        perceive_bonds,
        bond_tolerance,
        pdb_explicit_connectivity,
    )?;
    let check = chematic_mol::HubMol2CheckOptions {
        random_seed,
        max_seeds,
        allow_mol_fallback,
    };
    let result = chematic_mol::hub_convert_to_mol2_checked(text, input, &options, &check)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let json = serde_json::to_string(&result).map_err(|e| PyValueError::new_err(e.to_string()))?;
    materials::json_loads(py, &json)
}

/// Return checked 3D MOL2, or checked 2D V2000 if MOL2 fails.
/// The result is (text, format, mol2_rejection), with a reason on fallback.
/// The in-process identity checks cannot guarantee other readers agree.
#[pyfunction]
#[pyo3(signature = (smiles, *, random_seed=42, max_seeds=2))]
pub(super) fn smiles_to_mol2_or_mol_checked(
    #[pyo3(from_py_with = serialized_text)] smiles: &str,
    random_seed: i32,
    max_seeds: usize,
) -> PyResult<(String, &'static str, Option<String>)> {
    let result = chematic_mol::hub_smiles_to_mol2_or_mol_checked(smiles, random_seed, max_seeds)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok((result.text, result.format, result.mol2_rejection))
}

/// Read every structure of a file as dictionaries (title, atomic_numbers,
/// positions, cell, charges, energy, properties, residues, and `mol`: the
/// molecular graph, with bonds perceived for coordinate-only formats).
/// `bond_tolerance` is the finite offset in Å used for coordinate-based bonds;
/// None uses the default 0.40 Å.
/// `pdb_explicit_connectivity=True` selects the strict CONECT-only PDB graph.
#[pyfunction]
#[pyo3(signature = (text, input_format, *, file_name=None, all_frames=false, perceive_bonds=true, bond_tolerance=None, pdb_explicit_connectivity=false))]
#[allow(clippy::too_many_arguments)]
pub(super) fn read_structures<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
    input_format: &str,
    file_name: Option<&str>,
    all_frames: bool,
    perceive_bonds: bool,
    bond_tolerance: Option<f64>,
    pdb_explicit_connectivity: bool,
) -> PyResult<Bound<'py, PyList>> {
    let input = if input_format.eq_ignore_ascii_case("auto") {
        chematic_mol::hub_detect_format(file_name, text)
            .ok_or_else(|| PyValueError::new_err("could not detect the input format"))?
    } else {
        input_format
    };
    let options = hub_options(
        all_frames,
        perceive_bonds,
        bond_tolerance,
        pdb_explicit_connectivity,
    )?;
    let structures = chematic_mol::hub_read(input, text, &options)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let list = PyList::empty(py);
    for s in &structures {
        let dict = materials::json_loads(py, &s.to_json().to_string())?;
        let mol = s
            .graph(&options)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        dict.set_item("mol", Mol::bare(mol))?;
        list.append(dict)?;
    }
    Ok(list)
}

/// Registered conversion formats: [{id, aliases, description, read, write}].
#[pyfunction]
pub(super) fn formats<'py>(py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
    py.import("json")?
        .call_method1("loads", (chematic_mol::hub_formats_json().to_string(),))
}

/// Format ID for a file from its name and/or content, or None.
#[pyfunction]
#[pyo3(signature = (file_name=None, text=""))]
pub(super) fn detect_format(file_name: Option<&str>, text: &str) -> Option<&'static str> {
    chematic_mol::hub_detect_format(file_name, text)
}

/// Compare two molecules aspect by aspect.
///
/// Returns ``same``, ``worst``, ``source_smiles``, ``target_smiles`` and
/// ``aspects``: one dict per aspect (``atoms``, ``connectivity``,
/// ``bond_orders``, ``charges``, ``hydrogens``, ``isotopes``,
/// ``tetrahedral_stereo``, ``double_bond_stereo``, ``atom_maps``) with
/// ``status`` (``preserved``, ``normalized``, ``inferred``, ``unverified``,
/// ``lost``, ``changed``), ``detail`` and ``source_atoms``.
#[pyfunction]
pub(super) fn diff_molecules<'py>(
    py: Python<'py>,
    source: PyRef<'py, crate::Mol>,
    target: PyRef<'py, crate::Mol>,
) -> PyResult<Bound<'py, PyDict>> {
    let diff = chematic_mol::chem_diff::diff_molecules(&source.inner, &target.inner);
    let mut value =
        serde_json::to_value(&diff).map_err(|e| PyValueError::new_err(e.to_string()))?;
    value["worst"] = diff.worst().as_str().into();
    materials::json_loads(py, &value.to_string())
}

/// Convert ``text`` and check every record: each record is written on its
/// own, read back with chematic's reader for ``output_format`` and compared
/// with the source.
///
/// ``policy`` is ``strict`` (reject changed, lost and unverified aspects),
/// ``allow_loss`` (reject changed and unverified) or ``report_only``. Append
/// ``+title``, ``+properties``, ``+coordinates``, ``+cell``,
/// ``+formal_charges``, ``+partial_charges``, ``+charge``,
/// ``+multiplicity``, ``+energy``, ``+residues`` and/or
/// ``+dimensionality`` to reject loss, change or unverifiable values of
/// those fields; bare ``strict`` remains graph-only. The
/// result has ``accepted``, ``rejected``, ``output`` (the accepted records
/// concatenated; ``bytes`` for CDX) and ``records``: per record ``index``,
/// ``title``, ``accepted``, ``output``, ``diff`` (as
/// :func:`diff_molecules`), ``fields`` (chemical-independent field checks) and
/// ``error``. The checks use chematic's readers; other readers can differ.
/// ``check_input_stereo=True`` additionally rejects unresolved 2D source
/// stereo under strict and allow-loss policies. It supports 2D MOL/SDF inputs
/// only and does not establish stereo that was absent from the source.
#[pyfunction]
#[pyo3(signature = (text, input_format, output_format, *, policy="strict", file_name=None, all_frames=false, perceive_bonds=true, bond_tolerance=None, pdb_explicit_connectivity=false, check_input_stereo=false))]
#[allow(clippy::too_many_arguments)]
pub(super) fn convert_checked<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
    input_format: &str,
    output_format: &str,
    policy: &str,
    file_name: Option<&str>,
    all_frames: bool,
    perceive_bonds: bool,
    bond_tolerance: Option<f64>,
    pdb_explicit_connectivity: bool,
    check_input_stereo: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let policy = chematic_mol::HubCheckSpec::parse(policy)
        .ok_or_else(|| PyValueError::new_err("policy must be strict, allow_loss or report_only, optionally followed by +title, +properties, +coordinates, +cell, +formal_charges, +partial_charges, +charge, +multiplicity, +energy, +residues and/or +dimensionality"))?;
    let input = if input_format.eq_ignore_ascii_case("auto") {
        chematic_mol::hub_detect_format(file_name, text)
            .ok_or_else(|| PyValueError::new_err("could not detect the input format"))?
    } else {
        input_format
    };
    let options = hub_options(
        all_frames,
        perceive_bonds,
        bond_tolerance,
        pdb_explicit_connectivity,
    )?;
    let converter = if check_input_stereo {
        chematic_mol::hub_convert_checked_with_input_stereo
    } else {
        chematic_mol::hub_convert_checked_with_spec
    };
    let result = converter(text.as_bytes(), input, output_format, &options, policy)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let mut value =
        serde_json::to_value(&result).map_err(|e| PyValueError::new_err(e.to_string()))?;
    let binary = result.output_format == "cdx";
    value["policy"] =
        serde_json::to_value(policy).map_err(|e| PyValueError::new_err(e.to_string()))?;
    for (record, json) in result
        .records
        .iter()
        .zip(value["records"].as_array_mut().into_iter().flatten())
    {
        json["output"] = match (&record.output, binary) {
            (Some(bytes), false) => String::from_utf8_lossy(bytes).into_owned().into(),
            _ => serde_json::Value::Null,
        };
        if let Some(diff) = &record.diff {
            json["diff"]["worst"] = diff.worst().as_str().into();
        }
    }
    let dict = materials::json_loads(py, &value.to_string())?;
    let output = result.accepted_output();
    if binary {
        dict.set_item("output", pyo3::types::PyBytes::new(py, &output))?;
    } else {
        dict.set_item("output", String::from_utf8_lossy(&output).into_owned())?;
    }
    Ok(dict)
}
