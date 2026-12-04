use super::*;
use pyo3::types::PyList;

fn hub_options(all_frames: bool, perceive_bonds: bool) -> chematic_mol::HubOptions {
    chematic_mol::HubOptions {
        frames: if all_frames {
            chematic_mol::HubFrames::All
        } else {
            chematic_mol::HubFrames::Last
        },
        perceive_bonds,
        ..chematic_mol::HubOptions::default()
    }
}

/// Convert text between any two registered formats (Open Babel IDs such as
/// `xyz`, `sdf`, `pdb`, `g09`, `orca`, `nwo`, `tmol`; see `formats()`).
/// `input_format="auto"` detects it from `file_name` and the content.
#[pyfunction]
#[pyo3(signature = (text, input_format, output_format, *, file_name=None, all_frames=false, perceive_bonds=true))]
pub(super) fn convert(
    #[pyo3(from_py_with = serialized_text)] text: &str,
    input_format: &str,
    output_format: &str,
    file_name: Option<&str>,
    all_frames: bool,
    perceive_bonds: bool,
) -> PyResult<String> {
    let input = if input_format.eq_ignore_ascii_case("auto") {
        chematic_mol::hub_detect_format(file_name, text)
            .ok_or_else(|| PyValueError::new_err("could not detect the input format"))?
    } else {
        input_format
    };
    chematic_mol::hub_convert(
        text,
        input,
        output_format,
        &hub_options(all_frames, perceive_bonds),
    )
    .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Read every structure of a file as dictionaries (title, atomic_numbers,
/// positions, cell, charges, energy, properties, residues, and `mol`: the
/// molecular graph, with bonds perceived for coordinate-only formats).
#[pyfunction]
#[pyo3(signature = (text, input_format, *, file_name=None, all_frames=false, perceive_bonds=true))]
pub(super) fn read_structures<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
    input_format: &str,
    file_name: Option<&str>,
    all_frames: bool,
    perceive_bonds: bool,
) -> PyResult<Bound<'py, PyList>> {
    let input = if input_format.eq_ignore_ascii_case("auto") {
        chematic_mol::hub_detect_format(file_name, text)
            .ok_or_else(|| PyValueError::new_err("could not detect the input format"))?
    } else {
        input_format
    };
    let options = hub_options(all_frames, perceive_bonds);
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
