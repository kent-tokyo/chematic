use super::*;
use chematic_chem::{GasteigerOptions, GasteigerResult};
use pyo3::exceptions::PyValueError;
use pyo3::types::PyDict;

/// Options from the keyword arguments shared by the two entry points.
pub(crate) fn options(
    iterations: usize,
    parameters: Option<Vec<Option<(f64, f64, f64)>>>,
    initial_charges: Option<Vec<f64>>,
    strict: bool,
) -> GasteigerOptions {
    GasteigerOptions {
        iterations,
        parameters: parameters.unwrap_or_default(),
        initial_charges,
        strict,
    }
}

pub(crate) fn report<'py>(
    py: Python<'py>,
    result: &GasteigerResult,
) -> PyResult<Bound<'py, PyDict>> {
    let atoms = |list: &[chematic_core::AtomIdx]| list.iter().map(|a| a.0).collect::<Vec<u32>>();
    let dict = PyDict::new(py);
    dict.set_item("charges", &result.charges)?;
    dict.set_item("hydrogen_charges", &result.hydrogen_charges)?;
    dict.set_item(
        "unparameterized_atoms",
        atoms(&result.unparameterized_atoms),
    )?;
    dict.set_item("non_finite_atoms", atoms(&result.non_finite_atoms))?;
    let extrema = result.extrema();
    dict.set_item("max", extrema.map(|e| e.max))?;
    dict.set_item("min", extrema.map(|e| e.min))?;
    dict.set_item("max_abs", extrema.map(|e| e.max_abs))?;
    dict.set_item("min_abs", extrema.map(|e| e.min_abs))?;
    Ok(dict)
}

/// ``Mol.gasteiger_report`` for many molecules, computed without the GIL.
///
/// Returns one report per molecule, in order. With ``strict=True`` a
/// molecule with a missing parameter raises ValueError.
#[pyfunction]
#[pyo3(signature = (mols, *, iterations=12, strict=false))]
pub(crate) fn gasteiger_reports<'py>(
    py: Python<'py>,
    mols: Vec<PyRef<'py, Mol>>,
    iterations: usize,
    strict: bool,
) -> PyResult<Vec<Bound<'py, PyDict>>> {
    let inner: Vec<_> = mols.iter().map(|m| Arc::clone(&m.inner)).collect();
    let settings = options(iterations, None, None, strict);
    let results = py.detach(|| {
        inner
            .iter()
            .enumerate()
            .map(|(index, mol)| {
                chematic_chem::gasteiger_charges_with(mol, &settings)
                    .map_err(|e| format!("molecule {index}: {e}"))
            })
            .collect::<Result<Vec<_>, _>>()
    });
    results
        .map_err(PyValueError::new_err)?
        .iter()
        .map(|r| report(py, r))
        .collect()
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    register_pyfunctions!(m, gasteiger_reports)
}
