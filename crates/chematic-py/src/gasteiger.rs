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
/// Ctrl-C is honoured between blocks of 64 molecules.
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
    batch(py, &inner, |index, mol| {
        chematic_chem::gasteiger_charges_with(mol, &settings)
            .map_err(|e| format!("molecule {index}: {e}"))
    })?
    .iter()
    .map(|r| report(py, r))
    .collect()
}

/// Molecules computed between two checks for a pending interrupt.
const BATCH_CHUNK: usize = 64;

/// Run `one` over `mols` without the GIL, checking for Ctrl-C between chunks.
pub(crate) fn batch<T: Send>(
    py: Python<'_>,
    mols: &[Arc<chematic_core::Molecule>],
    one: impl Fn(usize, &chematic_core::Molecule) -> Result<T, String> + Sync,
) -> PyResult<Vec<T>> {
    let mut results = Vec::with_capacity(mols.len());
    for (chunk_index, chunk) in mols.chunks(BATCH_CHUNK).enumerate() {
        py.check_signals()?;
        let done = py.detach(|| {
            chunk
                .iter()
                .enumerate()
                .map(|(i, mol)| one(chunk_index * BATCH_CHUNK + i, mol))
                .collect::<Result<Vec<_>, _>>()
        });
        results.extend(done.map_err(PyValueError::new_err)?);
    }
    Ok(results)
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    register_pyfunctions!(m, gasteiger_reports)
}
