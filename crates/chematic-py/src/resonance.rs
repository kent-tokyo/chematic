use super::*;
use chematic_chem::{Resonance, ResonanceOptions, ResonanceStatus};
use pyo3::types::{PyDict, PyList};

pub(crate) fn report<'py>(py: Python<'py>, result: &Resonance) -> PyResult<Bound<'py, PyDict>> {
    let status = match result.status() {
        ResonanceStatus::Complete => "complete",
        ResonanceStatus::StructureLimit => "structure_limit",
        ResonanceStatus::StepLimit => "step_limit",
    };
    let structures = PyList::empty(py);
    let changes = PyList::empty(py);
    for (index, structure) in result.iter().enumerate() {
        structures.append(Mol::bare(structure))?;
        changes.append(result.changes_stereo_bond(index))?;
    }
    let report = PyDict::new(py);
    report.set_item("structures", structures)?;
    report.set_item("status", status)?;
    report.set_item("conjugated_systems", result.conjugated_system_count())?;
    report.set_item("changes_stereo_bond", changes)?;
    Ok(report)
}

/// ``Mol.resonance_structures`` for many molecules, computed without the GIL.
///
/// Takes the same flags and limits, applied to each molecule, and returns one
/// report per molecule, in order. Ctrl-C is honoured between blocks of 64
/// molecules.
#[pyfunction]
#[pyo3(signature = (
    mols,
    *,
    allow_incomplete_octets=false,
    allow_charge_separation=false,
    kekule_all=false,
    unconstrained_cations=false,
    unconstrained_anions=false,
    max_structures=1000,
    max_steps=20_000_000,
))]
#[allow(clippy::too_many_arguments)]
pub(crate) fn resonance_structures_batch<'py>(
    py: Python<'py>,
    mols: Vec<PyRef<'py, Mol>>,
    allow_incomplete_octets: bool,
    allow_charge_separation: bool,
    kekule_all: bool,
    unconstrained_cations: bool,
    unconstrained_anions: bool,
    max_structures: usize,
    max_steps: usize,
) -> PyResult<Vec<Bound<'py, PyDict>>> {
    let inner: Vec<_> = mols.iter().map(|m| Arc::clone(&m.inner)).collect();
    let options = ResonanceOptions {
        allow_incomplete_octets,
        allow_charge_separation,
        kekule_all,
        unconstrained_cations,
        unconstrained_anions,
        max_structures,
        max_steps,
    };
    crate::gasteiger::batch(py, &inner, |index, mol| {
        chematic_chem::enumerate_resonance(mol, &options)
            .map_err(|e| format!("molecule {index}: {e}"))
    })?
    .iter()
    .map(|r| report(py, r))
    .collect()
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    register_pyfunctions!(m, resonance_structures_batch)
}
