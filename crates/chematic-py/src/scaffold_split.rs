use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

/// Split SMILES indices into train, validation and test scaffold groups.
///
/// Invalid molecules fail with their input index. Ringless molecules share one
/// scaffold. Requested sizes are targets and may not be attainable for large
/// groups. The returned dictionary includes indices, sizes and scaffold count.
/// Some sulfur and phosphorus scaffolds differ from RDKit; see the fixed-corpus
/// comparison under `validation/results/scaffold-rdkit-2026-12-09`.
#[pyfunction]
#[pyo3(signature = (smiles, fractions=(0.8, 0.1, 0.1), seed=0))]
fn scaffold_split<'py>(
    py: Python<'py>,
    smiles: Vec<String>,
    fractions: (f64, f64, f64),
    seed: u64,
) -> PyResult<Bound<'py, PyDict>> {
    let molecules = smiles
        .iter()
        .enumerate()
        .map(|(i, s)| {
            chematic_smiles::parse(s)
                .map_err(|e| PyValueError::new_err(format!("invalid SMILES at index {i}: {e}")))
        })
        .collect::<PyResult<Vec<_>>>()?;
    let result = chematic_chem::scaffold_split::scaffold_split(
        &molecules,
        [fractions.0, fractions.1, fractions.2],
        seed,
    )
    .map_err(|e| PyValueError::new_err(format!("scaffold split failed: {e:?}")))?;
    let output = PyDict::new(py);
    output.set_item("train", &result.partitions[0])?;
    output.set_item("validation", &result.partitions[1])?;
    output.set_item("test", &result.partitions[2])?;
    output.set_item(
        "sizes",
        result.partitions.iter().map(Vec::len).collect::<Vec<_>>(),
    )?;
    output.set_item("fractions", fractions)?;
    output.set_item("scaffold_count", result.scaffold_count)?;
    Ok(output)
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(scaffold_split, m)?)?;
    Ok(())
}
