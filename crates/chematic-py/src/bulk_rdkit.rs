//! `chematic.bulk.rdkit_descriptors`: RDKit's 217 2D descriptors for many
//! molecules at once, in parallel without the GIL, one row per input.

use ndarray::Array2;
use numpy::{IntoPyArray, PyArray2};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use rayon::prelude::*;

use crate::Mol;

/// The column indices of `names` in `RDKIT_DESCRIPTOR_NAMES` (all of them
/// for `None`), with the names in output order.
fn descriptor_columns(names: Option<Vec<String>>) -> PyResult<(Vec<String>, Vec<usize>)> {
    let all = chematic_chem::RDKIT_DESCRIPTOR_NAMES;
    let Some(names) = names else {
        return Ok((
            all.iter().map(|s| s.to_string()).collect(),
            (0..all.len()).collect(),
        ));
    };
    let mut columns = Vec::with_capacity(names.len());
    for name in &names {
        let Some(k) = all.iter().position(|n| n == name) else {
            return Err(PyValueError::new_err(format!(
                "unknown RDKit descriptor {name:?} (see chematic.RDKIT_DESCRIPTOR_NAMES)"
            )));
        };
        columns.push(k);
    }
    Ok((names, columns))
}

/// One input: a SMILES string, or a molecule already read.
enum Input {
    Smiles(String),
    Molecule(std::sync::Arc<chematic_core::Molecule>),
    Missing,
}

fn row(input: &Input, columns: &[usize]) -> Option<Vec<f64>> {
    let parsed;
    let mol = match input {
        Input::Smiles(s) => {
            parsed = chematic_smiles::parse(s).ok()?;
            &parsed
        }
        Input::Molecule(m) => m,
        Input::Missing => return None,
    };
    let values = chematic_chem::rdkit_descriptors(mol);
    Some(columns.iter().map(|&k| values[k]).collect())
}

/// RDKit's full 2D descriptor list (``Descriptors.CalcMolDescriptors``,
/// RDKit 2026.09.3; the values of :meth:`Mol.rdkit_descriptors`) for many
/// molecules, computed in parallel with the GIL released.
///
/// ``molecules`` holds SMILES strings and/or :class:`Mol` objects (``None``
/// is allowed). Returns ``(names, values)``: the descriptor names and a
/// ``float64`` array of shape ``(len(molecules), len(names))`` whose row
/// ``i`` belongs to ``molecules[i]``. A SMILES that does not parse, or a
/// ``None``, gives a row of NaN, so rows never shift; ``valid`` (third
/// element) marks the rows that were computed. ``names`` selects and
/// orders columns (default: all 217 of ``chematic.RDKIT_DESCRIPTOR_NAMES``).
///
///     names, values, valid = chematic.bulk.rdkit_descriptors(smiles)
///     df = pd.DataFrame(values, columns=names)
///     names, values, _ = chematic.bulk.rdkit_descriptors(mols, ["MolWt", "TPSA"])
#[pyfunction]
#[pyo3(signature = (molecules, names = None))]
#[allow(clippy::type_complexity)]
pub fn rdkit_descriptors<'py>(
    py: Python<'py>,
    molecules: Vec<Bound<'py, PyAny>>,
    names: Option<Vec<String>>,
) -> PyResult<(Vec<String>, Bound<'py, PyArray2<f64>>, Vec<bool>)> {
    let (names, columns) = descriptor_columns(names)?;
    let mut inputs = Vec::with_capacity(molecules.len());
    for (i, item) in molecules.iter().enumerate() {
        if item.is_none() {
            inputs.push(Input::Missing);
        } else if let Ok(mol) = item.cast::<Mol>() {
            inputs.push(Input::Molecule(mol.borrow().inner.clone()));
        } else if let Ok(s) = item.extract::<String>() {
            inputs.push(Input::Smiles(s));
        } else {
            return Err(PyTypeError::new_err(format!(
                "molecules[{i}] must be a SMILES string, a chematic.Mol or None"
            )));
        }
    }
    let rows: Vec<Option<Vec<f64>>> = py.detach(|| {
        inputs
            .par_iter()
            .map(|input| row(input, &columns))
            .collect()
    });
    let mut values = Array2::<f64>::from_elem((rows.len(), columns.len()), f64::NAN);
    let mut valid = Vec::with_capacity(rows.len());
    for (i, r) in rows.iter().enumerate() {
        valid.push(r.is_some());
        if let Some(r) = r {
            for (j, v) in r.iter().enumerate() {
                values[[i, j]] = *v;
            }
        }
    }
    Ok((names, values.into_pyarray(py), valid))
}
