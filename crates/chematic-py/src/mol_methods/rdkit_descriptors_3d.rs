use super::*;

fn d3_err(e: chematic_3d::Rdkit3dDescriptorError) -> PyErr {
    PyValueError::new_err(e.to_string())
}

/// RDKit-compatible Dragon-style 3D descriptor vectors (`rdMolDescriptors`).
///
/// Every method takes one coordinate row per atom, explicit hydrogens
/// included, in the molecule's atom order. ``weights`` replaces RDKit's
/// ``CustomAtomProperty`` argument: one value per atom (RDKit uses 1.0 for
/// atoms without the property).
#[pymethods]
impl Mol {
    /// RDKit ``CalcAUTOCORR3D``: 80 values, or 10 with ``weights``.
    #[pyo3(signature = (coords, weights=None))]
    fn rdkit_autocorr3d(
        &self,
        #[pyo3(from_py_with = extract_coordinate_rows)] coords: Vec<[f64; 3]>,
        weights: Option<Vec<f64>>,
    ) -> PyResult<Vec<f64>> {
        match weights {
            Some(w) => chematic_3d::rdkit_autocorr3d_custom(&self.inner, &coords, &w),
            None => chematic_3d::rdkit_autocorr3d(&self.inner, &coords),
        }
        .map_err(d3_err)
    }

    /// RDKit ``CalcRDF``: 210 values, or 30 with ``weights``.
    #[pyo3(signature = (coords, weights=None))]
    fn rdkit_rdf(
        &self,
        #[pyo3(from_py_with = extract_coordinate_rows)] coords: Vec<[f64; 3]>,
        weights: Option<Vec<f64>>,
    ) -> PyResult<Vec<f64>> {
        match weights {
            Some(w) => chematic_3d::rdkit_rdf_custom(&self.inner, &coords, &w),
            None => chematic_3d::rdkit_rdf(&self.inner, &coords),
        }
        .map_err(d3_err)
    }

    /// RDKit ``CalcMORSE``: 224 values, or 32 with ``weights``.
    ///
    /// Same values as RDKit for the same atom order. As in RDKit, a value on
    /// a rounding tie can differ by 0.001 between atom orders of one molecule.
    #[pyo3(signature = (coords, weights=None))]
    fn rdkit_morse(
        &self,
        #[pyo3(from_py_with = extract_coordinate_rows)] coords: Vec<[f64; 3]>,
        weights: Option<Vec<f64>>,
    ) -> PyResult<Vec<f64>> {
        match weights {
            Some(w) => chematic_3d::rdkit_morse_custom(&self.inner, &coords, &w),
            None => chematic_3d::rdkit_morse(&self.inner, &coords),
        }
        .map_err(d3_err)
    }

    /// RDKit ``CalcWHIM``: 114 values, or 17 with ``weights``.
    #[pyo3(signature = (coords, thresh=0.001, weights=None))]
    fn rdkit_whim(
        &self,
        #[pyo3(from_py_with = extract_coordinate_rows)] coords: Vec<[f64; 3]>,
        thresh: f64,
        weights: Option<Vec<f64>>,
    ) -> PyResult<Vec<f64>> {
        match weights {
            Some(w) => chematic_3d::rdkit_whim_custom(&self.inner, &coords, thresh, &w),
            None => chematic_3d::rdkit_whim(&self.inner, &coords, thresh),
        }
        .map_err(d3_err)
    }

    /// RDKit ``CalcGETAWAY``: 273 values, or 45 with ``weights``.
    #[pyo3(signature = (coords, precision=2, weights=None))]
    fn rdkit_getaway(
        &self,
        #[pyo3(from_py_with = extract_coordinate_rows)] coords: Vec<[f64; 3]>,
        precision: usize,
        weights: Option<Vec<f64>>,
    ) -> PyResult<Vec<f64>> {
        match weights {
            Some(w) => chematic_3d::rdkit_getaway_custom(&self.inner, &coords, precision, &w),
            None => chematic_3d::rdkit_getaway(&self.inner, &coords, precision),
        }
        .map_err(d3_err)
    }

    /// RDKit ``CalcCoulombMat``: n × n Coulomb matrix.
    fn rdkit_coulomb_matrix(
        &self,
        #[pyo3(from_py_with = extract_coordinate_rows)] coords: Vec<[f64; 3]>,
    ) -> PyResult<Vec<Vec<f64>>> {
        chematic_3d::rdkit_coulomb_matrix(&self.inner, &coords).map_err(d3_err)
    }
}
