use super::*;

fn tfd_err(e: chematic_3d::RdkitTfdError) -> PyErr {
    PyValueError::new_err(e.to_string())
}

fn tfd_options(
    use_weights: bool,
    max_dev: &str,
    symm_radius: u32,
    ignore_colinear_bonds: bool,
) -> PyResult<chematic_3d::RdkitTfdOptions> {
    let max_dev = match max_dev {
        "equal" => chematic_3d::RdkitTfdMaxDev::Equal,
        "spec" => chematic_3d::RdkitTfdMaxDev::Spec,
        other => {
            return Err(PyValueError::new_err(format!(
                "max_dev must be 'equal' or 'spec', got {other:?}"
            )));
        }
    };
    Ok(chematic_3d::RdkitTfdOptions {
        use_weights,
        max_dev,
        symm_radius,
        ignore_colinear_bonds,
    })
}

type PyTorsion = (Vec<[usize; 4]>, f64);

/// RDKit-compatible torsion fingerprint deviation
/// (`rdkit.Chem.TorsionFingerprints`).
///
/// Coordinates are one row per atom in the molecule's atom order, explicit
/// hydrogens included when the molecule has them.
#[pymethods]
impl Mol {
    /// RDKit ``GetTFDBetweenConformers`` for one pair of conformers.
    #[pyo3(signature = (coords1, coords2, *, use_weights=true, max_dev="equal", symm_radius=2, ignore_colinear_bonds=true))]
    fn rdkit_tfd(
        &self,
        #[pyo3(from_py_with = extract_coordinate_rows)] coords1: Vec<[f64; 3]>,
        #[pyo3(from_py_with = extract_coordinate_rows)] coords2: Vec<[f64; 3]>,
        use_weights: bool,
        max_dev: &str,
        symm_radius: u32,
        ignore_colinear_bonds: bool,
    ) -> PyResult<f64> {
        let o = tfd_options(use_weights, max_dev, symm_radius, ignore_colinear_bonds)?;
        chematic_3d::rdkit_tfd(&self.inner, &coords1, &coords2, &o).map_err(tfd_err)
    }

    /// RDKit ``GetTFDMatrix``: lower triangle, row by row
    /// (``(1,0), (2,0), (2,1), ...``).
    #[pyo3(signature = (conformers, *, use_weights=true, max_dev="equal", symm_radius=2, ignore_colinear_bonds=true))]
    fn rdkit_tfd_matrix(
        &self,
        conformers: Vec<Vec<[f64; 3]>>,
        use_weights: bool,
        max_dev: &str,
        symm_radius: u32,
        ignore_colinear_bonds: bool,
    ) -> PyResult<Vec<f64>> {
        let o = tfd_options(use_weights, max_dev, symm_radius, ignore_colinear_bonds)?;
        let refs: Vec<&[[f64; 3]]> = conformers.iter().map(|c| c.as_slice()).collect();
        chematic_3d::rdkit_tfd_matrix(&self.inner, &refs, &o).map_err(tfd_err)
    }

    /// RDKit ``CalculateTorsionLists``: ``(non_ring, ring)``, each a list of
    /// ``(atom quartets, max deviation)``.
    #[pyo3(signature = (*, max_dev="equal", symm_radius=2, ignore_colinear_bonds=true))]
    fn rdkit_torsion_lists(
        &self,
        max_dev: &str,
        symm_radius: u32,
        ignore_colinear_bonds: bool,
    ) -> PyResult<(Vec<PyTorsion>, Vec<PyTorsion>)> {
        let o = tfd_options(true, max_dev, symm_radius, ignore_colinear_bonds)?;
        let l = chematic_3d::rdkit_torsion_lists(&self.inner, &o).map_err(tfd_err)?;
        let conv = |v: Vec<chematic_3d::RdkitTorsion>| {
            v.into_iter().map(|t| (t.quartets, t.max_dev)).collect()
        };
        Ok((conv(l.non_ring), conv(l.ring)))
    }

    /// RDKit ``CalculateTorsionWeights`` (central bond chosen automatically).
    #[pyo3(signature = (*, ignore_colinear_bonds=true))]
    fn rdkit_torsion_weights(&self, ignore_colinear_bonds: bool) -> PyResult<Vec<f64>> {
        chematic_3d::rdkit_torsion_weights(&self.inner, ignore_colinear_bonds).map_err(tfd_err)
    }
}
