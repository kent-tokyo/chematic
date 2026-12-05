use super::*;

#[pymethods]
impl Mol {
    /// RDKit-compatible UFF energy: ``UFFGetMoleculeForceField(m,
    /// vdwThresh, ignoreInterfragInteractions=...).CalcEnergy()`` for
    /// ``coords`` (all atoms, in :meth:`add_hydrogens` order, which is
    /// RDKit's ``AddHs`` order).
    #[pyo3(signature = (coords, vdw_thresh = 10.0, ignore_interfrag_interactions = true))]
    fn rdkit_uff_energy(
        &self,
        coords: Vec<[f64; 3]>,
        vdw_thresh: f64,
        ignore_interfrag_interactions: bool,
    ) -> PyResult<f64> {
        let ff = rdkit_uff_field(
            &self.inner,
            &coords,
            vdw_thresh,
            ignore_interfrag_interactions,
        )?;
        Ok(ff.energy(coords.as_flattened()))
    }

    /// RDKit-compatible UFF gradient (``CalcGrad()``, unscaled) for
    /// ``coords``, flattened.
    #[pyo3(signature = (coords, vdw_thresh = 10.0, ignore_interfrag_interactions = true))]
    fn rdkit_uff_gradient(
        &self,
        coords: Vec<[f64; 3]>,
        vdw_thresh: f64,
        ignore_interfrag_interactions: bool,
    ) -> PyResult<Vec<f64>> {
        let ff = rdkit_uff_field(
            &self.inner,
            &coords,
            vdw_thresh,
            ignore_interfrag_interactions,
        )?;
        let pos = coords.as_flattened();
        let mut grad = vec![0.0; pos.len()];
        ff.gradient(pos, &mut grad);
        Ok(grad)
    }

    /// RDKit-compatible ``UFFOptimizeMolecule(m, maxIters, vdwThresh,
    /// ignoreInterfragInteractions=...)`` from ``coords``: returns
    /// ``(status, energy, coords)`` with RDKit's status (0 converged, 1 more
    /// iterations needed) and final energy.
    #[pyo3(signature = (coords, max_iters = 200, vdw_thresh = 10.0, ignore_interfrag_interactions = true))]
    fn rdkit_uff_optimize(
        &self,
        coords: Vec<[f64; 3]>,
        max_iters: u32,
        vdw_thresh: f64,
        ignore_interfrag_interactions: bool,
    ) -> PyResult<(i32, f64, Vec<[f64; 3]>)> {
        let ff = rdkit_uff_field(
            &self.inner,
            &coords,
            vdw_thresh,
            ignore_interfrag_interactions,
        )?;
        let mut pos = coords.as_flattened().to_vec();
        let (status, energy) = ff.optimize(&mut pos, max_iters);
        if status < 0 {
            return Err(PyValueError::new_err("bad direction in linearSearch"));
        }
        Ok((
            status,
            energy,
            pos.chunks(3).map(|c| [c[0], c[1], c[2]]).collect(),
        ))
    }

    /// Diagnostic: the RDKit UFF terms ``(kind, atoms, params)`` in RDKit's
    /// contribution order.
    #[pyo3(signature = (coords, vdw_thresh = 10.0))]
    fn _rdkit_uff_terms(&self, coords: Vec<[f64; 3]>, vdw_thresh: f64) -> PyResult<Vec<PyUffTerm>> {
        let ff = rdkit_uff_field(&self.inner, &coords, vdw_thresh, true)?;
        Ok(ff
            .debug_terms()
            .into_iter()
            .map(|(k, a, p)| (k.to_string(), a, p))
            .collect())
    }

    /// RDKit ``UFFHasAllMoleculeParams``: whether every atom (of this
    /// explicit-hydrogen molecule) has a UFF atom type with parameters.
    fn rdkit_uff_has_all_params(&self) -> bool {
        chematic_ff::rdkit_uff::rdkit_uff_has_all_params(&self.inner)
    }

    /// RDKit's UFF atom labels (``UFF::Tools::getAtomLabel``), one per atom.
    fn rdkit_uff_atom_labels(&self) -> Vec<String> {
        chematic_ff::rdkit_uff::rdkit_uff_atom_labels(&self.inner)
    }
}
