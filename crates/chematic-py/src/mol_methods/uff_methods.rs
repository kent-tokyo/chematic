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

    /// Optimize UFF and report energy and raw gradient at the returned coordinates.
    ///
    /// `status` and `cached_energy` retain RDKit-compatible optimizer behavior;
    /// `energy_at_position` and `max_abs_gradient` are freshly evaluated with
    /// the field constructed at the supplied initial coordinates. Status zero
    /// is not a certificate of a small final gradient or a local minimum.
    #[pyo3(signature = (coords, max_iters = 200, vdw_thresh = 10.0, ignore_interfrag_interactions = true))]
    fn rdkit_uff_optimize_report<'py>(
        &self,
        py: Python<'py>,
        coords: Vec<[f64; 3]>,
        max_iters: u32,
        vdw_thresh: f64,
        ignore_interfrag_interactions: bool,
    ) -> PyResult<Bound<'py, PyDict>> {
        if !vdw_thresh.is_finite() || vdw_thresh <= 0.0 {
            return Err(PyValueError::new_err(
                "vdw_thresh must be finite and positive",
            ));
        }
        if coords.iter().flatten().any(|x| !x.is_finite()) {
            return Err(PyValueError::new_err("coordinates must be finite"));
        }
        if !chematic_ff::rdkit_uff::rdkit_uff_has_all_params(&self.inner) {
            return Err(PyValueError::new_err("UFF is missing parameters"));
        }
        let field = rdkit_uff_field(
            &self.inner,
            &coords,
            vdw_thresh,
            ignore_interfrag_interactions,
        )?;
        let mut pos = coords.as_flattened().to_vec();
        let report = field
            .optimize_with_report(&mut pos, max_iters)
            .map_err(PyValueError::new_err)?;
        let output = PyDict::new(py);
        output.set_item("status", report.status)?;
        output.set_item("cached_energy", report.cached_energy)?;
        output.set_item("energy_at_position", report.energy_at_position)?;
        output.set_item("max_abs_gradient", report.max_abs_gradient)?;
        output.set_item(
            "coordinates",
            pos.chunks(3)
                .map(|v| [v[0], v[1], v[2]])
                .collect::<Vec<_>>(),
        )?;
        Ok(output)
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

    /// Minimise geometry using the Universal Force Field (UFF, Rappé 1992).
    ///
    /// UFF handles all elements including metals, making it suitable for
    /// metal-ligand complexes where MMFF94 is not parameterised.
    ///
    /// Args:
    ///     coords: list of ``[x, y, z]`` lists (Å) — initial 3D coordinates.
    ///     max_iter: maximum steepest-descent iterations (default 500).
    ///
    /// Returns:
    ///     dict with keys:
    ///     ``coords`` (list of [x,y,z]), ``energy`` (float, kcal/mol),
    ///     ``iterations`` (int), ``converged`` (bool), ``sound`` (bool —
    ///     all-finite coordinates and no bond stretched past a sane
    ///     covalent-bond length; independent of ``converged``, since
    ///     steepest descent often reports ``converged=False`` on geometries
    ///     that are perfectly fine but simply haven't hit the tight
    ///     RMS-gradient threshold yet. Check this, not just ``converged``,
    ///     before trusting a result), ``worst_bond_length`` (float, Å), and
    ///     ``rejected_unsound_step`` (bool — the line search rejected at
    ///     least one energy-decreasing step for violating the bond-length
    ///     soundness bound).
    ///
    /// Example::
    ///
    ///     mol = chematic.from_smiles("CCO")
    ///     result = mol.minimize_uff([[0,0,0],[1.54,0,0],[2.5,1.2,0]])
    ///     print(result["energy"], result["converged"], result["sound"])
    fn minimize_uff<'py>(
        &self,
        py: Python<'py>,
        coords: Vec<[f64; 3]>,
        max_iter: Option<usize>,
    ) -> PyResult<pyo3::Bound<'py, pyo3::types::PyDict>> {
        let types = chematic_ff::assign_uff_types(&self.inner);
        let result =
            chematic_ff::minimize_uff(&self.inner, &types, coords, max_iter.unwrap_or(500));
        let d = pyo3::types::PyDict::new(py);
        let py_coords: Vec<Vec<f64>> = result.coords.iter().map(|c| c.to_vec()).collect();
        d.set_item("coords", py_coords)?;
        d.set_item("energy", result.energy)?;
        d.set_item("iterations", result.iterations)?;
        d.set_item("converged", result.converged)?;
        d.set_item("sound", result.sound)?;
        d.set_item("worst_bond_length", result.worst_bond_length)?;
        d.set_item("rejected_unsound_step", result.rejected_unsound_step)?;
        Ok(d)
    }
}
