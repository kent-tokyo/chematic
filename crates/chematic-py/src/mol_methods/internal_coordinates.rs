use super::identity_helpers::*;
use super::*;
use chematic_3d::rdkit_embed::RdkitEmbedOptions;

#[pymethods]
impl Mol {
    /// Distance-geometry bounds with custom internal coordinates applied
    /// before triangle smoothing (a capability requested in RDKit #9343).
    ///
    /// ``bond_lengths`` entries are ``(a, b, target_angstrom, tolerance)``;
    /// ``bond_angles`` entries are ``(a, center, b, target_deg, tolerance_deg)``;
    /// ``torsions`` entries are ``(a, b, c, d, target_deg, tolerance_deg)``.
    /// Atom indices use this molecule's zero-based order. Invalid, cross-
    /// fragment or mutually inconsistent constraints raise ``ValueError``.
    #[pyo3(signature = (*, bond_lengths = None, bond_angles = None, torsions = None,
                        set15bounds = true, do_triangle_smoothing = true,
                        use_macrocycle_14_config = false))]
    fn rdkit_bounds_matrix_with_constraints(
        &self,
        bond_lengths: Option<Vec<PyBondLengthConstraint>>,
        bond_angles: Option<Vec<PyBondAngleConstraint>>,
        torsions: Option<Vec<PyTorsionConstraint>>,
        set15bounds: bool,
        do_triangle_smoothing: bool,
        use_macrocycle_14_config: bool,
    ) -> PyResult<Vec<Vec<f64>>> {
        let constraints = internal_coordinate_constraints(bond_lengths, bond_angles, torsions);
        chematic_3d::rdkit_embed::rdkit_bounds_matrix_with_constraints(
            &self.inner,
            &constraints,
            set15bounds,
            do_triangle_smoothing,
            use_macrocycle_14_config,
        )
        .map_err(map_rdkit_embed_error)
    }

    /// Seeded ETKDG embedding with internal-coordinate constraints incorporated
    /// into the bounds matrix before triangle smoothing. Version 4 uses
    /// sequential Gaussian torsions and keeps those bounds as soft restraints;
    /// the final distances are not guaranteed to lie inside the intervals.
    #[pyo3(signature = (*, bond_lengths = None, bond_angles = None, torsions = None,
                        random_seed = 42, max_iterations = 0, et_version = 2))]
    fn rdkit_embed_with_constraints(
        &self,
        bond_lengths: Option<Vec<PyBondLengthConstraint>>,
        bond_angles: Option<Vec<PyBondAngleConstraint>>,
        torsions: Option<Vec<PyTorsionConstraint>>,
        random_seed: i32,
        max_iterations: u32,
        et_version: u32,
    ) -> PyResult<Vec<[f64; 3]>> {
        if !matches!(et_version, 1 | 2 | 4) {
            return Err(PyValueError::new_err("ETversion must be 1, 2, or 4"));
        }
        let constraints = internal_coordinate_constraints(bond_lengths, bond_angles, torsions);
        let options = RdkitEmbedOptions {
            random_seed,
            max_iterations,
            et_version,
            ..Default::default()
        };
        chematic_3d::rdkit_embed::rdkit_embed_molecule_with_constraints(
            &self.inner,
            &options,
            &constraints,
        )
        .map_err(map_rdkit_embed_error)
    }
}
