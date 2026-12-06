//! Persistent force-field bindings.
//!
//! The older `Mol.rdkit_*_energy()` and `Mol.rdkit_*_optimize()` methods build
//! their force field for every call.  This wrapper keeps the prepared term
//! lists and coordinates together so iterative modelling workflows can reuse
//! the expensive preparation step without changing the existing APIs.

use crate::Mol;
use pyo3::exceptions::{PyIndexError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::time::Instant;

#[derive(Clone, Debug)]
enum PreparedField {
    Mmff {
        field: chematic_ff::rdkit_mmff::RdkitMmffField,
        variant: &'static str,
    },
    Uff(chematic_ff::rdkit_uff::RdkitUffField),
}

impl PreparedField {
    fn num_atoms(&self) -> usize {
        match self {
            Self::Mmff { field, .. } => field.num_atoms(),
            Self::Uff(field) => field.num_atoms(),
        }
    }

    fn kind(&self) -> &'static str {
        match self {
            Self::Mmff { variant, .. } => variant,
            Self::Uff(_) => "UFF",
        }
    }

    fn energy(&self, positions: &[f64]) -> f64 {
        match self {
            Self::Mmff { field, .. } => field.energy(positions),
            Self::Uff(field) => field.energy(positions),
        }
    }

    fn gradient(&self, positions: &[f64]) -> Vec<f64> {
        let mut gradient = vec![0.0; positions.len()];
        match self {
            Self::Mmff { field, .. } => field.gradient(positions, &mut gradient),
            Self::Uff(field) => field.gradient(positions, &mut gradient),
        }
        gradient
    }

    fn restraints(&self) -> &chematic_ff::rdkit_restraints::ForceFieldRestraints {
        match self {
            Self::Mmff { field, .. } => field.restraints(),
            Self::Uff(field) => field.restraints(),
        }
    }

    fn restraints_mut(&mut self) -> &mut chematic_ff::rdkit_restraints::ForceFieldRestraints {
        match self {
            Self::Mmff { field, .. } => field.restraints_mut(),
            Self::Uff(field) => field.restraints_mut(),
        }
    }

    fn optimize(&self, positions: &mut [f64], max_iters: u32) -> (i32, f64) {
        match self {
            Self::Mmff { field, .. } => field.optimize(positions, max_iters),
            Self::Uff(field) => field.optimize(positions, max_iters),
        }
    }
}

fn flatten_positions(coords: Vec<[f64; 3]>, atom_count: usize) -> PyResult<Vec<f64>> {
    if coords.len() != atom_count {
        return Err(PyValueError::new_err(format!(
            "expected {atom_count} coordinates, got {}",
            coords.len()
        )));
    }
    if coords.iter().flatten().any(|value| !value.is_finite()) {
        return Err(PyValueError::new_err("coordinates must be finite"));
    }
    Ok(coords.into_iter().flatten().collect())
}

fn collect_partial_charges(value: &Bound<'_, PyAny>, count: usize) -> PyResult<Vec<f64>> {
    let charges: Vec<f64> = value
        .try_iter()?
        .take(count + 1)
        .map(|item| item?.extract::<f64>())
        .collect::<PyResult<_>>()?;
    if charges.len() != count {
        return Err(PyValueError::new_err(format!(
            "partial charges must have one entry per atom: expected {count}, got {}",
            charges.len()
        )));
    }
    Ok(charges)
}

fn restraint_error(error: chematic_ff::rdkit_restraints::RestraintError) -> PyErr {
    use chematic_ff::rdkit_restraints::RestraintError;
    match error {
        RestraintError::AtomIndexOutOfRange { .. } => PyIndexError::new_err(error.to_string()),
        _ => PyValueError::new_err(error.to_string()),
    }
}

fn nested_positions(flat: &[f64]) -> Vec<[f64; 3]> {
    (0..flat.len() / 3)
        .map(|index| {
            let offset = index * 3;
            [flat[offset], flat[offset + 1], flat[offset + 2]]
        })
        .collect()
}

fn mmff_variant(variant: &str) -> PyResult<chematic_ff::rdkit_mmff::MmffVariant> {
    match variant {
        "MMFF94" => Ok(chematic_ff::rdkit_mmff::MmffVariant::Mmff94),
        "MMFF94s" | "MMFF94S" => Ok(chematic_ff::rdkit_mmff::MmffVariant::Mmff94s),
        _ => Err(PyValueError::new_err(format!(
            "unsupported MMFF variant {variant:?} (expected \"MMFF94\" or \"MMFF94s\")"
        ))),
    }
}

/// A prepared MMFF94 or UFF force field with mutable coordinates.
///
/// Construct with :meth:`Mol.mmff_force_field` or :meth:`Mol.uff_force_field`.
/// Reusing the object avoids repeating atom typing and force-field term
/// construction for each energy, gradient, or minimization call.
#[pyclass(name = "MolecularForceField", skip_from_py_object)]
#[derive(Clone, Debug)]
pub(crate) struct PyMolecularForceField {
    field: PreparedField,
    positions: Vec<f64>,
}

#[pymethods]
impl PyMolecularForceField {
    /// Constant relative dielectric for MMFF94/MMFF94s (default 1.0).
    /// UFF has no electrostatic term and raises ``ValueError``.
    #[getter]
    fn dielectric_constant(&self) -> PyResult<f64> {
        match &self.field {
            PreparedField::Mmff { field, .. } => Ok(field.dielectric_constant()),
            PreparedField::Uff(_) => Err(PyValueError::new_err(
                "UFF has no dielectric electrostatic term",
            )),
        }
    }

    /// Change constant screening immediately, preserving coordinates and terms.
    /// Finite positive values are required; overflowing coefficients are refused.
    fn set_dielectric_constant_<'py>(
        mut slf: PyRefMut<'py, Self>,
        value: f64,
    ) -> PyResult<PyRefMut<'py, Self>> {
        match &mut slf.field {
            PreparedField::Mmff { field, .. } => field
                .set_dielectric_constant(value)
                .map_err(|e| PyValueError::new_err(e.to_string()))?,
            PreparedField::Uff(_) => {
                return Err(PyValueError::new_err(
                    "UFF has no dielectric electrostatic term",
                ));
            }
        }
        Ok(slf)
    }

    /// Force-field family (``"MMFF94"`` or ``"UFF"``).
    #[getter]
    fn kind(&self) -> &'static str {
        self.field.kind()
    }

    /// Number of atoms represented by the field.
    #[getter]
    fn num_atoms(&self) -> usize {
        self.field.num_atoms()
    }

    /// Current coordinates in molecule atom order.
    #[getter]
    fn positions(&self) -> Vec<[f64; 3]> {
        nested_positions(&self.positions)
    }

    /// Replace all coordinates and return ``self``.
    fn set_positions_<'py>(
        mut slf: PyRefMut<'py, Self>,
        coords: Vec<[f64; 3]>,
    ) -> PyResult<PyRefMut<'py, Self>> {
        slf.positions = flatten_positions(coords, slf.field.num_atoms())?;
        Ok(slf)
    }

    /// Return one atom position.
    fn position(&self, atom_index: usize) -> PyResult<[f64; 3]> {
        if atom_index >= self.field.num_atoms() {
            return Err(PyIndexError::new_err(format!(
                "atom index {atom_index} out of range for {} atoms",
                self.field.num_atoms()
            )));
        }
        let offset = atom_index * 3;
        Ok([
            self.positions[offset],
            self.positions[offset + 1],
            self.positions[offset + 2],
        ])
    }

    /// Replace one atom position and return ``self``.
    fn set_position_<'py>(
        mut slf: PyRefMut<'py, Self>,
        atom_index: usize,
        position: [f64; 3],
    ) -> PyResult<PyRefMut<'py, Self>> {
        if atom_index >= slf.field.num_atoms() {
            return Err(PyIndexError::new_err(format!(
                "atom index {atom_index} out of range for {} atoms",
                slf.field.num_atoms()
            )));
        }
        if position.iter().any(|value| !value.is_finite()) {
            return Err(PyValueError::new_err("coordinates must be finite"));
        }
        let offset = atom_index * 3;
        slf.positions[offset..offset + 3].copy_from_slice(&position);
        Ok(slf)
    }

    /// Keep an atom in place during minimization (RDKit ``AddFixedPoint``).
    ///
    /// Its gradient is zeroed after every contribution, so the BFGS
    /// minimizer never moves it. Adding the same atom twice has no effect.
    fn add_fixed_point(&mut self, atom_index: usize) -> PyResult<()> {
        self.field
            .restraints_mut()
            .add_fixed_point(atom_index)
            .map_err(restraint_error)
    }

    /// Flat-bottom distance restraint (RDKit ``MMFFAddDistanceConstraint`` /
    /// ``UFFAddDistanceConstraint``, same argument order).
    ///
    /// Adds ``0.5 * force_constant * (d - bound)**2`` kcal/mol when the
    /// distance ``d`` (Å) leaves ``[min_len, max_len]``. With ``relative``
    /// the bounds are offsets from the current distance, clamped at zero.
    #[pyo3(signature = (idx1, idx2, relative, min_len, max_len, force_constant))]
    fn add_distance_constraint(
        &mut self,
        idx1: usize,
        idx2: usize,
        relative: bool,
        min_len: f64,
        max_len: f64,
        force_constant: f64,
    ) -> PyResult<()> {
        let positions = self.positions.clone();
        self.field
            .restraints_mut()
            .add_distance(
                &positions,
                idx1,
                idx2,
                relative,
                min_len,
                max_len,
                force_constant,
            )
            .map_err(restraint_error)
    }

    /// Flat-bottom angle restraint on ``idx1-idx2-idx3`` (vertex ``idx2``),
    /// RDKit ``MMFFAddAngleConstraint`` argument order.
    ///
    /// Adds ``force_constant * (theta - bound)**2`` kcal/mol with ``theta``
    /// in degrees. Bounds, after any relative offset, must lie in 0..180.
    #[pyo3(signature = (idx1, idx2, idx3, relative, min_angle_deg, max_angle_deg, force_constant))]
    #[allow(clippy::too_many_arguments)]
    fn add_angle_constraint(
        &mut self,
        idx1: usize,
        idx2: usize,
        idx3: usize,
        relative: bool,
        min_angle_deg: f64,
        max_angle_deg: f64,
        force_constant: f64,
    ) -> PyResult<()> {
        let positions = self.positions.clone();
        self.field
            .restraints_mut()
            .add_angle(
                &positions,
                idx1,
                idx2,
                idx3,
                relative,
                min_angle_deg,
                max_angle_deg,
                force_constant,
            )
            .map_err(restraint_error)
    }

    /// Flat-bottom dihedral restraint, RDKit ``MMFFAddTorsionConstraint``
    /// argument order.
    ///
    /// Adds ``force_constant * (phi - bound)**2`` kcal/mol with ``phi`` in
    /// degrees. Bounds are normalized to -180..180 after any relative offset,
    /// so an interval such as ``170..190`` wraps through 180.
    #[pyo3(signature = (idx1, idx2, idx3, idx4, relative, min_dihedral_deg, max_dihedral_deg, force_constant))]
    #[allow(clippy::too_many_arguments)]
    fn add_torsion_constraint(
        &mut self,
        idx1: usize,
        idx2: usize,
        idx3: usize,
        idx4: usize,
        relative: bool,
        min_dihedral_deg: f64,
        max_dihedral_deg: f64,
        force_constant: f64,
    ) -> PyResult<()> {
        let positions = self.positions.clone();
        self.field
            .restraints_mut()
            .add_torsion(
                &positions,
                [idx1, idx2, idx3, idx4],
                relative,
                min_dihedral_deg,
                max_dihedral_deg,
                force_constant,
            )
            .map_err(restraint_error)
    }

    /// Restrain an atom to within ``max_displ`` Å of its current position
    /// (RDKit ``MMFFAddPositionConstraint``): ``0.5 * k * excess**2``.
    #[pyo3(signature = (idx, max_displ, force_constant))]
    fn add_position_constraint(
        &mut self,
        idx: usize,
        max_displ: f64,
        force_constant: f64,
    ) -> PyResult<()> {
        let positions = self.positions.clone();
        self.field
            .restraints_mut()
            .add_position(&positions, idx, max_displ, force_constant)
            .map_err(restraint_error)
    }

    /// Fixed atom indices, in the order they were added.
    #[getter]
    fn fixed_points(&self) -> Vec<usize> {
        self.field.restraints().fixed_points().to_vec()
    }

    /// Number of restraints by kind: ``fixed_points``, ``distance``,
    /// ``angle``, ``torsion`` and ``position``.
    fn restraint_counts(&self, py: Python<'_>) -> PyResult<Py<PyDict>> {
        let counts = self.field.restraints().counts();
        let result = PyDict::new(py);
        result.set_item("fixed_points", counts.fixed_points)?;
        result.set_item("distance", counts.distance)?;
        result.set_item("angle", counts.angle)?;
        result.set_item("torsion", counts.torsion)?;
        result.set_item("position", counts.position)?;
        Ok(result.unbind())
    }

    /// Remove every restraint and fixed point.
    fn clear_restraints(&mut self) {
        self.field.restraints_mut().clear();
    }

    /// Energy at the current coordinates in kcal/mol, including restraints.
    fn energy(&self) -> f64 {
        self.field.energy(&self.positions)
    }

    /// Unscaled Cartesian gradient at the current coordinates.
    fn gradient(&self) -> Vec<[f64; 3]> {
        nested_positions(&self.field.gradient(&self.positions))
    }

    /// Cartesian MMFF gradient with torsion terms differentiated consistently
    /// with their energy. Other terms retain their RDKit-compatible behavior.
    fn gradient_with_consistent_torsions(&self) -> PyResult<Vec<[f64; 3]>> {
        match &self.field {
            PreparedField::Mmff { field, .. } => {
                let mut gradient = vec![0.0; self.positions.len()];
                field.gradient_with_consistent_torsions(&self.positions, &mut gradient);
                if gradient.iter().any(|value| !value.is_finite()) {
                    return Err(PyValueError::new_err("MMFF gradient is non-finite"));
                }
                Ok(nested_positions(&gradient))
            }
            PreparedField::Uff(_) => Err(PyValueError::new_err(
                "consistent torsion gradients require an MMFF force field",
            )),
        }
    }

    /// Cartesian MMFF gradient with torsion and out-of-plane terms using
    /// unrounded plane normals. Other terms keep their existing behavior.
    fn gradient_with_consistent_planes(&self) -> PyResult<Vec<[f64; 3]>> {
        match &self.field {
            PreparedField::Mmff { field, .. } => {
                let mut gradient = vec![0.0; self.positions.len()];
                field.gradient_with_consistent_planes(&self.positions, &mut gradient);
                if gradient.iter().any(|value| !value.is_finite()) {
                    return Err(PyValueError::new_err("MMFF gradient is non-finite"));
                }
                Ok(nested_positions(&gradient))
            }
            PreparedField::Uff(_) => Err(PyValueError::new_err(
                "consistent plane gradients require an MMFF force field",
            )),
        }
    }

    /// Return ``(energy, gradient)`` without rebuilding the field.
    fn energy_gradient(&self) -> (f64, Vec<[f64; 3]>) {
        (self.energy(), self.gradient())
    }

    /// Minimize in place and return ``(status, energy)``.
    ///
    /// Status follows RDKit: 0 means converged and 1 means more iterations
    /// are needed. A failed line search raises ``ValueError``.
    #[pyo3(signature = (max_iters = 200))]
    fn minimize_(&mut self, max_iters: u32) -> PyResult<(i32, f64)> {
        let (status, energy) = self.field.optimize(&mut self.positions, max_iters);
        if status < 0 {
            return Err(PyValueError::new_err("bad direction in linearSearch"));
        }
        Ok((status, energy))
    }

    /// Minimize MMFF with energy-consistent torsion and out-of-plane gradients.
    ///
    /// Returns ``(status, energy)`` at the returned coordinates. Status 1
    /// includes an iteration limit or a stalled, nonconverged line search.
    /// Other terms retain their existing gradient behavior. This opt-in mode
    /// can follow a different trajectory from RDKit; it does not certify the
    /// final stereochemistry or find a global minimum.
    #[pyo3(signature = (max_iters = 200))]
    fn minimize_with_consistent_planes_(&mut self, max_iters: u32) -> PyResult<(i32, f64)> {
        match &self.field {
            PreparedField::Mmff { field, .. } => {
                let result = field.optimize_with_consistent_planes(&mut self.positions, max_iters);
                if result.status < 0 {
                    return Err(PyValueError::new_err("MMFF minimization failed"));
                }
                Ok((result.status, result.energy))
            }
            PreparedField::Uff(_) => Err(PyValueError::new_err(
                "consistent plane minimization requires an MMFF force field",
            )),
        }
    }

    /// Cooperatively minimize the prepared force field until its time budget.
    /// Coordinates stay at the last accepted point on timeout. Individual
    /// energy or gradient evaluations cannot be interrupted and can overrun.
    /// The returned coordinates are not checked for stereochemical validity.
    #[pyo3(signature = (timeout_seconds, *, max_iters = 200))]
    fn minimize_with_timeout_(
        &mut self,
        py: Python<'_>,
        timeout_seconds: f64,
        max_iters: u32,
    ) -> PyResult<Py<PyDict>> {
        if !timeout_seconds.is_finite() || timeout_seconds <= 0.0 {
            return Err(PyValueError::new_err(
                "timeout_seconds must be positive and finite",
            ));
        }
        let started = Instant::now();
        let field = &self.field;
        let positions = &mut self.positions;
        let (native_status, energy, iterations) = py.detach(move || {
            let expired = || started.elapsed().as_secs_f64() >= timeout_seconds;
            match field {
                PreparedField::Mmff { field, .. } => {
                    use chematic_ff::rdkit_mmff::RdkitMmffInterruptibleOptimization as Result;
                    match field.optimize_interruptible(positions, max_iters, expired) {
                        Result::Finished(outcome) => (
                            Some(outcome.status),
                            Some(outcome.energy),
                            outcome.iterations,
                        ),
                        Result::Interrupted {
                            completed_iterations,
                            energy_at_position,
                        } => (None, energy_at_position, completed_iterations),
                    }
                }
                PreparedField::Uff(field) => {
                    use chematic_ff::rdkit_uff::RdkitUffInterruptibleOptimization as Result;
                    match field.optimize_interruptible(positions, max_iters, expired) {
                        Result::Finished {
                            status,
                            energy,
                            iterations,
                        } => (Some(status), Some(energy), iterations),
                        Result::Interrupted {
                            completed_iterations,
                            energy_at_position,
                        } => (None, energy_at_position, completed_iterations),
                    }
                }
            }
        });
        let status = match native_status {
            None => "timeout",
            Some(0) => "converged",
            Some(1) => "iteration_limit",
            Some(_) => "line_search_failed",
        };
        let result = PyDict::new(py);
        result.set_item("status", status)?;
        result.set_item("energy", energy)?;
        result.set_item("iterations", iterations)?;
        result.set_item("force_field_status", native_status)?;
        result.set_item("elapsed_seconds", started.elapsed().as_secs_f64())?;
        Ok(result.unbind())
    }
}

#[pymethods]
impl Mol {
    /// Build a reusable RDKit-compatible MMFF94 force field.
    ///
    /// ``coords`` must contain one position per explicit atom. Non-bonded
    /// pairs are selected once at construction, matching RDKit's force-field
    /// lifecycle; coordinate updates reuse that prepared term set.
    /// Optional partial_charges override electrostatics in input atom order,
    /// including explicit H. Rebuild to change them; no net-charge adjustment
    /// is applied. This opt-in hybrid model is not standard MMFF parameters.
    #[pyo3(signature = (coords, variant = "MMFF94", non_bonded_thresh = 100.0, ignore_interfrag_interactions = true, *, partial_charges=None))]
    fn mmff_force_field(
        &self,
        coords: Vec<[f64; 3]>,
        variant: &str,
        non_bonded_thresh: f64,
        ignore_interfrag_interactions: bool,
        partial_charges: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<PyMolecularForceField> {
        if !non_bonded_thresh.is_finite() || non_bonded_thresh < 0.0 {
            return Err(PyValueError::new_err(
                "non_bonded_thresh must be finite and non-negative",
            ));
        }
        let positions = flatten_positions(coords, self.inner.atom_count())?;
        let nested = nested_positions(&positions);
        let parsed_variant = mmff_variant(variant)?;
        let variant_name = match parsed_variant {
            chematic_ff::rdkit_mmff::MmffVariant::Mmff94 => "MMFF94",
            chematic_ff::rdkit_mmff::MmffVariant::Mmff94s => "MMFF94s",
        };
        let field = if let Some(values) = partial_charges {
            let charges = collect_partial_charges(values, self.inner.atom_count())?;
            chematic_ff::rdkit_mmff::RdkitMmffField::with_terms_and_partial_charges(
                &self.inner,
                &nested,
                parsed_variant,
                non_bonded_thresh,
                ignore_interfrag_interactions,
                [true; 7],
                &charges,
            )
            .map_err(|error| PyValueError::new_err(error.to_string()))?
        } else {
            chematic_ff::rdkit_mmff::RdkitMmffField::with_terms(
                &self.inner,
                &nested,
                parsed_variant,
                non_bonded_thresh,
                ignore_interfrag_interactions,
                [true; 7],
            )
            .map_err(|error| PyValueError::new_err(error.to_string()))?
        };
        Ok(PyMolecularForceField {
            field: PreparedField::Mmff {
                field,
                variant: variant_name,
            },
            positions,
        })
    }

    /// Build a reusable RDKit-compatible UFF force field.
    #[pyo3(signature = (coords, vdw_thresh = 10.0, ignore_interfrag_interactions = true))]
    fn uff_force_field(
        &self,
        coords: Vec<[f64; 3]>,
        vdw_thresh: f64,
        ignore_interfrag_interactions: bool,
    ) -> PyResult<PyMolecularForceField> {
        if !vdw_thresh.is_finite() || vdw_thresh < 0.0 {
            return Err(PyValueError::new_err(
                "vdw_thresh must be finite and non-negative",
            ));
        }
        let positions = flatten_positions(coords, self.inner.atom_count())?;
        let nested = nested_positions(&positions);
        let field = chematic_ff::rdkit_uff::RdkitUffField::new(
            &self.inner,
            &nested,
            vdw_thresh,
            ignore_interfrag_interactions,
        );
        Ok(PyMolecularForceField {
            field: PreparedField::Uff(field),
            positions,
        })
    }
}
