use super::*;

use chematic_3d::rdkit_embed::{RdkitEmbedError, RdkitEmbedOptions};

pub(super) type PyRdkitMmffConformer = (i32, f64, Vec<[f64; 3]>);
pub(super) type PyRdkitMmffConformerDiagnostics = (i32, f64, u32, Option<f64>, Vec<[f64; 3]>);
pub(super) type PyBondLengthConstraint = (usize, usize, f64, f64);
pub(super) type PyBondAngleConstraint = (usize, usize, usize, f64, f64);
pub(super) type PyTorsionConstraint = (usize, usize, usize, usize, f64, f64);

pub(super) fn internal_coordinate_constraints(
    bond_lengths: Option<Vec<PyBondLengthConstraint>>,
    bond_angles: Option<Vec<PyBondAngleConstraint>>,
    torsions: Option<Vec<PyTorsionConstraint>>,
) -> chematic_3d::rdkit_embed::InternalCoordinateConstraints {
    use chematic_3d::rdkit_embed::{
        BondAngleConstraint, BondLengthConstraint, InternalCoordinateConstraints,
        TorsionAngleConstraint,
    };

    InternalCoordinateConstraints {
        bond_lengths: bond_lengths
            .unwrap_or_default()
            .into_iter()
            .map(|(atom1, atom2, target, tolerance)| {
                BondLengthConstraint::around(atom1, atom2, target, tolerance)
            })
            .collect(),
        bond_angles: bond_angles
            .unwrap_or_default()
            .into_iter()
            .map(
                |(atom1, center, atom2, target_degrees, tolerance_degrees)| {
                    BondAngleConstraint::around_degrees(
                        atom1,
                        center,
                        atom2,
                        target_degrees,
                        tolerance_degrees,
                    )
                },
            )
            .collect(),
        torsions: torsions
            .unwrap_or_default()
            .into_iter()
            .map(
                |(atom1, atom2, atom3, atom4, target_degrees, tolerance_degrees)| {
                    TorsionAngleConstraint::around_degrees(
                        atom1,
                        atom2,
                        atom3,
                        atom4,
                        target_degrees,
                        tolerance_degrees,
                    )
                },
            )
            .collect(),
    }
}

#[allow(clippy::too_many_arguments)]
pub(super) fn rdkit_embed_options(
    random_seed: i32,
    max_iterations: u32,
    use_exp_torsion_angle_prefs: bool,
    use_basic_knowledge: bool,
    et_version: u32,
    use_small_ring_torsions: bool,
    use_macrocycle_torsions: bool,
    use_macrocycle_14_config: bool,
    enforce_chirality: bool,
    ignore_smoothing_failures: bool,
) -> PyResult<RdkitEmbedOptions> {
    if !matches!(et_version, 1 | 2 | 4) {
        return Err(PyValueError::new_err(
            "Only versions 1, 2, and the restricted sequential version 4 of experimental torsion-angle preferences (ETversion) are supported",
        ));
    }
    Ok(RdkitEmbedOptions {
        random_seed,
        max_iterations,
        use_exp_torsion_angle_prefs,
        use_basic_knowledge,
        et_version,
        use_small_ring_torsions,
        use_macrocycle_torsions,
        use_macrocycle14config: use_macrocycle_14_config,
        enforce_chirality,
        force_trans_amides: true,
        ignore_smoothing_failures,
    })
}

pub(super) fn rdkit_embed_extra_options(
    use_random_coords: bool,
    box_size_mult: f64,
    rand_neg_eig: bool,
    optimizer_force_tol: f64,
    basin_thresh: f64,
    timeout: u32,
    enable_sequential_random_seeds: bool,
) -> chematic_3d::rdkit_embed::RdkitEmbedExtraOptions {
    chematic_3d::rdkit_embed::RdkitEmbedExtraOptions::default()
        .with_random_coords(use_random_coords)
        .with_box_size_mult(box_size_mult)
        .with_rand_neg_eig(rand_neg_eig)
        .with_optimizer_force_tol(optimizer_force_tol)
        .with_basin_thresh(basin_thresh)
        .with_timeout(timeout)
        .with_sequential_random_seeds(enable_sequential_random_seeds)
}

/// RDKit's `SetCPCI` dict as `(i, j, charge product)` triples.
pub(super) fn cpci_pairs(
    cpci: Option<std::collections::HashMap<(usize, usize), f64>>,
) -> Vec<(usize, usize, f64)> {
    cpci.unwrap_or_default()
        .into_iter()
        .map(|((i, j), q)| (i, j, q))
        .collect()
}

pub(super) fn failure_counts_dict<'py>(
    py: Python<'py>,
    failures: &chematic_3d::rdkit_embed::RdkitEmbedFailureCounts,
) -> PyResult<Bound<'py, pyo3::types::PyDict>> {
    let dict = pyo3::types::PyDict::new(py);
    for (name, count) in failures.named() {
        dict.set_item(name, count)?;
    }
    Ok(dict)
}

pub(super) fn map_rdkit_embed_error(error: RdkitEmbedError) -> PyErr {
    match error {
        RdkitEmbedError::Failed => pyo3::exceptions::PyRuntimeError::new_err(error.to_string()),
        _ => PyValueError::new_err(error.to_string()),
    }
}

type CheckedEnsemble = fn(
    &chematic_core::Molecule,
    usize,
    &chematic_3d::rdkit_embed::RdkitEmbedOptions,
    u32,
    u32,
) -> Result<
    Vec<chematic_3d::rdkit_embed::RdkitMmffConformer>,
    chematic_3d::rdkit_embed::RdkitEmbedMmffError,
>;

/// Run one checked MMFF ensemble generator without the GIL.
#[allow(clippy::too_many_arguments)]
pub(super) fn run_checked_ensemble(
    py: Python<'_>,
    mol: std::sync::Arc<chematic_core::Molecule>,
    generate: CheckedEnsemble,
    num_confs: usize,
    random_seed: i32,
    max_iterations: u32,
    max_mmff_iters: u32,
    repair_mmff_iters: u32,
) -> PyResult<Vec<PyRdkitMmffConformer>> {
    let options = chematic_3d::rdkit_embed::RdkitEmbedOptions {
        random_seed,
        max_iterations,
        ..Default::default()
    };
    py.detach(move || generate(&mol, num_confs, &options, max_mmff_iters, repair_mmff_iters))
        .map(|conformers| {
            conformers
                .into_iter()
                .map(|conformer| (conformer.status, conformer.energy, conformer.coords))
                .collect()
        })
        .map_err(|error| PyValueError::new_err(error.to_string()))
}
