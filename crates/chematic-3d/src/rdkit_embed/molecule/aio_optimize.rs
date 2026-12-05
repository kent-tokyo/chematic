//! Experimental molecule-level entry to the two-stage v4 component optimizer.
use super::*;
use crate::rdkit_embed::aio_base_field::{AioBaseField, AioGradientMode};
use crate::rdkit_embed::aio_combined_field::{CombinedField, StagedMinimum};
use crate::rdkit_embed::linear_angle::LinearAngleField;
use crate::rdkit_embed::planarity_field::{ETKDG_V4_PLANARITY_FORCE_CONSTANT, PlanarityField};

/// Coordinates and optimizer diagnostics; the caller must check stereochemistry
/// and molecular geometry even when `accepted_energy` is true.
#[derive(Clone, Debug)]
pub struct AioMolecularOptimization {
    pub coordinates: Vec<[f64; 3]>,
    pub optimization: StagedMinimum,
    pub attempts: u32,
    /// `None` for the energy-only API; checked APIs return the last verdict.
    pub validation: Option<super::aio_acceptance::AioValidation>,
    /// Empty for the energy-only API; otherwise one verdict per attempt.
    pub validation_history: Vec<super::aio_acceptance::AioValidation>,
}

/// Optimize supplied 3D coordinates for one explicit-hydrogen fragment.
///
/// This prepares version-4 all-in-one weights, initializes a fourth coordinate
/// to zero when chirality terms are present, and performs two-stage BFGS. It
/// does not generate coordinates, retry failures, or enforce geometry/stereo
/// acceptance; it is not a replacement for the complete RDKit embedding API.
pub fn etkdg_v4_aio_optimize_from_3d(
    molecule: &Molecule,
    coordinates: &[[f64; 3]],
    options: &RdkitEmbedOptions,
    gradient_mode: AioGradientMode,
) -> Result<AioMolecularOptimization, RdkitEmbedError> {
    etkdg_v4_aio_optimize_from_3d_with_retries(molecule, coordinates, options, gradient_mode, 1)
}

/// Retry the two-stage optimizer from its last coordinates until the energy
/// gate passes or the specified attempt limit is reached. The 4D coordinates
/// are retained between attempts. Geometry and stereo checks remain the caller's
/// responsibility; this is not the complete RDKit retry/acceptance pipeline.
pub fn etkdg_v4_aio_optimize_from_3d_with_retries(
    molecule: &Molecule,
    coordinates: &[[f64; 3]],
    options: &RdkitEmbedOptions,
    gradient_mode: AioGradientMode,
    max_attempts: u32,
) -> Result<AioMolecularOptimization, RdkitEmbedError> {
    optimize(
        molecule,
        coordinates,
        options,
        gradient_mode,
        max_attempts,
        false,
    )
}

/// Retry with post-minimization basic-knowledge, stereo, clash and linearity
/// checks as well as the energy gate. The result retains the last rejection;
/// reaching the attempt limit is not considered acceptance.
pub fn etkdg_v4_aio_optimize_checked(
    molecule: &Molecule,
    coordinates: &[[f64; 3]],
    options: &RdkitEmbedOptions,
    gradient_mode: AioGradientMode,
    max_attempts: u32,
) -> Result<AioMolecularOptimization, RdkitEmbedError> {
    optimize(
        molecule,
        coordinates,
        options,
        gradient_mode,
        max_attempts,
        true,
    )
}

fn optimize(
    molecule: &Molecule,
    coordinates: &[[f64; 3]],
    options: &RdkitEmbedOptions,
    gradient_mode: AioGradientMode,
    max_attempts: u32,
    checked: bool,
) -> Result<AioMolecularOptimization, RdkitEmbedError> {
    if max_attempts == 0 {
        return Err(RdkitEmbedError::Unsupported(
            "max_attempts must be positive".into(),
        ));
    }
    if molecule.atom_count() != coordinates.len()
        || coordinates.iter().flatten().any(|x| !x.is_finite())
    {
        return Err(RdkitEmbedError::Unsupported(
            "coordinates must be finite and match the molecule".into(),
        ));
    }
    let mut params = options.clone();
    params.et_version = 4;
    validate_options(molecule, &params)?;
    let fragments = prepare_fragments(molecule, &params)?;
    if fragments.len() != 1 {
        return Err(RdkitEmbedError::Unsupported(
            "all-in-one optimization currently requires one fragment".into(),
        ));
    }
    let fragment = &fragments[0];
    let n = molecule.atom_count();
    let dim = if fragment.chiral.is_empty() { 3 } else { 4 };
    let details = fragment
        .details
        .clone()
        .unwrap_or_else(|| CrystalFfDetails {
            bonds_angles: collect_bonds_and_angles(&fragment.view),
            ..Default::default()
        });
    let base = AioBaseField::new(molecule, &fragment.bounds, &fragment.chiral, dim, 1.0)
        .map_err(convert)?;
    let angles =
        LinearAngleField::from_bonds_and_angles(n, &details.bonds_angles).map_err(convert)?;
    let planar =
        PlanarityField::from_crystal_details(n, &details, ETKDG_V4_PLANARITY_FORCE_CONSTANT)
            .map_err(convert)?;
    let (torsion, _) = super::super::etk::prepare_gaussian_v4_aio_terms(
        &fragment.view,
        &fragment.forced_torsions,
        params.use_exp_torsion_angle_prefs,
        params.use_basic_knowledge,
        params.use_small_ring_torsions,
        params.use_macrocycle_torsions,
    )
    .map_err(RdkitEmbedError::Unsupported)?;
    let field = CombinedField {
        base: &base,
        linear_angle: &angles,
        planarity: &planar,
        torsion: &torsion,
        dimension: dim,
        base_gradient: gradient_mode,
    };
    let mut flat: Vec<f64> = coordinates
        .iter()
        .flat_map(|xyz| xyz.iter().copied().chain((dim == 4).then_some(0.0)))
        .collect();
    let heavy = molecule
        .atoms()
        .filter(|(_, a)| a.element.atomic_number() > 1)
        .count();
    let heavy = u32::try_from(heavy.max(1))
        .map_err(|_| RdkitEmbedError::Unsupported("too many atoms".into()))?;
    let mut attempts = 0;
    let mut validation_history = Vec::new();
    let (optimization, validation) = loop {
        let optimization = field
            .minimize_staged(&mut flat, 1e-3, heavy)
            .map_err(convert)?;
        attempts += 1;
        let validation = if checked {
            Some(if !optimization.accepted_energy {
                super::aio_acceptance::AioValidation::Rejected(
                    super::aio_acceptance::AioRejection::Energy,
                )
            } else {
                super::aio_acceptance::validate(&flat, dim, fragment, &params, &details)
            })
        } else {
            None
        };
        if let Some(verdict) = validation {
            validation_history.push(verdict);
        }
        let accepted = match validation {
            Some(super::aio_acceptance::AioValidation::Accepted) => true,
            Some(super::aio_acceptance::AioValidation::Rejected(_)) => false,
            None => optimization.accepted_energy,
        };
        if accepted || attempts >= max_attempts {
            break (optimization, validation);
        }
    };
    let result = flat.chunks_exact(dim).map(|p| [p[0], p[1], p[2]]).collect();
    Ok(AioMolecularOptimization {
        coordinates: result,
        optimization,
        attempts,
        validation,
        validation_history,
    })
}

fn convert(error: impl std::fmt::Display) -> RdkitEmbedError {
    RdkitEmbedError::Unsupported(format!("all-in-one optimization: {error}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn molecule_coordinates_are_optimized_with_staged_field() {
        for smiles in ["CCCCO", "CC#CC", "CC(=O)NCC", "c1ccccc1CC", "C[C@H](F)Cl"] {
            let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
            let options = RdkitEmbedOptions::default();
            let coords = rdkit_embed_initial_molecule(&molecule, &options).unwrap();
            let result = etkdg_v4_aio_optimize_from_3d(
                &molecule,
                &coords,
                &options,
                AioGradientMode::Corrected,
            )
            .unwrap_or_else(|e| panic!("{smiles}: {e}"));
            assert_eq!(result.coordinates.len(), molecule.atom_count());
            assert!(result.coordinates.iter().flatten().all(|v| v.is_finite()));
            assert!(result.optimization.final_runs <= 8);
            eprintln!("{smiles}: {:?}", result.optimization);
        }
    }

    #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
    #[test]
    fn records_pinned_wheel_from_the_same_initial_coordinates() {
        let cases: serde_json::Value =
            serde_json::from_str(include_str!("aio_optimize/rdkit_wheel_fixture.json")).unwrap();
        for row in cases.as_array().unwrap() {
            let smiles = row["smiles"].as_str().unwrap();
            let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
            let atomic_numbers: Vec<_> = molecule
                .atoms()
                .map(|(_, a)| u64::from(a.element.atomic_number()))
                .collect();
            let reference_numbers: Vec<_> = row["atomic_numbers"]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_u64().unwrap())
                .collect();
            assert_eq!(atomic_numbers, reference_numbers, "{smiles}");
            let parse = |value: &serde_json::Value| -> Vec<[f64; 3]> {
                value
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|p| std::array::from_fn(|i| p[i].as_f64().unwrap()))
                    .collect()
            };
            let initial = parse(&row["initial"]);
            let options = RdkitEmbedOptions {
                use_small_ring_torsions: true,
                ..Default::default()
            };
            let actual = etkdg_v4_aio_optimize_from_3d(
                &molecule,
                &initial,
                &options,
                AioGradientMode::RdkitCompatible,
            )
            .unwrap_or_else(|e| panic!("{smiles}: {e}"));
            let single = &row["single"];
            let accepted = single["result"].as_i64().unwrap() >= 0;
            assert_eq!(actual.optimization.accepted_energy, accepted, "{smiles}");
            if accepted {
                let expected = parse(&single["final"]);
                let sum: f64 = actual
                    .coordinates
                    .iter()
                    .zip(expected.iter())
                    .flat_map(|(a, b)| (0..3).map(move |i| (a[i] - b[i]).powi(2)))
                    .sum();
                let rmsd = (sum / molecule.atom_count() as f64).sqrt();
                eprintln!("{smiles}: first-attempt raw RMSD {rmsd:.12} Å");
                assert!(rmsd < 1e-5, "{smiles}: {rmsd}");
            } else {
                assert!(row["retry"]["result"].as_i64().unwrap() >= 0, "{smiles}");
                let retry = etkdg_v4_aio_optimize_from_3d_with_retries(
                    &molecule,
                    &initial,
                    &options,
                    AioGradientMode::RdkitCompatible,
                    (10 * molecule.atom_count()) as u32,
                )
                .unwrap();
                let expected = parse(&row["retry"]["final"]);
                let sum: f64 = retry
                    .coordinates
                    .iter()
                    .zip(expected.iter())
                    .flat_map(|(a, b)| (0..3).map(move |i| (a[i] - b[i]).powi(2)))
                    .sum();
                let rmsd = (sum / molecule.atom_count() as f64).sqrt();
                eprintln!(
                    "{smiles}: retry raw RMSD {rmsd:.12} Å; attempts {}",
                    retry.attempts
                );
                assert!(retry.optimization.accepted_energy);
                assert!(rmsd < 0.01, "{smiles}: {rmsd}");
            }
        }
    }

    #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
    #[test]
    fn checked_optimizer_accepts_wheel_cases_with_matching_coordinates() {
        let cases: serde_json::Value =
            serde_json::from_str(include_str!("aio_optimize/rdkit_wheel_fixture.json")).unwrap();
        for row in cases.as_array().unwrap() {
            let smiles = row["smiles"].as_str().unwrap();
            let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
            let parse = |v: &serde_json::Value| -> Vec<[f64; 3]> {
                v.as_array()
                    .unwrap()
                    .iter()
                    .map(|p| std::array::from_fn(|i| p[i].as_f64().unwrap()))
                    .collect()
            };
            let initial = parse(&row["initial"]);
            let expected = parse(&row["retry"]["final"]);
            let options = RdkitEmbedOptions {
                use_small_ring_torsions: true,
                ..Default::default()
            };
            let result = etkdg_v4_aio_optimize_checked(
                &mol,
                &initial,
                &options,
                AioGradientMode::RdkitCompatible,
                (10 * mol.atom_count()) as u32,
            )
            .unwrap();
            eprintln!(
                "{smiles}: validation {:?}, attempts {}",
                result.validation, result.attempts
            );
            assert_eq!(result.validation, Some(AioValidation::Accepted), "{smiles}");
            assert_eq!(result.validation_history.len(), result.attempts as usize);
            assert_eq!(result.validation_history.last().copied(), result.validation);
            let first = etkdg_v4_aio_optimize_checked(
                &mol,
                &initial,
                &options,
                AioGradientMode::RdkitCompatible,
                1,
            )
            .unwrap();
            let wheel_first_ok = row["single"]["result"].as_i64().unwrap() >= 0;
            assert_eq!(
                first.validation == Some(AioValidation::Accepted),
                wheel_first_ok,
                "{smiles}"
            );
            let sum: f64 = result
                .coordinates
                .iter()
                .zip(&expected)
                .flat_map(|(a, b)| (0..3).map(move |i| (a[i] - b[i]).powi(2)))
                .sum();
            let rmsd = (sum / mol.atom_count() as f64).sqrt();
            assert!(rmsd < 0.01, "{smiles}: {rmsd}");
        }
    }

    #[test]
    fn invalid_inputs_and_multiple_fragments_are_rejected() {
        let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("CC").unwrap());
        let options = RdkitEmbedOptions::default();
        assert!(
            etkdg_v4_aio_optimize_from_3d(
                &molecule,
                &[],
                &options,
                AioGradientMode::RdkitCompatible
            )
            .is_err()
        );
        let original = vec![[0.0; 3]; molecule.atom_count()];
        assert!(
            etkdg_v4_aio_optimize_from_3d_with_retries(
                &molecule,
                &original,
                &options,
                AioGradientMode::RdkitCompatible,
                0
            )
            .is_err()
        );
        let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("C.C").unwrap());
        let coords = vec![[0.0; 3]; molecule.atom_count()];
        assert!(
            etkdg_v4_aio_optimize_from_3d(
                &molecule,
                &coords,
                &options,
                AioGradientMode::RdkitCompatible
            )
            .is_err()
        );
    }
}
