//! Every ETKDGv4 field error renders a distinct, descriptive message.
use super::aio_base_field::AioBaseFieldError;
use super::aio_combined_field::CombinedFieldError;
use super::gaussian_torsion::GaussianTorsionError;
use super::gaussian_torsion_field::GaussianTorsionFieldError;
use super::gaussian_torsion_patterns::GaussianPatternError;
use super::harmonic_distance::HarmonicDistanceError;
use super::linear_angle::LinearAngleError;
use super::planarity::PlanarityError;
use super::planarity_field::PlanarityFieldError;

fn assert_distinct(messages: Vec<String>) {
    for message in &messages {
        assert!(!message.is_empty());
    }
    let mut unique = messages.clone();
    unique.sort();
    unique.dedup();
    assert_eq!(unique.len(), messages.len(), "{messages:#?}");
}

#[test]
fn base_field_errors_render() {
    let messages: Vec<String> = [
        AioBaseFieldError::AtomCountMismatch {
            molecule: 3,
            bounds: 4,
        },
        AioBaseFieldError::InvalidDimension { dimension: 5 },
        AioBaseFieldError::InvalidScale,
        AioBaseFieldError::InvalidBond { bond: 2 },
        AioBaseFieldError::DuplicateBond { atom1: 0, atom2: 1 },
        AioBaseFieldError::InvalidBounds { atom1: 1, atom2: 2 },
        AioBaseFieldError::InvalidChiralSet { index: 7 },
        AioBaseFieldError::CoordinateCount {
            expected: 9,
            actual: 8,
        },
        AioBaseFieldError::CoordinateCountOverflow,
        AioBaseFieldError::NonFiniteCoordinate { index: 4 },
        AioBaseFieldError::NonFiniteResult,
    ]
    .iter()
    .map(ToString::to_string)
    .collect();
    assert!(messages[0].contains("3 atoms") && messages[0].contains("4"));
    assert!(messages[4].contains("between 0 and 1"));
    assert_distinct(messages);
}

#[test]
fn component_field_errors_render() {
    let planarity: Vec<String> = [
        PlanarityError::InvalidForceConstant,
        PlanarityError::NonFiniteCoordinates,
        PlanarityError::DegenerateGeometry,
        PlanarityError::NonFiniteResult,
    ]
    .iter()
    .map(ToString::to_string)
    .collect();
    assert_distinct(planarity);

    let planarity_field: Vec<String> = [
        PlanarityFieldError::AtomOutOfRange {
            term: 1,
            atom: 9,
            atom_count: 4,
        },
        PlanarityFieldError::RepeatedAtom { term: 1 },
        PlanarityFieldError::InvalidForceConstant { term: 1 },
        PlanarityFieldError::InvalidDimension { dimension: 2 },
        PlanarityFieldError::CoordinateCount {
            expected: 12,
            actual: 3,
        },
        PlanarityFieldError::CoordinateCountOverflow,
        PlanarityFieldError::NonFiniteCoordinate { index: 3 },
        PlanarityFieldError::InvalidGeometry {
            term: 2,
            source: PlanarityError::DegenerateGeometry,
        },
        PlanarityFieldError::NonFiniteSum,
    ]
    .iter()
    .map(ToString::to_string)
    .collect();
    assert!(planarity_field[0].contains("atom 9 outside 4 atoms"));
    assert_distinct(planarity_field);

    let harmonic: Vec<String> = [
        HarmonicDistanceError::AtomOutOfRange {
            term: 0,
            atom: 5,
            atom_count: 2,
        },
        HarmonicDistanceError::RepeatedAtom { term: 0 },
        HarmonicDistanceError::InvalidBounds { term: 0 },
        HarmonicDistanceError::InvalidForceConstant { term: 0 },
        HarmonicDistanceError::InvalidDimension { dimension: 7 },
        HarmonicDistanceError::CoordinateCount {
            expected: 6,
            actual: 5,
        },
        HarmonicDistanceError::CoordinateCountOverflow,
        HarmonicDistanceError::NonFiniteCoordinate { index: 1 },
        HarmonicDistanceError::NonFiniteResult,
    ]
    .iter()
    .map(ToString::to_string)
    .collect();
    assert_distinct(harmonic);

    let torsion: Vec<String> = [
        GaussianTorsionFieldError::AtomOutOfRange {
            term: 0,
            atom: 6,
            atom_count: 4,
        },
        GaussianTorsionFieldError::RepeatedAtom { term: 0 },
        GaussianTorsionFieldError::InvalidScale { term: 0 },
        GaussianTorsionFieldError::InvalidSharedScale,
        GaussianTorsionFieldError::InvalidProfile {
            term: 0,
            source: GaussianTorsionError::EmptyProfile,
        },
        GaussianTorsionFieldError::CoordinateCount {
            expected: 4,
            actual: 3,
        },
        GaussianTorsionFieldError::NonFiniteCoordinates { atom: 2 },
        GaussianTorsionFieldError::InvalidGeometry {
            term: 1,
            source: GaussianTorsionError::DegenerateGeometry,
        },
        GaussianTorsionFieldError::NonFiniteSum,
    ]
    .iter()
    .map(ToString::to_string)
    .collect();
    assert_distinct(torsion);

    let linear: Vec<String> = [
        LinearAngleError::InvalidTerm { index: 3 },
        LinearAngleError::InvalidDimension,
        LinearAngleError::CoordinateCount,
        LinearAngleError::NonFiniteCoordinate,
        LinearAngleError::NonFiniteResult,
    ]
    .iter()
    .map(ToString::to_string)
    .collect();
    assert_distinct(linear);

    let gaussian: Vec<String> = [
        GaussianTorsionError::EmptyProfile,
        GaussianTorsionError::InvalidPeak,
        GaussianTorsionError::InvalidAngle,
        GaussianTorsionError::InvalidCoordinates,
        GaussianTorsionError::DegenerateGeometry,
        GaussianTorsionError::NonFiniteResult,
    ]
    .iter()
    .map(ToString::to_string)
    .collect();
    assert_distinct(gaussian);

    let pattern = GaussianPatternError("line 3: bad".into()).to_string();
    assert!(pattern.contains("line 3: bad"));
}

#[test]
fn combined_field_errors_wrap_component_messages() {
    let messages: Vec<String> = [
        CombinedFieldError::InvalidDimension,
        CombinedFieldError::InvalidOptions,
        CombinedFieldError::Base(AioBaseFieldError::InvalidScale),
        CombinedFieldError::Planarity(PlanarityFieldError::NonFiniteSum),
        CombinedFieldError::LinearAngle(LinearAngleError::CoordinateCount),
        CombinedFieldError::Torsion(GaussianTorsionFieldError::InvalidSharedScale),
        CombinedFieldError::NonFiniteSum,
        CombinedFieldError::OptimizationFailed,
    ]
    .iter()
    .map(ToString::to_string)
    .collect();
    assert!(messages[2].starts_with("base field: "));
    assert!(messages[3].starts_with("planarity field: "));
    assert!(messages[4].starts_with("linear angle field: "));
    assert!(messages[5].starts_with("torsion field: "));
    assert_distinct(messages);
}

#[test]
fn outcome_and_force_field_labels() {
    use super::molecule::{AioSeedMmffOutcome, CheckedConformerOutcome, CompactEnsembleForceField};
    assert_eq!(CompactEnsembleForceField::Mmff94.as_str(), "MMFF94");
    assert_eq!(CompactEnsembleForceField::Uff.as_str(), "UFF");
    assert_eq!(
        CompactEnsembleForceField::NotEvaluated.as_str(),
        "NOT_EVALUATED"
    );
    assert_eq!(
        AioSeedMmffOutcome::EmbeddingExhausted.as_str(),
        "embedding_exhausted"
    );
    assert_eq!(
        AioSeedMmffOutcome::StereoRejected.as_str(),
        "stereo_rejected"
    );
    assert_eq!(
        AioSeedMmffOutcome::Checked(CheckedConformerOutcome::Converged).as_str(),
        CheckedConformerOutcome::Converged.as_str()
    );
}

#[test]
fn ranked_prune_errors_render() {
    use crate::conformer_prune::RankedPruneError;
    assert_distinct(
        [
            RankedPruneError::InvalidThreshold,
            RankedPruneError::InvalidMolecule,
            RankedPruneError::CountMismatch,
            RankedPruneError::InvalidEnergy,
            RankedPruneError::InvalidCoordinates,
        ]
        .iter()
        .map(ToString::to_string)
        .collect(),
    );
}

#[test]
fn harmonic_distance_overflow_is_reported() {
    use super::harmonic_distance::{
        HarmonicDistanceField, HarmonicDistanceTerm, HarmonicGradientMode,
    };
    let field = HarmonicDistanceField::new(
        2,
        vec![HarmonicDistanceTerm {
            atoms: [0, 1],
            lower: 1.0,
            upper: 1.5,
            force_constant: 10.0,
        }],
    )
    .unwrap();
    for far in [1e200, 1e154] {
        assert_eq!(
            field.evaluate(
                &[0.0, 0.0, 0.0, far, 0.0, 0.0],
                3,
                HarmonicGradientMode::AllDimensions
            ),
            Err(HarmonicDistanceError::NonFiniteResult)
        );
    }
}

#[test]
fn unsupported_torsion_version_names_the_version() {
    let message = super::etk::UnsupportedTorsionVersion(7).to_string();
    assert!(message.contains("ETversion 7"), "{message}");
}

#[test]
fn degenerate_profile_is_rejected_when_tabulated() {
    use super::gaussian_torsion::GaussianPeak;
    use super::gaussian_torsion_field::{GaussianTorsionField, GaussianTorsionTerm};
    let result = GaussianTorsionField::new(
        4,
        vec![GaussianTorsionTerm {
            atoms: [0, 1, 2, 3],
            peaks: vec![GaussianPeak {
                height: 1.0,
                position: 0.5,
                width: 1e-200,
            }],
            scale: 1.0,
        }],
    );
    assert!(matches!(
        result,
        Err(GaussianTorsionFieldError::InvalidProfile { term: 0, .. })
    ));
}

#[test]
fn all_in_one_and_compact_paths_report_unembeddable_input() {
    use super::RdkitEmbedOptions;
    use super::aio_base_field::AioGradientMode;
    use super::molecule::{
        AioEmbedAttempt, CompactEnsembleOptions, compact_conformer_ensemble,
        etkdg_v4_aio_embed_molecule, etkdg_v4_aio_embed_seeds,
    };
    let two = chematic_chem::add_hydrogens(&chematic_smiles::parse("C.C").unwrap());
    assert!(
        etkdg_v4_aio_embed_seeds(
            &two,
            &[1],
            &RdkitEmbedOptions::default(),
            AioGradientMode::Corrected,
            false
        )
        .is_err()
    );
    // A bridged lactam this small has no embeddable geometry.
    let strained = chematic_chem::add_hydrogens(&chematic_smiles::parse("O=C1N2CCC1C2").unwrap());
    let options = RdkitEmbedOptions {
        max_iterations: 2,
        ..Default::default()
    };
    let aio =
        etkdg_v4_aio_embed_molecule(&strained, &options, AioGradientMode::RdkitCompatible).unwrap();
    assert!(aio.coordinates.is_none());
    assert_eq!(aio.attempts.len(), 2);
    assert!(!aio.attempts.contains(&AioEmbedAttempt::Accepted));
    let report = super::molecule::etkdg_v4_aio_embed_seeds_mmff_checked(
        &strained,
        &[3, 4],
        &options,
        AioGradientMode::RdkitCompatible,
        false,
        50,
        0,
    )
    .unwrap();
    assert_eq!(report.entries.len(), 2);
    for entry in &report.entries {
        assert_eq!(
            entry.outcome,
            super::molecule::AioSeedMmffOutcome::EmbeddingExhausted
        );
        assert!(entry.conformer.is_none());
    }
    assert!(report.best_index.is_none());
    let compact = compact_conformer_ensemble(
        &strained,
        &options,
        &CompactEnsembleOptions {
            candidates: 2,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(compact.conformers.is_empty());
    assert_eq!(compact.embedded, 0);
}
