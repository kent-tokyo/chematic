//! Port of RDKit 2026.09.3's distance-geometry embedding
//! (`DGeomHelpers::EmbedMolecule`, ETKDGv3). The compatibility lane targets
//! the same fixed-seed behavior while treating platform-dependent final-bit
//! coordinate drift as a versioned artifact-gate concern.
//! Multi-conformer seed zero intentionally fixes RDKit #9738: the attempt
//! seeds are `0, 2, 3, ...`, preserving the first conformer without repeatedly
//! embedding the same seed. Positive-seed compatibility remains unchanged.

// The port keeps RDKit's index loops, mirrored if/else chains and negated
// (NaN-propagating) comparisons so it reads side by side with the C++.
#![allow(
    clippy::needless_range_loop,
    clippy::if_same_then_else,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::too_many_arguments
)]

pub mod aio_base_field;
pub mod aio_combined_field;
mod alkene_path;
pub mod bounds;
pub use alkene_path::{AlkenePathStereo, rdkit_alkene_path_stereo};
mod constraints;
pub mod dg;
pub mod embed;
pub mod etk;
pub mod gaussian_torsion;
pub mod gaussian_torsion_field;
pub mod gaussian_torsion_patterns;
pub mod harmonic_distance;
pub mod linear_angle;
mod molecule;
pub mod planarity;
pub mod planarity_field;
mod rng;
mod stdsort;
pub(crate) mod substruct;
mod torsion_prefs;

pub use bounds::{
    BondsAndAngles, BoundsInvariant, collect_bonds_and_angles, init_bounds_mat, set_topol_bounds,
};
pub use constraints::{
    BondAngleConstraint, BondLengthConstraint, InternalCoordinateConstraintError,
    InternalCoordinateConstraints, TorsionAngleConstraint,
};
pub use dg::{BoundsMatrix, ChiralSet, triangle_smooth_bounds};
pub use embed::RDKIT_EMBED_FAILURE_CAUSES;
pub use embed::{EmbedArgs, EmbedError, EmbedParams, embed_initial_points, embed_points};
pub use molecule::{
    AioEmbedAttempt, AioEmbedding, AioMmffContinuation, AioMolecularOptimization, AioRejection,
    AioSeedMmffEntry, AioSeedMmffOutcome, AioSeedMmffReport, AioValidation, CheckedConformer,
    CheckedConformerOutcome, CheckedCorrectedEmbedding, CheckedEnsembleDiagnostics,
    CheckedEnsembleReport, ConstrainedEmbedding, CorrectedEmbedding, PreparedCorrectedEmbedding,
    RdkitEmbedError, RdkitEmbedMmffError, RdkitEmbedOptions, RdkitMmffConformer,
    RdkitMmffConformerDiagnostics, continue_aio_seed_mmff_report, etkdg_embed_corrected_checked,
    etkdg_embed_corrected_relaxed_ring_nitrogen, etkdg_embed_corrected_with_retries,
    etkdg_embed_molecule_corrected, etkdg_embed_multiple_confs_corrected,
    etkdg_embed_multiple_confs_mixed_checked_diagnostics,
    etkdg_embed_multiple_confs_mixed_checked_report,
    etkdg_embed_multiple_confs_mixed_checked_with_fallback,
    etkdg_embed_multiple_confs_mmff_best_gradient,
    etkdg_embed_multiple_confs_mmff_best_gradient_checked_with_retry,
    etkdg_embed_multiple_confs_mmff_best_gradient_diverse_with_retry,
    etkdg_embed_multiple_confs_mmff_best_gradient_with_retry,
    etkdg_embed_multiple_confs_mmff_compatible_checked, etkdg_embed_multiple_confs_mmff_corrected,
    etkdg_embed_multiple_confs_mmff_corrected_checked,
    etkdg_embed_multiple_confs_mmff_corrected_fallback,
    etkdg_embed_multiple_confs_mmff_corrected_repair,
    etkdg_embed_multiple_confs_mmff_corrected_report,
    etkdg_embed_multiple_confs_mmff_corrected_with_fallback,
    etkdg_embed_multiple_confs_mmff_mixed_checked, etkdg_embed_multiple_confs_mmff_torsion_search,
    etkdg_embed_multiple_confs_mmff_torsion_search_with_pool,
    etkdg_embed_multiple_confs_mmff_torsion_search_with_pool_checked, etkdg_v4_aio_embed_molecule,
    etkdg_v4_aio_embed_molecule_fused_distances, etkdg_v4_aio_embed_seeds,
    etkdg_v4_aio_embed_seeds_mmff_checked, etkdg_v4_aio_optimize_checked,
    etkdg_v4_aio_optimize_from_3d, etkdg_v4_aio_optimize_from_3d_with_retries,
    optimize_embedded_checked_diagnostics, optimize_embedded_checked_report, rdkit_bounds_matrix,
    rdkit_bounds_matrix_with_constraints, rdkit_constrained_embed, rdkit_embed_initial_molecule,
    rdkit_embed_molecule, rdkit_embed_molecule_with_constraints,
    rdkit_embed_molecule_with_coord_map, rdkit_embed_multiple_confs,
    rdkit_embed_multiple_confs_mmff, rdkit_embed_multiple_confs_mmff_adaptive,
    rdkit_embed_multiple_confs_mmff_diagnostics, rdkit_embed_multiple_confs_mmff_gradient_rescue,
    rdkit_embed_multiple_confs_mmff_rescue, rdkit_embed_multiple_confs_with_coord_map,
};
pub use molecule::{
    CompactConformer, CompactDielectric, CompactEnsemble, CompactEnsembleForceField,
    CompactEnsembleOptions, CompactFilledEnsemble, CompactFirst, UffTerminalRescueReport,
    compact_conformer_ensemble, compact_conformer_ensemble_with_dielectric,
    compact_conformer_ensemble_with_fill, compact_conformer_ensemble_with_fill_and_dielectric,
    compact_conformer_ensemble_with_selection, pose_accuracy_conformer_ensemble,
    uff_terminal_angle_rescue,
};
pub use molecule::{
    RdkitEmbedExtraOptions, RdkitEmbedFailureCounts, rdkit_embed_molecule_ext,
    rdkit_embed_molecule_tracked, rdkit_embed_multiple_confs_ext,
    rdkit_embed_multiple_confs_tracked,
};

#[cfg(test)]
mod error_display_tests;
