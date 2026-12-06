//! Prepare reusable components for molecular all-in-one embedding.
use super::*;
use crate::rdkit_embed::aio_base_field::{AioBaseField, AioGradientMode};
use crate::rdkit_embed::aio_combined_field::CombinedField;
use crate::rdkit_embed::gaussian_torsion_field::GaussianTorsionField;
use crate::rdkit_embed::linear_angle::LinearAngleField;
use crate::rdkit_embed::planarity_field::{ETKDG_V4_PLANARITY_FORCE_CONSTANT, PlanarityField};

pub(super) struct AioPrepared {
    pub(super) dimension: usize,
    pub(super) details: CrystalFfDetails,
    pub(super) heavy: u32,
    base: AioBaseField,
    angles: LinearAngleField,
    planar: PlanarityField,
    torsion: GaussianTorsionField,
}
impl AioPrepared {
    pub(super) fn new(
        molecule: &Molecule,
        fragment: &PreparedFragment,
        options: &RdkitEmbedOptions,
    ) -> Result<Self, RdkitEmbedError> {
        let n = molecule.atom_count();
        let dimension = if fragment.chiral.is_empty() { 3 } else { 4 };
        let details = fragment
            .details
            .clone()
            .unwrap_or_else(|| CrystalFfDetails {
                bonds_angles: collect_bonds_and_angles(&fragment.view),
                ..Default::default()
            });
        let base = AioBaseField::new(molecule, &fragment.bounds, &fragment.chiral, dimension, 1.0)
            .map_err(convert)?;
        let angles =
            LinearAngleField::from_bonds_and_angles(n, &details.bonds_angles).map_err(convert)?;
        let planar =
            PlanarityField::from_crystal_details(n, &details, ETKDG_V4_PLANARITY_FORCE_CONSTANT)
                .map_err(convert)?;
        let (torsion, _) = super::super::etk::prepare_gaussian_v4_aio_terms(
            &fragment.view,
            &fragment.forced_torsions,
            options.use_exp_torsion_angle_prefs,
            options.use_basic_knowledge,
            options.use_small_ring_torsions,
            options.use_macrocycle_torsions,
        )
        .map_err(RdkitEmbedError::Unsupported)?;
        let heavy = molecule
            .atoms()
            .filter(|(_, a)| a.element.atomic_number() > 1)
            .count();
        let heavy = u32::try_from(heavy.max(1))
            .map_err(|_| RdkitEmbedError::Unsupported("too many atoms".into()))?;
        Ok(Self {
            dimension,
            details,
            heavy,
            base,
            angles,
            planar,
            torsion,
        })
    }
    pub(super) fn field(&self, gradient_mode: AioGradientMode) -> CombinedField<'_> {
        CombinedField {
            base: &self.base,
            linear_angle: &self.angles,
            planarity: &self.planar,
            torsion: &self.torsion,
            dimension: self.dimension,
            base_gradient: gradient_mode,
        }
    }
}

pub(super) fn convert(error: impl std::fmt::Display) -> RdkitEmbedError {
    RdkitEmbedError::Unsupported(format!("all-in-one optimization: {error}"))
}

#[cfg(test)]
mod tests {
    #[test]
    fn conversion_keeps_the_component_message() {
        let error = super::convert("planarity field: term 1: repeated atom");
        assert!(matches!(
            &error,
            super::RdkitEmbedError::Unsupported(m)
                if m == "all-in-one optimization: planarity field: term 1: repeated atom"
        ));
    }
}
