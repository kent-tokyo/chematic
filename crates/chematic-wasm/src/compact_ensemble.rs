//! Compact, energy-ranked diverse conformer ensembles.

use serde::Serialize;
use wasm_bindgen::prelude::*;

use crate::{MolHandle, bounded_json_string, enforce_wasm_molecule_size};

const MAX_ATOMS: usize = 512;
const MAX_CANDIDATES: usize = 200;
const MAX_ITERS: u32 = 10_000;

#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct ConformerJson {
    coordinates: Vec<[f64; 3]>,
    energy: f64,
    converged: bool,
    candidate_index: usize,
}

#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct EnsembleJson {
    conformers: Vec<ConformerJson>,
    embedded: usize,
    force_field: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    primary_count: Option<usize>,
}

fn error(message: impl std::fmt::Display) -> JsValue {
    JsValue::from_str(&format!("compact_ensemble_error: {message}"))
}

#[wasm_bindgen]
impl MolHandle {
    /// Embed `candidates` RDKit-compatible ETKDGv3 conformers, minimize them
    /// with MMFF94 (UFF when MMFF94 cannot type the molecule) and return at
    /// most `max_conformers` distinct low-energy ones as JSON
    /// `{conformers: [{coordinates, energy, converged, candidateIndex}],
    /// embedded, forceField}`. Converged conformers come first by increasing
    /// energy; one within `rms_threshold` Å (symmetry-aware heavy-atom RMSD)
    /// of a kept conformer is skipped. `forceField` is `NOT_EVALUATED` when
    /// no candidate embeds. Call on an explicit-hydrogen molecule.
    /// At most 512 atoms, 200 candidates and 10,000 iterations.
    /// Returns an error if neither force field has parameters for every atom.
    pub fn compact_conformer_ensemble_json(
        &self,
        max_conformers: usize,
        candidates: usize,
        rms_threshold: f64,
        random_seed: i32,
        max_iters: u32,
    ) -> Result<String, JsValue> {
        self.compact_impl(
            max_conformers,
            candidates,
            rms_threshold,
            random_seed,
            max_iters,
            None,
            false,
        )
    }

    /// Preset for poses close to crystal structures: 50 ETKDGv3 candidates,
    /// MMFF94 with a distance-dependent dielectric (ε = 4), at most 10
    /// conformers 1 Å apart. Same JSON as `compact_conformer_ensemble_json`.
    /// Opt-in; the other functions keep RDKit-compatible defaults.
    pub fn pose_accuracy_conformers_json(&self, random_seed: i32) -> Result<String, JsValue> {
        self.compact_impl(10, 50, 1.0, random_seed, 500, None, true)
    }

    /// Keep the ordinary compact result as a prefix, then fill spare slots
    /// using `fill_rms_threshold` against all retained conformers. The JSON
    /// field `primaryCount` identifies the prefix; the suffix only meets the
    /// smaller threshold. This does not certify stereochemistry or pose quality.
    pub fn compact_conformer_ensemble_with_fill_json(
        &self,
        max_conformers: usize,
        candidates: usize,
        rms_threshold: f64,
        fill_rms_threshold: f64,
        random_seed: i32,
        max_iters: u32,
    ) -> Result<String, JsValue> {
        self.compact_impl(
            max_conformers,
            candidates,
            rms_threshold,
            random_seed,
            max_iters,
            Some(fill_rms_threshold),
            false,
        )
    }
}

impl MolHandle {
    #[allow(clippy::too_many_arguments)] // private helper shared by three exports
    fn compact_impl(
        &self,
        max_conformers: usize,
        candidates: usize,
        rms_threshold: f64,
        random_seed: i32,
        max_iters: u32,
        fill: Option<f64>,
        distance_dielectric: bool,
    ) -> Result<String, JsValue> {
        enforce_wasm_molecule_size(&self.inner)?;
        if self.inner.atom_count() > MAX_ATOMS {
            return Err(error(format!("molecule has more than {MAX_ATOMS} atoms")));
        }
        if candidates > MAX_CANDIDATES || max_iters > MAX_ITERS {
            return Err(error(format!(
                "candidates must not exceed {MAX_CANDIDATES} and max_iters {MAX_ITERS}"
            )));
        }
        let embed = chematic_3d::rdkit_embed::RdkitEmbedOptions {
            random_seed,
            ..Default::default()
        };
        let options = chematic_3d::rdkit_embed::CompactEnsembleOptions {
            candidates,
            max_conformers,
            rms_threshold,
            max_iters,
            energy_window: None,
        };
        let (ensemble, primary_count) = if let Some(fill) = fill {
            let filled = chematic_3d::rdkit_embed::compact_conformer_ensemble_with_fill(
                &self.inner,
                &embed,
                &options,
                fill,
            )
            .map_err(error)?;
            (filled.ensemble, Some(filled.primary_count))
        } else {
            let dielectric = if distance_dielectric {
                chematic_3d::rdkit_embed::CompactDielectric::Distance(4.0)
            } else {
                chematic_3d::rdkit_embed::CompactDielectric::Constant(1.0)
            };
            (
                chematic_3d::rdkit_embed::compact_conformer_ensemble_with_dielectric(
                    &self.inner,
                    &embed,
                    &options,
                    dielectric,
                )
                .map_err(error)?,
                None,
            )
        };
        bounded_json_string(&EnsembleJson {
            conformers: ensemble
                .conformers
                .into_iter()
                .map(|c| ConformerJson {
                    coordinates: c.coords,
                    energy: c.energy,
                    converged: c.converged,
                    candidate_index: c.candidate_index,
                })
                .collect(),
            embedded: ensemble.embedded,
            force_field: ensemble.force_field.as_str(),
            primary_count,
        })
    }
}
