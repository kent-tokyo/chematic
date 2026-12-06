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
        let ensemble =
            chematic_3d::rdkit_embed::compact_conformer_ensemble(&self.inner, &embed, &options)
                .map_err(error)?;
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
        })
    }
}
