//! RDKit 2026.09-compatible MMFF94 energy and optimizer, the same kernels as
//! Python `Mol.rdkit_mmff_energy` / `rdkit_mmff_optimize`. Used with
//! `rdkit_embed_json` by the cross-platform 3D parity lane.

use serde::Serialize;
use wasm_bindgen::prelude::*;

use crate::{MolHandle, bounded_json_string, enforce_wasm_input_len, enforce_wasm_molecule_size};

const MAX_ITERS: u32 = 100_000;

fn error(message: impl std::fmt::Display) -> JsValue {
    JsValue::from_str(&format!("rdkit_3d_error: {message}"))
}

fn variant(name: &str) -> Result<chematic_ff::rdkit_mmff::MmffVariant, JsValue> {
    match name {
        "MMFF94" => Ok(chematic_ff::rdkit_mmff::MmffVariant::Mmff94),
        "MMFF94s" | "MMFF94S" => Ok(chematic_ff::rdkit_mmff::MmffVariant::Mmff94s),
        _ => Err(error(format!(
            "unsupported MMFF variant {name:?} (expected \"MMFF94\" or \"MMFF94s\")"
        ))),
    }
}

#[derive(Serialize)]
struct OptimizeJson {
    status: i32,
    energy: f64,
    coordinates: Vec<[f64; 3]>,
}

impl MolHandle {
    fn rdkit_mmff_field_from_json(
        &self,
        coords_json: &str,
        variant_name: &str,
    ) -> Result<(chematic_ff::rdkit_mmff::RdkitMmffField, Vec<[f64; 3]>), JsValue> {
        enforce_wasm_molecule_size(&self.inner)?;
        enforce_wasm_input_len("coords_json", coords_json)?;
        let coords: Vec<[f64; 3]> = serde_json::from_str(coords_json).map_err(error)?;
        if coords.len() != self.inner.atom_count() {
            return Err(error(format!(
                "expected {} coordinates, got {}",
                self.inner.atom_count(),
                coords.len()
            )));
        }
        if coords.iter().flatten().any(|v| !v.is_finite()) {
            return Err(error("coordinates must be finite"));
        }
        let field = chematic_ff::rdkit_mmff::RdkitMmffField::with_terms(
            &self.inner,
            &coords,
            variant(variant_name)?,
            100.0,
            true,
            [true; 7],
        )
        .map_err(error)?;
        Ok((field, coords))
    }
}

#[wasm_bindgen]
impl MolHandle {
    /// RDKit-compatible MMFF94 energy (`nonBondedThresh = 100`,
    /// `ignoreInterfragInteractions = true`) at `coords_json`, a JSON array of
    /// `[x, y, z]` in atom order. `variant` is `"MMFF94"` or `"MMFF94s"`.
    pub fn rdkit_mmff_energy(&self, coords_json: &str, variant: &str) -> Result<f64, JsValue> {
        let (field, coords) = self.rdkit_mmff_field_from_json(coords_json, variant)?;
        Ok(field.energy(coords.as_flattened()))
    }

    /// RDKit-compatible `MMFFOptimizeMolecule(maxIters = max_iters)` from
    /// `coords_json`; returns JSON `{status, energy, coordinates}` with
    /// RDKit's status (0 converged, 1 more iterations needed).
    pub fn rdkit_mmff_optimize_json(
        &self,
        coords_json: &str,
        max_iters: u32,
        variant: &str,
    ) -> Result<String, JsValue> {
        if max_iters > MAX_ITERS {
            return Err(error(format!("max_iters must not exceed {MAX_ITERS}")));
        }
        let (field, coords) = self.rdkit_mmff_field_from_json(coords_json, variant)?;
        let mut pos = coords.as_flattened().to_vec();
        let (status, energy) = field.optimize(&mut pos, max_iters);
        if status < 0 {
            return Err(error("bad direction in linearSearch"));
        }
        bounded_json_string(&OptimizeJson {
            status,
            energy,
            coordinates: pos.chunks(3).map(|c| [c[0], c[1], c[2]]).collect(),
        })
    }
}
