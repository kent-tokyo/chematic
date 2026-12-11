//! JS bindings for RDKit-compatible coordinate-map embedding, conformer RMS
//! pruning and restrained MMFF94/UFF minimization, the WASM counterparts of
//! Python's `Mol.rdkit_embed_with_coord_map`, `rdkit_constrained_embed`,
//! `rdkit_embed_multiple_confs(prune_rms_thresh=…)`,
//! `rdkit_prune_conformers_by_rms` and `MolecularForceField.add_*_constraint`.
//!
//! Atom indices are zero-based in [`MolHandle`] order. Errors are strings
//! prefixed with a stable code, as in the rest of the RDKit-compatible surface.

use serde::{Deserialize, Serialize};
use wasm_bindgen::prelude::*;

use crate::rdkit_compat::{
    MAX_ALIGNMENT_ITERATIONS, MAX_MMFF_ITERATIONS, chemistry_error, js_error, parse_conformers,
    parse_coords, parse_json, validate_3d_size,
};
use crate::{MolHandle, bounded_json_string};

/// Largest ensemble one call may request or prune.
const MAX_ENSEMBLE: usize = 256;

/// `[[atom_index, [x, y, z]], ...]`.
fn parse_coord_map(input: &str, atom_count: usize) -> Result<Vec<(usize, [f64; 3])>, JsValue> {
    let map: Vec<(usize, [f64; 3])> = parse_json(input, "coord_map_json")?;
    if let Some(&(atom, _)) = map.iter().find(|(atom, _)| *atom >= atom_count) {
        return Err(js_error(
            "rdkit_atom_index",
            format!("coord_map_json names atom {atom}, but the molecule has {atom_count} atoms"),
        ));
    }
    Ok(map)
}

fn embed_options(
    random_seed: i32,
    max_iterations: u32,
) -> Result<chematic_3d::rdkit_embed::RdkitEmbedOptions, JsValue> {
    if max_iterations > MAX_ALIGNMENT_ITERATIONS {
        return Err(js_error(
            "rdkit_embed_limit",
            format!("max_iterations must not exceed {MAX_ALIGNMENT_ITERATIONS}"),
        ));
    }
    Ok(chematic_3d::rdkit_embed::RdkitEmbedOptions {
        random_seed,
        max_iterations,
        ..Default::default()
    })
}

fn check_ensemble_size(count: usize, label: &str) -> Result<(), JsValue> {
    if count > MAX_ENSEMBLE {
        return Err(js_error(
            "rdkit_ensemble_limit",
            format!("{label} must not exceed {MAX_ENSEMBLE}"),
        ));
    }
    Ok(())
}

#[derive(Serialize)]
struct ConstrainedEmbeddingJson {
    coordinates: Vec<[f64; 3]>,
    rms: f64,
}

#[derive(Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
enum RestraintJson {
    Fixed {
        atom: usize,
    },
    Distance {
        atoms: [usize; 2],
        #[serde(default)]
        relative: bool,
        min: f64,
        max: f64,
        force_constant: f64,
    },
    Angle {
        atoms: [usize; 3],
        #[serde(default)]
        relative: bool,
        min: f64,
        max: f64,
        force_constant: f64,
    },
    Torsion {
        atoms: [usize; 4],
        #[serde(default)]
        relative: bool,
        min: f64,
        max: f64,
        force_constant: f64,
    },
    Position {
        atom: usize,
        max_displacement: f64,
        force_constant: f64,
    },
}

fn default_force_field() -> String {
    "MMFF94".into()
}
fn default_max_iters() -> u32 {
    200
}
fn default_mmff_thresh() -> f64 {
    100.0
}
fn default_uff_thresh() -> f64 {
    10.0
}
fn default_true() -> bool {
    true
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ForceFieldSpecJson {
    /// `MMFF94`, `MMFF94s` or `UFF`.
    #[serde(default = "default_force_field")]
    force_field: String,
    /// 0: energy only, no minimization.
    #[serde(default = "default_max_iters")]
    max_iters: u32,
    #[serde(default = "default_mmff_thresh")]
    non_bonded_thresh: f64,
    #[serde(default = "default_uff_thresh")]
    vdw_thresh: f64,
    #[serde(default = "default_true")]
    ignore_interfrag_interactions: bool,
    #[serde(default)]
    restraints: Vec<RestraintJson>,
}

#[derive(Serialize)]
struct RestrainedOptimizationJson {
    /// RDKit's minimizer status (0 converged, 1 more iterations needed);
    /// 0 when `max_iters` is 0.
    status: i32,
    /// Energy including restraints, kcal/mol.
    energy: f64,
    coordinates: Vec<[f64; 3]>,
}

enum Field {
    Mmff(chematic_ff::rdkit_mmff::RdkitMmffField),
    Uff(chematic_ff::rdkit_uff::RdkitUffField),
}

impl Field {
    fn restraints_mut(&mut self) -> &mut chematic_ff::rdkit_restraints::ForceFieldRestraints {
        match self {
            Self::Mmff(field) => field.restraints_mut(),
            Self::Uff(field) => field.restraints_mut(),
        }
    }
    fn energy(&self, pos: &[f64]) -> f64 {
        match self {
            Self::Mmff(field) => field.energy(pos),
            Self::Uff(field) => field.energy(pos),
        }
    }
    fn optimize(&self, pos: &mut [f64], max_iters: u32) -> (i32, f64) {
        match self {
            Self::Mmff(field) => field.optimize(pos, max_iters),
            Self::Uff(field) => field.optimize(pos, max_iters),
        }
    }
}

fn restraint_error(error: impl std::fmt::Display) -> JsValue {
    js_error("rdkit_restraint_error", error)
}

#[wasm_bindgen]
impl MolHandle {
    /// `AllChem.EmbedMolecule(mh, coordMap=…, randomSeed=…)`: seeded ETKDGv3
    /// coordinates in which the mapped atoms keep their pairwise distances.
    /// `coord_map_json` is `[[atom, [x, y, z]], ...]`. The result is not
    /// superimposed on the map (see `rdkit_constrained_embed_json`). Call on
    /// an explicit-hydrogen, single-fragment molecule (at most 512 atoms).
    pub fn rdkit_embed_with_coord_map_json(
        &self,
        coord_map_json: &str,
        random_seed: i32,
        max_iterations: u32,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        let map = parse_coord_map(coord_map_json, self.inner.atom_count())?;
        let options = embed_options(random_seed, max_iterations)?;
        let coords = chematic_3d::rdkit_embed::rdkit_embed_molecule_with_coord_map(
            &self.inner,
            &options,
            &map,
        )
        .map_err(chemistry_error)?;
        bounded_json_string(&coords)
    }

    /// `AllChem.ConstrainedEmbed(mh, core, useTethers, randomseed=…)` with
    /// the core given as `coord_map_json` (`[[atom, [x, y, z]], ...]`).
    /// Returns `{"coordinates": [...], "rms": EmbedRMS}`. Refuses molecules
    /// with atoms that lack UFF parameters.
    pub fn rdkit_constrained_embed_json(
        &self,
        coord_map_json: &str,
        random_seed: i32,
        use_tethers: bool,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        let map = parse_coord_map(coord_map_json, self.inner.atom_count())?;
        let options = embed_options(random_seed, 0)?;
        let result = chematic_3d::rdkit_embed::rdkit_constrained_embed(
            &self.inner,
            &options,
            &map,
            use_tethers,
        )
        .map_err(chemistry_error)?;
        bounded_json_string(&ConstrainedEmbeddingJson {
            coordinates: result.coords,
            rms: result.rms,
        })
    }

    /// `AllChem.EmbedMultipleConfs(mh, numConfs, randomSeed=…,
    /// pruneRmsThresh=…, coordMap=…)`: seeded ETKDGv3 conformers as JSON
    /// (failed attempts omitted). `prune_rms_thresh <= 0` keeps all;
    /// otherwise conformers within that heavy-atom RMSD of an earlier kept
    /// one are dropped, with symmetry-aware matching when `use_symmetry`.
    /// `coord_map_json` (`[[atom, [x, y, z]], ...]`) is optional. At most 256
    /// conformers.
    pub fn rdkit_embed_multiple_confs_json(
        &self,
        num_confs: usize,
        random_seed: i32,
        prune_rms_thresh: f64,
        use_symmetry: bool,
        coord_map_json: Option<String>,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        check_ensemble_size(num_confs, "num_confs")?;
        if prune_rms_thresh.is_nan() {
            return Err(js_error(
                "rdkit_invalid_threshold",
                "prune_rms_thresh must not be NaN",
            ));
        }
        let options = embed_options(random_seed, 0)?;
        let confs = match coord_map_json {
            Some(json) => {
                let map = parse_coord_map(&json, self.inner.atom_count())?;
                chematic_3d::rdkit_embed::rdkit_embed_multiple_confs_with_coord_map(
                    &self.inner,
                    num_confs,
                    &options,
                    &map,
                )
            }
            None => chematic_3d::rdkit_embed::rdkit_embed_multiple_confs(
                &self.inner,
                num_confs,
                &options,
            ),
        }
        .map_err(chemistry_error)?;
        if prune_rms_thresh <= 0.0 {
            return bounded_json_string(&confs);
        }
        let kept = chematic_3d::rdkit_prune_conformers_by_rms(
            &self.inner,
            &confs,
            prune_rms_thresh,
            use_symmetry,
        );
        let kept: Vec<&Vec<[f64; 3]>> = kept.iter().map(|&i| &confs[i]).collect();
        bounded_json_string(&kept)
    }

    /// Indices of the conformers RDKit keeps for `pruneRmsThresh =
    /// threshold` (heavy-atom RMSD, in input order), as JSON. Each
    /// conformer has one `[x, y, z]` row per atom. At most 256 conformers.
    pub fn rdkit_prune_conformers_by_rms_json(
        &self,
        conformers_json: &str,
        threshold: f64,
        use_symmetry: bool,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        if threshold.is_nan() {
            return Err(js_error(
                "rdkit_invalid_threshold",
                "threshold must not be NaN",
            ));
        }
        let confs = parse_conformers(conformers_json, "conformers_json", self.inner.atom_count())?;
        check_ensemble_size(confs.len(), "the conformer count")?;
        bounded_json_string(&chematic_3d::rdkit_prune_conformers_by_rms(
            &self.inner,
            &confs,
            threshold,
            use_symmetry,
        ))
    }

    /// RDKit-compatible MMFF94/MMFF94s/UFF energy and minimization with
    /// restraints (`MMFFAddDistanceConstraint`, `…AngleConstraint`,
    /// `…TorsionConstraint`, `…PositionConstraint`, fixed points), the WASM
    /// form of Python's `MolecularForceField`.
    ///
    /// `spec_json` is `{"force_field": "MMFF94"|"MMFF94s"|"UFF",
    /// "max_iters": 200, "non_bonded_thresh": 100, "vdw_thresh": 10,
    /// "ignore_interfrag_interactions": true, "restraints": [...]}` (all
    /// optional). Restraints, in RDKit's argument order and units (Å,
    /// degrees, kcal/mol):
    /// `{"kind": "fixed", "atom": i}`,
    /// `{"kind": "distance", "atoms": [i, j], "relative": false, "min", "max", "force_constant"}`,
    /// `{"kind": "angle", "atoms": [i, j, k], …}`,
    /// `{"kind": "torsion", "atoms": [i, j, k, l], …}`,
    /// `{"kind": "position", "atom": i, "max_displacement", "force_constant"}`.
    /// Relative bounds and position restraints use the input coordinates.
    /// Returns `{"status", "energy", "coordinates"}`; `max_iters` 0 only
    /// evaluates the energy. UFF refuses atoms without parameters.
    pub fn rdkit_force_field_optimize_json(
        &self,
        coords_json: &str,
        spec_json: &str,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        let coords = parse_coords(coords_json, "coords_json", self.inner.atom_count())?;
        let spec: ForceFieldSpecJson = parse_json(spec_json, "spec_json")?;
        if spec.max_iters > MAX_MMFF_ITERATIONS {
            return Err(js_error(
                "rdkit_force_field_limit",
                format!("max_iters must not exceed {MAX_MMFF_ITERATIONS}"),
            ));
        }
        let thresh = |value: f64, name: &str| -> Result<f64, JsValue> {
            if value.is_finite() && value >= 0.0 {
                Ok(value)
            } else {
                Err(js_error(
                    "rdkit_force_field_error",
                    format!("{name} must be finite and non-negative"),
                ))
            }
        };
        let mut field = match spec.force_field.as_str() {
            "MMFF94" | "MMFF94s" => {
                let variant = if spec.force_field == "MMFF94s" {
                    chematic_ff::rdkit_mmff::MmffVariant::Mmff94s
                } else {
                    chematic_ff::rdkit_mmff::MmffVariant::Mmff94
                };
                Field::Mmff(
                    chematic_ff::rdkit_mmff::RdkitMmffField::with_terms(
                        &self.inner,
                        &coords,
                        variant,
                        thresh(spec.non_bonded_thresh, "non_bonded_thresh")?,
                        spec.ignore_interfrag_interactions,
                        [true; 7],
                    )
                    .map_err(|error| js_error("rdkit_force_field_error", error))?,
                )
            }
            "UFF" => {
                if !chematic_ff::rdkit_uff::rdkit_uff_has_all_params(&self.inner) {
                    return Err(js_error(
                        "rdkit_force_field_error",
                        "UFF has no parameters for every atom of this molecule",
                    ));
                }
                Field::Uff(chematic_ff::rdkit_uff::RdkitUffField::new(
                    &self.inner,
                    &coords,
                    thresh(spec.vdw_thresh, "vdw_thresh")?,
                    spec.ignore_interfrag_interactions,
                ))
            }
            other => {
                return Err(js_error(
                    "rdkit_force_field_error",
                    format!("unknown force_field {other:?} (MMFF94, MMFF94s or UFF)"),
                ));
            }
        };
        let mut pos: Vec<f64> = coords.iter().flatten().copied().collect();
        let restraints = field.restraints_mut();
        for restraint in spec.restraints {
            match restraint {
                RestraintJson::Fixed { atom } => restraints.add_fixed_point(atom),
                RestraintJson::Distance {
                    atoms,
                    relative,
                    min,
                    max,
                    force_constant,
                } => restraints.add_distance(
                    &pos,
                    atoms[0],
                    atoms[1],
                    relative,
                    min,
                    max,
                    force_constant,
                ),
                RestraintJson::Angle {
                    atoms,
                    relative,
                    min,
                    max,
                    force_constant,
                } => restraints.add_angle(
                    &pos,
                    atoms[0],
                    atoms[1],
                    atoms[2],
                    relative,
                    min,
                    max,
                    force_constant,
                ),
                RestraintJson::Torsion {
                    atoms,
                    relative,
                    min,
                    max,
                    force_constant,
                } => restraints.add_torsion(&pos, atoms, relative, min, max, force_constant),
                RestraintJson::Position {
                    atom,
                    max_displacement,
                    force_constant,
                } => restraints.add_position(&pos, atom, max_displacement, force_constant),
            }
            .map_err(restraint_error)?;
        }
        let (status, energy) = if spec.max_iters == 0 {
            (0, field.energy(&pos))
        } else {
            field.optimize(&mut pos, spec.max_iters)
        };
        bounded_json_string(&RestrainedOptimizationJson {
            status,
            energy,
            coordinates: pos.chunks(3).map(|c| [c[0], c[1], c[2]]).collect(),
        })
    }
}
