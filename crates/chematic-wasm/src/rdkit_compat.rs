//! JS-friendly bindings for the RDKit-compatible interoperability surface.
//!
//! Atom indices in every JSON result are zero-based and refer to the
//! [`MolHandle`] atom order. Coordinate arrays use that same order.

use std::collections::BTreeMap;
use std::rc::Rc;

use serde::{Deserialize, Serialize};
use wasm_bindgen::prelude::*;

use crate::{MolHandle, bounded_json_string, enforce_wasm_input_len, enforce_wasm_molecule_size};

const MAX_3D_ATOMS: usize = 512;
const MAX_TORSION_CANDIDATES: u32 = 64;
const MAX_MMFF_CONFORMERS: usize = 64;
const MAX_MMFF_ITERATIONS: u32 = 10_000;
const MAX_STEREOISOMERS: usize = 4096;
const MAX_ALIGNMENT_MATCHES: usize = 1_000_000;
const MAX_ALIGNMENT_ITERATIONS: u32 = 1_000_000;

#[derive(Serialize)]
struct CheckedMmffConformerJson {
    status: i32,
    outcome: &'static str,
    minimized: bool,
    energy: Option<f64>,
    coordinates: Vec<[f64; 3]>,
    force_field_error: Option<String>,
}

#[derive(Serialize)]
struct CheckedMmffReportJson {
    conformers: Vec<CheckedMmffConformerJson>,
    embedded: usize,
    force_field_error: Option<String>,
    stereo_violated: Option<usize>,
    stereo_unevaluable: Option<usize>,
    invalid_coordinates: Option<usize>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
struct BondLengthConstraintJson {
    atom1: usize,
    atom2: usize,
    target: f64,
    tolerance: f64,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
struct BondAngleConstraintJson {
    atom1: usize,
    center: usize,
    atom2: usize,
    target_degrees: f64,
    tolerance_degrees: f64,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
struct TorsionConstraintJson {
    atom1: usize,
    atom2: usize,
    atom3: usize,
    atom4: usize,
    target_degrees: f64,
    tolerance_degrees: f64,
}

#[derive(Deserialize, Default)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
struct InternalCoordinateConstraintsJson {
    #[serde(default)]
    bond_lengths: Vec<BondLengthConstraintJson>,
    #[serde(default)]
    bond_angles: Vec<BondAngleConstraintJson>,
    #[serde(default)]
    torsions: Vec<TorsionConstraintJson>,
}

fn internal_coordinate_constraints(
    json: InternalCoordinateConstraintsJson,
) -> chematic_3d::rdkit_embed::InternalCoordinateConstraints {
    use chematic_3d::rdkit_embed::{
        BondAngleConstraint, BondLengthConstraint, InternalCoordinateConstraints,
        TorsionAngleConstraint,
    };

    InternalCoordinateConstraints {
        bond_lengths: json
            .bond_lengths
            .into_iter()
            .map(|constraint| {
                BondLengthConstraint::around(
                    constraint.atom1,
                    constraint.atom2,
                    constraint.target,
                    constraint.tolerance,
                )
            })
            .collect(),
        bond_angles: json
            .bond_angles
            .into_iter()
            .map(|constraint| {
                BondAngleConstraint::around_degrees(
                    constraint.atom1,
                    constraint.center,
                    constraint.atom2,
                    constraint.target_degrees,
                    constraint.tolerance_degrees,
                )
            })
            .collect(),
        torsions: json
            .torsions
            .into_iter()
            .map(|constraint| {
                TorsionAngleConstraint::around_degrees(
                    constraint.atom1,
                    constraint.atom2,
                    constraint.atom3,
                    constraint.atom4,
                    constraint.target_degrees,
                    constraint.tolerance_degrees,
                )
            })
            .collect(),
    }
}

fn js_error(code: &str, message: impl std::fmt::Display) -> JsValue {
    JsValue::from_str(&format!("{code}: {message}"))
}

fn chemistry_error(error: impl std::fmt::Display) -> JsValue {
    js_error("rdkit_compatibility_error", error)
}

fn validate_3d_size(mol: &MolHandle) -> Result<(), JsValue> {
    enforce_wasm_molecule_size(&mol.inner)?;
    if mol.inner.atom_count() > MAX_3D_ATOMS {
        return Err(js_error(
            "rdkit_3d_limit",
            format!(
                "molecule has {} atoms; the RDKit-compatible WASM 3D limit is {MAX_3D_ATOMS}",
                mol.inner.atom_count()
            ),
        ));
    }
    Ok(())
}

fn parse_json<T: serde::de::DeserializeOwned>(input: &str, label: &str) -> Result<T, JsValue> {
    enforce_wasm_input_len(label, input)?;
    serde_json::from_str(input).map_err(|error| {
        js_error(
            "rdkit_invalid_json",
            format!("{label} must be valid JSON: {error}"),
        )
    })
}

fn parse_coords(input: &str, label: &str, atom_count: usize) -> Result<Vec<[f64; 3]>, JsValue> {
    let coords: Vec<[f64; 3]> = parse_json(input, label)?;
    if coords.len() != atom_count {
        return Err(js_error(
            "rdkit_coordinate_count",
            format!(
                "{label} has {} rows, but the molecule has {atom_count} atoms",
                coords.len()
            ),
        ));
    }
    if coords.iter().flatten().any(|value| !value.is_finite()) {
        return Err(js_error(
            "rdkit_non_finite_coordinate",
            format!("{label} contains a non-finite coordinate"),
        ));
    }
    Ok(coords)
}

fn parse_conformers(
    input: &str,
    label: &str,
    atom_count: usize,
) -> Result<Vec<Vec<[f64; 3]>>, JsValue> {
    let conformers: Vec<Vec<[f64; 3]>> = parse_json(input, label)?;
    for (index, coords) in conformers.iter().enumerate() {
        if coords.len() != atom_count {
            return Err(js_error(
                "rdkit_coordinate_count",
                format!(
                    "{label}[{index}] has {} rows, but the molecule has {atom_count} atoms",
                    coords.len()
                ),
            ));
        }
        if coords.iter().flatten().any(|value| !value.is_finite()) {
            return Err(js_error(
                "rdkit_non_finite_coordinate",
                format!("{label}[{index}] contains a non-finite coordinate"),
            ));
        }
    }
    Ok(conformers)
}

fn parse_optional_weights(
    input: Option<String>,
    expected_len: usize,
) -> Result<Option<Vec<f64>>, JsValue> {
    let Some(input) = input else {
        return Ok(None);
    };
    let weights: Vec<f64> = parse_json(&input, "weights_json")?;
    if weights.len() != expected_len {
        return Err(js_error(
            "rdkit_weight_count",
            format!(
                "weights_json has {} entries, expected {expected_len}",
                weights.len()
            ),
        ));
    }
    if weights
        .iter()
        .any(|weight| !weight.is_finite() || *weight <= 0.0)
    {
        return Err(js_error(
            "rdkit_invalid_weight",
            "weights must be finite and greater than zero",
        ));
    }
    Ok(Some(weights))
}

fn validate_max_matches(max_matches: usize) -> Result<(), JsValue> {
    if max_matches == 0 || max_matches > MAX_ALIGNMENT_MATCHES {
        return Err(js_error(
            "rdkit_alignment_limit",
            format!("max_matches must be between 1 and {MAX_ALIGNMENT_MATCHES}"),
        ));
    }
    Ok(())
}

fn validate_max_iterations(max_iterations: u32) -> Result<(), JsValue> {
    if max_iterations == 0 || max_iterations > MAX_ALIGNMENT_ITERATIONS {
        return Err(js_error(
            "rdkit_alignment_limit",
            format!("max_iterations must be between 1 and {MAX_ALIGNMENT_ITERATIONS}"),
        ));
    }
    Ok(())
}

#[derive(Serialize)]
struct AlignmentJson {
    rmsd: f64,
    transform: [[f64; 4]; 4],
    atom_map: Vec<(usize, usize)>,
}

/// Result of an RDKit-compatible PDB, XYZ, or MOL2 reader.
///
/// `coords_json()` is a JSON array with one `[x,y,z]` row per zero-based
/// molecule atom. `smiles` is empty for XYZ and unsanitized readers.
#[wasm_bindgen]
pub struct RdkitReadResult {
    molecule: Rc<chematic_core::Molecule>,
    coords: Vec<[f64; 3]>,
    smiles: String,
}

#[wasm_bindgen]
impl RdkitReadResult {
    /// A cloned handle to the parsed molecule.
    pub fn molecule(&self) -> MolHandle {
        MolHandle {
            inner: Rc::clone(&self.molecule),
        }
    }

    /// Coordinates as JSON, in zero-based molecule atom order.
    pub fn coords_json(&self) -> Result<String, JsValue> {
        bounded_json_string(&self.coords)
    }

    /// RDKit canonical SMILES when the reader sanitized the molecule.
    #[wasm_bindgen(getter)]
    pub fn smiles(&self) -> String {
        self.smiles.clone()
    }
}

#[wasm_bindgen]
impl MolHandle {
    /// Generate a schema-1 versioned 2D pharmacophore fingerprint record.
    /// The layout is explicit: use 1 for legacy fingerprints or 2 for the
    /// current layout. JSON is compatible with Python's record `to_dict()`.
    pub fn pharmacophore_record_2d_json(
        &self,
        #[wasm_bindgen(unchecked_param_type = "number")] layout_version: JsValue,
    ) -> Result<String, JsValue> {
        enforce_wasm_molecule_size(&self.inner)?;
        let version = checked_pharmacophore_record_version(&layout_version)?;
        let bits = chematic_fp::pharmacophore_fp_2d_with_version(&self.inner, version);
        let record = chematic_fp::PharmacophoreFingerprintRecord::from_fingerprint(
            &bits,
            chematic_fp::PharmacophoreDimension::TwoD,
            version,
            Some(env!("CARGO_PKG_VERSION").to_string()),
        )
        .map_err(chemistry_error)?;
        bounded_json_string(&record)
    }

    /// Generate a schema-1 versioned 3D pharmacophore record from finite
    /// coordinates in zero-based molecule atom order. The layout is explicit.
    pub fn pharmacophore_record_3d_json(
        &self,
        coords_json: &str,
        #[wasm_bindgen(unchecked_param_type = "number")] layout_version: JsValue,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        let version = checked_pharmacophore_record_version(&layout_version)?;
        let coords = parse_coords(coords_json, "coords_json", self.inner.atom_count())?;
        let coords = chematic_core::Coords3D {
            points: coords
                .into_iter()
                .map(|[x, y, z]| chematic_core::Point3::new(x, y, z))
                .collect(),
        };
        let bits = chematic_3d::pharmacophore_fp_3d_with_version(&self.inner, &coords, version);
        let record = chematic_fp::PharmacophoreFingerprintRecord::from_fingerprint(
            &bits,
            chematic_fp::PharmacophoreDimension::ThreeD,
            version,
            Some(env!("CARGO_PKG_VERSION").to_string()),
        )
        .map_err(chemistry_error)?;
        bounded_json_string(&record)
    }

    /// RDKit-compatible SMARTS in input atom order.
    pub fn rdkit_smarts(
        &self,
        isomeric: bool,
        rooted_at_atom: Option<usize>,
    ) -> Result<String, JsValue> {
        enforce_wasm_molecule_size(&self.inner)?;
        chematic_smiles::rdkit_smarts(&self.inner, isomeric, rooted_at_atom)
            .map_err(chemistry_error)
    }

    /// RDKit-compatible CXSMARTS.
    pub fn rdkit_cx_smarts(&self) -> Result<String, JsValue> {
        enforce_wasm_molecule_size(&self.inner)?;
        chematic_smiles::rdkit_cx_smarts(&self.inner).map_err(chemistry_error)
    }

    /// RDKit-compatible PDB block. Optional coordinates are a JSON array in
    /// zero-based molecule atom order; omit them to write zero coordinates.
    pub fn rdkit_pdb_block(&self, coords_json: Option<String>) -> Result<String, JsValue> {
        enforce_wasm_molecule_size(&self.inner)?;
        let coords = coords_json
            .as_deref()
            .map(|json| parse_coords(json, "coords_json", self.inner.atom_count()))
            .transpose()?;
        chematic_smiles::rdkit_pdb_block(&self.inner, coords.as_deref()).map_err(chemistry_error)
    }

    /// RDKit-compatible Murcko scaffold SMILES.
    pub fn rdkit_murcko_scaffold(&self) -> Result<String, JsValue> {
        enforce_wasm_molecule_size(&self.inner)?;
        chematic_smiles::rdkit_murcko_scaffold(&self.inner).map_err(chemistry_error)
    }

    /// Chiral centres as `[[atomIndex,"R"|"S"|"?"], ...]` JSON.
    pub fn rdkit_chiral_centers_json(&self, include_unassigned: bool) -> Result<String, JsValue> {
        enforce_wasm_molecule_size(&self.inner)?;
        let centers = chematic_smiles::rdkit_chiral_centers(&self.inner, include_unassigned)
            .map_err(chemistry_error)?;
        bounded_json_string(&centers)
    }

    /// Number of default RDKit stereoisomers as a decimal string (u128-safe).
    pub fn rdkit_stereoisomer_count(&self) -> Result<String, JsValue> {
        enforce_wasm_molecule_size(&self.inner)?;
        chematic_smiles::rdkit_stereoisomer_count(&self.inner)
            .map(|count| count.to_string())
            .map_err(chemistry_error)
    }

    /// Sorted RDKit stereoisomer SMILES JSON. `max_isomers` is required and
    /// must be between 1 and 4096 so browser work remains bounded.
    pub fn rdkit_stereoisomer_smiles_json(&self, max_isomers: usize) -> Result<String, JsValue> {
        enforce_wasm_molecule_size(&self.inner)?;
        if max_isomers == 0 || max_isomers > MAX_STEREOISOMERS {
            return Err(js_error(
                "rdkit_stereoisomer_limit",
                format!("max_isomers must be between 1 and {MAX_STEREOISOMERS}"),
            ));
        }
        let smiles = chematic_smiles::rdkit_stereoisomer_smiles(&self.inner, max_isomers)
            .map_err(chemistry_error)?;
        bounded_json_string(&smiles)
    }

    /// RDKit MolHash by case-insensitive function name.
    pub fn rdkit_mol_hash(&self, function: &str, use_cx_smiles: bool) -> Result<String, JsValue> {
        enforce_wasm_molecule_size(&self.inner)?;
        let function =
            chematic_smiles::RdkitHashFunction::from_name(function).ok_or_else(|| {
                js_error(
                    "rdkit_hash_function",
                    format!("unknown RDKit hash function: {function}"),
                )
            })?;
        chematic_smiles::rdkit_mol_hash(&self.inner, function, use_cx_smiles)
            .map_err(chemistry_error)
    }

    /// RDKit Morgan folded bitInfo as `{bit:[[atomIndex,radius],...]}` JSON.
    pub fn rdkit_morgan_bit_info_json(
        &self,
        radius: u32,
        n_bits: usize,
        include_chirality: bool,
    ) -> Result<String, JsValue> {
        enforce_wasm_molecule_size(&self.inner)?;
        let config = rdkit_morgan_config(radius, n_bits, include_chirality)?;
        let result =
            chematic_fp::rdkit_morgan_fingerprint(&self.inner, &config).map_err(chemistry_error)?;
        let info: BTreeMap<usize, Vec<(u32, u32)>> = result
            .folded_bit_info
            .into_iter()
            .map(|(bit, mut environments)| {
                environments.sort_unstable();
                (bit, environments)
            })
            .collect();
        bounded_json_string(&info)
    }

    /// RDKit `AlignMol` result JSON. Coordinates and optional atom map and
    /// weights use zero-based molecule atom order.
    #[allow(clippy::too_many_arguments)]
    pub fn rdkit_align_json(
        &self,
        probe_coords_json: &str,
        reference_coords_json: &str,
        atom_map_json: Option<String>,
        weights_json: Option<String>,
        reflect: bool,
        max_iterations: u32,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        validate_max_iterations(max_iterations)?;
        let probe = parse_coords(
            probe_coords_json,
            "probe_coords_json",
            self.inner.atom_count(),
        )?;
        let reference = parse_coords(
            reference_coords_json,
            "reference_coords_json",
            self.inner.atom_count(),
        )?;
        let atom_map: Option<Vec<(usize, usize)>> = atom_map_json
            .as_deref()
            .map(|json| parse_json(json, "atom_map_json"))
            .transpose()?;
        let weight_count = atom_map.as_ref().map_or(self.inner.atom_count(), Vec::len);
        let weights = parse_optional_weights(weights_json, weight_count)?;
        let result = chematic_smiles::rdkit_align_mol(
            &self.inner,
            &probe,
            &reference,
            atom_map.as_deref(),
            weights.as_deref(),
            reflect,
            max_iterations,
        )
        .map_err(chemistry_error)?;
        bounded_json_string(&AlignmentJson {
            rmsd: result.rmsd,
            transform: result.transform.rows(),
            atom_map: result.atom_map,
        })
    }

    /// RDKit `GetBestRMS`, bounded by `max_matches <= 1_000_000`.
    pub fn rdkit_best_rms(
        &self,
        probe_coords_json: &str,
        reference_coords_json: &str,
        max_matches: usize,
        symmetrize: bool,
        weights_json: Option<String>,
    ) -> Result<f64, JsValue> {
        validate_3d_size(self)?;
        validate_max_matches(max_matches)?;
        let probe = parse_coords(
            probe_coords_json,
            "probe_coords_json",
            self.inner.atom_count(),
        )?;
        let reference = parse_coords(
            reference_coords_json,
            "reference_coords_json",
            self.inner.atom_count(),
        )?;
        let weights = parse_optional_weights(weights_json, self.inner.atom_count())?;
        chematic_smiles::rdkit_best_rms(
            &self.inner,
            &probe,
            &reference,
            max_matches,
            symmetrize,
            weights.as_deref(),
        )
        .map(|result| result.rmsd)
        .map_err(chemistry_error)
    }

    /// RDKit `GetAllConformerBestRMS` as a JSON number array in
    /// `(1,0), (2,0), (2,1), ...` order. Atom mappings are computed once for
    /// the entire batch.
    pub fn rdkit_all_conformer_best_rms_json(
        &self,
        conformers_json: &str,
        max_matches: usize,
        symmetrize: bool,
        weights_json: Option<String>,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        validate_max_matches(max_matches)?;
        let conformers =
            parse_conformers(conformers_json, "conformers_json", self.inner.atom_count())?;
        let weights = parse_optional_weights(weights_json, self.inner.atom_count())?;
        let result = chematic_smiles::rdkit_all_conformer_best_rms(
            &self.inner,
            &conformers,
            max_matches,
            symmetrize,
            weights.as_deref(),
        )
        .map_err(chemistry_error)?;
        bounded_json_string(&result)
    }

    /// RDKit 2026.09.1 `GetAllConformerBestRMSToRef` as a JSON number array
    /// in reference-major order. Atom mappings are computed once for the
    /// entire Cartesian product.
    pub fn rdkit_all_conformer_best_rms_to_reference_json(
        &self,
        reference: &MolHandle,
        probe_conformers_json: &str,
        reference_conformers_json: &str,
        max_matches: usize,
        symmetrize: bool,
        weights_json: Option<String>,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        validate_3d_size(reference)?;
        validate_max_matches(max_matches)?;
        let probe_conformers = parse_conformers(
            probe_conformers_json,
            "probe_conformers_json",
            self.inner.atom_count(),
        )?;
        let reference_conformers = parse_conformers(
            reference_conformers_json,
            "reference_conformers_json",
            reference.inner.atom_count(),
        )?;
        let weights = parse_optional_weights(weights_json, self.inner.atom_count())?;
        let result = chematic_smiles::rdkit_all_conformer_best_rms_to_ref(
            &self.inner,
            &reference.inner,
            &probe_conformers,
            &reference_conformers,
            max_matches,
            symmetrize,
            weights.as_deref(),
        )
        .map_err(chemistry_error)?;
        bounded_json_string(&result)
    }

    /// RDKit `GetBestAlignmentTransform` as JSON, bounded by `max_matches`.
    pub fn rdkit_best_alignment_json(
        &self,
        probe_coords_json: &str,
        reference_coords_json: &str,
        max_matches: usize,
        symmetrize: bool,
        weights_json: Option<String>,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        validate_max_matches(max_matches)?;
        let probe = parse_coords(
            probe_coords_json,
            "probe_coords_json",
            self.inner.atom_count(),
        )?;
        let reference = parse_coords(
            reference_coords_json,
            "reference_coords_json",
            self.inner.atom_count(),
        )?;
        let weights = parse_optional_weights(weights_json, self.inner.atom_count())?;
        let result = chematic_smiles::rdkit_best_rms(
            &self.inner,
            &probe,
            &reference,
            max_matches,
            symmetrize,
            weights.as_deref(),
        )
        .map_err(chemistry_error)?;
        bounded_json_string(&AlignmentJson {
            rmsd: result.rmsd,
            transform: result.transform.rows(),
            atom_map: result.atom_map,
        })
    }

    /// RDKit `CalcRMS`, bounded by `max_matches <= 1_000_000`.
    pub fn rdkit_calc_rms(
        &self,
        probe_coords_json: &str,
        reference_coords_json: &str,
        max_matches: usize,
        symmetrize: bool,
        weights_json: Option<String>,
    ) -> Result<f64, JsValue> {
        validate_3d_size(self)?;
        validate_max_matches(max_matches)?;
        let probe = parse_coords(
            probe_coords_json,
            "probe_coords_json",
            self.inner.atom_count(),
        )?;
        let reference = parse_coords(
            reference_coords_json,
            "reference_coords_json",
            self.inner.atom_count(),
        )?;
        let weights = parse_optional_weights(weights_json, self.inner.atom_count())?;
        chematic_smiles::rdkit_calc_rms(
            &self.inner,
            &probe,
            &reference,
            max_matches,
            symmetrize,
            weights.as_deref(),
        )
        .map_err(chemistry_error)
    }

    /// Seeded RDKit ETKDGv3 coordinates as JSON. Call on an
    /// explicit-hydrogen molecule. At most 512 atoms are accepted.
    pub fn rdkit_embed_json(
        &self,
        random_seed: i32,
        max_iterations: u32,
    ) -> Result<String, JsValue> {
        self.rdkit_embed_with_torsion_options_json(random_seed, max_iterations, true, true)
    }

    /// Seeded coordinates with independent experimental-torsion and basic
    /// knowledge switches. Set (true, false) for plain ETDG. Call on an
    /// explicit-hydrogen molecule. At most 512 atoms are accepted.
    pub fn rdkit_embed_with_torsion_options_json(
        &self,
        random_seed: i32,
        max_iterations: u32,
        use_exp_torsion_angle_prefs: bool,
        use_basic_knowledge: bool,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        if max_iterations > MAX_ALIGNMENT_ITERATIONS {
            return Err(js_error(
                "rdkit_embed_limit",
                format!("max_iterations must not exceed {MAX_ALIGNMENT_ITERATIONS}"),
            ));
        }
        let options = chematic_3d::rdkit_embed::RdkitEmbedOptions {
            random_seed,
            max_iterations,
            use_exp_torsion_angle_prefs,
            use_basic_knowledge,
            ..Default::default()
        };
        let coords = chematic_3d::rdkit_embed::rdkit_embed_molecule(&self.inner, &options)
            .map_err(chemistry_error)?;
        bounded_json_string(&coords)
    }

    /// Sequential Gaussian ETDG (ETversion 4) without basic knowledge.
    /// This is not the all-in-one ETKDGv4 preset. Call on an explicit-H
    /// molecule; at most 512 atoms are accepted.
    pub fn etdg_v4_sequential_json(
        &self,
        random_seed: i32,
        max_iterations: u32,
        use_small_ring_torsions: bool,
        use_macrocycle_torsions: bool,
    ) -> Result<String, JsValue> {
        self.etdg_v4_sequential_with_options_json(
            random_seed,
            max_iterations,
            true,
            false,
            use_small_ring_torsions,
            use_macrocycle_torsions,
        )
    }

    /// Sequential version-4 Gaussian embedding with independent experimental
    /// torsion and basic-knowledge options. This is not all-in-one ETKDGv4.
    pub fn etdg_v4_sequential_with_options_json(
        &self,
        random_seed: i32,
        max_iterations: u32,
        use_exp_torsion_angle_prefs: bool,
        use_basic_knowledge: bool,
        use_small_ring_torsions: bool,
        use_macrocycle_torsions: bool,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        if max_iterations > MAX_ALIGNMENT_ITERATIONS {
            return Err(js_error(
                "rdkit_embed_limit",
                format!("max_iterations must not exceed {MAX_ALIGNMENT_ITERATIONS}"),
            ));
        }
        let options = chematic_3d::rdkit_embed::RdkitEmbedOptions {
            random_seed,
            max_iterations,
            et_version: 4,
            use_exp_torsion_angle_prefs,
            use_basic_knowledge,
            use_small_ring_torsions,
            use_macrocycle_torsions,
            ..Default::default()
        };
        let coords = chematic_3d::rdkit_embed::rdkit_embed_molecule(&self.inner, &options)
            .map_err(chemistry_error)?;
        bounded_json_string(&coords)
    }

    /// Seeded ETKDGv3 coordinates using the exact sixth-order torsion
    /// gradient tracked by RDKit issue #8715. At most 512 atoms are accepted.
    /// RDKit 2026.09.2 and later include the same mathematical fix. Rounding
    /// can make results differ from `rdkit_embed_json` even without a
    /// sixth-order term.
    /// Near-collinear inversion terms use a numerically stable gradient.
    pub fn etkdg_embed_corrected_json(
        &self,
        random_seed: i32,
        max_iterations: u32,
    ) -> Result<String, JsValue> {
        self.etkdg_embed_corrected_version_json(random_seed, max_iterations, 2)
    }

    /// Corrected cosine and near-collinear inversion gradients. Version 4
    /// uses sequential Gaussian torsions, not the all-in-one preset.
    pub fn etkdg_embed_corrected_version_json(
        &self,
        random_seed: i32,
        max_iterations: u32,
        et_version: u32,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        if max_iterations > MAX_ALIGNMENT_ITERATIONS {
            return Err(js_error(
                "etkdg_embed_limit",
                format!("max_iterations must not exceed {MAX_ALIGNMENT_ITERATIONS}"),
            ));
        }
        let options = chematic_3d::rdkit_embed::RdkitEmbedOptions {
            random_seed,
            max_iterations,
            et_version,
            ..Default::default()
        };
        let coords =
            chematic_3d::rdkit_embed::etkdg_embed_molecule_corrected(&self.inner, &options)
                .map_err(chemistry_error)?;
        bounded_json_string(&coords)
    }

    /// Search seeded ETKDG/MMFF94 conformers with bounded torsion moves.
    /// Call on an explicit-hydrogen molecule. `candidate_confs` must be at
    /// least `num_confs` and at most 64; at most 512 atoms are accepted.
    /// Both iteration limits must be at most 1,000,000.
    ///
    /// Set `gradient_tolerance` to a finite, nonnegative maximum MMFF
    /// gradient component in kcal/mol/Å to recheck apparent convergence.
    /// Omit it for the unchecked profile. The checked profile rejects
    /// enhanced stereo groups. This is not a geometry or stereo guarantee.
    ///
    /// Returns JSON objects with `status`, `energy` (null when non-finite),
    /// and `coords` in molecule atom order. Status 0 means converged; status 1
    /// means unfinished. The lowest-energy result may still be unfinished.
    /// This synchronous calculation can be run in a Web Worker.
    #[allow(clippy::too_many_arguments)]
    pub fn etkdg_mmff_torsion_search_json(
        &self,
        num_confs: u32,
        candidate_confs: u32,
        random_seed: i32,
        max_iterations: u32,
        max_mmff_iters: u32,
        gradient_tolerance: Option<f64>,
    ) -> Result<String, JsValue> {
        use chematic_3d::rdkit_embed::{
            RdkitEmbedOptions, etkdg_embed_multiple_confs_mmff_torsion_search_with_pool,
            etkdg_embed_multiple_confs_mmff_torsion_search_with_pool_checked,
        };
        validate_3d_size(self)?;
        if candidate_confs > MAX_TORSION_CANDIDATES || candidate_confs < num_confs {
            return Err(js_error(
                "etkdg_torsion_limit",
                format!("candidate_confs must be between num_confs and {MAX_TORSION_CANDIDATES}"),
            ));
        }
        if max_iterations > MAX_ALIGNMENT_ITERATIONS || max_mmff_iters > MAX_ALIGNMENT_ITERATIONS {
            return Err(js_error("etkdg_torsion_limit", "iteration limit exceeded"));
        }
        let options = RdkitEmbedOptions {
            random_seed,
            max_iterations,
            ..Default::default()
        };
        let rows = if let Some(limit) = gradient_tolerance {
            etkdg_embed_multiple_confs_mmff_torsion_search_with_pool_checked(
                &self.inner,
                num_confs as usize,
                candidate_confs as usize,
                &options,
                max_mmff_iters,
                limit,
            )
        } else {
            etkdg_embed_multiple_confs_mmff_torsion_search_with_pool(
                &self.inner,
                num_confs as usize,
                candidate_confs as usize,
                &options,
                max_mmff_iters,
            )
        }
        .map_err(chemistry_error)?;
        if rows
            .iter()
            .any(|row| row.coords.iter().flatten().any(|x| !x.is_finite()))
        {
            return Err(js_error("etkdg_torsion_result", "non-finite coordinates"));
        }
        #[derive(Serialize)]
        struct ResultRow {
            status: i32,
            energy: Option<f64>,
            coords: Vec<[f64; 3]>,
        }
        let result: Vec<_> = rows
            .into_iter()
            .map(|row| ResultRow {
                status: row.status,
                energy: row.energy.is_finite().then_some(row.energy),
                coords: row.coords,
            })
            .collect();
        bounded_json_string(&result)
    }

    /// Experimental corrected embedding with widened fused beta-lactam
    /// nitrogen bounds. Requires one component; not a geometry guarantee.
    pub fn etkdg_embed_corrected_relaxed_ring_nitrogen_json(
        &self,
        random_seed: i32,
        max_iterations: u32,
        et_version: u32,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        if max_iterations > MAX_ALIGNMENT_ITERATIONS {
            return Err(js_error(
                "etkdg_embed_limit",
                format!("max_iterations must not exceed {MAX_ALIGNMENT_ITERATIONS}"),
            ));
        }
        let options = chematic_3d::rdkit_embed::RdkitEmbedOptions {
            random_seed,
            max_iterations,
            et_version,
            ..Default::default()
        };
        let coords = chematic_3d::rdkit_embed::etkdg_embed_corrected_relaxed_ring_nitrogen(
            &self.inner,
            &options,
        )
        .map_err(chemistry_error)?;
        bounded_json_string(&coords)
    }

    /// MMFF minimization with tetrahedral/E-Z checks of atom-ordered conformers.
    /// Enhanced, allene and other non-tetrahedral stereo are rejected.
    /// Returns named outcomes; an output is not necessarily a converged minimum.
    pub fn optimize_embedded_mmff_checked_report_json(
        &self,
        conformers_json: &str,
        max_mmff_iters: u32,
        repair_mmff_iters: u32,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        if max_mmff_iters > MAX_MMFF_ITERATIONS || repair_mmff_iters > MAX_MMFF_ITERATIONS {
            return Err(js_error(
                "rdkit_mmff_limit",
                format!("each iteration budget must not exceed {MAX_MMFF_ITERATIONS}"),
            ));
        }
        let conformers =
            parse_conformers(conformers_json, "conformers_json", self.inner.atom_count())?;
        if conformers.len() > MAX_MMFF_CONFORMERS {
            return Err(js_error(
                "rdkit_mmff_limit",
                format!("at most {MAX_MMFF_CONFORMERS} conformers are allowed"),
            ));
        }
        let report = chematic_3d::rdkit_embed::optimize_embedded_checked_report(
            &self.inner,
            conformers,
            max_mmff_iters,
            repair_mmff_iters,
        )
        .map_err(chemistry_error)?;
        let diagnostics = report.diagnostics;
        if diagnostics.conformers.len() != report.outcomes.len() {
            return Err(js_error(
                "rdkit_mmff_result",
                "conformer/outcome count mismatch",
            ));
        }
        let mut rows = Vec::with_capacity(report.outcomes.len());
        for (conformer, outcome) in diagnostics.conformers.into_iter().zip(report.outcomes) {
            if conformer.energy.is_some_and(|energy| !energy.is_finite())
                || conformer
                    .coords
                    .iter()
                    .flatten()
                    .any(|value| !value.is_finite())
            {
                return Err(js_error(
                    "rdkit_mmff_result",
                    "non-finite energy or coordinates",
                ));
            }
            rows.push(CheckedMmffConformerJson {
                status: conformer.status,
                outcome: outcome.as_str(),
                minimized: outcome.is_minimized(),
                energy: conformer.energy,
                coordinates: conformer.coords,
                force_field_error: conformer.force_field_error,
            });
        }
        bounded_json_string(&CheckedMmffReportJson {
            conformers: rows,
            embedded: diagnostics.embedded,
            force_field_error: diagnostics.force_field_error,
            stereo_violated: diagnostics.stereo_violated,
            stereo_unevaluable: diagnostics.stereo_unevaluable,
            invalid_coordinates: diagnostics.invalid_coordinates,
        })
    }

    /// Bounded corrected-gradient retries. Returns JSON `null` on exhaustion,
    /// otherwise `{coords, seed, attempts}`. Each seed may consume a complete
    /// embedding budget; returned coordinates need not match the first seed.
    pub fn etkdg_embed_corrected_retry_json(
        &self,
        random_seed: i32,
        max_iterations: u32,
        et_version: u32,
        max_seeds: u32,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        if max_iterations > MAX_ALIGNMENT_ITERATIONS {
            return Err(js_error(
                "etkdg_embed_limit",
                format!("max_iterations must not exceed {MAX_ALIGNMENT_ITERATIONS}"),
            ));
        }
        let options = chematic_3d::rdkit_embed::RdkitEmbedOptions {
            random_seed,
            max_iterations,
            et_version,
            ..Default::default()
        };
        let result = chematic_3d::rdkit_embed::etkdg_embed_corrected_with_retries(
            &self.inner,
            &options,
            max_seeds as usize,
        )
        .map_err(chemistry_error)?;
        let result = result.map(|r| {
            serde_json::json!({
                "coords": r.coordinates, "seed": r.seed, "attempts": r.attempts
            })
        });
        bounded_json_string(&result)
    }

    /// Bounded corrected-gradient embedding with heuristic bond, heavy-contact
    /// and declared-stereo screens. JSON contains coordinates/seed or null
    /// and separate rejection counts. This is not a chemical-quality proof.
    pub fn etkdg_embed_corrected_checked_json(
        &self,
        random_seed: i32,
        max_iterations: u32,
        et_version: u32,
        max_seeds: u32,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        if max_iterations > MAX_ALIGNMENT_ITERATIONS {
            return Err(js_error(
                "etkdg_embed_limit",
                format!("max_iterations must not exceed {MAX_ALIGNMENT_ITERATIONS}"),
            ));
        }
        let options = chematic_3d::rdkit_embed::RdkitEmbedOptions {
            random_seed,
            max_iterations,
            et_version,
            ..Default::default()
        };
        let r = chematic_3d::rdkit_embed::etkdg_embed_corrected_checked(
            &self.inner,
            &options,
            max_seeds as usize,
        )
        .map_err(chemistry_error)?;
        bounded_json_string(&serde_json::json!({
            "coords": r.coordinates, "seed": r.seed, "attempts": r.attempts,
            "embedding_failures": r.embedding_failures, "geometry_rejections": r.geometry_rejections,
            "stereo_rejections": r.stereo_rejections, "unevaluable_stereo": r.unevaluable_stereo
        }))
    }

    /// RDKit distance-geometry bounds matrix JSON. Row and column `i`
    /// refer to zero-based molecule atom `i`; upper bounds are above the
    /// diagonal and lower bounds below it. At most 512 atoms are accepted.
    pub fn rdkit_bounds_matrix_json(
        &self,
        set15bounds: bool,
        do_triangle_smoothing: bool,
        use_macrocycle_14_config: bool,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        let matrix = chematic_3d::rdkit_embed::rdkit_bounds_matrix(
            &self.inner,
            set15bounds,
            do_triangle_smoothing,
            use_macrocycle_14_config,
        )
        .map_err(chemistry_error)?;
        bounded_json_string(&matrix)
    }

    /// Distance-geometry bounds with user bond-length, angle and torsion
    /// constraints injected before triangle smoothing.
    ///
    /// `constraintsJson` contains optional camelCase arrays `bondLengths`,
    /// `bondAngles`, and `torsions`; atom indices are zero based. Lengths use
    /// angstrom and angles use degrees.
    pub fn rdkit_bounds_matrix_with_constraints_json(
        &self,
        constraints_json: &str,
        set15bounds: bool,
        do_triangle_smoothing: bool,
        use_macrocycle_14_config: bool,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        let parsed: InternalCoordinateConstraintsJson =
            parse_json(constraints_json, "internal-coordinate constraints")?;
        let constraints = internal_coordinate_constraints(parsed);
        let matrix = chematic_3d::rdkit_embed::rdkit_bounds_matrix_with_constraints(
            &self.inner,
            &constraints,
            set15bounds,
            do_triangle_smoothing,
            use_macrocycle_14_config,
        )
        .map_err(chemistry_error)?;
        bounded_json_string(&matrix)
    }

    /// Seeded ETKDG embedding using constraints injected before triangle
    /// smoothing. Returns one `[x,y,z]` row per atom as JSON.
    pub fn rdkit_embed_with_constraints_json(
        &self,
        constraints_json: &str,
        random_seed: i32,
        max_iterations: u32,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        if max_iterations > MAX_ALIGNMENT_ITERATIONS {
            return Err(js_error(
                "rdkit_embed_limit",
                format!("max_iterations must not exceed {MAX_ALIGNMENT_ITERATIONS}"),
            ));
        }
        let parsed: InternalCoordinateConstraintsJson =
            parse_json(constraints_json, "internal-coordinate constraints")?;
        let constraints = internal_coordinate_constraints(parsed);
        let options = chematic_3d::rdkit_embed::RdkitEmbedOptions {
            random_seed,
            max_iterations,
            ..Default::default()
        };
        let coords = chematic_3d::rdkit_embed::rdkit_embed_molecule_with_constraints(
            &self.inner,
            &options,
            &constraints,
        )
        .map_err(chemistry_error)?;
        bounded_json_string(&coords)
    }
}

fn checked_pharmacophore_record_version(
    value: &JsValue,
) -> Result<chematic_fp::PharmacophoreFpVersion, JsValue> {
    match value.as_f64() {
        Some(1.0) => Ok(chematic_fp::PharmacophoreFpVersion::V1),
        Some(2.0) => Ok(chematic_fp::PharmacophoreFpVersion::V2),
        _ => Err(js_error(
            "pharmacophore_record_version",
            "layout_version must be the number 1 or 2",
        )),
    }
}

/// Compare schema-1 pharmacophore JSON records, rejecting mismatched 2D/3D
/// dimensions or bit-layout versions. Generator versions are provenance only.
#[wasm_bindgen]
pub fn pharmacophore_record_tanimoto_json(left: &str, right: &str) -> Result<f64, JsValue> {
    let a: chematic_fp::PharmacophoreFingerprintRecord = parse_json(left, "left")?;
    let b: chematic_fp::PharmacophoreFingerprintRecord = parse_json(right, "right")?;
    a.tanimoto(&b).map_err(chemistry_error)
}

/// Exact in-memory pharmacophore index with a fixed dimension and layout.
/// Record metadata is caller-supplied and is not authenticated. The index
/// retains up to 1,024 records and does not store molecule identifiers.
#[wasm_bindgen]
pub struct PharmacophoreFingerprintIndex {
    inner: chematic_fp::PharmacophoreFingerprintIndex,
}

#[wasm_bindgen]
impl PharmacophoreFingerprintIndex {
    /// Create an empty index for `2d` or `3d` records and layout 1 or 2.
    #[wasm_bindgen(constructor)]
    pub fn new(
        dimension: &str,
        #[wasm_bindgen(unchecked_param_type = "number")] layout_version: JsValue,
    ) -> Result<PharmacophoreFingerprintIndex, JsValue> {
        let dimension = match dimension {
            "2d" => chematic_fp::PharmacophoreDimension::TwoD,
            "3d" => chematic_fp::PharmacophoreDimension::ThreeD,
            _ => {
                return Err(js_error(
                    "pharmacophore_index_dimension",
                    "dimension must be 2d or 3d",
                ));
            }
        };
        Ok(Self {
            inner: chematic_fp::PharmacophoreFingerprintIndex::new(
                dimension,
                checked_pharmacophore_record_version(&layout_version)?,
            ),
        })
    }

    /// Append a schema-1 JSON record and return its zero-based insertion index.
    pub fn add(&mut self, record_json: &str) -> Result<usize, JsValue> {
        if self.inner.len() >= crate::WASM_MAX_BATCH_ITEMS {
            return Err(js_error(
                "pharmacophore_index_limit",
                "index exceeds 1,024 records",
            ));
        }
        let record = parse_json(record_json, "record_json")?;
        self.inner.push(record).map_err(chemistry_error)
    }

    /// Append a JSON array of schema-1 records atomically.
    pub fn extend_json(&mut self, records_json: &str) -> Result<(), JsValue> {
        let records: Vec<chematic_fp::PharmacophoreFingerprintRecord> =
            parse_json(records_json, "records_json")?;
        if records.len() > crate::WASM_MAX_BATCH_ITEMS.saturating_sub(self.inner.len()) {
            return Err(js_error(
                "pharmacophore_index_limit",
                "index exceeds 1,024 records",
            ));
        }
        self.inner.extend(records).map_err(chemistry_error)
    }

    /// Number of records currently in the index.
    pub fn len(&self) -> usize {
        self.inner.len()
    }

    /// Whether the index contains no records.
    pub fn is_empty(&self) -> bool {
        self.inner.is_empty()
    }

    /// Search with an inclusive threshold; returns JSON `[index, score]` rows
    /// sorted by descending score and then ascending insertion index. Two
    /// all-zero fingerprints score 1.0, matching chematic's byte API.
    pub fn search_json(
        &self,
        query_json: &str,
        #[wasm_bindgen(unchecked_param_type = "number")] k: JsValue,
        #[wasm_bindgen(unchecked_param_type = "number")] threshold: JsValue,
    ) -> Result<String, JsValue> {
        let query = parse_json(query_json, "query_json")?;
        let k = match k.as_f64() {
            Some(n)
                if n.is_finite()
                    && n >= 0.0
                    && n.fract() == 0.0
                    && n <= 9_007_199_254_740_991.0 =>
            {
                n.min(self.inner.len() as f64) as usize
            }
            _ => {
                return Err(js_error(
                    "pharmacophore_index_k",
                    "k must be a nonnegative safe integer",
                ));
            }
        };
        let threshold = threshold.as_f64().ok_or_else(|| {
            js_error(
                "pharmacophore_index_threshold",
                "threshold must be finite and between 0 and 1",
            )
        })?;
        let results = self
            .inner
            .search(&query, k, threshold)
            .map_err(chemistry_error)?;
        bounded_json_string(&results)
    }
}

/// RDKit-compatible `MolFromPDBBlock` with molecule and coordinates.
#[wasm_bindgen]
pub fn rdkit_from_pdb_block(
    text: &str,
    sanitize: bool,
    remove_hs: bool,
    flavor: u32,
    proximity_bonding: bool,
) -> Result<RdkitReadResult, JsValue> {
    enforce_wasm_input_len("PDB input", text)?;
    let result = chematic_smiles::rdkit_mol_from_pdb_block(
        text,
        sanitize,
        remove_hs,
        flavor,
        proximity_bonding,
    )
    .map_err(chemistry_error)?
    .ok_or_else(|| {
        js_error(
            "rdkit_parse_failed",
            "RDKit returned no molecule for PDB input",
        )
    })?;
    enforce_wasm_molecule_size(&result.molecule)?;
    Ok(RdkitReadResult {
        molecule: Rc::new(result.molecule),
        coords: result.coords,
        smiles: result.smiles,
    })
}

/// RDKit-compatible `MolFromXYZBlock`; the molecule has atoms but no bonds.
#[wasm_bindgen]
pub fn rdkit_from_xyz_block(text: &str) -> Result<RdkitReadResult, JsValue> {
    enforce_wasm_input_len("XYZ input", text)?;
    let (molecule, coords) =
        chematic_smiles::rdkit_mol_from_xyz_block(text).map_err(chemistry_error)?;
    enforce_wasm_molecule_size(&molecule)?;
    Ok(RdkitReadResult {
        molecule: Rc::new(molecule),
        coords,
        smiles: String::new(),
    })
}

/// RDKit-compatible `MolFromMol2Block` with molecule and coordinates.
#[wasm_bindgen]
pub fn rdkit_from_mol2_block(
    text: &str,
    sanitize: bool,
    remove_hs: bool,
    cleanup_substructures: bool,
) -> Result<RdkitReadResult, JsValue> {
    enforce_wasm_input_len("MOL2 input", text)?;
    let result = chematic_smiles::rdkit_mol_from_mol2_block(
        text,
        sanitize,
        remove_hs,
        cleanup_substructures,
    )
    .map_err(chemistry_error)?;
    enforce_wasm_molecule_size(&result.molecule)?;
    Ok(RdkitReadResult {
        molecule: Rc::new(result.molecule),
        coords: result.coords,
        smiles: result.smiles,
    })
}

fn rdkit_morgan_config(
    radius: u32,
    n_bits: usize,
    include_chirality: bool,
) -> Result<chematic_fp::RdkitMorganConfig, JsValue> {
    let radius = match radius {
        0 => chematic_fp::RdkitMorganRadius::R0,
        1 => chematic_fp::RdkitMorganRadius::R1,
        2 => chematic_fp::RdkitMorganRadius::R2,
        3 => chematic_fp::RdkitMorganRadius::R3,
        _ => {
            return Err(js_error(
                "rdkit_morgan_config",
                "radius must be 0, 1, 2, or 3",
            ));
        }
    };
    let fp_size = match n_bits {
        128 => chematic_fp::RdkitMorganFpSize::B128,
        256 => chematic_fp::RdkitMorganFpSize::B256,
        512 => chematic_fp::RdkitMorganFpSize::B512,
        1024 => chematic_fp::RdkitMorganFpSize::B1024,
        2048 => chematic_fp::RdkitMorganFpSize::B2048,
        _ => {
            return Err(js_error(
                "rdkit_morgan_config",
                "n_bits must be 128, 256, 512, 1024, or 2048",
            ));
        }
    };
    Ok(chematic_fp::RdkitMorganConfig {
        radius,
        fp_size,
        include_chirality,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn molecule(smiles: &str) -> MolHandle {
        MolHandle {
            inner: Rc::new(chematic_smiles::parse(smiles).unwrap()),
        }
    }

    #[test]
    fn rdkit_writer_and_structure_json_match_rust_api() {
        let mol = molecule("O=C1CC[C@H](C)N1CCc1ccccc1");
        assert_eq!(
            mol.rdkit_smarts(true, None).unwrap(),
            chematic_smiles::rdkit_smarts(&mol.inner, true, None).unwrap()
        );
        assert_eq!(mol.rdkit_murcko_scaffold().unwrap(), "O=C1CCCN1CCc1ccccc1");
        let centers: Vec<(usize, String)> =
            serde_json::from_str(&mol.rdkit_chiral_centers_json(true).unwrap()).unwrap();
        assert_eq!(centers, vec![(4, "S".into())]);
    }

    #[test]
    fn rdkit_reader_results_preserve_atom_order_and_coords() {
        let result = rdkit_from_xyz_block("2\nethane\nC 0 0 0\nC 1.5 0 0\n").unwrap();
        assert_eq!(result.molecule().atom_count(), 2);
        let coords: Vec<[f64; 3]> = serde_json::from_str(&result.coords_json().unwrap()).unwrap();
        assert_eq!(coords, vec![[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]]);
    }

    #[test]
    fn rdkit_alignment_matches_rust_api() {
        let mol = molecule("CCO");
        let probe = "[[1,0,0],[2,0,0],[3,0,0]]";
        let reference = "[[0,0,0],[1,0,0],[2,0,0]]";
        let json = mol
            .rdkit_best_alignment_json(probe, reference, 100, true, None)
            .unwrap();
        let value: serde_json::Value = serde_json::from_str(&json).unwrap();
        assert!(value["rmsd"].as_f64().unwrap() < 1e-12);
        assert_eq!(value["atom_map"].as_array().unwrap().len(), 3);
    }

    #[test]
    fn rdkit_conformer_batch_rmsd_preserves_order() {
        let probe = molecule("CCO");
        let reference = molecule("OCC");
        let probes = r#"[
            [[0,0,0],[1,0,0],[1,1,0]],
            [[0,0,0],[1,0,0],[1,2,0]]
        ]"#;
        let references = r#"[
            [[1,1,0],[1,0,0],[0,0,0]],
            [[1,3,0],[1,0,0],[0,0,0]]
        ]"#;
        let pairwise: Vec<f64> = serde_json::from_str(
            &probe
                .rdkit_all_conformer_best_rms_json(probes, 100, true, None)
                .unwrap(),
        )
        .unwrap();
        assert_eq!(pairwise.len(), 1);
        assert!(pairwise[0] > 0.1);

        let to_reference: Vec<f64> = serde_json::from_str(
            &probe
                .rdkit_all_conformer_best_rms_to_reference_json(
                    &reference, probes, references, 100, true, None,
                )
                .unwrap(),
        )
        .unwrap();
        assert_eq!(to_reference.len(), 4);
        assert!(to_reference[0] < 1e-7);
        assert!(to_reference[2] > 0.1);
    }

    #[test]
    fn rdkit_embed_and_bounds_have_atom_aligned_shapes() {
        let mol = molecule("[H]OC([H])([H])C([H])([H])[H]");
        let coords: Vec<[f64; 3]> =
            serde_json::from_str(&mol.rdkit_embed_json(42, 0).unwrap()).unwrap();
        let bounds: Vec<Vec<f64>> =
            serde_json::from_str(&mol.rdkit_bounds_matrix_json(true, true, false).unwrap())
                .unwrap();
        assert_eq!(coords.len(), mol.atom_count());
        let plain: Vec<[f64; 3]> = serde_json::from_str(
            &mol.rdkit_embed_with_torsion_options_json(42, 0, true, false)
                .unwrap(),
        )
        .unwrap();
        assert_eq!(plain.len(), mol.atom_count());
        let v4: Vec<[f64; 3]> =
            serde_json::from_str(&mol.etdg_v4_sequential_json(42, 0, false, true).unwrap())
                .unwrap();
        assert_eq!(v4.len(), mol.atom_count());
        assert_eq!(bounds.len(), mol.atom_count());
        assert!(bounds.iter().all(|row| row.len() == mol.atom_count()));
    }

    #[test]
    fn torsion_search_json_returns_checked_molecule_order_coordinates() {
        let mol = crate::mol_reactions::add_hydrogens(&molecule("CCCO"));
        let text = mol
            .etkdg_mmff_torsion_search_json(1, 2, 42, 0, 200, Some(0.01))
            .unwrap();
        let rows: Vec<serde_json::Value> = serde_json::from_str(&text).unwrap();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0]["status"], 0);
        let coords: Vec<[f64; 3]> = serde_json::from_value(rows[0]["coords"].clone()).unwrap();
        assert_eq!(coords.len(), mol.atom_count());
        let field =
            chematic_ff::rdkit_mmff::RdkitMmffField::new(&mol.inner, &coords, 100.0, true).unwrap();
        let flat = coords.as_flattened();
        let mut gradient = vec![0.0; flat.len()];
        field.gradient(flat, &mut gradient);
        assert!(gradient.iter().all(|g| g.is_finite() && g.abs() <= 0.01));
        assert!((rows[0]["energy"].as_f64().unwrap() - field.energy(flat)).abs() < 1e-8);
    }

    #[test]
    fn internal_coordinate_constraints_are_available_without_js_runtime() {
        let mol = molecule("CCCC");
        let constraints = r#"{
            "bondLengths":[{"atom1":0,"atom2":1,"target":1.8,"tolerance":0.01}],
            "bondAngles":[{"atom1":0,"center":1,"atom2":2,"targetDegrees":100.0,"toleranceDegrees":1.0}],
            "torsions":[{"atom1":0,"atom2":1,"atom3":2,"atom4":3,"targetDegrees":60.0,"toleranceDegrees":2.0}]
        }"#;
        let bounds: Vec<Vec<f64>> = serde_json::from_str(
            &mol.rdkit_bounds_matrix_with_constraints_json(constraints, true, true, false)
                .unwrap(),
        )
        .unwrap();
        assert!((1.79..=1.81).contains(&bounds[1][0]));

        let coords: Vec<[f64; 3]> = serde_json::from_str(
            &mol.rdkit_embed_with_constraints_json(constraints, 42, 0)
                .unwrap(),
        )
        .unwrap();
        assert_eq!(coords.len(), 4);
        assert!(coords.iter().flatten().all(|value| value.is_finite()));
    }

    #[test]
    fn corrected_etkdg_sixfold_gradient_is_opt_in() {
        let mol = crate::mol_reactions::add_hydrogens(&molecule("CCN(C)C"));
        let corrected: Vec<[f64; 3]> =
            serde_json::from_str(&mol.etkdg_embed_corrected_json(42, 0).unwrap()).unwrap();
        let repeated: Vec<[f64; 3]> =
            serde_json::from_str(&mol.etkdg_embed_corrected_json(42, 0).unwrap()).unwrap();
        let compatible: Vec<[f64; 3]> =
            serde_json::from_str(&mol.rdkit_embed_json(42, 0).unwrap()).unwrap();
        assert_eq!(corrected, repeated);
        assert_ne!(corrected, compatible);
        assert!(corrected.iter().flatten().all(|value| value.is_finite()));
    }
}
