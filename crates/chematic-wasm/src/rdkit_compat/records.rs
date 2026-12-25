//! Pharmacophore records and structure-file readers exported to JavaScript.

use super::*;

pub(super) fn checked_pharmacophore_record_version(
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

pub(super) fn rdkit_morgan_config(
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
