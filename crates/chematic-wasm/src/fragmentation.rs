//! RDKit-compatible BRICS/RECAP and QED components for JavaScript.

use wasm_bindgen::prelude::*;

use chematic_rxn::fragmentation as frag;

use crate::MolHandle;

fn js_err(e: frag::FragmentationError) -> JsValue {
    JsValue::from_str(&e.to_string())
}

/// `BRICS.FindBRICSBonds`: JSON `[[a, b, "label_a", "label_b"], ...]` in RDKit's order.
#[wasm_bindgen]
pub fn find_brics_bonds_json(mol: &MolHandle) -> String {
    let rows: Vec<(u32, u32, String, String)> = frag::find_brics_bonds(&mol.inner)
        .into_iter()
        .map(|b| (b.atoms.0, b.atoms.1, b.labels.0, b.labels.1))
        .collect();
    serde_json::to_string(&rows).unwrap_or_else(|_| "[]".to_string())
}

/// `BRICS.BreakBRICSBonds(mol)`: every BRICS bond cut and capped with `[n*]`.
#[wasm_bindgen]
pub fn break_brics_bonds(mol: &MolHandle) -> Result<MolHandle, JsValue> {
    frag::break_brics_bonds(&mol.inner, None)
        .map(|m| MolHandle {
            inner: std::rc::Rc::new(m),
        })
        .map_err(js_err)
}

/// `BRICS.BRICSDecompose`: sorted fragment SMILES as a JSON array.
#[wasm_bindgen]
pub fn brics_decompose_json(
    mol: &MolHandle,
    min_fragment_size: u32,
    keep_non_leaf_nodes: bool,
    single_pass: bool,
) -> Result<String, JsValue> {
    let mut o = frag::BricsDecomposeOptions::default();
    o.min_fragment_size = min_fragment_size as usize;
    o.keep_non_leaf_nodes = keep_non_leaf_nodes;
    o.single_pass = single_pass;
    let v = frag::brics_decompose(&mol.inner, &o).map_err(js_err)?;
    serde_json::to_string(&v).map_err(|e| JsValue::from_str(&e.to_string()))
}

#[derive(serde::Serialize)]
struct RecapNodeJson {
    smiles: String,
    children: Vec<usize>,
    parents: Vec<usize>,
}

#[derive(serde::Serialize)]
struct RecapJson {
    nodes: Vec<RecapNodeJson>,
    leaves: Vec<String>,
    all_children: Vec<String>,
}

/// `Recap.RecapDecompose`: JSON `{nodes:[{smiles,children,parents}], leaves, all_children}`;
/// node 0 is the input, `leaves` is the standard RECAP fragment set.
#[wasm_bindgen]
pub fn recap_decompose_json(mol: &MolHandle, min_fragment_size: u32) -> Result<String, JsValue> {
    let mut o = frag::RecapOptions::default();
    o.min_fragment_size = min_fragment_size as usize;
    let h = frag::recap_decompose(&mol.inner, &o).map_err(js_err)?;
    let out = RecapJson {
        leaves: h.leaves(0).into_keys().collect(),
        all_children: h.all_children(0).into_keys().collect(),
        nodes: h
            .nodes
            .into_iter()
            .map(|n| RecapNodeJson {
                smiles: n.smiles,
                children: n.children,
                parents: n.parents,
            })
            .collect(),
    };
    serde_json::to_string(&out).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// `QED.properties`: `[MW, ALOGP, HBA, HBD, PSA, ROTB, AROM, ALERTS]`.
#[wasm_bindgen]
pub fn qed_properties(mol: &MolHandle) -> Vec<f64> {
    chematic_chem::qed_properties(&mol.inner)
        .to_array()
        .to_vec()
}

/// The eight QED desirabilities (`QED.ads`) of `properties`.
#[wasm_bindgen]
pub fn qed_desirabilities(properties: Vec<f64>) -> Result<Vec<f64>, JsValue> {
    let p: [f64; 8] = properties
        .try_into()
        .map_err(|_| JsValue::from_str("properties must have 8 entries"))?;
    Ok(chematic_chem::qed_desirabilities(&chematic_chem::QedProperties::from_array(p)).to_vec())
}

/// `QED.qed(mol, w=weights)`; `weights` has 8 entries in property order.
#[wasm_bindgen]
pub fn qed_weighted(mol: &MolHandle, weights: Vec<f64>) -> Result<f64, JsValue> {
    let w: [f64; 8] = weights
        .try_into()
        .map_err(|_| JsValue::from_str("weights must have 8 entries"))?;
    Ok(chematic_chem::qed_weighted(&mol.inner, &w))
}

/// PAINS alerts restricted to RDKit FilterCatalog families: `families` is a
/// string of `A`, `B` and/or `C` (e.g. `"AB"`). Returns JSON
/// `[[name, [atom, ...]], ...]`.
#[wasm_bindgen]
pub fn pains_matches_in_families_json(mol: &MolHandle, families: &str) -> Result<String, JsValue> {
    let mut fams = Vec::new();
    for c in families.chars() {
        fams.push(match c.to_ascii_uppercase() {
            'A' => chematic_chem::PainsFamily::A,
            'B' => chematic_chem::PainsFamily::B,
            'C' => chematic_chem::PainsFamily::C,
            ',' | ' ' => continue,
            _ => return Err(JsValue::from_str("families must contain only A, B or C")),
        });
    }
    let rows: Vec<(&str, Vec<u32>)> = chematic_chem::pains_matches_detailed_in(&mol.inner, &fams)
        .into_iter()
        .map(|(n, atoms)| (n, atoms.into_iter().map(|a| a.0).collect()))
        .collect();
    serde_json::to_string(&rows).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// RDKit `FindAllSubgraphsOfLengthN` (or `FindUniqueSubgraphsOfLengthN` when
/// `unique`): bond-index lists of the sanitized RDKit model as JSON.
#[wasm_bindgen]
pub fn rdkit_subgraphs_of_length_json(
    mol: &MolHandle,
    length: u32,
    use_hs: bool,
    unique: bool,
    use_bo: bool,
) -> Result<String, JsValue> {
    let mut params = chematic_smiles::RdkitSubgraphParams::default();
    params.use_hs = use_hs;
    let res = if unique {
        chematic_smiles::rdkit_unique_subgraphs_of_length(
            &mol.inner,
            length as usize,
            use_bo,
            &params,
        )
    } else {
        chematic_smiles::rdkit_subgraphs_of_length(&mol.inner, length as usize, &params)
    }
    .map_err(|e| JsValue::from_str(&e.to_string()))?;
    serde_json::to_string(&res).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// RDKit `CanonicalRankAtoms(mol, breakTies, includeChirality, includeIsotopes)`.
#[wasm_bindgen]
pub fn rdkit_canonical_rank_atoms(
    mol: &MolHandle,
    break_ties: bool,
    include_chirality: bool,
    include_isotopes: bool,
) -> Result<Vec<u32>, JsValue> {
    let mut params = chematic_smiles::RdkitRankParams::default();
    params.break_ties = break_ties;
    params.include_chirality = include_chirality;
    params.include_isotopes = include_isotopes;
    chematic_smiles::rdkit_canonical_rank_atoms(&mol.inner, &params)
        .map_err(|e| JsValue::from_str(&e.to_string()))
}
