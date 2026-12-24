//! 3D functions that report failures instead of returning stand-in
//! coordinates.

use crate::mol_io::coords_all_finite;
use crate::{MolHandle, WASM_MAX_ATOMS, WASM_MAX_INPUT_BYTES, WASM_MAX_JSON_STRING_BYTES};
use wasm_bindgen::prelude::*;

fn rows(coords: &chematic_3d::Coords3D) -> Vec<[f64; 3]> {
    coords.points.iter().map(|p| [p.x, p.y, p.z]).collect()
}

fn refusal(reason: &str, message: impl std::fmt::Display) -> String {
    serde_json::json!({"ok": false, "reason": reason, "message": message.to_string()}).to_string()
}

/// Checked 3D coordinates from SMILES: hydrogens added, ETKDG, MMFF94, then
/// bond-length, overlap and stereo checks.
///
/// Returns JSON. `{"ok":true,"elements":[...],"coords":[[x,y,z],...],
/// "parsed_atom_count":N,"mmff_energy":E}` (all hydrogens explicit), or
/// `{"ok":false,"reason":"...","message":"..."}` with the reasons of the
/// Python `embed_smiles_checked` plus `"too_large"`.
#[wasm_bindgen]
pub fn embed_smiles_checked_json(
    smiles: &str,
    num_confs: u32,
    max_iterations: u32,
    random_seed: i32,
) -> String {
    let too_large = || {
        refusal(
            "too_large",
            format!("at most {WASM_MAX_ATOMS} atoms and 100 conformers"),
        )
    };
    if smiles.len() > WASM_MAX_INPUT_BYTES || num_confs > 100 {
        return too_large();
    }
    if chematic_smiles::parse(smiles).is_ok_and(|mol| mol.atom_count() > WASM_MAX_ATOMS) {
        return too_large();
    }
    let mut options = chematic_3d::EmbedSmilesOptions::default();
    options.num_confs = num_confs as usize;
    options.max_iterations = max_iterations;
    options.random_seed = random_seed;
    let mut rejections = chematic_3d::ConformerRejections::default();
    match chematic_3d::embed_smiles_checked_with_rejections(smiles, &options, &mut rejections) {
        Ok(conformer) => {
            let elements: Vec<&str> = conformer
                .molecule
                .atoms()
                .map(|(_, atom)| atom.element.symbol())
                .collect();
            serde_json::json!({
                "ok": true,
                "elements": elements,
                "coords": rows(&conformer.coords),
                "parsed_atom_count": conformer.parsed_atom_count,
                "mmff_energy": conformer.mmff_energy,
            })
            .to_string()
        }
        Err(error) => refusal(error.code(), error.message_with(&rejections)),
    }
}

/// MMFF94 optimization that says whether it worked.
///
/// Returns `{"status":"...","coords":[...],"energy":E|null,"detail":...,
/// "implicit_hydrogens":bool}` with the statuses of the Python
/// `Mol.minimize_mmff94_report`, or `{"ok":false,...}` for unreadable input.
#[wasm_bindgen]
pub fn minimize_mmff94_report_json(
    mol: &MolHandle,
    coords_json: &str,
    max_iterations: u32,
) -> String {
    if mol.inner.atom_count() > WASM_MAX_ATOMS || coords_json.len() > WASM_MAX_JSON_STRING_BYTES {
        return refusal("too_large", "molecule or coordinates too large");
    }
    let points: Vec<[f64; 3]> = match serde_json::from_str(coords_json) {
        Ok(points) => points,
        Err(error) => return refusal("invalid_coordinates", error),
    };
    if !coords_all_finite(&points) {
        return refusal("invalid_coordinates", "a coordinate is not finite");
    }
    let mut coords = chematic_3d::Coords3D::new_zeroed(points.len());
    for (point, &[x, y, z]) in coords.points.iter_mut().zip(&points) {
        *point = chematic_3d::Point3::new(x, y, z);
    }
    let report = chematic_3d::minimize_mmff94_report(&mol.inner, &coords, max_iterations);
    serde_json::json!({
        "status": report.status.as_str(),
        "coords": rows(&report.coords),
        "energy": report.energy,
        "detail": report.detail,
        "implicit_hydrogens": report.implicit_hydrogens,
    })
    .to_string()
}

/// `generate_3d_etkdg_coords_json` with the method used:
/// `{"coords":[...],"method":"etkdg"|"dreiding","etkdg_error":...}`.
#[wasm_bindgen]
pub fn generate_3d_etkdg_report_json(mol: &MolHandle) -> String {
    if mol.inner.atom_count() > WASM_MAX_ATOMS {
        return refusal("too_large", "molecule too large");
    }
    let embedded = chematic_3d::embed_or_dreiding(&mol.inner);
    let method = if embedded.etkdg_error.is_none() {
        "etkdg"
    } else {
        "dreiding"
    };
    serde_json::json!({
        "coords": rows(&embedded.coords),
        "method": method,
        "etkdg_error": embedded.etkdg_error,
    })
    .to_string()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn value(json: String) -> serde_json::Value {
        serde_json::from_str(&json).unwrap()
    }

    #[test]
    fn reports_name_success_and_failure() {
        let ok = value(embed_smiles_checked_json("CCO", 3, 2000, 42));
        assert_eq!(ok["ok"], true);
        assert_eq!(ok["elements"].as_array().unwrap().len(), 9);
        let salt = value(embed_smiles_checked_json("CC.O", 3, 2000, 42));
        assert_eq!(salt["reason"], "disconnected");
        let big = value(embed_smiles_checked_json("CCO", 1000, 2000, 42));
        assert_eq!(big["reason"], "too_large");

        let mol = MolHandle {
            inner: std::rc::Rc::new(chematic_smiles::parse("CCO").unwrap()),
        };
        let embedded = value(generate_3d_etkdg_report_json(&mol));
        assert_eq!(embedded["method"], "etkdg");
        let coords = embedded["coords"].to_string();
        let done = value(minimize_mmff94_report_json(&mol, &coords, 500));
        assert_eq!(done["implicit_hydrogens"], true);
        let bad = value(minimize_mmff94_report_json(&mol, "[[0,0]]", 500));
        assert_eq!(bad["reason"], "invalid_coordinates");
        let short = value(minimize_mmff94_report_json(&mol, "[[0,0,0]]", 500));
        assert_eq!(short["status"], "invalid_coordinates");
    }
}
