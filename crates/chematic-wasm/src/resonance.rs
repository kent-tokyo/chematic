use crate::{MolHandle, WASM_MAX_ATOMS, bounded_json_string};
use chematic_chem::{ResonanceOptions, ResonanceStatus, enumerate_resonance};
use chematic_core::BondOrder;
use wasm_bindgen::prelude::*;

/// Resonance structures of a molecule, as RDKit's `ResonanceMolSupplier`
/// ranks them. `flags` uses RDKit's `ResonanceFlags` bits: 1 incomplete
/// octets, 2 charge separation, 4 all Kekulé forms, 8 unconstrained cations,
/// 16 unconstrained anions.
///
/// Returns JSON with `status`, `conjugated_systems` and `structures`, each
/// with a Kekulé `smiles`, `charges` per atom, `bond_orders` per bond and
/// `changes_stereo_bond`.
#[wasm_bindgen]
pub fn resonance_structures_json(
    mol: &MolHandle,
    flags: u32,
    max_structures: u32,
) -> Result<String, JsValue> {
    if flags > 31 {
        return Err(JsValue::from_str("unknown resonance flag"));
    }
    if mol.inner.atom_count() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str("molecule too large"));
    }
    let options = ResonanceOptions {
        allow_incomplete_octets: flags & 1 != 0,
        allow_charge_separation: flags & 2 != 0,
        kekule_all: flags & 4 != 0,
        unconstrained_cations: flags & 8 != 0,
        unconstrained_anions: flags & 16 != 0,
        max_structures: max_structures as usize,
        ..Default::default()
    };
    let result =
        enumerate_resonance(&mol.inner, &options).map_err(|e| JsValue::from_str(&e.to_string()))?;
    let status = match result.status() {
        ResonanceStatus::Complete => "complete",
        ResonanceStatus::StructureLimit => "structure_limit",
        ResonanceStatus::StepLimit => "step_limit",
    };
    let structures: Vec<serde_json::Value> = result
        .iter()
        .enumerate()
        .map(|(index, molecule)| {
            let charges: Vec<i8> = molecule.atoms().map(|(_, a)| a.charge).collect();
            let bond_orders: Vec<u8> = molecule
                .bonds()
                .map(|(_, b)| match b.order {
                    BondOrder::Double => 2,
                    BondOrder::Triple => 3,
                    BondOrder::Zero | BondOrder::Dative => 0,
                    _ => 1,
                })
                .collect();
            serde_json::json!({
                "smiles": chematic_smiles::write(&molecule),
                "charges": charges,
                "bond_orders": bond_orders,
                "changes_stereo_bond": result.changes_stereo_bond(index),
            })
        })
        .collect();
    bounded_json_string(&serde_json::json!({
        "status": status,
        "conjugated_systems": result.conjugated_system_count(),
        "structures": structures,
    }))
}
