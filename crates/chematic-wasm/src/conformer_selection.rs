//! Energy-ranked aligned RMS pruning of supplied conformers.
use crate::rdkit_compat::{
    MAX_MMFF_CONFORMERS, chemistry_error, js_error, parse_conformers, parse_json, validate_3d_size,
};
use crate::{MolHandle, bounded_json_string};
use wasm_bindgen::prelude::*;

#[wasm_bindgen]
impl MolHandle {
    /// Return input indices in ascending-energy order, pruning aligned RMS
    /// duplicates. The caller must supply stereo-checked, converged conformers
    /// and comparable energies. At most 64 conformers are accepted.
    pub fn select_energy_ranked_diverse_json(
        &self,
        conformers_json: &str,
        energies_json: &str,
        max_conformers: u32,
        rmsd_threshold: f64,
        use_symmetry: bool,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        let conformers = parse_conformers(conformers_json, "conformers", self.inner.atom_count())?;
        let energies: Vec<f64> = parse_json(energies_json, "energies")?;
        if conformers.len() > MAX_MMFF_CONFORMERS || max_conformers as usize > MAX_MMFF_CONFORMERS {
            return Err(js_error(
                "rdkit_embed_limit",
                format!("at most {MAX_MMFF_CONFORMERS} conformers are allowed"),
            ));
        }
        let indices = chematic_3d::select_energy_ranked_diverse(
            &self.inner,
            &conformers,
            &energies,
            max_conformers as usize,
            rmsd_threshold,
            use_symmetry,
        )
        .map_err(chemistry_error)?;
        bounded_json_string(&indices)
    }
}
