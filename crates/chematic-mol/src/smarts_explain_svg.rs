//! SVG drawing of a SMARTS mismatch explanation.
//!
//! [`explanation_svg`] takes the atom and bond lists of
//! `chematic_smarts::SubstructureExplanation::highlight` and draws the target with atom indices shown. Atoms and
//! bonds where a dropped query condition failed are red; the other atoms of
//! the embedding (or of the match) are green. Indices are the target's own,
//! the ones the report refers to.

use std::collections::{HashMap, HashSet};

use chematic_core::{AtomIdx, BondIdx, Molecule};
use chematic_depict::RenderOptions;

/// Fill for atoms and bonds where a dropped condition failed.
pub const FAILED_COLOR: &str = "#F28B82";
/// Fill for the other matched atoms.
pub const MATCHED_COLOR: &str = "#A8DAB5";

/// Draw `mol` with `failed_atoms` / `failed_bonds` in red and
/// `matched_atoms` in green (out-of-range indices are ignored).
pub fn explanation_svg(
    mol: &Molecule,
    failed_atoms: &[usize],
    failed_bonds: &[usize],
    matched_atoms: &[usize],
) -> String {
    let n_atoms = mol.atom_count();
    let n_bonds = mol.bond_count();
    let mut atom_color_map = HashMap::new();
    for &a in matched_atoms.iter().filter(|&&a| a < n_atoms) {
        atom_color_map.insert(AtomIdx(a as u32), MATCHED_COLOR.to_string());
    }
    for &a in failed_atoms.iter().filter(|&&a| a < n_atoms) {
        atom_color_map.insert(AtomIdx(a as u32), FAILED_COLOR.to_string());
    }
    let highlight_bonds: HashSet<BondIdx> = failed_bonds
        .iter()
        .filter(|&&b| b < n_bonds)
        .map(|&b| BondIdx(b as u32))
        .collect();
    let opts = RenderOptions {
        highlight_bonds,
        highlight_color: FAILED_COLOR.into(),
        atom_color_map,
        show_atom_indices: true,
        ..RenderOptions::default()
    };
    crate::stereo_depiction::with_stereo_depiction(mol, |m, layout| {
        chematic_depict::render_svg_opts(m, layout, &opts)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smarts::{ExplainConfig, explain_smarts};

    fn draw(smiles: &str, smarts: &str) -> String {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let h = explain_smarts(smarts, &mol, &ExplainConfig::default())
            .unwrap()
            .highlight();
        explanation_svg(&mol, &h.failed_atoms, &h.failed_bonds, &h.matched_atoms)
    }

    #[test]
    fn colours_failed_and_matched_atoms() {
        let svg = draw("c1ccccc1", "[C]");
        assert!(svg.contains("<svg"));
        assert!(svg.contains(FAILED_COLOR));
        let svg = draw("CC=O", "CC-O");
        assert!(svg.contains(MATCHED_COLOR));
        assert!(svg.contains("bond-highlight"));
    }

    #[test]
    fn ignores_out_of_range_indices() {
        let mol = chematic_smiles::parse("CCO").unwrap();
        let svg = explanation_svg(&mol, &[7], &[9], &[0, 1, 50]);
        assert!(svg.contains(MATCHED_COLOR));
        assert!(!svg.contains(FAILED_COLOR));
    }
}
