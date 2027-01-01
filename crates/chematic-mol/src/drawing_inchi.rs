//! Standard InChI from a Mol block, and how the three ways to make it differ.

use chematic_inchi::native::{
    standard_inchi, standard_inchi_from_drawing, standard_inchi_with_positions,
};

use crate::mol2000::{parse_mol_drawing, parse_mol_with_coords_3d};
use crate::mol3000::parse_mol_v3000_with_coords_3d;

/// Standard InChI of a V2000 or V3000 block as drawn, with its wedges,
/// radicals and explicit valences.
pub fn standard_inchi_from_mol_block(block: &str) -> Result<String, String> {
    let drawing = parse_mol_drawing(block).map_err(|e| e.to_string())?;
    standard_inchi_from_drawing(&drawing.mol, &drawing.positions, &drawing.radicals)
        .map_err(|e| e.to_string())
}

/// The Standard InChI of one Mol block by each path.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct InchiPathReport {
    /// [`standard_inchi_from_mol_block`].
    pub drawing: Result<String, String>,
    /// From the molecule read from the block, without coordinates.
    pub graph: Result<String, String>,
    /// From that molecule with the block's coordinates.
    pub positions: Result<String, String>,
}

impl InchiPathReport {
    /// Whether any two paths give different results.
    pub fn differs(&self) -> bool {
        self.drawing != self.graph || self.drawing != self.positions
    }
}

/// Make the Standard InChI of a Mol block by all three paths.
pub fn inchi_path_report(block: &str) -> InchiPathReport {
    let v3000 = block
        .lines()
        .nth(3)
        .is_some_and(|counts| counts.trim_end().ends_with("V3000"));
    let read = if v3000 {
        parse_mol_v3000_with_coords_3d(block)
    } else {
        parse_mol_with_coords_3d(block)
    }
    .map_err(|e| e.to_string());
    let (graph, positions) = match read {
        Ok((mol, _, coords)) => {
            let xyz: Vec<_> = coords.into_iter().map(|(x, y, z)| [x, y, z]).collect();
            (
                standard_inchi(&mol).map_err(|e| e.to_string()),
                standard_inchi_with_positions(&mol, &xyz).map_err(|e| e.to_string()),
            )
        }
        Err(e) => (Err(e.clone()), Err(e)),
    };
    InchiPathReport {
        drawing: standard_inchi_from_mol_block(block),
        graph,
        positions,
    }
}
