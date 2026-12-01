//! Source-preserving PubChem XML coordinate updates.
use super::{PubchemXmlDocument, checked_elements, err, integer, one, required};
use roxmltree::Document;
use std::collections::HashMap;
use std::ops::Range;

/// Rewrite only changed conformer coordinates in the source XML. Structural,
/// dimension, unit and atom-order edits are refused; all other bytes remain
/// unchanged. Positions remain in their source coordinate units.
pub fn write_pubchem_xml(doc: &PubchemXmlDocument) -> Result<String, String> {
    let baseline = super::parse_pubchem_xml(&doc.source_xml)?;
    if doc.compounds.len() != baseline.compounds.len() {
        return Err(err("compound count changed"));
    }
    let tree = Document::parse(&doc.source_xml).map_err(err)?;
    let nodes = checked_elements(tree.root_element(), "PC-Compound")?;
    let mut edits: Vec<(Range<usize>, String)> = Vec::new();
    for ((edited, original), node) in doc.compounds.iter().zip(&baseline.compounds).zip(nodes) {
        if edited.cid != original.cid
            || edited.atoms != original.atoms
            || edited.bonds != original.bonds
            || edited.total_charge != original.total_charge
            || edited.conformers.len() != original.conformers.len()
        {
            return Err(err("unsupported structural or conformer-count edit"));
        }
        let atom_index: HashMap<u32, usize> = original
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (a.aid, i))
            .collect();
        let mut conf_index = 0usize;
        if let Some(coords) = one(node, "PC-Compound_coords")? {
            for set in checked_elements(coords, "PC-Coordinates")? {
                let aid_node = required(set, "PC-Coordinates_aid")?;
                let ids: Vec<u32> = checked_elements(aid_node, "PC-Coordinates_aid_E")?
                    .into_iter()
                    .map(integer)
                    .collect::<Result<_, _>>()?;
                let slots: Vec<usize> = ids
                    .iter()
                    .map(|id| {
                        atom_index
                            .get(id)
                            .copied()
                            .ok_or_else(|| err("unknown coordinate atom ID"))
                    })
                    .collect::<Result<_, _>>()?;
                let conformers = required(set, "PC-Coordinates_conformers")?;
                for conf in checked_elements(conformers, "PC-Conformer")? {
                    let old = original
                        .conformers
                        .get(conf_index)
                        .ok_or_else(|| err("conformer count mismatch"))?;
                    let new = edited
                        .conformers
                        .get(conf_index)
                        .ok_or_else(|| err("conformer count mismatch"))?;
                    conf_index += 1;
                    if old.two_d != new.two_d
                        || old.coordinate_types != new.coordinate_types
                        || old.positions.len() != new.positions.len()
                        || new.positions.iter().flatten().any(|x| !x.is_finite())
                    {
                        return Err(err("invalid dimension, units, atom count or coordinate"));
                    }
                    if old.two_d
                        && old
                            .positions
                            .iter()
                            .zip(&new.positions)
                            .any(|(a, b)| a[2].to_bits() != b[2].to_bits())
                    {
                        return Err(err("cannot edit z coordinates of a 2D conformer"));
                    }
                    for (axis, container, child) in [
                        (0, "PC-Conformer_x", "PC-Conformer_x_E"),
                        (1, "PC-Conformer_y", "PC-Conformer_y_E"),
                        (2, "PC-Conformer_z", "PC-Conformer_z_E"),
                    ] {
                        let Some(axis_node) = one(conf, container)? else {
                            if axis < 2
                                || slots.iter().any(|&i| {
                                    old.positions[i][axis].to_bits()
                                        != new.positions[i][axis].to_bits()
                                })
                            {
                                return Err(err("missing coordinate axis"));
                            }
                            continue;
                        };
                        let values = checked_elements(axis_node, child)?;
                        if values.len() != slots.len() {
                            return Err(err("coordinate count mismatch"));
                        }
                        for (value, &slot) in values.into_iter().zip(&slots) {
                            let before = old.positions[slot][axis];
                            let after = new.positions[slot][axis];
                            if before.to_bits() != after.to_bits() {
                                let text_node = value
                                    .children()
                                    .find(|n| n.is_text())
                                    .ok_or_else(|| err("missing coordinate text"))?;
                                edits.push((text_node.range(), format!("{after:.17e}")));
                            }
                        }
                    }
                }
            }
        }
        if conf_index != original.conformers.len() {
            return Err(err("conformer count mismatch"));
        }
    }
    edits.sort_by_key(|(r, _)| r.start);
    let mut output = String::with_capacity(doc.source_xml.len());
    let mut offset = 0usize;
    for (range, replacement) in edits {
        if range.start < offset || range.end > doc.source_xml.len() {
            return Err(err("overlapping coordinate ranges"));
        }
        output.push_str(&doc.source_xml[offset..range.start]);
        output.push_str(&replacement);
        offset = range.end;
        if output.len() > 16 * 1024 * 1024 {
            return Err(err("output byte limit exceeded"));
        }
    }
    output.push_str(&doc.source_xml[offset..]);
    if output.len() > 16 * 1024 * 1024 {
        return Err(err("output byte limit exceeded"));
    }
    let verified = super::parse_pubchem_xml(&output)?;
    if verified.compounds != doc.compounds {
        return Err(err("rewritten coordinate verification failed"));
    }
    Ok(output)
}
