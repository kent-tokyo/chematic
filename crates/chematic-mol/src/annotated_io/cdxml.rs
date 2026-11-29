//! CDXML documents <-> [`AnnotatedMolecule`]s.

use chematic_core::annotated::{AnnotatedMolecule, Conformer, SGroup};

use super::{AnnotatedIoError, AnnotatedWrite, Omission, conformer_and_property_omissions};
use crate::cdxml::{CdxmlParseLimits, CdxmlParseOptions};

/// `SUP` S-group field holding the CDXML id of the abbreviation node that
/// was expanded into the group's atoms.
pub const CDXML_NODE_ID_FIELD: &str = "cdxml:node_id";

/// Read every molecule of a CDXML document. Molecule `i` gets source input
/// `i`; its 2D coordinates (CDXML page units, Y down, as
/// [`crate::parse_cdxml_all`] returns them) become a 2D conformer, and every
/// expanded ChemDraw abbreviation becomes a `SUP` S-group with its `LABEL`.
///
/// The parse is fail-closed like [`crate::parse_cdxml_all`]: a feature the
/// tolerant parser would reduce or drop is an error here.
pub fn read_annotated_cdxml(input: &str) -> Result<Vec<AnnotatedMolecule>, AnnotatedIoError> {
    let options = CdxmlParseOptions::default();
    let limits = CdxmlParseLimits::default();
    let report = crate::cdxml::parse_cdxml_all_with_report(input, &options, &limits)?;
    if !report.diagnostics.is_empty() {
        // The strict parser names the first refused feature.
        crate::cdxml::parse_cdxml_all_with_options_and_limits(input, &options, &limits)?;
        let first = &report.diagnostics[0];
        return Err(AnnotatedIoError::SGroup {
            line: 0,
            message: format!("{}: {}", first.code, first.message),
        });
    }
    let mut docs = Vec::with_capacity(report.molecules.len());
    for (index, (mol, coords)) in report.molecules.into_iter().enumerate() {
        let n = mol.atom_count();
        let mut doc = AnnotatedMolecule::new(mol, index as u32);
        if n > 0 && coords.len() == n {
            doc.add_conformer(Conformer {
                is_3d: false,
                points: coords.iter().map(|&(x, y)| [x, y, 0.0]).collect(),
            })?;
        }
        for abbreviation in report
            .abbreviations
            .iter()
            .filter(|a| a.molecule_index == index)
        {
            let mut fields = Vec::new();
            if let Some(label) = &abbreviation.label {
                fields.push(("LABEL".to_owned(), label.clone()));
            }
            fields.push((CDXML_NODE_ID_FIELD.to_owned(), abbreviation.node_id.clone()));
            doc.add_sgroup(SGroup {
                kind: "SUP".into(),
                atoms: abbreviation.atoms.clone(),
                bonds: Vec::new(),
                parent: None,
                fields,
            })?;
        }
        docs.push(doc);
    }
    Ok(docs)
}

/// Write `doc` as a CDXML document using its first conformer's x/y. The
/// minimal CDXML writer has no S-groups or properties, so each one is listed
/// in [`AnnotatedWrite::omitted`]; abbreviations are written expanded.
pub fn write_annotated_cdxml(doc: &AnnotatedMolecule) -> AnnotatedWrite {
    let coords: Vec<(f64, f64)> = doc
        .conformers()
        .first()
        .map(|c| c.points.iter().map(|p| (p[0], p[1])).collect())
        .unwrap_or_default();
    let text = crate::cdxml::write_cdxml(doc.molecule(), &coords);
    let mut omitted: Vec<Omission> = (0..doc.sgroups().len()).map(Omission::SGroup).collect();
    omitted.extend(
        doc.properties()
            .iter()
            .map(|(k, _)| Omission::Property(k.clone())),
    );
    if doc.conformers().first().is_some_and(|c| c.is_3d) {
        omitted.push(Omission::Conformer(0));
    }
    omitted.extend(conformer_and_property_omissions(doc, false));
    AnnotatedWrite { text, omitted }
}
