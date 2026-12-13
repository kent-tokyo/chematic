use crate::{error::MolParseError, mol2000::MolMetadata};
use chematic_core::{Coords3D, Molecule};

/// One group of SDF records that share the same order-sensitive molecular
/// graph and each carry a real 3D conformer.
pub struct ConformerEnsemble {
    /// The molecular graph shared by every member.
    pub mol: Molecule,
    /// Metadata from the first record in the group.
    pub metadata: MolMetadata,
    /// One conformer per member record, in file order.
    pub conformers: Vec<Coords3D>,
}

/// Parse an SDF string and group 3D records that share the same atom and bond
/// ordering into conformer ensembles.
///
/// Records without a 3D conformer are omitted. Grouping is independent of
/// record adjacency, but deliberately remains order-sensitive: repeated
/// conformers emitted by one embedding tool preserve atom and bond order.
/// Atom attributes, mapping, wildcard labels, and stored stereo metadata must
/// agree; this is not an isomorphism or stereo-equivalence calculation. Use
/// [`read_sdf_conformer_report`] to retain metadata for every source record.
pub fn read_sdf_conformer_ensembles(input: &str) -> Result<Vec<ConformerEnsemble>, MolParseError> {
    let mut ensembles: Vec<ConformerEnsemble> = Vec::new();

    for report in super::SdfRecordReader::new(input) {
        let report = report?;
        let Some(conformer) = report.conformer else {
            continue;
        };
        if let Some(existing) = ensembles
            .iter_mut()
            .find(|ensemble| same_graph_identity(&ensemble.mol, &report.mol))
        {
            existing.conformers.push(conformer);
        } else {
            ensembles.push(ConformerEnsemble {
                mol: report.mol,
                metadata: report.meta,
                conformers: vec![conformer],
            });
        }
    }

    Ok(ensembles)
}

/// A source record and its zero-based ordinal among non-empty SDF records.
pub struct SdfEnsembleRecord {
    pub record_index: usize,
    /// Original parsed record, including its properties and diagnostics.
    pub record: super::SdfRecord,
}

/// Records with the same order-sensitive graph identity and 3D coordinates.
pub struct SdfEnsembleGroup {
    pub records: Vec<SdfEnsembleRecord>,
}

/// Grouped 3D records and the records without a 3D conformer.
pub struct SdfEnsembleReport {
    pub groups: Vec<SdfEnsembleGroup>,
    pub without_conformer: Vec<SdfEnsembleRecord>,
}

impl SdfEnsembleReport {
    /// Return all retained records in their original order, including skipped records.
    pub fn records_in_source_order(&self) -> Vec<&SdfEnsembleRecord> {
        let mut records: Vec<_> = self
            .groups
            .iter()
            .flat_map(|g| &g.records)
            .chain(&self.without_conformer)
            .collect();
        records.sort_by_key(|r| r.record_index);
        records
    }

    /// Find a retained record by its zero-based non-empty input ordinal.
    pub fn record(&self, index: usize) -> Option<&SdfEnsembleRecord> {
        self.groups
            .iter()
            .flat_map(|g| &g.records)
            .chain(&self.without_conformer)
            .find(|r| r.record_index == index)
    }
}

/// Parsing failure and the zero-based non-empty record ordinal at which it occurred.
#[derive(Debug)]
pub struct SdfEnsembleError {
    pub record_index: usize,
    pub source: MolParseError,
}
impl core::fmt::Display for SdfEnsembleError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "SDF record {}: {}", self.record_index, self.source)
    }
}
impl std::error::Error for SdfEnsembleError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.source)
    }
}

/// Group records while retaining each record's metadata, properties, and diagnostics.
///
/// Groups are ordered by first appearance and members by source order. Records
/// without a conformer are returned separately rather than dropped. Indices are
/// zero-based ordinals of non-empty records, not physical line numbers. Any
/// parse error aborts the operation without returning a partial report.
pub fn read_sdf_conformer_report(input: &str) -> Result<SdfEnsembleReport, SdfEnsembleError> {
    read_sdf_conformer_report_with_limits(input, super::SdfParseLimits::default())
}

/// Like [`read_sdf_conformer_report`], with explicit SDF parsing limits.
pub fn read_sdf_conformer_report_with_limits(
    input: &str,
    limits: super::SdfParseLimits,
) -> Result<SdfEnsembleReport, SdfEnsembleError> {
    let mut result = SdfEnsembleReport {
        groups: Vec::new(),
        without_conformer: Vec::new(),
    };
    for (record_index, parsed) in super::SdfRecordReader::with_limits(input, limits).enumerate() {
        let record = parsed.map_err(|source| SdfEnsembleError {
            record_index,
            source,
        })?;
        let entry = SdfEnsembleRecord {
            record_index,
            record,
        };
        if entry.record.conformer.is_none() {
            result.without_conformer.push(entry);
        } else if let Some(group) = result
            .groups
            .iter_mut()
            .find(|g| same_graph_identity(&g.records[0].record.mol, &entry.record.mol))
        {
            group.records.push(entry);
        } else {
            result.groups.push(SdfEnsembleGroup {
                records: vec![entry],
            });
        }
    }
    Ok(result)
}

// This is deliberately a representation-sensitive equality check, not a
// stereochemical graph-isomorphism test. Different representations must not
// silently put distinct structures into the same ensemble.
fn same_graph_identity(a: &Molecule, b: &Molecule) -> bool {
    a.atom_count() == b.atom_count()
        && a.bond_count() == b.bond_count()
        && a.atoms().zip(b.atoms()).all(|((i, a_atom), (_, b_atom))| {
            a_atom.element == b_atom.element
                && a_atom.charge == b_atom.charge
                && a_atom.isotope == b_atom.isotope
                && a_atom.hydrogen_count == b_atom.hydrogen_count
                && a_atom.aromatic == b_atom.aromatic
                && a_atom.chirality == b_atom.chirality
                && a_atom.wildcard == b_atom.wildcard
                && a_atom.atom_map == b_atom.atom_map
                && a.wildcard_label(i) == b.wildcard_label(i)
                && a.stereo_neighbor_order(i) == b.stereo_neighbor_order(i)
        })
        && a.bonds().zip(b.bonds()).all(|((i, a_bond), (_, b_bond))| {
            a_bond.atom1 == b_bond.atom1
                && a_bond.atom2 == b_bond.atom2
                && a_bond.order == b_bond.order
                && a.bond_direction(i) == b.bond_direction(i)
                && a.bond_direction_anchor(i) == b.bond_direction_anchor(i)
                && a.bond_stereo_is_unspecified(i) == b.bond_stereo_is_unspecified(i)
                && a.atropisomer(i) == b.atropisomer(i)
        })
        && a.stereo_groups() == b.stereo_groups()
        && (0..a.stereo_groups().len())
            .all(|i| a.stereo_group_bond_indices(i) == b.stereo_group_bond_indices(i))
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_core::{
        Atom, AtomIdx, BondIdx, BondOrder, Chirality, Element, MoleculeBuilder, StereoGroup,
        StereoGroupKind,
    };

    fn atom_molecule(atom: Atom) -> Molecule {
        let mut builder = MoleculeBuilder::new();
        builder.add_atom(atom);
        builder.build()
    }

    #[test]
    fn identity_distinguishes_chemical_atom_attributes() {
        let base = Atom::new(Element::C);
        let a = atom_molecule(base.clone());
        let mut variants = Vec::new();
        let mut value = base.clone();
        value.element = Element::N;
        variants.push(value);
        let mut value = base.clone();
        value.isotope = Some(13);
        variants.push(value);
        let mut value = base.clone();
        value.charge = 1;
        variants.push(value);
        let mut value = base.clone();
        value.hydrogen_count = Some(1);
        variants.push(value);
        let mut value = base.clone();
        value.aromatic = true;
        variants.push(value);
        let mut value = base.clone();
        value.chirality = Chirality::Clockwise;
        variants.push(value);
        let mut value = base.clone();
        value.wildcard = true;
        variants.push(value);
        let mut value = base.clone();
        value.atom_map = Some(9);
        variants.push(value);
        for value in variants {
            let other = atom_molecule(value);
            assert!(!same_graph_identity(&a, &other));
            assert!(!same_graph_identity(&other, &a));
        }
        assert!(same_graph_identity(&a, &atom_molecule(base)));
    }

    fn bonded() -> Molecule {
        let mut builder = MoleculeBuilder::new();
        let a = builder.add_atom(Atom::new(Element::C));
        let b = builder.add_atom(Atom::new(Element::N));
        builder.add_bond(a, b, BondOrder::Single).unwrap();
        builder.build()
    }

    #[test]
    fn identity_distinguishes_bond_and_stereo_metadata() {
        let base = bonded();
        let mut builder = MoleculeBuilder::from_molecule(&base);
        builder.set_stereo_neighbor_order(AtomIdx(0), vec![1]);
        assert!(!same_graph_identity(&base, &builder.build()));
        let mut builder = MoleculeBuilder::from_molecule(&base);
        builder.set_bond_direction(BondIdx(0), BondOrder::Up);
        assert!(!same_graph_identity(&base, &builder.build()));
        let mut builder = MoleculeBuilder::from_molecule(&base);
        builder.set_bond_direction_anchor(BondIdx(0), AtomIdx(0));
        assert!(!same_graph_identity(&base, &builder.build()));
        let mut builder = MoleculeBuilder::from_molecule(&base);
        builder.set_bond_stereo_unspecified(BondIdx(0));
        assert!(!same_graph_identity(&base, &builder.build()));
        let mut builder = MoleculeBuilder::from_molecule(&base);
        builder.add_stereo_group(StereoGroup::new(
            StereoGroupKind::Absolute,
            vec![AtomIdx(0)],
        ));
        assert!(!same_graph_identity(&base, &builder.build()));
        assert!(same_graph_identity(
            &base,
            &MoleculeBuilder::from_molecule(&base).build()
        ));
    }

    #[test]
    fn identity_distinguishes_labels_atropisomers_and_group_bonds() {
        use chematic_core::{Atropisomer, RGroupLabel};
        let mut left = MoleculeBuilder::new();
        let i = left.add_atom(Atom::wildcard());
        left.set_r_group(i, RGroupLabel::numbered(1).unwrap());
        let mut right = MoleculeBuilder::new();
        let i = right.add_atom(Atom::wildcard());
        right.set_r_group(i, RGroupLabel::numbered(2).unwrap());
        assert!(!same_graph_identity(&left.build(), &right.build()));

        let base = bonded();
        let mut marked = MoleculeBuilder::from_molecule(&base);
        marked.set_atropisomer(
            BondIdx(0),
            Atropisomer {
                references: [AtomIdx(0), AtomIdx(1)],
                clockwise: true,
            },
        );
        assert!(!same_graph_identity(&base, &marked.build()));

        let group = StereoGroup::new(StereoGroupKind::Absolute, vec![AtomIdx(0)]);
        let mut left = MoleculeBuilder::from_molecule(&base);
        left.add_stereo_group(group.clone());
        let mut right = MoleculeBuilder::from_molecule(&base);
        right.add_stereo_group_with_bonds(group, vec![BondIdx(0)]);
        assert!(!same_graph_identity(&left.build(), &right.build()));
    }
}
