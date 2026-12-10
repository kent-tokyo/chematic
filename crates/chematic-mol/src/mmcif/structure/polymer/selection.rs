//! Reusable atom selections over one parsed macromolecular structure.
//!
//! A selection is a sorted set of zero-based source `_atom_site` rows, so it
//! always maps back to the deposited atoms, residues and identifiers.

mod classify;
pub(crate) mod grid;

use std::collections::{BTreeMap, HashSet};
use std::ops::{BitAnd, BitOr, RangeInclusive, Sub};

use chematic_core::Element;

use super::{MmcifMacromolecule, MmcifStructureError};
use crate::mmcif::structure::contacts::validate_cutoff;
use crate::{MmcifResidue, MmcifResidueContact};

pub use classify::{MmcifMoleculeKind, MmcifPolymerKind};

/// How alternate locations (`label_alt_id`) are filtered.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum MmcifAltLocFilter {
    /// Keep every deposited row, including all alternate conformers.
    #[default]
    All,
    /// Keep rows without an alternate ID and, per residue, rows with the
    /// first alternate ID that appears in the file.
    First,
    /// Keep rows without an alternate ID and rows with this one.
    Only(String),
}

/// Conjunction of filters. An empty list or `None` places no restriction.
/// Within one list, any value matches (logical OR).
#[derive(Debug, Clone, Default, PartialEq)]
#[non_exhaustive]
pub struct MmcifSelectionQuery {
    pub kinds: Vec<MmcifMoleculeKind>,
    pub polymer_kinds: Vec<MmcifPolymerKind>,
    /// Author chain IDs (`auth_asym_id`, or `label_asym_id` when absent).
    pub chains: Vec<String>,
    /// Label chain IDs (`label_asym_id`).
    pub label_chains: Vec<String>,
    /// Inclusive author residue numbers (`auth_seq_id`); every insertion
    /// code at a number matches. Non-numeric author IDs never match.
    pub residue_range: Option<RangeInclusive<i64>>,
    /// Inclusive registered polymer positions (`label_seq_id`).
    pub label_seq_range: Option<RangeInclusive<i64>>,
    /// Component IDs; label or author component names match.
    pub components: Vec<String>,
    /// Atom names; label or author atom names match.
    pub atom_names: Vec<String>,
    pub elements: Vec<Element>,
    /// `None` selects every model.
    pub model_num: Option<i32>,
    pub alt_loc: MmcifAltLocFilter,
}

impl MmcifSelectionQuery {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn kind(mut self, kind: MmcifMoleculeKind) -> Self {
        self.kinds.push(kind);
        self
    }

    pub fn polymer_kind(mut self, kind: MmcifPolymerKind) -> Self {
        self.polymer_kinds.push(kind);
        self
    }

    pub fn chain(mut self, id: impl Into<String>) -> Self {
        self.chains.push(id.into());
        self
    }

    pub fn label_chain(mut self, id: impl Into<String>) -> Self {
        self.label_chains.push(id.into());
        self
    }

    pub fn residues(mut self, range: RangeInclusive<i64>) -> Self {
        self.residue_range = Some(range);
        self
    }

    pub fn label_seqs(mut self, range: RangeInclusive<i64>) -> Self {
        self.label_seq_range = Some(range);
        self
    }

    pub fn component(mut self, id: impl Into<String>) -> Self {
        self.components.push(id.into());
        self
    }

    pub fn atom_name(mut self, name: impl Into<String>) -> Self {
        self.atom_names.push(name.into());
        self
    }

    pub fn element(mut self, element: Element) -> Self {
        self.elements.push(element);
        self
    }

    pub fn model(mut self, model_num: i32) -> Self {
        self.model_num = Some(model_num);
        self
    }

    pub fn alt_loc(mut self, filter: MmcifAltLocFilter) -> Self {
        self.alt_loc = filter;
        self
    }
}

/// A set of source atom rows. Set operations keep rows sorted and unique.
#[derive(Debug, Clone, PartialEq, Eq, Hash, Default)]
pub struct MmcifSelection {
    atoms: Vec<usize>,
}

impl MmcifSelection {
    /// Build a selection from arbitrary source rows (duplicates are merged).
    /// Rows are checked against a structure when the selection is used.
    pub fn from_atom_indices(indices: impl IntoIterator<Item = usize>) -> Self {
        let mut atoms: Vec<_> = indices.into_iter().collect();
        atoms.sort_unstable();
        atoms.dedup();
        Self { atoms }
    }

    /// Ascending zero-based `_atom_site` rows.
    pub fn atom_indices(&self) -> &[usize] {
        &self.atoms
    }

    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    pub fn contains(&self, atom_index: usize) -> bool {
        self.atoms.binary_search(&atom_index).is_ok()
    }

    pub fn union(&self, other: &Self) -> Self {
        Self::from_atom_indices(self.atoms.iter().chain(&other.atoms).copied())
    }

    pub fn intersection(&self, other: &Self) -> Self {
        Self {
            atoms: self
                .atoms
                .iter()
                .copied()
                .filter(|&atom| other.contains(atom))
                .collect(),
        }
    }

    pub fn difference(&self, other: &Self) -> Self {
        Self {
            atoms: self
                .atoms
                .iter()
                .copied()
                .filter(|&atom| !other.contains(atom))
                .collect(),
        }
    }
}

impl BitOr for &MmcifSelection {
    type Output = MmcifSelection;
    fn bitor(self, other: Self) -> MmcifSelection {
        self.union(other)
    }
}

impl BitAnd for &MmcifSelection {
    type Output = MmcifSelection;
    fn bitand(self, other: Self) -> MmcifSelection {
        self.intersection(other)
    }
}

impl Sub for &MmcifSelection {
    type Output = MmcifSelection;
    fn sub(self, other: Self) -> MmcifSelection {
        self.difference(other)
    }
}

impl MmcifMacromolecule {
    /// Every source atom row, in every model.
    pub fn all_atoms(&self) -> MmcifSelection {
        MmcifSelection {
            atoms: (0..self.structure.document().parsed.atoms.len()).collect(),
        }
    }

    /// Deposited model numbers in first-seen order.
    pub fn model_numbers(&self) -> Vec<i32> {
        let mut seen = HashSet::new();
        self.structure
            .document()
            .residues
            .iter()
            .map(|residue| residue.identity.model_num)
            .filter(|model| seen.insert(*model))
            .collect()
    }

    /// Molecule class of a source residue.
    pub fn molecule_kind(
        &self,
        residue_index: usize,
    ) -> Result<MmcifMoleculeKind, MmcifStructureError> {
        self.residue_class(residue_index).map(|(kind, _)| kind)
    }

    /// Polymer class of a source residue; `None` for non-polymer residues.
    pub fn polymer_kind(
        &self,
        residue_index: usize,
    ) -> Result<Option<MmcifPolymerKind>, MmcifStructureError> {
        self.residue_class(residue_index).map(|(_, kind)| kind)
    }

    fn residue_class(
        &self,
        residue_index: usize,
    ) -> Result<(MmcifMoleculeKind, Option<MmcifPolymerKind>), MmcifStructureError> {
        let residue = self
            .structure
            .document()
            .residues
            .get(residue_index)
            .ok_or(MmcifStructureError::ResidueIndex(residue_index))?;
        Ok(self.classify(residue))
    }

    /// Source rows that satisfy every filter in `query`, in source order.
    pub fn select(
        &self,
        query: &MmcifSelectionQuery,
    ) -> Result<MmcifSelection, MmcifStructureError> {
        let document = self.structure.document();
        if let Some(model) = query.model_num
            && !document
                .residues
                .iter()
                .any(|residue| residue.identity.model_num == model)
        {
            return Err(MmcifStructureError::UnknownModel(model));
        }
        let mut atoms = Vec::new();
        for residue in &document.residues {
            if self.residue_matches(residue, query) {
                let first_alt = self.first_alt(residue, &query.alt_loc);
                atoms.extend(
                    residue
                        .atom_indices
                        .iter()
                        .copied()
                        .filter(|&atom| self.atom_matches(atom, query, first_alt)),
                );
            }
        }
        Ok(MmcifSelection::from_atom_indices(atoms))
    }

    fn residue_matches(&self, residue: &MmcifResidue, query: &MmcifSelectionQuery) -> bool {
        let id = &residue.identity;
        let author_chain = id.auth_asym_id.as_deref().or(id.label_asym_id.as_deref());
        let author_number = id
            .auth_seq_id
            .as_deref()
            .and_then(|value| value.parse::<i64>().ok());
        let (kind, polymer) = self.classify(residue);
        any_or_empty(&query.kinds, |&wanted| wanted == kind)
            && any_or_empty(&query.polymer_kinds, |&wanted| Some(wanted) == polymer)
            && any_or_empty(&query.chains, |wanted| author_chain == Some(wanted))
            && any_or_empty(&query.label_chains, |wanted| {
                id.label_asym_id.as_deref() == Some(wanted)
            })
            && any_or_empty(&query.components, |wanted| {
                id.label_comp_id.as_deref() == Some(wanted)
                    || id.auth_comp_id.as_deref() == Some(wanted)
            })
            && query.model_num.is_none_or(|model| model == id.model_num)
            && in_range(query.residue_range.as_ref(), author_number)
            && in_range(query.label_seq_range.as_ref(), id.label_seq_id)
    }

    fn first_alt<'a>(
        &'a self,
        residue: &MmcifResidue,
        filter: &'a MmcifAltLocFilter,
    ) -> Option<&'a str> {
        let ids = &self.structure.document().atom_ids;
        match filter {
            MmcifAltLocFilter::All => None,
            MmcifAltLocFilter::Only(code) => Some(code),
            MmcifAltLocFilter::First => residue
                .atom_indices
                .iter()
                .find_map(|&atom| ids[atom].alt_id.as_deref()),
        }
    }

    fn atom_matches(&self, atom: usize, query: &MmcifSelectionQuery, alt: Option<&str>) -> bool {
        let document = self.structure.document();
        let ids = &document.atom_ids[atom];
        let alt_ok = match query.alt_loc {
            MmcifAltLocFilter::All => true,
            _ => ids.alt_id.is_none() || ids.alt_id.as_deref() == alt,
        };
        alt_ok
            && any_or_empty(&query.atom_names, |wanted| {
                ids.label_atom_id.as_deref() == Some(wanted)
                    || ids.auth_atom_id.as_deref() == Some(wanted)
            })
            && any_or_empty(&query.elements, |&wanted| {
                document.parsed.atoms[atom].element == wanted
            })
    }

    /// Source residues with at least one selected row, in ascending order.
    pub fn selection_residues(
        &self,
        selection: &MmcifSelection,
    ) -> Result<Vec<usize>, MmcifStructureError> {
        self.check_selection(selection)?;
        let map = &self.structure.document().atom_to_residue;
        let mut residues: Vec<_> = selection.atoms.iter().map(|&atom| map[atom]).collect();
        residues.sort_unstable();
        residues.dedup();
        Ok(residues)
    }

    pub(super) fn check_selection(
        &self,
        selection: &MmcifSelection,
    ) -> Result<(), MmcifStructureError> {
        let count = self.structure.document().parsed.atoms.len();
        match selection.atoms.last() {
            Some(&last) if last >= count => Err(MmcifStructureError::AtomIndex(last)),
            _ => Ok(()),
        }
    }

    /// Nearest atom pair per neighboring residue within the inclusive cutoff.
    ///
    /// Neighbors are the residues of `candidates` (every row when `None`)
    /// that contain no query row; only atoms of the same model are compared.
    /// Results are in source residue order. Ties use (distance, query row,
    /// neighbor row) order, which reproduces
    /// [`MmcifStructure::residue_contacts`](crate::MmcifStructure::residue_contacts)
    /// for a single-residue, single-conformer query.
    pub fn selection_contacts(
        &self,
        query: &MmcifSelection,
        candidates: Option<&MmcifSelection>,
        cutoff_angstrom: f64,
    ) -> Result<Vec<MmcifResidueContact>, MmcifStructureError> {
        validate_cutoff(cutoff_angstrom)?;
        self.check_selection(query)?;
        if query.is_empty() {
            return Err(MmcifStructureError::EmptySelection);
        }
        if let Some(candidates) = candidates {
            self.check_selection(candidates)?;
        }
        let document = self.structure.document();
        let atoms = &document.parsed.atoms;
        let excluded: HashSet<_> = self.selection_residues(query)?.into_iter().collect();
        let mut grids = BTreeMap::new();
        for &atom in &query.atoms {
            grids
                .entry(atoms[atom].model_num)
                .or_insert_with(Vec::new)
                .push(atom);
        }
        let grids: BTreeMap<_, _> = grids
            .into_iter()
            .map(|(model, rows)| {
                let points = rows.iter().map(|&row| xyz(&atoms[row])).collect();
                (model, (rows, grid::Grid::new(points, cutoff_angstrom)))
            })
            .collect();
        let all;
        let candidates = match candidates {
            Some(selection) => selection.atoms.as_slice(),
            None => {
                all = self.all_atoms();
                all.atoms.as_slice()
            }
        };
        let mut nearest: BTreeMap<usize, MmcifResidueContact> = BTreeMap::new();
        for &neighbor in candidates {
            let residue_index = document.atom_to_residue[neighbor];
            let Some((rows, grid)) = grids.get(&atoms[neighbor].model_num) else {
                continue;
            };
            if excluded.contains(&residue_index) {
                continue;
            }
            grid.for_each_within(xyz(&atoms[neighbor]), |slot, distance| {
                let contact = MmcifResidueContact {
                    residue_index,
                    ligand_atom_index: rows[slot],
                    neighbor_atom_index: neighbor,
                    distance_angstrom: distance,
                };
                nearest
                    .entry(residue_index)
                    .and_modify(|best| {
                        if contact_key(&contact) < contact_key(best) {
                            *best = contact;
                        }
                    })
                    .or_insert(contact);
            });
        }
        Ok(nearest.into_values().collect())
    }
}

fn contact_key(contact: &MmcifResidueContact) -> (f64, usize, usize) {
    (
        contact.distance_angstrom,
        contact.ligand_atom_index,
        contact.neighbor_atom_index,
    )
}

pub(crate) fn xyz(atom: &crate::MmcifAtomRecord) -> [f64; 3] {
    [atom.x, atom.y, atom.z]
}

fn any_or_empty<T>(values: &[T], matches: impl Fn(&T) -> bool) -> bool {
    values.is_empty() || values.iter().any(matches)
}

fn in_range(range: Option<&RangeInclusive<i64>>, value: Option<i64>) -> bool {
    range.is_none_or(|range| value.is_some_and(|value| range.contains(&value)))
}
