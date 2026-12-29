//! [`AnnotatedMolecule`]: a molecule plus the document-level data that
//! chemical editors carry beside the graph, edited under one
//! metadata-preserving contract.
//!
//! # The preservation contract
//!
//! RDKit's `RenumberAtoms` (and ports that copy it, such as COSMolKit 0.6.4)
//! builds a fresh molecule, so molecule-level user properties and S-groups
//! disappear on *any* reorder, even an identity permutation. Chematic's native
//! edit API does the opposite. Every edit on an [`AnnotatedMolecule`]:
//!
//! 1. **keeps** every molecule property, in order;
//! 2. **moves** each surviving atom's properties, coordinates (in every
//!    conformer), source reference, atom map, caller tag, wildcard label and
//!    stereo metadata together with that atom;
//! 3. **moves** each surviving bond's properties, source reference and
//!    stereo markers together with that bond;
//! 4. **remaps** S-group atom/bond members, parents and index-bearing fields
//!    ([`SGroupIndexField`]); an S-group is
//!    removed only when an edit removes *all* of its atom and bond members,
//!    and that removal is reported in [`EditOutcome::dropped_sgroups`] — never
//!    silent;
//! 5. is **failure-atomic**: an `Err` leaves the receiver bit-for-bit
//!    unchanged (the `&self` editors never mutate, and the `apply_*`
//!    in-place editors validate before writing).
//!
//! As a consequence an identity edit is a no-op, `renumber(p)` followed by
//! `renumber(p⁻¹)` restores the original exactly, and
//! `remove_atoms(S) == extract_atoms(complement of S)`. These are checked by
//! the metamorphic tests in `tests/annotated_edit_contract.rs`.
//!
//! Derived perception caches (rings, aromaticity, …) are *not* metadata; they
//! are recomputed on demand after every edit.

use crate::atom::Atom;
use crate::molecule::{AtomIdx, BondIdx, EditIndexMap, Molecule, RenumberError};

/// Insertion-ordered string key/value properties.
pub type Properties = Vec<(String, String)>;

/// One coordinate set, one point per atom (2D sets keep `z = 0`).
#[derive(Debug, Clone, PartialEq)]
pub struct Conformer {
    /// `true` for a 3D coordinate set, `false` for a 2D depiction.
    pub is_3d: bool,
    /// `points[atom] = [x, y, z]`.
    pub points: Vec<[f64; 3]>,
}

/// A substance group (CTfile `SGROUP`, CDXML bracket, …) referencing atoms
/// and bonds by index.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SGroup {
    /// Format-level type, e.g. `SUP`, `SRU`, `COP`, `MUL`, `DAT`, `GEN`.
    pub kind: String,
    pub atoms: Vec<AtomIdx>,
    pub bonds: Vec<BondIdx>,
    /// Index of the parent S-group in [`AnnotatedMolecule::sgroups`]; it
    /// must be an earlier entry.
    pub parent: Option<usize>,
    /// Format-specific fields (label, connectivity, subscript, data, …).
    pub fields: Properties,
}

/// An S-group field whose value names atoms or bonds, such as CTfile
/// `SAP` (attachment point), `PATOMS`, `CSTATE`, `XBHEAD`, `XBCORR` or
/// `CBONDS`. Edits renumber these references together with the graph, so
/// they never go stale the way index text inside [`SGroup::fields`] would.
///
/// References are positional: an edit that removes a referenced atom or bond
/// leaves `None` in its slot instead of shifting later entries, so a pair
/// such as `SAP`'s (attachment atom, leaving atom) keeps its meaning.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct SGroupIndexField {
    /// Field name, e.g. `SAP`.
    pub key: String,
    /// Referenced atoms, in field order.
    pub atoms: Vec<Option<AtomIdx>>,
    /// Referenced bonds, in field order.
    pub bonds: Vec<Option<BondIdx>>,
    /// The rest of the payload (for example the `SAP` id or the `CSTATE`
    /// vector), copied verbatim.
    pub text: String,
}

/// Where an atom or bond came from: an index into the originating input
/// (file record, parsed string, or the molecule an [`AnnotatedMolecule`] was
/// first built from). Edits carry it unchanged, so it always names the
/// original object even after many renumberings, deletions and insertions.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct SourceRef {
    /// Caller-chosen input identifier (`0` for the first input; insertions
    /// keep the inserted molecule's own `input` values).
    pub input: u32,
    /// Index of the object in that input.
    pub index: u32,
}

/// Why an edit was refused. The receiver is unchanged in every case.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum EditError {
    /// Invalid atom/bond index, duplicate index or wrong permutation length.
    Index(RenumberError),
    /// A sidecar array does not match the graph size.
    SizeMismatch {
        field: &'static str,
        expected: usize,
        actual: usize,
    },
    /// An S-group references a missing atom, bond or parent.
    InvalidSGroup { sgroup: usize, reason: &'static str },
    /// Both molecules of an insertion must carry the same conformer layout
    /// (count and 2D/3D kind) so that every atom keeps a coordinate.
    ConformerMismatch,
}

impl core::fmt::Display for EditError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Index(e) => e.fmt(f),
            Self::SizeMismatch {
                field,
                expected,
                actual,
            } => write!(f, "{field} has {actual} entries, expected {expected}"),
            Self::InvalidSGroup { sgroup, reason } => {
                write!(f, "S-group {sgroup}: {reason}")
            }
            Self::ConformerMismatch => {
                write!(f, "inserted molecule has a different conformer layout")
            }
        }
    }
}

impl std::error::Error for EditError {}

impl From<RenumberError> for EditError {
    fn from(e: RenumberError) -> Self {
        Self::Index(e)
    }
}

/// Result of a successful edit.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EditOutcome {
    /// Old-to-new atom and bond indices of the receiver.
    pub map: EditIndexMap,
    /// Old indices of S-groups that lost every member and were removed.
    pub dropped_sgroups: Vec<usize>,
}

/// A molecule with molecule/atom/bond properties, conformers, S-groups and
/// source references, all kept consistent across graph edits.
///
/// See the [module documentation](self) for the preservation contract.
#[derive(Clone)]
pub struct AnnotatedMolecule {
    mol: Molecule,
    props: Properties,
    atom_props: Vec<Properties>,
    bond_props: Vec<Properties>,
    conformers: Vec<Conformer>,
    sgroups: Vec<SGroup>,
    /// `sgroup_refs[i]` holds the index-bearing fields of `sgroups[i]`.
    sgroup_refs: Vec<Vec<SGroupIndexField>>,
    atom_sources: Vec<Option<SourceRef>>,
    bond_sources: Vec<Option<SourceRef>>,
}

impl core::fmt::Debug for AnnotatedMolecule {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("AnnotatedMolecule")
            .field("atoms", &self.mol.atom_count())
            .field("bonds", &self.mol.bond_count())
            .field("props", &self.props)
            .field("conformers", &self.conformers.len())
            .field("sgroups", &self.sgroups)
            .finish_non_exhaustive()
    }
}

impl AnnotatedMolecule {
    /// Wrap `mol` with no annotations. Every atom and bond gets the source
    /// reference `(input, own index)`, so later edits can always be traced
    /// back to this molecule.
    pub fn new(mol: Molecule, input: u32) -> Self {
        let atom_sources = (0..mol.atom_count() as u32)
            .map(|index| Some(SourceRef { input, index }))
            .collect();
        let bond_sources = (0..mol.bond_count() as u32)
            .map(|index| Some(SourceRef { input, index }))
            .collect();
        Self {
            atom_props: vec![Vec::new(); mol.atom_count()],
            bond_props: vec![Vec::new(); mol.bond_count()],
            mol,
            props: Vec::new(),
            conformers: Vec::new(),
            sgroups: Vec::new(),
            sgroup_refs: Vec::new(),
            atom_sources,
            bond_sources,
        }
    }

    // ---- read access -----------------------------------------------------

    pub fn molecule(&self) -> &Molecule {
        &self.mol
    }
    pub fn into_molecule(self) -> Molecule {
        self.mol
    }
    pub fn properties(&self) -> &Properties {
        &self.props
    }
    pub fn atom_properties(&self, idx: AtomIdx) -> &Properties {
        &self.atom_props[idx.0 as usize]
    }
    pub fn bond_properties(&self, idx: BondIdx) -> &Properties {
        &self.bond_props[idx.0 as usize]
    }
    pub fn conformers(&self) -> &[Conformer] {
        &self.conformers
    }
    pub fn sgroups(&self) -> &[SGroup] {
        &self.sgroups
    }
    /// Index-bearing fields of S-group `sgroup` (empty when it has none or
    /// `sgroup` is out of range).
    pub fn sgroup_index_fields(&self, sgroup: usize) -> &[SGroupIndexField] {
        self.sgroup_refs.get(sgroup).map_or(&[], Vec::as_slice)
    }
    pub fn atom_source(&self, idx: AtomIdx) -> Option<SourceRef> {
        self.atom_sources[idx.0 as usize]
    }
    pub fn bond_source(&self, idx: BondIdx) -> Option<SourceRef> {
        self.bond_sources[idx.0 as usize]
    }

    /// First value of molecule property `key`.
    pub fn property(&self, key: &str) -> Option<&str> {
        lookup(&self.props, key)
    }
    /// First value of atom property `key`.
    pub fn atom_property(&self, idx: AtomIdx, key: &str) -> Option<&str> {
        lookup(self.atom_props.get(idx.0 as usize)?, key)
    }
    /// First value of bond property `key`.
    pub fn bond_property(&self, idx: BondIdx, key: &str) -> Option<&str> {
        lookup(self.bond_props.get(idx.0 as usize)?, key)
    }

    // ---- annotation setters ----------------------------------------------

    /// Set (replace or append) molecule property `key`.
    pub fn set_property(&mut self, key: impl Into<String>, value: impl Into<String>) {
        upsert(&mut self.props, key.into(), value.into());
    }
    /// Set atom property `key`. Panics if `idx` is out of range.
    pub fn set_atom_property(
        &mut self,
        idx: AtomIdx,
        key: impl Into<String>,
        value: impl Into<String>,
    ) {
        upsert(
            &mut self.atom_props[idx.0 as usize],
            key.into(),
            value.into(),
        );
    }
    /// Set bond property `key`. Panics if `idx` is out of range.
    pub fn set_bond_property(
        &mut self,
        idx: BondIdx,
        key: impl Into<String>,
        value: impl Into<String>,
    ) {
        upsert(
            &mut self.bond_props[idx.0 as usize],
            key.into(),
            value.into(),
        );
    }
    /// Override the source reference of one atom.
    pub fn set_atom_source(&mut self, idx: AtomIdx, source: Option<SourceRef>) {
        self.atom_sources[idx.0 as usize] = source;
    }
    /// Override the source reference of one bond.
    pub fn set_bond_source(&mut self, idx: BondIdx, source: Option<SourceRef>) {
        self.bond_sources[idx.0 as usize] = source;
    }

    /// Add a conformer; it must have one point per atom.
    pub fn add_conformer(&mut self, conformer: Conformer) -> Result<usize, EditError> {
        expect_len("conformer", self.mol.atom_count(), conformer.points.len())?;
        self.conformers.push(conformer);
        Ok(self.conformers.len() - 1)
    }

    /// Add an S-group after checking every reference.
    pub fn add_sgroup(&mut self, sgroup: SGroup) -> Result<usize, EditError> {
        let index = self.sgroups.len();
        check_sgroup(&self.mol, index, &sgroup)?;
        self.sgroups.push(sgroup);
        self.sgroup_refs.push(Vec::new());
        Ok(index)
    }

    /// Attach an index-bearing field to S-group `sgroup` after checking its
    /// references. Fields keep insertion order.
    pub fn add_sgroup_index_field(
        &mut self,
        sgroup: usize,
        field: SGroupIndexField,
    ) -> Result<(), EditError> {
        if sgroup >= self.sgroups.len() {
            return Err(EditError::InvalidSGroup {
                sgroup,
                reason: "no such S-group",
            });
        }
        check_index_field(&self.mol, sgroup, &field)?;
        self.sgroup_refs[sgroup].push(field);
        Ok(())
    }

    // ---- edits (pure) ----------------------------------------------------

    /// Reorder atoms with `new_order[new_index] = old_index`. Bond indices
    /// are unchanged. An identity order returns an equal document.
    pub fn renumber_atoms(&self, new_order: &[AtomIdx]) -> Result<(Self, EditOutcome), EditError> {
        expect_len("atom order", self.mol.atom_count(), new_order.len())?;
        self.retain(new_order, &[])
    }

    /// Remove `atoms` and every bond touching them; survivors keep their
    /// relative order. Duplicates in `atoms` are rejected.
    pub fn remove_atoms(&self, atoms: &[AtomIdx]) -> Result<(Self, EditOutcome), EditError> {
        let removed = self.atom_mask(atoms)?;
        let keep: Vec<AtomIdx> = (0..self.mol.atom_count() as u32)
            .filter(|&i| !removed[i as usize])
            .map(AtomIdx)
            .collect();
        self.retain(&keep, &[])
    }

    /// Remove `bonds`; atoms are untouched. Duplicates are rejected.
    pub fn remove_bonds(&self, bonds: &[BondIdx]) -> Result<(Self, EditOutcome), EditError> {
        let mut seen = vec![false; self.mol.bond_count()];
        for b in bonds {
            let slot = seen
                .get_mut(b.0 as usize)
                .ok_or(RenumberError::InvalidMetadata {
                    field: "removed bond",
                    index: b.0,
                })?;
            if *slot {
                return Err(RenumberError::InvalidMetadata {
                    field: "duplicate removed bond",
                    index: b.0,
                }
                .into());
            }
            *slot = true;
        }
        let all: Vec<AtomIdx> = (0..self.mol.atom_count() as u32).map(AtomIdx).collect();
        self.retain(&all, bonds)
    }

    /// Induced sub-graph on `atoms`, in that order. Source references still
    /// name the original objects, so the extracted fragment can be mapped
    /// back. `extract_atoms(complement(S))` equals `remove_atoms(S)`.
    pub fn extract_atoms(&self, atoms: &[AtomIdx]) -> Result<(Self, EditOutcome), EditError> {
        self.retain(atoms, &[])
    }

    /// Append `other` as a disjoint fragment. Its atoms/bonds/S-groups follow
    /// the receiver's, and keep their own properties, coordinates and source
    /// references. The returned map is for `other`'s indices. Molecule
    /// properties of `other` are not merged (the receiver's document-level
    /// properties stay authoritative). Both sides must have the same
    /// conformer layout.
    pub fn insert_molecule(&self, other: &Self) -> Result<(Self, EditOutcome), EditError> {
        if self.conformers.len() != other.conformers.len()
            || self
                .conformers
                .iter()
                .zip(&other.conformers)
                .any(|(a, b)| a.is_3d != b.is_3d)
        {
            return Err(EditError::ConformerMismatch);
        }
        let (mol, map) = self.mol.append_molecule(&other.mol);
        let sgroup_offset = self.sgroups.len();
        let mut out = Self {
            mol,
            props: self.props.clone(),
            atom_props: concat(&self.atom_props, &other.atom_props),
            bond_props: concat(&self.bond_props, &other.bond_props),
            conformers: self
                .conformers
                .iter()
                .zip(&other.conformers)
                .map(|(a, b)| Conformer {
                    is_3d: a.is_3d,
                    points: concat(&a.points, &b.points),
                })
                .collect(),
            sgroups: self.sgroups.clone(),
            sgroup_refs: self.sgroup_refs.clone(),
            atom_sources: concat(&self.atom_sources, &other.atom_sources),
            bond_sources: concat(&self.bond_sources, &other.bond_sources),
        };
        out.sgroups.extend(other.sgroups.iter().map(|g| SGroup {
            kind: g.kind.clone(),
            atoms: g.atoms.iter().filter_map(|a| map.atom(*a)).collect(),
            bonds: g.bonds.iter().filter_map(|b| map.bond(*b)).collect(),
            parent: g.parent.map(|p| p + sgroup_offset),
            fields: g.fields.clone(),
        }));
        out.sgroup_refs
            .extend(other.sgroup_refs.iter().map(|fields| {
                fields
                    .iter()
                    .map(|f| remap_index_field(f, |a| map.atom(a), |b| map.bond(b)))
                    .collect()
            }));
        Ok((
            out,
            EditOutcome {
                map,
                dropped_sgroups: Vec::new(),
            },
        ))
    }

    /// Replace atom `idx`'s chemistry with `atom`. Index, bonds, properties,
    /// coordinates, S-group membership and source reference are kept.
    pub fn replace_atom(&self, idx: AtomIdx, atom: Atom) -> Result<Self, EditError> {
        let mol = self.mol.with_atom_replaced(idx, atom)?;
        Ok(Self {
            mol,
            ..self.clone()
        })
    }

    // ---- edits (in place, failure-atomic) --------------------------------

    /// In-place [`Self::renumber_atoms`]; on `Err`, `self` is unchanged.
    pub fn apply_renumber_atoms(
        &mut self,
        new_order: &[AtomIdx],
    ) -> Result<EditOutcome, EditError> {
        self.apply(|doc| doc.renumber_atoms(new_order))
    }
    /// In-place [`Self::remove_atoms`]; on `Err`, `self` is unchanged.
    pub fn apply_remove_atoms(&mut self, atoms: &[AtomIdx]) -> Result<EditOutcome, EditError> {
        self.apply(|doc| doc.remove_atoms(atoms))
    }
    /// In-place [`Self::remove_bonds`]; on `Err`, `self` is unchanged.
    pub fn apply_remove_bonds(&mut self, bonds: &[BondIdx]) -> Result<EditOutcome, EditError> {
        self.apply(|doc| doc.remove_bonds(bonds))
    }
    /// In-place [`Self::insert_molecule`]; on `Err`, `self` is unchanged.
    pub fn apply_insert_molecule(&mut self, other: &Self) -> Result<EditOutcome, EditError> {
        self.apply(|doc| doc.insert_molecule(other))
    }
    /// In-place [`Self::replace_atom`]; on `Err`, `self` is unchanged.
    pub fn apply_replace_atom(&mut self, idx: AtomIdx, atom: Atom) -> Result<(), EditError> {
        *self = self.replace_atom(idx, atom)?;
        Ok(())
    }

    fn apply(
        &mut self,
        edit: impl FnOnce(&Self) -> Result<(Self, EditOutcome), EditError>,
    ) -> Result<EditOutcome, EditError> {
        let (next, outcome) = edit(self)?;
        *self = next;
        Ok(outcome)
    }

    // ---- internals -------------------------------------------------------

    fn atom_mask(&self, atoms: &[AtomIdx]) -> Result<Vec<bool>, EditError> {
        let mut mask = vec![false; self.mol.atom_count()];
        for a in atoms {
            let slot = mask
                .get_mut(a.0 as usize)
                .ok_or(RenumberError::InvalidAtom(*a))?;
            if *slot {
                return Err(RenumberError::DuplicateAtom(*a).into());
            }
            *slot = true;
        }
        Ok(mask)
    }

    /// Validate every sidecar against the graph. All edits call this first,
    /// so a document assembled with inconsistent parts is refused instead of
    /// being silently truncated.
    fn validate(&self) -> Result<(), EditError> {
        let n = self.mol.atom_count();
        let m = self.mol.bond_count();
        expect_len("atom properties", n, self.atom_props.len())?;
        expect_len("bond properties", m, self.bond_props.len())?;
        expect_len("atom sources", n, self.atom_sources.len())?;
        expect_len("bond sources", m, self.bond_sources.len())?;
        for c in &self.conformers {
            expect_len("conformer", n, c.points.len())?;
        }
        for (i, g) in self.sgroups.iter().enumerate() {
            check_sgroup(&self.mol, i, g)?;
        }
        expect_len(
            "S-group index fields",
            self.sgroups.len(),
            self.sgroup_refs.len(),
        )?;
        for (i, fields) in self.sgroup_refs.iter().enumerate() {
            for f in fields {
                check_index_field(&self.mol, i, f)?;
            }
        }
        Ok(())
    }

    fn retain(
        &self,
        order: &[AtomIdx],
        drop_bonds: &[BondIdx],
    ) -> Result<(Self, EditOutcome), EditError> {
        self.validate()?;
        let (mol, map) = self.mol.retain_atoms(order, drop_bonds)?;
        let mut new_to_old_bond = vec![0usize; mol.bond_count()];
        for (old, new) in map.bonds.iter().enumerate() {
            if let Some(new) = new {
                new_to_old_bond[new.0 as usize] = old;
            }
        }
        // S-groups: remap members; drop only those left with no member, and
        // renumber parents past the dropped ones.
        let mut sgroup_map: Vec<Option<usize>> = vec![None; self.sgroups.len()];
        let mut kept = Vec::new();
        let mut kept_refs = Vec::new();
        let mut dropped = Vec::new();
        for (i, g) in self.sgroups.iter().enumerate() {
            let atoms: Vec<AtomIdx> = g.atoms.iter().filter_map(|a| map.atom(*a)).collect();
            let bonds: Vec<BondIdx> = g.bonds.iter().filter_map(|b| map.bond(*b)).collect();
            if atoms.is_empty() && bonds.is_empty() && !(g.atoms.is_empty() && g.bonds.is_empty()) {
                dropped.push(i);
                continue;
            }
            sgroup_map[i] = Some(kept.len());
            kept.push(SGroup {
                kind: g.kind.clone(),
                atoms,
                bonds,
                parent: g.parent,
                fields: g.fields.clone(),
            });
            kept_refs.push(
                self.sgroup_refs[i]
                    .iter()
                    .map(|f| remap_index_field(f, |a| map.atom(a), |b| map.bond(b)))
                    .collect(),
            );
        }
        for g in &mut kept {
            // A dropped parent re-attaches the child to the nearest surviving
            // ancestor, so the hierarchy never points at a missing group.
            let mut parent = g.parent;
            while let Some(p) = parent {
                if let Some(new) = sgroup_map[p] {
                    parent = Some(new);
                    break;
                }
                parent = self.sgroups[p].parent;
            }
            g.parent = parent;
        }
        let out = Self {
            props: self.props.clone(),
            atom_props: order
                .iter()
                .map(|o| self.atom_props[o.0 as usize].clone())
                .collect(),
            bond_props: new_to_old_bond
                .iter()
                .map(|&o| self.bond_props[o].clone())
                .collect(),
            conformers: self
                .conformers
                .iter()
                .map(|c| Conformer {
                    is_3d: c.is_3d,
                    points: pick(order, &c.points),
                })
                .collect(),
            sgroups: kept,
            sgroup_refs: kept_refs,
            atom_sources: pick(order, &self.atom_sources),
            bond_sources: new_to_old_bond
                .iter()
                .map(|&o| self.bond_sources[o])
                .collect(),
            mol,
        };
        Ok((
            out,
            EditOutcome {
                map,
                dropped_sgroups: dropped,
            },
        ))
    }
}

fn lookup<'a>(props: &'a Properties, key: &str) -> Option<&'a str> {
    props
        .iter()
        .find(|(k, _)| k == key)
        .map(|(_, v)| v.as_str())
}

fn upsert(props: &mut Properties, key: String, value: String) {
    match props.iter_mut().find(|(k, _)| *k == key) {
        Some(slot) => slot.1 = value,
        None => props.push((key, value)),
    }
}

fn pick<T: Copy>(order: &[AtomIdx], values: &[T]) -> Vec<T> {
    order.iter().map(|o| values[o.0 as usize]).collect()
}

fn concat<T: Clone>(a: &[T], b: &[T]) -> Vec<T> {
    let mut v = Vec::with_capacity(a.len() + b.len());
    v.extend_from_slice(a);
    v.extend_from_slice(b);
    v
}

fn expect_len(field: &'static str, expected: usize, actual: usize) -> Result<(), EditError> {
    if expected == actual {
        Ok(())
    } else {
        Err(EditError::SizeMismatch {
            field,
            expected,
            actual,
        })
    }
}

fn check_sgroup(mol: &Molecule, index: usize, g: &SGroup) -> Result<(), EditError> {
    let bad = |reason| {
        Err(EditError::InvalidSGroup {
            sgroup: index,
            reason,
        })
    };
    if g.atoms.iter().any(|a| a.0 as usize >= mol.atom_count()) {
        return bad("atom member out of range");
    }
    if g.bonds.iter().any(|b| b.0 as usize >= mol.bond_count()) {
        return bad("bond member out of range");
    }
    // Parents precede children, so the hierarchy is acyclic by construction.
    if g.parent.is_some_and(|p| p >= index) {
        return bad("parent must be an earlier S-group");
    }
    Ok(())
}

fn remap_index_field(
    f: &SGroupIndexField,
    atom: impl Fn(AtomIdx) -> Option<AtomIdx>,
    bond: impl Fn(BondIdx) -> Option<BondIdx>,
) -> SGroupIndexField {
    SGroupIndexField {
        key: f.key.clone(),
        atoms: f.atoms.iter().map(|a| a.and_then(&atom)).collect(),
        bonds: f.bonds.iter().map(|b| b.and_then(&bond)).collect(),
        text: f.text.clone(),
    }
}

fn check_index_field(mol: &Molecule, index: usize, f: &SGroupIndexField) -> Result<(), EditError> {
    let bad = |reason| {
        Err(EditError::InvalidSGroup {
            sgroup: index,
            reason,
        })
    };
    if f.atoms
        .iter()
        .flatten()
        .any(|a| a.0 as usize >= mol.atom_count())
    {
        return bad("index field atom out of range");
    }
    if f.bonds
        .iter()
        .flatten()
        .any(|b| b.0 as usize >= mol.bond_count())
    {
        return bad("index field bond out of range");
    }
    Ok(())
}
