//! RDKit-style substructure edits: delete, replace and side-chain replacement.
//!
//! Ports of RDKit's `ChemTransforms` entry points with their default
//! arguments' semantics:
//!
//! - [`delete_substructs`] — `Chem.DeleteSubstructs(mol, query, onlyFrags)`;
//! - [`replace_substructs`] — `Chem.ReplaceSubstructs(mol, query, replacement,
//!   replaceAll, replacementConnectionPoint)`;
//! - [`replace_sidechains`] — `Chem.ReplaceSidechains(mol, coreQuery)`.
//!
//! A query is either compiled SMARTS or a concrete molecule
//! ([`SubstructQuery`]); a molecule query uses RDKit's mol-mol atom/bond
//! comparison ([`chematic_smarts::mol_query`]). Results are new molecules:
//! surviving source atoms keep their relative order and attributes, and
//! organic-subset atoms recompute implicit hydrogens from the new graph, as
//! RDKit's unsanitized results do. Products are not sanitized.
//!
//! The `*_with_chirality` variants take RDKit's `useChirality` flag: a
//! molecule query then also compares the stereo RDKit keeps after
//! `MolFromSmiles` perception ([`rdkit_mol_stereo`]), and a SMARTS query
//! enforces its `@`/`@@` and `/`/`\\` primitives.

use chematic_core::{AtomIdx, BondOrder, Chirality, Molecule};
use chematic_smarts::{MatchConfig, MolMatchOptions, MolStereo, QueryMolecule};

/// The stereo declarations RDKit's `useChirality` compares for `mol`: the
/// tetrahedral tags and E/Z double bonds RDKit's legacy stereo perception
/// (`MolFromSmiles`) keeps. Where that port cannot model `mol`, every stored
/// declaration counts ([`MolStereo::declared`]).
pub fn rdkit_mol_stereo(mol: &Molecule) -> MolStereo {
    let declared = MolStereo::declared(mol);
    match chematic_smiles::rdkit_legacy_stereo(mol) {
        Ok(legacy) if legacy.atom_tagged.len() == mol.atom_count() => MolStereo {
            atoms: declared
                .atoms
                .iter()
                .zip(&legacy.atom_tagged)
                .map(|(&a, &b)| a && b)
                .collect(),
            bonds: legacy.bond_stereo.iter().map(|&s| s >= 2).collect(),
        },
        _ => declared,
    }
}

/// [`rdkit_mol_stereo`] as a chiral match uses it. A molecule with no
/// tetrahedral tag and no E/Z marker counts nothing: RDKit's legacy
/// perception (which costs far more than a match) could only clear its
/// declarations, and a chiral check of a declared bond without E/Z markers
/// fails either way, so the match result is the same.
pub(crate) fn match_stereo(mol: &Molecule) -> MolStereo {
    let atoms: Vec<bool> = mol
        .atoms()
        .map(|(i, a)| a.chirality.is_tetrahedral() && !mol.is_allene_stereo(i))
        .collect();
    if !atoms.iter().any(|&a| a)
        && chematic_core::ez_markers::read_ez_facts(mol).is_none_or(|(facts, _)| facts.is_empty())
    {
        return MolStereo {
            atoms,
            bonds: vec![false; mol.bond_count()],
        };
    }
    // Memoized on the molecule: a target searched by many queries (or a
    // Python `Mol` reused across calls) runs the perception once.
    MolStereo::clone(&mol.derived(
        chematic_core::derived_cache::DerivedSlot::RdkitUseChiralityStereo,
        || rdkit_mol_stereo(mol),
    ))
}

/// Molecule-query matches with RDKit `useChirality` semantics: both
/// molecules' stereo is taken from [`rdkit_mol_stereo`].
pub fn substruct_matches_mol_with_chirality(
    target: &Molecule,
    query: &Molecule,
    options: MolMatchOptions,
    use_chirality: bool,
) -> Vec<Vec<usize>> {
    if !use_chirality {
        return chematic_smarts::substruct_matches_mol(target, query, options);
    }
    let query_stereo = match_stereo(query);
    if query_stereo.is_empty() {
        return chematic_smarts::substruct_matches_mol(target, query, options);
    }
    chematic_smarts::substruct_matches_with_query_chiral_lazy(
        target,
        &match_stereo,
        query,
        &query_stereo,
        &chematic_smarts::rdkit_query_from_molecule_shared(query),
        options,
    )
}

/// A substructure query: compiled SMARTS or a concrete molecule.
#[derive(Clone, Copy)]
pub enum SubstructQuery<'a> {
    /// SMARTS semantics against the target's perceived aromaticity.
    Smarts(&'a QueryMolecule),
    /// RDKit mol-as-query semantics (`Atom::Match` / `Bond::Match`).
    Molecule(&'a Molecule),
}

impl SubstructQuery<'_> {
    /// Number of query atoms.
    pub fn atom_count(&self) -> usize {
        match self {
            Self::Smarts(q) => q.atom_count(),
            Self::Molecule(m) => m.atom_count(),
        }
    }

    /// Degree (explicit neighbour count) of query atom `i`.
    fn degree(&self, i: usize) -> usize {
        match self {
            Self::Smarts(q) => q.adj[i].len(),
            Self::Molecule(m) => m.degree(AtomIdx(i as u32)),
        }
    }

    /// Unique matches in query-atom order (`m[i]` is the target atom of query atom `i`).
    pub fn matches(&self, target: &Molecule) -> Vec<Vec<usize>> {
        self.matches_with_chirality(target, false)
    }

    /// [`Self::matches`] with RDKit's `useChirality` flag.
    pub fn matches_with_chirality(
        &self,
        target: &Molecule,
        use_chirality: bool,
    ) -> Vec<Vec<usize>> {
        match self {
            Self::Molecule(q) => substruct_matches_mol_with_chirality(
                target,
                q,
                MolMatchOptions::default(),
                use_chirality,
            ),
            Self::Smarts(q) => {
                let n = q.atom_count();
                let config = MatchConfig {
                    use_chirality,
                    ..MatchConfig::ignoring_stereo()
                };
                chematic_smarts::find_matches_perceived(q, target, &config)
                    .into_iter()
                    .filter_map(|map| (0..n).map(|i| map.get(&i).map(|a| a.0 as usize)).collect())
                    .collect()
            }
        }
    }
}

/// Remove the flagged atoms from an owned molecule.
fn without_atoms(mut out: Molecule, remove: &[bool]) -> Molecule {
    out.remove_atoms_mask(remove);
    out
}

/// [`without_atoms`] for the deletion and replacement edits: an atom of
/// `source` that is left with fewer neighbours takes hydrogens in their place
/// where RDKit's products read that way. That is a stereocentre, which also
/// loses its tetrahedral mark, and a bracket atom with a full valence and no
/// hydrogen. A bracket atom that stated hydrogens keeps that count.
fn without_matched_atoms(out: Molecule, remove: &[bool], source: &Molecule) -> Molecule {
    let kept = remove.iter().enumerate().filter(|&(_, &r)| !r);
    let lost: Vec<AtomIdx> = kept
        .enumerate()
        .filter(|&(_, (old, _))| {
            old < source.atom_count() && {
                let i = AtomIdx(old as u32);
                let after = out.neighbors(i).filter(|(n, _)| !remove[n.0 as usize]);
                after.count() < source.degree(i) && takes_implicit_hydrogens(source, i)
            }
        })
        .map(|(new, _)| AtomIdx(new as u32))
        .collect();
    let mut out = without_atoms(out, remove);
    for i in lost {
        out.set_hydrogen_count(i, None);
        out.set_chirality(i, Chirality::None);
    }
    out
}

/// Whether `i`, a neutral organic-subset atom, is written without brackets
/// once a neighbour is gone.
fn takes_implicit_hydrogens(mol: &Molecule, i: AtomIdx) -> bool {
    let atom = mol.atom(i);
    let valence = match atom.element.atomic_number() {
        5 | 7 | 15 => 3,
        6 => 4,
        8 | 16 => 2,
        9 | 17 | 35 | 53 => 1,
        _ => return false,
    };
    if atom.aromatic || atom.charge != 0 || atom.isotope.is_some() {
        return false;
    }
    if atom.chirality != Chirality::None {
        return true;
    }
    let bonds = mol.neighbors(i).map(|(_, b)| match mol.bond(b).order {
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        _ => 1,
    });
    atom.hydrogen_count == Some(0) && bonds.sum::<u32>() >= valence
}

/// `Chem.DeleteSubstructs`: remove every atom of every unique match.
///
/// With `only_frags`, a match is removed only when it covers a whole
/// connected component. Without a match the result is a copy of `mol`.
pub fn delete_substructs(mol: &Molecule, query: SubstructQuery<'_>, only_frags: bool) -> Molecule {
    delete_substructs_with_chirality(mol, query, only_frags, false)
}

/// [`delete_substructs`] with RDKit's `useChirality` flag.
pub fn delete_substructs_with_chirality(
    mol: &Molecule,
    query: SubstructQuery<'_>,
    only_frags: bool,
    use_chirality: bool,
) -> Molecule {
    delete_substructs_changed(mol, query, only_frags, use_chirality).unwrap_or_else(|| mol.clone())
}

/// Return `None` when no atoms would be deleted.
#[doc(hidden)]
pub fn delete_substructs_changed(
    mol: &Molecule,
    query: SubstructQuery<'_>,
    only_frags: bool,
    use_chirality: bool,
) -> Option<Molecule> {
    let matches = query.matches_with_chirality(mol, use_chirality);
    if matches.is_empty() {
        return None;
    }
    let mut remove = vec![false; mol.atom_count()];
    if only_frags {
        let mut sorted: Vec<Vec<usize>> = matches
            .into_iter()
            .map(|mut m| {
                m.sort_unstable();
                m
            })
            .collect();
        sorted.sort();
        for (_, source) in mol.fragments_with_source_atoms() {
            let mut atoms: Vec<usize> = source.iter().map(|a| a.0 as usize).collect();
            atoms.sort_unstable();
            if sorted.binary_search(&atoms).is_ok() {
                for a in atoms {
                    remove[a] = true;
                }
            }
        }
    } else {
        for a in matches.into_iter().flatten() {
            remove[a] = true;
        }
    }
    if !remove.iter().any(|&remove| remove) {
        return None;
    }
    Some(without_matched_atoms(mol.clone(), &remove, mol))
}

/// Error from [`replace_substructs`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ReplaceSubstructsError(pub String);

impl std::fmt::Display for ReplaceSubstructsError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for ReplaceSubstructsError {}

/// `Chem.ReplaceSubstructs`: replace matches of `query` with `replacement`.
///
/// For each unique match, `replacement` is appended after the source atoms,
/// every bond from the match's first atom (query atom 0) to an unmatched atom
/// is re-created from the replacement's `connection_point` atom with the same
/// bond order, and the matched atoms are removed; one product per match. As
/// in RDKit, outside bonds of the other matched atoms are dropped, so a
/// multi-attachment match leaves those substituents as separate fragments.
/// With `replace_all`, every match receives its own copy of `replacement` in
/// a single product. Without a match the result is a single copy of `mol`.
///
/// A stereocentre bonded to a replaced atom keeps its configuration: the
/// replacement anchor takes the removed atom's place in its neighbour frame.
/// RDKit instead keeps the tag with the new bond appended to the neighbour
/// list, which inverts the configuration whenever that changes the parity.
pub fn replace_substructs(
    mol: &Molecule,
    query: SubstructQuery<'_>,
    replacement: &Molecule,
    replace_all: bool,
    connection_point: usize,
) -> Result<Vec<Molecule>, ReplaceSubstructsError> {
    replace_substructs_with_chirality(
        mol,
        query,
        replacement,
        replace_all,
        connection_point,
        false,
    )
}

/// [`replace_substructs`] with RDKit's `useChirality` flag.
pub fn replace_substructs_with_chirality(
    mol: &Molecule,
    query: SubstructQuery<'_>,
    replacement: &Molecule,
    replace_all: bool,
    connection_point: usize,
    use_chirality: bool,
) -> Result<Vec<Molecule>, ReplaceSubstructsError> {
    Ok(replace_substructs_changed(
        mol,
        query,
        replacement,
        replace_all,
        connection_point,
        use_chirality,
    )?
    .unwrap_or_else(|| vec![mol.clone()]))
}

/// Replace matching substructures, returning `None` when the query has no matches.
/// The returned products have the same ordering as [`replace_substructs_with_chirality`].
pub fn replace_substructs_changed(
    mol: &Molecule,
    query: SubstructQuery<'_>,
    replacement: &Molecule,
    replace_all: bool,
    connection_point: usize,
    use_chirality: bool,
) -> Result<Option<Vec<Molecule>>, ReplaceSubstructsError> {
    if connection_point >= replacement.atom_count() {
        return Err(ReplaceSubstructsError(
            "replacement connection point is out of range".into(),
        ));
    }
    let matches = query.matches_with_chirality(mol, use_chirality);
    if matches.is_empty() {
        return Ok(None);
    }
    if replace_all {
        let mut out = mol.clone();
        let mut remove = vec![false; mol.atom_count()];
        for m in &matches {
            attach_replacement(&mut out, mol, m, &remove, replacement, connection_point);
            for &a in m {
                remove[a] = true;
            }
        }
        // Atoms matched by any match are gone, including neighbours a later
        // match removed after an earlier one bonded a replacement to them.
        remove.resize(out.atom_count(), false);
        return Ok(Some(vec![without_matched_atoms(out, &remove, mol)]));
    }
    Ok(Some(
        matches
            .iter()
            .map(|m| {
                let mut out = mol.clone();
                attach_replacement(&mut out, mol, m, &[], replacement, connection_point);
                let mut remove = vec![false; out.atom_count()];
                for &a in m {
                    remove[a] = true;
                }
                without_matched_atoms(out, &remove, mol)
            })
            .collect(),
    ))
}

/// Append `replacement` to `out` and bond its connection point to every
/// neighbour of the first matched atom that is neither matched nor already
/// `removed`.
fn attach_replacement(
    out: &mut Molecule,
    mol: &Molecule,
    matched: &[usize],
    removed: &[bool],
    replacement: &Molecule,
    connection_point: usize,
) {
    let offset = out.atom_count() as u32;
    let shift = |a: AtomIdx| AtomIdx(a.0 + offset);
    for (_, atom) in replacement.atoms() {
        out.add_atom(atom.clone());
    }
    // The replacement's own stereo: neighbour frames and bond directions move
    // with it, renumbered.
    for (i, _) in replacement.atoms() {
        if let Some(order) = replacement.stereo_neighbor_order(i) {
            let order = order
                .iter()
                .map(|&v| {
                    if (v as usize) < replacement.atom_count() {
                        v + offset
                    } else {
                        v
                    }
                })
                .collect();
            out.set_stereo_neighbor_order(shift(i), order);
        }
    }
    for (i, bond) in replacement.bonds() {
        if let Ok(new) = out.add_bond(shift(bond.atom1), shift(bond.atom2), bond.order) {
            if let Some(direction) = replacement.bond_direction(i) {
                out.set_bond_direction(new, direction);
            }
            if let Some(end) = replacement.bond_direction_anchor(i) {
                out.set_bond_direction_anchor(new, shift(end));
            }
        }
    }
    let anchor = shift(AtomIdx(connection_point as u32));
    // RDKit re-attaches only the bonds of the match's first atom.
    if let Some(&a) = matched.first() {
        let old = AtomIdx(a as u32);
        for (nb, b) in mol.neighbors(old) {
            let n = nb.0 as usize;
            if matched.contains(&n) || removed.get(n).copied().unwrap_or(false) {
                continue;
            }
            if out.bond_between(anchor, nb).is_none() {
                // Keep the written order of the two ends: `/` and `\\` (and a
                // dative arrow) are read relative to it.
                let entry = mol.bond(b);
                let (from, to) = if entry.atom1 == old {
                    (anchor, nb)
                } else {
                    (nb, anchor)
                };
                if let Ok(new) = out.add_bond(from, to, entry.order) {
                    if let Some(direction) = mol.bond_direction(b) {
                        out.set_bond_direction(new, direction);
                    }
                    if let Some(end) = mol.bond_direction_anchor(b) {
                        out.set_bond_direction_anchor(new, if end == old { anchor } else { end });
                    }
                }
                keep_stereo_frame(out, nb, a as u32, anchor.0);
            }
        }
    }
}

/// Put the replacement anchor where the removed matched atom stood in a
/// stereocentre's neighbour frame, so the configuration is preserved.
fn keep_stereo_frame(out: &mut Molecule, centre: AtomIdx, old: u32, new: u32) {
    if out.atom(centre).chirality == chematic_core::Chirality::None {
        return;
    }
    if let Some(order) = out.stereo_neighbor_order(centre) {
        let order: Vec<u32> = order
            .iter()
            .map(|&v| if v == old { new } else { v })
            .collect();
        out.set_stereo_neighbor_order(centre, order);
    }
}

/// `Chem.ReplaceSidechains`: keep the first match of `core`, turning each
/// side-chain attachment into an isotope-labelled dummy atom.
///
/// Walking the match in query-atom order, a matched atom whose degree exceeds
/// its query atom's degree has its unmatched neighbours converted into dummy
/// atoms labelled `1, 2, ...` in visiting order (a neighbour reached twice
/// keeps the later label, as in RDKit). Dummies keep their formal charge;
/// core-dummy bonds become single and dummy-dummy bonds are dropped. All other unmatched atoms are removed.
/// Returns `None` when `core` does not match.
pub fn replace_sidechains(mol: &Molecule, core: SubstructQuery<'_>) -> Option<Molecule> {
    replace_sidechains_with_chirality(mol, core, false)
}

/// [`replace_sidechains`] with RDKit's `useChirality` flag.
pub fn replace_sidechains_with_chirality(
    mol: &Molecule,
    core: SubstructQuery<'_>,
    use_chirality: bool,
) -> Option<Molecule> {
    let matched = core
        .matches_with_chirality(mol, use_chirality)
        .into_iter()
        .next()?;
    let mut in_core = vec![false; mol.atom_count()];
    for &a in &matched {
        in_core[a] = true;
    }
    let mut out = mol.clone();
    let mut keep = in_core.clone();
    let mut dummies: u16 = 0;
    for (qi, &a) in matched.iter().enumerate() {
        let idx = AtomIdx(a as u32);
        if mol.degree(idx) <= core.degree(qi) {
            continue;
        }
        for (nb, _) in mol.neighbors(idx) {
            if in_core[nb.0 as usize] {
                continue;
            }
            dummies += 1;
            out.set_wildcard(nb);
            out.set_isotope(nb, Some(dummies));
            keep[nb.0 as usize] = true;
        }
    }
    // RDKit makes every bond between the core and a dummy single. A `/` or `\\`
    // bond already is one, and carries the E/Z of the core's double bond.
    let single: Vec<_> = out
        .bonds()
        .filter(|(_, b)| keep[b.atom1.0 as usize] && keep[b.atom2.0 as usize])
        .filter(|(_, b)| in_core[b.atom1.0 as usize] != in_core[b.atom2.0 as usize])
        .filter(|(_, b)| !matches!(b.order, BondOrder::Up | BondOrder::Down))
        .map(|(i, _)| i)
        .collect();
    for bond in single {
        out.set_bond_order(bond, BondOrder::Single);
    }
    // Dummies attach only to the core: drop bonds between two dummies.
    let mut between_dummies: Vec<_> = out
        .bonds()
        .filter(|(_, b)| {
            let (a, c) = (b.atom1.0 as usize, b.atom2.0 as usize);
            keep[a] && keep[c] && !in_core[a] && !in_core[c]
        })
        .map(|(i, _)| i)
        .collect();
    between_dummies.sort_unstable_by(|a, b| b.cmp(a));
    for bond in between_dummies {
        out.remove_bond(bond);
    }
    let remove: Vec<bool> = keep.iter().map(|&k| !k).collect();
    Some(without_atoms(out, &remove))
}

#[cfg(test)]
#[path = "substruct_edit_tests.rs"]
mod tests;
