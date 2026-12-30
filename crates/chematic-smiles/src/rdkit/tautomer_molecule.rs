//! RDKit's canonical tautomer as a molecule on the input's atoms.
use chematic_core::{AtomIdx, BondIdx, Chirality, STEREO_H_SENTINEL, StereoGroup, WildcardLabel};

use super::{Molecule, RdkitSmilesError, atropisomer, parse, pdb_read, sanitize, stereo, tautomer};

/// RDKit's canonical tautomer of `mol` (`TautomerEnumerator.Canonicalize`) as
/// a molecule with the atoms of `mol`, in the same order.
///
/// Hydrogens that `Chem.MolFromSmiles` merges into their neighbours
/// (`[H]O[H]`, a Mol block with all hydrogens) are merged here too. RDKit
/// itself writes impossible valences for a molecule that keeps them. Atom tags, wildcard labels,
/// enhanced stereo groups and atropisomers are carried over; a stereo group
/// loses the centres that the tautomer has lost.
///
/// `Err` where RDKit's sanitization rejects the molecule or the port cannot
/// represent it. [`super::rdkit_canonical_tautomer`] gives RDKit's SMILES.
///
/// ```
/// use chematic_smiles::{canonical_smiles, parse, rdkit_canonical_tautomer_molecule};
///
/// let mol = parse("Oc1ccccn1").unwrap();
/// let tautomer = rdkit_canonical_tautomer_molecule(&mol).unwrap();
/// assert_eq!(
///     canonical_smiles(&tautomer),
///     canonical_smiles(&parse("O=c1cccc[nH]1").unwrap())
/// );
/// ```
pub fn rdkit_canonical_tautomer_molecule(mol: &Molecule) -> Result<Molecule, RdkitSmilesError> {
    // Molfile readers store a CIP label next to the tag. The label does not
    // survive a proton shift, and the model reads the tag.
    let mut unlabelled = None;
    for (idx, atom) in mol.atoms() {
        if atom.cip_code.is_some() && atom.chirality != Chirality::None {
            unlabelled
                .get_or_insert_with(|| mol.clone())
                .set_cip_code(idx, None);
        }
    }
    let mol = unlabelled.as_ref().unwrap_or(mol);
    let mut model = parse::from_chematic(mol)?;
    let kept = sanitize::remove_hs(&mut model, true)?;
    stereo::legacy_stereo_perception(&mut model, true, true);
    atropisomer::tag_atropisomers(&mut model, mol, &kept);
    let (canonical, _) = tautomer::canonicalize(&model)?;
    let mut result = pdb_read::to_chematic(&canonical, true)?;
    let mut new_index = vec![None; mol.atom_count()];
    for (new, &old) in kept.iter().enumerate() {
        new_index[old] = Some(AtomIdx(new as u32));
    }
    carry_annotations(mol, &new_index, &mut result);
    Ok(result)
}

/// `new_index` is the atom of `result` for each atom of `source`.
fn carry_annotations(source: &Molecule, new_index: &[Option<AtomIdx>], result: &mut Molecule) {
    let mapped = |atom: AtomIdx| new_index[atom.0 as usize];
    let same_bond = |result: &Molecule, bond: BondIdx| {
        let entry = source.bond(bond);
        result
            .bond_between(mapped(entry.atom1)?, mapped(entry.atom2)?)
            .map(|(idx, _)| idx)
    };
    for i in 0..source.atom_count() {
        let old = AtomIdx(i as u32);
        let Some(atom) = mapped(old) else {
            continue;
        };
        if let Some(tag) = source.atom_tag(old) {
            result.set_tag(atom, Some(tag.get()));
        }
        match source.wildcard_label(old) {
            Some(WildcardLabel::RGroup(label)) => result.set_r_group(atom, label),
            Some(WildcardLabel::Generic(label)) => result.set_generic_label(atom, label),
            _ => {
                if let Some(label) = source.query_label(old) {
                    result.set_query_label(atom, label.clone());
                }
            }
        }
    }
    // A proton never moves through a non-tetrahedral centre. With vacant
    // sites its permutation number depends on where they are listed, so the
    // declaration of the input is kept as it is.
    for (old, entry) in source.atoms() {
        let Some(atom) = mapped(old) else {
            continue;
        };
        if entry.chirality.nontetrahedral().is_none()
            || result.atom(atom).chirality.nontetrahedral().is_none()
        {
            continue;
        }
        if let Some(order) = source.stereo_neighbor_order(old) {
            let order = order
                .iter()
                .map(|&site| match new_index.get(site as usize) {
                    Some(new) => new.map_or(STEREO_H_SENTINEL, |new| new.0),
                    None => site,
                })
                .collect();
            result.set_chirality(atom, entry.chirality);
            result.set_stereo_neighbor_order(atom, order);
        }
    }
    for (bond, atropisomer) in source.atropisomers() {
        if let Some(bond) = same_bond(result, bond) {
            result.set_atropisomer(bond, atropisomer);
        }
    }
    let groups = source
        .stereo_groups()
        .iter()
        .enumerate()
        .map(|(i, group)| {
            let atoms = group
                .atom_indices
                .iter()
                .filter_map(|&atom| mapped(atom))
                .filter(|&atom| result.atom(atom).chirality != Chirality::None)
                .collect();
            let bonds = source
                .stereo_group_bond_indices(i)
                .unwrap_or_default()
                .iter()
                .filter_map(|&bond| same_bond(result, bond))
                .collect::<Vec<_>>();
            (StereoGroup::new(group.kind.clone(), atoms), bonds)
        })
        .filter(|(group, bonds)| !group.atom_indices.is_empty() || !bonds.is_empty())
        .collect::<Vec<_>>();
    if !groups.is_empty() {
        result.set_stereo_groups_with_bonds(groups);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{canonical_smiles, parse, rdkit_canonical_tautomer, rdkit_smiles};

    #[test]
    fn hydrogen_atoms_do_not_change_the_tautomer() {
        for (written, plain) in [
            ("[H]Oc1ccccn1", "Oc1ccccn1"),
            ("[H]N([H])C([H])([H])C(=O)O[H]", "NCC(=O)O"),
            ("[H]C([H])([H])C(O[H])=C([H])[H]", "CC(O)=C"),
        ] {
            let tautomer = rdkit_canonical_tautomer_molecule(&parse(written).unwrap()).unwrap();
            assert_eq!(
                rdkit_smiles(&tautomer, &Default::default()).unwrap(),
                rdkit_canonical_tautomer(&parse(plain).unwrap()).unwrap(),
                "{written}"
            );
        }
    }

    #[test]
    fn non_tetrahedral_centres_stay_as_they_are() {
        for smiles in [
            "[S@OH6](Br)(F)(I)Cl",
            "[P@TB8](F)(Br)Cl",
            "C[Pt@SP2](F)(Cl)Br",
        ] {
            let mol = parse(smiles).unwrap();
            let tautomer = rdkit_canonical_tautomer_molecule(&mol).unwrap();
            assert_eq!(canonical_smiles(&tautomer), canonical_smiles(&mol));
        }
    }

    #[test]
    fn stereo_groups_and_tags_follow_their_atoms() {
        let mut mol = parse("[H]Oc1ccc([C@@H](F)Cl)cn1").unwrap();
        let centre = AtomIdx(6);
        mol.set_tag(centre, Some(7));
        mol.set_stereo_groups_with_bonds(vec![(
            StereoGroup::new(chematic_core::StereoGroupKind::And(1), vec![centre]),
            Vec::new(),
        )]);
        let tautomer = rdkit_canonical_tautomer_molecule(&mol).unwrap();
        assert_eq!(tautomer.atom_count(), mol.atom_count() - 1);
        assert_eq!(tautomer.atom_tag(AtomIdx(5)).map(|tag| tag.get()), Some(7));
        assert_eq!(tautomer.stereo_groups()[0].atom_indices, [AtomIdx(5)]);
        assert!(canonical_smiles(&tautomer).contains('@'));

        // The centre next to the carbonyl group loses its configuration.
        let mut ketone = parse("C[C@H](F)C(C)=O").unwrap();
        ketone.set_stereo_groups_with_bonds(vec![(
            StereoGroup::new(chematic_core::StereoGroupKind::And(1), vec![AtomIdx(1)]),
            Vec::new(),
        )]);
        let tautomer = rdkit_canonical_tautomer_molecule(&ketone).unwrap();
        assert!(tautomer.stereo_groups().is_empty());
    }
}
