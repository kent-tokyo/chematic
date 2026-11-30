//! RDKit-compatible RMS pruning of an embedded conformer ensemble.
//!
//! This is the `pruneRmsThresh` step of RDKit's `EmbedMultipleConfs`
//! (`Code/GraphMol/DistGeomHelpers/Embedder.cpp`, RDKit 2026.09.2): after all
//! attempts are embedded, conformers are visited in candidate order and one
//! is kept only when its aligned RMS to every already-kept conformer is at
//! least the threshold. Nothing is embedded to replace a pruned conformer, so
//! fewer than `numConfs` conformers can be returned, as in RDKit.
//!
//! With `use_symmetry` (RDKit's ETKDGv3 default `useSymmetryForPruning`), the
//! RMS is the minimum over heavy-atom automorphisms of the hydrogen-stripped
//! molecule, with conjugated terminal O/N pairs symmetrized
//! (`symmetrizeConjugatedTerminalGroupsForPruning`) and at most 1000
//! automorphisms, as in RDKit. Without it, only heavy atoms are compared in
//! input order (`onlyHeavyAtomsForRMS`). A molecule with no heavy atom is
//! compared over all atoms.

use chematic_core::{AtomIdx, BondIdx, Molecule, MoleculeBuilder};
use chematic_smarts::{MatchConfig, find_matches_with_config};

use crate::align::align_coords;
use crate::conformer::molecule_self_query;

/// RDKit's `maxMatches` for the pruning self-match.
const MAX_SELF_MATCHES: usize = 1000;

fn stripped_hydrogen(mol: &Molecule, atom: AtomIdx) -> bool {
    let a = mol.atom(atom);
    a.element.atomic_number() == 1
        && a.isotope.is_none()
        && mol.degree(atom) == 1
        && mol
            .neighbors(atom)
            .all(|(nb, _)| mol.atom(nb).element.atomic_number() != 1)
}

/// Atom-index lists, in input numbering, that RDKit compares for pruning.
fn self_matches(mol: &Molecule, use_symmetry: bool) -> Vec<Vec<usize>> {
    let n = mol.atom_count();
    let kept: Vec<usize> = (0..n)
        .filter(|&i| !stripped_hydrogen(mol, AtomIdx(i as u32)))
        .collect();
    if kept.is_empty() {
        return vec![(0..n).collect()];
    }
    if !use_symmetry {
        let heavy: Vec<usize> = (0..n)
            .filter(|&i| mol.atom(AtomIdx(i as u32)).element.atomic_number() != 1)
            .collect();
        return vec![if heavy.is_empty() {
            (0..n).collect()
        } else {
            heavy
        }];
    }
    let mut new_index = vec![usize::MAX; n];
    let mut builder = MoleculeBuilder::new();
    for (k, &i) in kept.iter().enumerate() {
        new_index[i] = k;
        builder.add_atom(mol.atom(AtomIdx(i as u32)).clone());
    }
    for b in 0..mol.bond_count() {
        let bond = mol.bond(BondIdx(b as u32));
        let (x, y) = (
            new_index[bond.atom1.0 as usize],
            new_index[bond.atom2.0 as usize],
        );
        if x != usize::MAX && y != usize::MAX {
            builder
                .add_bond(AtomIdx(x as u32), AtomIdx(y as u32), bond.order)
                .expect("bonds of a valid molecule stay valid in a subgraph");
        }
    }
    let stripped = builder.build();
    let query = molecule_self_query(&stripped);
    let config = MatchConfig {
        uniquify: false,
        max_matches: Some(MAX_SELF_MATCHES),
        ..MatchConfig::default()
    };
    let matches = find_matches_with_config(&query, &stripped, &config);
    if matches.is_empty() {
        return vec![kept];
    }
    matches
        .iter()
        .map(|m| (0..kept.len()).map(|q| kept[m[&q].0 as usize]).collect())
        .collect()
}

fn points(conformer: &[[f64; 3]], atoms: &[usize]) -> Vec<[f64; 3]> {
    atoms.iter().map(|&i| conformer[i]).collect()
}

/// Indices of the conformers RDKit keeps for `pruneRmsThresh = threshold`.
///
/// `conformers` must hold one coordinate per atom of `mol` (the molecule the
/// conformers were embedded for, normally with explicit hydrogens). A
/// threshold that is not positive keeps every conformer, as in RDKit.
///
/// # Panics
///
/// Panics if a conformer does not have one coordinate per atom.
pub fn rdkit_prune_conformers_by_rms(
    mol: &Molecule,
    conformers: &[Vec<[f64; 3]>],
    threshold: f64,
    use_symmetry: bool,
) -> Vec<usize> {
    assert!(
        conformers.iter().all(|c| c.len() == mol.atom_count()),
        "each conformer must have one coordinate per atom"
    );
    // NaN keeps everything, like a non-positive threshold.
    if threshold.is_nan() || threshold <= 0.0 || conformers.is_empty() {
        return (0..conformers.len()).collect();
    }
    let matches = self_matches(mol, use_symmetry);
    let mut kept: Vec<usize> = Vec::new();
    for (index, conformer) in conformers.iter().enumerate() {
        let reference = points(conformer, &matches[0]);
        let far = matches.iter().all(|m| {
            kept.iter().all(|&k| {
                let probe = points(&conformers[k], m);
                align_coords(&reference, &probe).rmsd >= threshold
            })
        });
        if far {
            kept.push(index);
        }
    }
    kept
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mol(smiles: &str) -> Molecule {
        chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap())
    }

    fn rotate(c: &[[f64; 3]], angle: f64) -> Vec<[f64; 3]> {
        let (s, co) = angle.sin_cos();
        c.iter()
            .map(|p| [co * p[0] - s * p[1] + 3.0, s * p[0] + co * p[1], p[2] - 1.0])
            .collect()
    }

    #[test]
    fn rigid_copies_are_pruned_and_distinct_shapes_kept() {
        let m = mol("CCCC");
        let confs = crate::rdkit_embed::rdkit_embed_multiple_confs(
            &m,
            4,
            &crate::rdkit_embed::RdkitEmbedOptions::default(),
        )
        .unwrap();
        let mut with_copy = confs.clone();
        with_copy.push(rotate(&confs[0], 1.1));
        let kept = rdkit_prune_conformers_by_rms(&m, &with_copy, 0.01, true);
        assert!(!kept.contains(&(with_copy.len() - 1)));
        assert_eq!(kept[0], 0);
        assert_eq!(
            rdkit_prune_conformers_by_rms(&m, &with_copy, 0.0, true).len(),
            with_copy.len()
        );
        assert_eq!(
            rdkit_prune_conformers_by_rms(&m, &with_copy, 100.0, false),
            vec![0]
        );
        assert!(rdkit_prune_conformers_by_rms(&m, &[], 1.0, true).is_empty());
    }

    #[test]
    fn symmetric_relabelling_is_pruned_only_with_symmetry() {
        // Swapping the two methyl carbons of isobutane (atoms 0 and 2) is an
        // automorphism: identical shape under symmetry, distinct without.
        let m = mol("CC(C)C");
        let base = crate::rdkit_embed::rdkit_embed_molecule(&m, &Default::default()).unwrap();
        let mut swapped = base.clone();
        swapped.swap(0, 2);
        let confs = vec![base, swapped];
        assert_eq!(
            rdkit_prune_conformers_by_rms(&m, &confs, 0.05, true),
            vec![0]
        );
        assert_eq!(
            rdkit_prune_conformers_by_rms(&m, &confs, 0.05, false),
            vec![0, 1]
        );
    }

    #[test]
    fn hydrogen_only_molecule_compares_all_atoms() {
        let m = chematic_smiles::parse("[H][H]").unwrap();
        let confs = vec![
            vec![[0.0; 3], [0.74, 0.0, 0.0]],
            vec![[0.0; 3], [0.0, 0.74, 0.0]],
        ];
        assert_eq!(
            rdkit_prune_conformers_by_rms(&m, &confs, 0.1, true),
            vec![0]
        );
        assert_eq!(
            rdkit_prune_conformers_by_rms(&m, &confs, 0.1, false),
            vec![0]
        );
    }
}
