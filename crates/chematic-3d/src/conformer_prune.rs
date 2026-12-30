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

use chematic_core::{AtomIdx, BondIdx, BondOrder, Molecule, MoleculeBuilder};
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
    // RDKit matches the sanitized molecule, so a ring written in Kekulé form
    // must still match its flipped image: use RDKit's aromatic bonds.
    let aromatic_pairs: std::collections::HashSet<(usize, usize)> =
        chematic_smiles::rdkit_mol_view(mol)
            .map(|view| {
                view.bonds
                    .iter()
                    .filter(|b| b.is_aromatic)
                    .map(|b| (b.begin.min(b.end), b.begin.max(b.end)))
                    .collect()
            })
            .unwrap_or_default();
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
            let (a, b) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
            let order = if aromatic_pairs.contains(&(a.min(b), a.max(b))) {
                BondOrder::Aromatic
            } else {
                bond.order
            };
            builder
                .add_bond(AtomIdx(x as u32), AtomIdx(y as u32), order)
                .expect("bonds of a valid molecule stay valid in a subgraph");
        }
    }
    let stripped = builder.build();
    let query = molecule_self_query(&stripped);
    let config = MatchConfig {
        uniquify: false,
        max_matches: Some(MAX_SELF_MATCHES),
        ..MatchConfig::ignoring_stereo()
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
    prune_with_limit(mol, conformers, threshold, use_symmetry, conformers.len())
}

pub(crate) fn prune_with_limit(
    mol: &Molecule,
    conformers: &[Vec<[f64; 3]>],
    threshold: f64,
    use_symmetry: bool,
    limit: usize,
) -> Vec<usize> {
    assert!(
        conformers.iter().all(|c| c.len() == mol.atom_count()),
        "each conformer must have one coordinate per atom"
    );
    // NaN keeps everything, like a non-positive threshold.
    if threshold.is_nan() || threshold <= 0.0 || conformers.is_empty() || limit == 0 {
        return (0..conformers.len().min(limit)).collect();
    }
    let matches = self_matches(mol, use_symmetry);
    let mut kept = Vec::new();
    append_distinct(
        &matches,
        conformers,
        0..conformers.len(),
        threshold,
        limit,
        &mut kept,
    );
    kept
}

fn append_distinct(
    matches: &[Vec<usize>],
    conformers: &[Vec<[f64; 3]>],
    candidates: impl Iterator<Item = usize>,
    threshold: f64,
    limit: usize,
    kept: &mut Vec<usize>,
) {
    for index in candidates {
        if kept.len() == limit {
            break;
        }
        if threshold <= 0.0 {
            kept.push(index);
            continue;
        }
        let reference = points(&conformers[index], &matches[0]);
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
}

/// Two-stage pruning with the original primary indices retained as a prefix.
/// Both thresholds must be finite and satisfy 0 <= fill <= primary.
pub(crate) fn prune_with_fill(
    mol: &Molecule,
    conformers: &[Vec<[f64; 3]>],
    primary: f64,
    fill: f64,
    use_symmetry: bool,
    limit: usize,
) -> (Vec<usize>, usize) {
    assert!(conformers.iter().all(|c| c.len() == mol.atom_count()));
    debug_assert!(primary.is_finite() && fill.is_finite() && 0.0 <= fill && fill <= primary);
    if limit == 0 || conformers.is_empty() {
        return (Vec::new(), 0);
    }
    if primary <= 0.0 {
        let kept: Vec<_> = (0..conformers.len().min(limit)).collect();
        let count = kept.len();
        return (kept, count);
    }
    let matches = self_matches(mol, use_symmetry);
    let mut kept = Vec::new();
    append_distinct(
        &matches,
        conformers,
        0..conformers.len(),
        primary,
        limit,
        &mut kept,
    );
    let count = kept.len();
    if count < limit && fill < primary {
        let mut is_primary = vec![false; conformers.len()];
        for &index in &kept {
            is_primary[index] = true;
        }
        append_distinct(
            &matches,
            conformers,
            (0..conformers.len()).filter(|&i| !is_primary[i]),
            fill,
            limit,
            &mut kept,
        );
    }
    (kept, count)
}

/// Index of the conformer whose Boltzmann-weighted neighbourhood is largest:
/// `score(i) = Σ_j exp(-(E_j - E_min) / kt)` over conformers `j` (including
/// `i`) within `radius` Å symmetry-aware heavy-atom RMSD of `i`. Ties go to
/// the lower energy, then the lower index. Neighbours whose weight is below
/// 1e-12 are skipped. Energies must be finite; `None` for an empty input.
pub(crate) fn boltzmann_basin_pick(
    mol: &Molecule,
    conformers: &[Vec<[f64; 3]>],
    energies: &[f64],
    kt: f64,
    radius: f64,
) -> Option<usize> {
    debug_assert_eq!(conformers.len(), energies.len());
    let lowest = energies.iter().copied().fold(f64::INFINITY, f64::min);
    if conformers.is_empty() || !lowest.is_finite() {
        return None;
    }
    let matches = self_matches(mol, true);
    let weights: Vec<f64> = energies
        .iter()
        .map(|e| (-(e - lowest) / kt).exp())
        .collect();
    let heavy: Vec<Vec<[f64; 3]>> = conformers.iter().map(|c| points(c, &matches[0])).collect();
    let near = |i: usize, j: usize| {
        i == j
            || matches.iter().any(|m| {
                let probe = points(&conformers[j], m);
                align_coords(&heavy[i], &probe).rmsd < radius
            })
    };
    let significant: Vec<usize> = (0..conformers.len())
        .filter(|&j| weights[j] > 1e-12)
        .collect();
    let mut best: Option<(f64, usize)> = None;
    for i in 0..conformers.len() {
        let score: f64 = significant
            .iter()
            .filter(|&&j| near(i, j))
            .map(|&j| weights[j])
            .sum();
        let better = match best {
            None => true,
            Some((s, b)) => {
                score > s || (score == s && energies[i].total_cmp(&energies[b]).is_lt())
            }
        };
        if better {
            best = Some((score, i));
        }
    }
    best.map(|(_, i)| i)
}

/// Position in `kept` of the conformer that stands for `target` after
/// pruning: `target` itself when it was kept, otherwise the first kept
/// conformer (in `kept` order) whose symmetry-aware heavy-atom RMS to `target`
/// is below `threshold`, which is the one that pruned it. `None` when no kept
/// conformer is that close (for example `target` fell beyond the size limit).
pub(crate) fn representative_of(
    mol: &Molecule,
    conformers: &[Vec<[f64; 3]>],
    kept: &[usize],
    target: usize,
    threshold: f64,
) -> Option<usize> {
    if let Some(pos) = kept.iter().position(|&k| k == target) {
        return Some(pos);
    }
    if threshold.is_nan() || threshold <= 0.0 {
        return None;
    }
    let matches = self_matches(mol, true);
    let reference = points(&conformers[target], &matches[0]);
    kept.iter().position(|&k| {
        matches.iter().any(|m| {
            let probe = points(&conformers[k], m);
            align_coords(&reference, &probe).rmsd < threshold
        })
    })
}

/// Invalid input to energy-ranked conformer selection.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum RankedPruneError {
    InvalidThreshold,
    InvalidMolecule,
    CountMismatch,
    InvalidEnergy,
    InvalidCoordinates,
}

impl std::fmt::Display for RankedPruneError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::InvalidThreshold => "RMS threshold must be finite and nonnegative",
            Self::InvalidMolecule => "nonempty conformers require a nonempty molecule",
            Self::CountMismatch => "one energy is required per conformer",
            Self::InvalidEnergy => "energies must be finite",
            Self::InvalidCoordinates => {
                "coordinates must match the molecule and be finite and in range"
            }
        })
    }
}
impl std::error::Error for RankedPruneError {}

/// Return input indices in increasing energy order, pruning each conformer
/// whose aligned RMS is strictly below `threshold` to an earlier retained
/// conformer, and keeping at most `limit`. Equal energies retain input order;
/// a zero threshold disables pruning. Symmetry uses the same capped mapping
/// as [`rdkit_prune_conformers_by_rms`].
///
/// The caller must supply comparable energies and check convergence and
/// stereochemistry before calling. This function does not optimize geometry,
/// infer conformer quality or guarantee symmetry mappings beyond the cap.
pub fn select_energy_ranked_diverse(
    mol: &Molecule,
    conformers: &[Vec<[f64; 3]>],
    energies: &[f64],
    limit: usize,
    threshold: f64,
    use_symmetry: bool,
) -> Result<Vec<usize>, RankedPruneError> {
    if !threshold.is_finite() || threshold < 0.0 {
        return Err(RankedPruneError::InvalidThreshold);
    }
    if conformers.len() != energies.len() {
        return Err(RankedPruneError::CountMismatch);
    }
    if !conformers.is_empty() && mol.atom_count() == 0 {
        return Err(RankedPruneError::InvalidMolecule);
    }
    if energies.iter().any(|energy| !energy.is_finite()) {
        return Err(RankedPruneError::InvalidEnergy);
    }
    if conformers.iter().any(|coords| {
        coords.len() != mol.atom_count()
            || coords.iter().flatten().any(|value| {
                !value.is_finite()
                    || value.abs() > crate::geometry_check::MAX_GEOMETRY_CHECK_COORDINATE
            })
    }) {
        return Err(RankedPruneError::InvalidCoordinates);
    }
    if limit == 0 || conformers.is_empty() {
        return Ok(Vec::new());
    }
    let mut order: Vec<_> = (0..energies.len()).collect();
    order.sort_by(|&a, &b| {
        if energies[a] == energies[b] {
            a.cmp(&b)
        } else {
            energies[a].total_cmp(&energies[b])
        }
    });
    let sorted: Vec<_> = order
        .iter()
        .map(|&index| conformers[index].clone())
        .collect();
    let kept = prune_with_limit(mol, &sorted, threshold, use_symmetry, limit);
    Ok(kept.into_iter().map(|index| order[index]).collect())
}

#[cfg(test)]
#[path = "conformer_prune_bench.rs"]
mod bench;

#[cfg(test)]
mod tests {
    use super::*;

    fn mol(smiles: &str) -> Molecule {
        chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap())
    }

    #[test]
    fn representative_is_the_kept_conformer_that_pruned_the_target() {
        let mh = mol("CCO");
        let n = mh.atom_count();
        let at = |dz: f64| -> Vec<[f64; 3]> {
            (0..n)
                .map(|i| {
                    [
                        i as f64 * 1.3,
                        (i % 2) as f64,
                        if i < 3 { i as f64 * dz } else { 0.0 },
                    ]
                })
                .collect()
        };
        // 0 and 2 are far apart; 1 sits next to 2.
        let coords = vec![at(3.0), at(0.01), at(0.0)];
        let kept = vec![0, 2];
        assert_eq!(representative_of(&mh, &coords, &kept, 2, 1.0), Some(1));
        assert_eq!(representative_of(&mh, &coords, &kept, 1, 1.0), Some(1));
        assert_eq!(representative_of(&mh, &coords, &[0], 1, 1.0), None);
        assert_eq!(representative_of(&mh, &coords, &kept, 1, 0.0), None);
    }

    #[test]
    fn two_stage_pruning_matches_independent_legacy_passes() {
        for smiles in ["CCCCO", "CC(C)(C)C", "c1ccccc1", "[H][H]"] {
            let molecule = mol(smiles);
            let count = molecule.atom_count();
            let mut conformers: Vec<Vec<[f64; 3]>> = (0..12)
                .map(|c| {
                    (0..count)
                        .map(|i| {
                            let x = (i * 17 + c * 7) as f64;
                            [(x * 0.17).sin(), (x * 0.11).cos(), (x * 0.07).sin()]
                        })
                        .collect()
                })
                .collect();
            conformers[2] = conformers[0].clone();
            for symmetric in [false, true] {
                for (primary, fill) in [(0.0, 0.0), (0.8, 0.0), (0.8, 0.3), (0.8, 0.8), (8.0, 0.4)]
                {
                    for limit in [0, 1, 4, 12, 20] {
                        let original =
                            prune_with_limit(&molecule, &conformers, primary, symmetric, limit);
                        let mut permutation = original.clone();
                        permutation.extend((0..conformers.len()).filter(|i| !original.contains(i)));
                        let reordered: Vec<_> =
                            permutation.iter().map(|&i| conformers[i].clone()).collect();
                        let legacy: Vec<_> =
                            prune_with_limit(&molecule, &reordered, fill, symmetric, limit)
                                .into_iter()
                                .map(|i| permutation[i])
                                .collect();
                        let (actual, primary_count) = prune_with_fill(
                            &molecule,
                            &conformers,
                            primary,
                            fill,
                            symmetric,
                            limit,
                        );
                        assert_eq!(
                            primary_count,
                            original.len(),
                            "{smiles} {primary} {fill} {limit}"
                        );
                        assert_eq!(actual, legacy, "{smiles} {primary} {fill} {limit}");
                    }
                }
            }
        }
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
    fn bounded_pruning_matches_prefix_of_full_pruning() {
        let m = mol("CCCOCC");
        let mut confs = crate::rdkit_embed::rdkit_embed_multiple_confs(
            &m,
            24,
            &crate::rdkit_embed::RdkitEmbedOptions::default(),
        )
        .unwrap();
        confs.push(rotate(&confs[0], 0.8));
        for symmetry in [false, true] {
            for threshold in [0.0, 0.1, 0.8, 100.0] {
                let full = rdkit_prune_conformers_by_rms(&m, &confs, threshold, symmetry);
                for limit in [0, 1, 2, 5, 10, 30] {
                    assert_eq!(
                        prune_with_limit(&m, &confs, threshold, symmetry, limit),
                        full.iter().copied().take(limit).collect::<Vec<_>>(),
                        "symmetry={symmetry}, threshold={threshold}, limit={limit}"
                    );
                }
            }
        }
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
        assert_eq!(
            select_energy_ranked_diverse(&m, &confs, &[1.0, 0.0], 2, 0.05, true).unwrap(),
            vec![1]
        );
        assert_eq!(
            select_energy_ranked_diverse(&m, &confs, &[1.0, 0.0], 2, 0.05, false).unwrap(),
            vec![1, 0]
        );
    }

    #[test]
    fn kekule_rings_are_symmetric_like_rdkit_sanitized_rings() {
        // RDKit aromatizes CC1=CC=CC=C1, so flipping the ring (ortho and meta
        // atoms swapped) is an automorphism even though the Kekulé bonds
        // swap single and double.
        for smiles in ["Cc1ccccc1", "CC1=CC=CC=C1"] {
            let m = mol(smiles);
            let base = crate::rdkit_embed::rdkit_embed_molecule(&m, &Default::default()).unwrap();
            let mut flipped = base.clone();
            flipped.swap(2, 6);
            flipped.swap(3, 5);
            let confs = vec![base, flipped];
            assert_eq!(
                rdkit_prune_conformers_by_rms(&m, &confs, 0.05, true),
                vec![0],
                "{smiles}"
            );
        }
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

    #[test]
    fn energy_ranked_pruning_preserves_input_identity_and_best() {
        let m = mol("CCCC");
        let base = crate::rdkit_embed::rdkit_embed_molecule(&m, &Default::default()).unwrap();
        let copy = rotate(&base, 1.1);
        let mut distinct = base.clone();
        distinct[0][0] += 4.0;
        let conformers = vec![base, copy, distinct];
        let energy = [3.0, -1.0, 0.0];
        assert_eq!(
            select_energy_ranked_diverse(&m, &conformers, &energy, 3, 0.01, true).unwrap(),
            vec![1, 2]
        );
        assert_eq!(
            select_energy_ranked_diverse(&m, &conformers, &energy, 1, 0.01, true).unwrap(),
            vec![1]
        );
        assert_eq!(
            select_energy_ranked_diverse(&m, &conformers, &energy, 3, 0.0, true).unwrap(),
            vec![1, 2, 0]
        );
        assert_eq!(
            select_energy_ranked_diverse(&m, &conformers, &[0.0, -0.0, 1.0], 3, 0.0, false)
                .unwrap(),
            vec![0, 1, 2]
        );
        assert!(
            select_energy_ranked_diverse(&m, &conformers, &energy, 0, 0.5, true)
                .unwrap()
                .is_empty()
        );
    }

    #[test]
    fn energy_ranked_pruning_rejects_bad_values_before_alignment() {
        let m = mol("CC");
        let base = crate::rdkit_embed::rdkit_embed_molecule(&m, &Default::default()).unwrap();
        let confs = vec![base.clone()];
        assert_eq!(
            select_energy_ranked_diverse(&m, &confs, &[], 1, 0.5, true),
            Err(RankedPruneError::CountMismatch)
        );
        assert_eq!(
            select_energy_ranked_diverse(&m, &confs, &[f64::NAN], 1, 0.5, true),
            Err(RankedPruneError::InvalidEnergy)
        );
        assert_eq!(
            select_energy_ranked_diverse(&m, &confs, &[0.0], 1, f64::INFINITY, true),
            Err(RankedPruneError::InvalidThreshold)
        );
        assert_eq!(
            select_energy_ranked_diverse(&m, &confs, &[0.0], 1, -0.1, true),
            Err(RankedPruneError::InvalidThreshold)
        );
        assert_eq!(
            select_energy_ranked_diverse(&m, &[vec![]], &[0.0], 1, 0.5, true),
            Err(RankedPruneError::InvalidCoordinates)
        );
        let mut bad = base;
        bad[0][0] = f64::NAN;
        assert_eq!(
            select_energy_ranked_diverse(&m, &[bad], &[0.0], 1, 0.5, true),
            Err(RankedPruneError::InvalidCoordinates)
        );
        let empty = MoleculeBuilder::new().build();
        assert_eq!(
            select_energy_ranked_diverse(&empty, &[vec![]], &[0.0], 1, 0.5, true),
            Err(RankedPruneError::InvalidMolecule)
        );
    }
}
