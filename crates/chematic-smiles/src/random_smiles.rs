use crate::writer::write;
use chematic_core::{
    AtomIdx, Molecule, MoleculeBuilder, STEREO_H_SENTINEL, STEREO_VACANT_SENTINEL, StereoGroup,
};
use std::collections::HashSet;

/// Generate a single random SMILES from a molecule using the given seed.
/// Atoms are permuted based on a simple xorshift64 RNG.
///
/// # Example
/// ```ignore
/// let mol = parse("CC(C)O")?;
/// let smiles = random_smiles(&mol, 42);
/// assert!(!smiles.is_empty());
/// ```
pub fn random_smiles(mol: &Molecule, seed: u64) -> String {
    let permutation = generate_permutation(mol.atom_count(), seed);
    let permuted = apply_permutation(mol, &permutation);
    write(&permuted)
}

/// Generate `count` unique random SMILES from a molecule using sequential seeds.
/// Each seed increments from the base seed. Returns up to `count` unique SMILES.
///
/// # Example
/// ```ignore
/// let mol = parse("CC(C)O")?;
/// let variants = random_smiles_vect(&mol, 5, 42);
/// assert!(variants.len() <= 5);
/// // All elements should be unique
/// ```
pub fn random_smiles_vect(mol: &Molecule, count: usize, seed: u64) -> Vec<String> {
    let mut seen = HashSet::new();
    let mut result = Vec::new();
    let max_attempts = count.saturating_mul(3).max(10);

    for attempt in 0..max_attempts {
        if result.len() >= count {
            break;
        }
        let smiles = random_smiles(mol, seed.wrapping_add(attempt as u64));
        if seen.insert(smiles.clone()) {
            result.push(smiles);
        }
    }
    result
}

/// Xorshift64 pseudo-random number generator.
struct Xorshift64 {
    state: u64,
}

impl Xorshift64 {
    fn new(seed: u64) -> Self {
        let state = if seed == 0 { 1 } else { seed };
        Xorshift64 { state }
    }

    fn next(&mut self) -> u64 {
        let mut x = self.state;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.state = x;
        x
    }

    fn range(&mut self, max: usize) -> usize {
        if max == 0 {
            0
        } else {
            (self.next() as usize) % max
        }
    }
}

/// Generate a random permutation of atom indices [0..n).
fn generate_permutation(n: usize, seed: u64) -> Vec<usize> {
    let mut rng = Xorshift64::new(seed);
    let mut perm: Vec<usize> = (0..n).collect();

    // Fisher-Yates shuffle
    for i in (1..n).rev() {
        let j = rng.range(i + 1);
        perm.swap(i, j);
    }
    perm
}

/// Apply an atom permutation to a molecule, returning a new molecule with atoms reordered.
fn apply_permutation(mol: &Molecule, permutation: &[usize]) -> Molecule {
    let mut builder = MoleculeBuilder::new();

    // Add atoms in permuted order
    for &old_idx in permutation {
        let atom = mol.atom(AtomIdx(old_idx as u32));
        builder.add_atom(atom.clone());
    }

    // Create old_to_new mapping
    let mut old_to_new = vec![0usize; mol.atom_count()];
    for (new_idx, &old_idx) in permutation.iter().enumerate() {
        old_to_new[old_idx] = new_idx;
    }

    // Add bonds with remapped indices
    let new_atom = |old: AtomIdx| AtomIdx(old_to_new[old.0 as usize] as u32);
    let mut bond_map = std::collections::HashMap::new();
    for (old_bidx, bond_entry) in mol.bonds() {
        let new_a = new_atom(bond_entry.atom1);
        let new_b = new_atom(bond_entry.atom2);
        // Stereo side tables follow the atoms: E/Z bond directions, and the
        // tetrahedral neighbour order a stored `@`/`@@` is relative to.
        // Without them the writer emitted the raw tag against the permuted
        // order and could invert a stereocentre.
        if let Ok(new_bidx) = builder.add_bond(new_a, new_b, bond_entry.order) {
            bond_map.insert(old_bidx, new_bidx);
            if let Some((label, occurrence, begins_at_open)) =
                mol.smiles_ring_closure_metadata(old_bidx)
            {
                builder.set_smiles_ring_closure(new_bidx, label, occurrence);
                if let Some(begins_at_open) = begins_at_open {
                    builder.set_smiles_ring_closure_begins_at_open(new_bidx, begins_at_open);
                }
            }
            if let Some(direction) = mol.bond_direction(old_bidx) {
                builder.set_bond_direction(new_bidx, direction);
            }
            if let Some(anchor) = mol.bond_direction_anchor(old_bidx) {
                builder.set_bond_direction_anchor(new_bidx, new_atom(anchor));
            }
            if mol.bond_stereo_is_unspecified(old_bidx) {
                builder.set_bond_stereo_unspecified(new_bidx);
            }
        }
    }
    for (old_idx, _) in mol.atoms() {
        if let Some(order) = mol.stereo_neighbor_order(old_idx) {
            let remapped = order
                .iter()
                .map(|&v| {
                    if matches!(v, STEREO_H_SENTINEL | STEREO_VACANT_SENTINEL) {
                        v
                    } else {
                        old_to_new[v as usize] as u32
                    }
                })
                .collect();
            builder.set_stereo_neighbor_order(new_atom(old_idx), remapped);
        }
    }
    let mut permuted = builder.build();
    if !mol.stereo_groups().is_empty() {
        permuted.set_stereo_groups_with_bonds(
            mol.stereo_groups()
                .iter()
                .enumerate()
                .map(|(group_index, g)| {
                    (
                        StereoGroup::new(
                            g.kind.clone(),
                            g.atom_indices.iter().map(|&a| new_atom(a)).collect(),
                        ),
                        mol.stereo_group_bond_indices(group_index)
                            .unwrap_or_default()
                            .iter()
                            .filter_map(|bond| bond_map.get(bond).copied())
                            .collect(),
                    )
                })
                .collect(),
        );
    }
    permuted
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parse;
    use chematic_core::{BondIdx, BondOrder, StereoGroupKind};

    #[test]
    fn permutation_preserves_unspecified_double_bond_stereo() {
        let mut mol = parse("F/C=C/F").unwrap();
        let double = mol
            .bonds()
            .find(|(_, b)| b.order == BondOrder::Double)
            .unwrap()
            .0;
        mol.set_bond_stereo_unspecified(double);

        let permuted = apply_permutation(&mol, &[3, 2, 1, 0]);
        assert!(permuted.bond_stereo_is_unspecified(double));
        for seed in 0..16 {
            let output = random_smiles(&mol, seed);
            assert!(!output.contains(['/', '\\']), "seed {seed}: {output}");
        }
    }

    #[test]
    fn random_smiles_keep_stereo() {
        // Before the side tables were remapped, about 40% of the stereo
        // rows of the exposed 10k corpus came back inverted or lost.
        for input in [
            "CN1CCC[C@H]1CN1CCN(Cc2ccncc2)CC1",
            "N[C@@H](C)C(=O)O",
            "C[C@]12CC[C@H]3[C@@H](CC=C4C[C@@H](O)CC[C@]34C)[C@@H]1CC[C@@H]2O",
            "F/C=C/C=C\\Cl",
        ] {
            let mol = parse(input).unwrap();
            let want = crate::canonical_smiles(&mol);
            for seed in 0..16 {
                let out = random_smiles(&mol, seed);
                assert_eq!(
                    crate::canonical_smiles(&parse(&out).unwrap()),
                    want,
                    "{input} seed {seed}: {out}"
                );
            }
        }
    }

    #[test]
    fn test_random_smiles_single() {
        let mol = parse("CC").unwrap();
        let smiles = random_smiles(&mol, 42);
        assert!(!smiles.is_empty());
    }

    #[test]
    fn test_random_smiles_vect_generates_multiple() {
        let mol = parse("CCCC").unwrap();
        let variants = random_smiles_vect(&mol, 3, 42);
        assert!(!variants.is_empty());
        // All variants should be valid SMILES
        for s in &variants {
            assert!(!s.is_empty());
        }
    }

    #[test]
    fn test_random_smiles_vect_unique() {
        let mol = parse("CCCC").unwrap();
        let variants = random_smiles_vect(&mol, 10, 100);
        let set: HashSet<_> = variants.iter().cloned().collect();
        // Should have multiple unique variants (may not be exactly 10 due to permutation limits)
        assert!(set.len() > 1);
    }

    #[test]
    fn test_random_smiles_roundtrip() {
        let original_smiles = "CC(C)O";
        let mol = parse(original_smiles).unwrap();
        let random = random_smiles(&mol, 99);
        // Parse the random SMILES back — should parse successfully
        let mol2 = parse(&random);
        assert!(mol2.is_ok());
    }

    #[test]
    fn test_permutation_deterministic() {
        let mol = parse("CCCC").unwrap();
        let s1 = random_smiles(&mol, 77);
        let s2 = random_smiles(&mol, 77);
        assert_eq!(s1, s2);
    }

    #[test]
    fn test_permutation_different_seeds() {
        let mol = parse("CCCC").unwrap();
        let s1 = random_smiles(&mol, 1);
        let s2 = random_smiles(&mol, 2);
        // Different seeds should (likely) produce different SMILES
        // Note: For some molecules, permutations might produce identical SMILES
        // due to symmetry, so we just check they're both valid
        assert!(!s1.is_empty());
        assert!(!s2.is_empty());
    }

    #[test]
    fn rng_and_empty_permutation_have_defined_boundaries() {
        let mut rng = Xorshift64::new(0);
        assert_eq!(rng.range(0), 0);
        assert!(rng.next() != 0);
        assert!(generate_permutation(0, 7).is_empty());
    }

    #[test]
    fn permutation_remaps_bond_metadata_and_enhanced_stereo_groups() {
        let mut mol = parse("F/C=C/[C@H](Cl)Br").unwrap();
        let centre = mol
            .atoms()
            .find_map(|(idx, atom)| atom.chirality.is_tetrahedral().then_some(idx))
            .unwrap();
        let (stereo_bond, anchor) = mol
            .bonds()
            .next()
            .map(|(idx, bond)| (idx, bond.atom1))
            .unwrap();
        mol.set_bond_direction(stereo_bond, BondOrder::Up);
        mol.set_bond_direction_anchor(stereo_bond, anchor);
        mol.set_stereo_groups_with_bonds(vec![(
            StereoGroup::new(StereoGroupKind::And(7), vec![centre]),
            vec![stereo_bond],
        )]);

        let permutation: Vec<_> = (0..mol.atom_count()).rev().collect();
        let permuted = apply_permutation(&mol, &permutation);
        assert_eq!(permuted.stereo_groups().len(), 1);
        assert_eq!(permuted.stereo_groups()[0].kind, StereoGroupKind::And(7));
        assert_eq!(permuted.stereo_group_bond_indices(0).unwrap().len(), 1);
        assert!(permuted.bonds().any(|(idx, _)| {
            permuted.bond_direction(idx).is_some() && permuted.bond_direction_anchor(idx).is_some()
        }));
        assert!(
            permuted
                .atoms()
                .any(|(idx, _)| permuted.stereo_neighbor_order(idx).is_some())
        );
    }

    #[test]
    fn permutation_remaps_enhanced_stereo_atoms_and_bonds() {
        let mut mol = parse("F[C@](Cl)(Br)I").unwrap();
        mol.set_stereo_groups_with_bonds(vec![(
            StereoGroup::new(StereoGroupKind::And(7), vec![AtomIdx(1)]),
            vec![BondIdx(0)],
        )]);

        let permuted = apply_permutation(&mol, &[4, 3, 2, 1, 0]);
        assert_eq!(
            permuted.stereo_groups(),
            &[StereoGroup::new(StereoGroupKind::And(7), vec![AtomIdx(3)])]
        );
        assert_eq!(
            permuted.stereo_group_bond_indices(0),
            Some(&[BondIdx(0)][..])
        );
    }
}
