//! MHFP (MinHash Fingerprint) — Circular SMILES MinHash
//!
//! Implements the MinHash algorithm (Lowe & Sayle 2013) using canonical
//! circular SMILES strings as shingles — the true Lowe & Sayle approach:
//! 1. For each (center_atom, radius=0..r), extract the induced subgraph
//!    and generate its canonical SMILES string.
//! 2. Hash the SMILES string with FNV-1a to produce a u64 shingle.
//! 3. MinHash over the set of u64 shingle hashes.
//! 4. Tanimoto similarity ≈ Jaccard(A, B) via MinHash theory.
//!
//! This replaces the v0.1.111 Morgan-invariant approach with proper circular
//! SMILES, closing the ±5% accuracy gap vs RDKit's MHFP implementation.

use chematic_core::{AtomIdx, BondOrder, Molecule, MoleculeBuilder};
use chematic_perception::with_perceived_aromaticity;
use rustc_hash::{FxHashMap, FxHashSet};

use crate::ecfp::fnv1a as fnv1a_hash;

/// Configuration for MinHash fingerprint generation.
#[derive(Clone, Debug)]
pub struct MhfpConfig {
    /// Number of hash functions (lanes) for MinHash
    pub num_hashes: usize,
    /// Seed offset for hash functions
    pub seed: u64,
    /// SMILES-based circular subgraph radius (default 2 = ECFP4 equivalent)
    pub radius: u32,
}

impl Default for MhfpConfig {
    fn default() -> Self {
        MhfpConfig {
            num_hashes: 128,
            seed: 0,
            radius: 2,
        }
    }
}

/// MinHash fingerprint for approximate similarity searching.
#[derive(Clone, Debug)]
pub struct MhfpFingerprint {
    /// Hash values (one per hash function / lane)
    pub hashes: Vec<u64>,
    /// Number of hash functions used
    pub num_hashes: usize,
}

impl MhfpFingerprint {
    /// Calculate Tanimoto-like similarity between MinHash fingerprints.
    ///
    /// Uses the Jaccard index approximation from MinHash theory:
    /// Jaccard(A, B) ≈ (agreements / total_hashes)
    pub fn tanimoto(&self, other: &MhfpFingerprint) -> f64 {
        if self.num_hashes == 0 {
            return 1.0;
        }

        let agreements = self
            .hashes
            .iter()
            .zip(other.hashes.iter())
            .filter(|(h1, h2)| h1 == h2)
            .count();

        agreements as f64 / self.num_hashes as f64
    }
}

/// The stored hydrogen count of atom `idx`, or `None` for a bracket atom
/// that could have been written without brackets (`[CH3]`, `[OH]`, `[cH]`
/// for `C`, `O`, `c`: neutral organic-subset atom, no isotope or atom map, hydrogen count equal to what valence inference gives).
/// Fragments then recompute it the same way whichever spelling the input
/// used; atoms that need their brackets keep the stored count.
fn shingle_hydrogen_count(mol: &Molecule, idx: AtomIdx) -> Option<u8> {
    let atom = mol.atom(idx);
    match atom.hydrogen_count {
        Some(h)
            if !atom.wildcard
                && atom.charge == 0
                && atom.isotope.is_none()
                && atom.atom_map.is_none()
                && atom.element.is_organic_subset()
                && h == chematic_core::valence::valence_inferred_hcount(mol, idx) =>
        {
            None
        }
        other => other,
    }
}

/// Extract the induced subgraph on `atom_set` as a new Molecule.
fn extract_subgraph(mol: &Molecule, atom_set: &[AtomIdx]) -> Molecule {
    let mut builder = MoleculeBuilder::new();
    let mut old_to_new: FxHashMap<AtomIdx, AtomIdx> =
        FxHashMap::with_capacity_and_hasher(atom_set.len(), Default::default());

    for &idx in atom_set {
        let mut atom = mol.atom(idx).clone();
        atom.hydrogen_count = shingle_hydrogen_count(mol, idx);
        // Shingles carry no stereo: `@`/`@@` and `/`/`\\` are relative to the
        // atom order, and a fragment may have lost the neighbours they refer to.
        atom.chirality = chematic_core::Chirality::None;
        atom.cip_code = None;
        let new_idx = builder.add_atom(atom);
        old_to_new.insert(idx, new_idx);
    }

    let mut bond_indices = Vec::new();
    for &atom in atom_set {
        for (neighbor, bond_idx) in mol.neighbors(atom) {
            if old_to_new.contains_key(&neighbor) {
                bond_indices.push(bond_idx);
            }
        }
    }
    bond_indices.sort_unstable_by_key(|idx| idx.0);
    bond_indices.dedup();
    for bond_idx in bond_indices {
        let bond = mol.bond(bond_idx);
        let n1 = old_to_new[&bond.atom1];
        let n2 = old_to_new[&bond.atom2];
        let order = match bond.order {
            BondOrder::Up | BondOrder::Down => BondOrder::Single,
            order => order,
        };
        let _ = builder.add_bond(n1, n2, order);
    }

    builder.build()
}

type FragmentAtomKey = (
    chematic_core::Element,
    Option<u16>,
    i8,
    Option<u8>,
    bool,
    bool,
    Option<u16>,
);
type FragmentKey = (
    Vec<FragmentAtomKey>,
    Vec<(AtomIdx, AtomIdx, chematic_core::BondOrder)>,
);
// A bounded per-thread cache shares fragment hashes across molecules without
// locking. Large fragments bypass it to bound retained memory.
thread_local! {
    static FRAGMENT_CACHE: std::cell::RefCell<FxHashMap<FragmentKey, u64>> =
        std::cell::RefCell::new(FxHashMap::default());
}

/// Compute all MHFP shingles for a molecule (one per center × radius level).
///
/// Uses incremental BFS expansion so each center atom's neighborhood is expanded
/// once (radius 0 → 1 → 2 → …) rather than re-running BFS from scratch for every
/// radius level.  For a 50-atom molecule at radius=2 this reduces BFS work from
/// 3×50 full traversals to 50 incremental expansions.
fn extract_fragment_hashes(mol: &Molecule, radius: u32) -> Vec<u64> {
    let mut hashes = Vec::with_capacity(mol.atom_count() * (radius as usize + 1));

    // The builder carries only atoms and bond endpoints/orders into each fragment.
    // Identical ordered fragments therefore have the same canonical SMILES.
    FRAGMENT_CACHE.with_borrow_mut(|fragment_cache| {
        for i in 0..mol.atom_count() {
            let center = AtomIdx(i as u32);
            let mut visited: FxHashSet<AtomIdx> = FxHashSet::default();
            let mut discovered: Vec<AtomIdx> = vec![center];
            visited.insert(center);
            let mut frontier_start = 0;

            // Emit shingle for the current atom set, then expand one shell at a time.
            for r in 0..=radius {
                let atoms: Vec<_> = discovered
                    .iter()
                    .map(|&index| {
                        let atom = mol.atom(index);
                        (
                            atom.element,
                            atom.isotope,
                            atom.charge,
                            shingle_hydrogen_count(mol, index),
                            atom.aromatic,
                            atom.wildcard,
                            atom.atom_map,
                        )
                    })
                    .collect();
                let mut positions = vec![None; mol.atom_count()];
                for (position, atom) in discovered.iter().enumerate() {
                    positions[atom.0 as usize] = Some(AtomIdx(position as u32));
                }
                let mut bond_indices = Vec::new();
                for &atom in &discovered {
                    for (neighbor, bond_idx) in mol.neighbors(atom) {
                        if positions[neighbor.0 as usize].is_some() {
                            bond_indices.push(bond_idx);
                        }
                    }
                }
                bond_indices.sort_unstable_by_key(|idx| idx.0);
                bond_indices.dedup();
                let bonds = bond_indices
                    .iter()
                    .map(|&index| {
                        let bond = mol.bond(index);
                        (
                            positions[bond.atom1.0 as usize].unwrap(),
                            positions[bond.atom2.0 as usize].unwrap(),
                            bond.order,
                        )
                    })
                    .collect();
                let key = (atoms, bonds);
                let hash = if let Some(&value) = fragment_cache.get(&key) {
                    value
                } else {
                    let subgraph = extract_subgraph(mol, &discovered);
                    let smiles = chematic_smiles::canonical_smiles(&subgraph);
                    let value = fnv1a_hash(smiles.as_bytes());
                    if subgraph.atom_count() <= 32 && key.1.len() <= 64 {
                        if fragment_cache.len() >= 8192 {
                            fragment_cache.clear();
                        }
                        fragment_cache.insert(key, value);
                    }
                    value
                };
                hashes.push(hash);

                if r < radius {
                    let frontier_end = discovered.len();
                    for j in frontier_start..frontier_end {
                        for (nb, _) in mol.neighbors(discovered[j]) {
                            if visited.insert(nb) {
                                discovered.push(nb);
                            }
                        }
                    }
                    frontier_start = frontier_end;
                }
            }
        }
    });
    hashes
}

/// Generate MinHash fingerprint from a molecule.
pub fn mhfp(mol: &Molecule) -> MhfpFingerprint {
    mhfp_with_config(mol, &MhfpConfig::default())
}

/// Generate MinHash fingerprint with custom configuration.
pub fn mhfp_with_config(mol: &Molecule, config: &MhfpConfig) -> MhfpFingerprint {
    let mol = &*with_perceived_aromaticity(mol);
    let mut shingles = extract_fragment_hashes(mol, config.radius);
    shingles.sort_unstable();
    shingles.dedup();

    if shingles.is_empty() {
        return MhfpFingerprint {
            hashes: vec![u64::MAX; config.num_hashes],
            num_hashes: config.num_hashes,
        };
    }

    // For each hash lane h, find min over all shingles of fnv1a(seed_h || shingle)
    let mut minhashes = vec![u64::MAX; config.num_hashes];
    for (h, slot) in minhashes.iter_mut().enumerate() {
        let seed = config.seed.wrapping_add(h as u64);
        let seed_hash = fnv1a_hash(&seed.to_le_bytes());
        for &shingle in &shingles {
            let mut v = seed_hash;
            for byte in shingle.to_le_bytes() {
                v ^= u64::from(byte);
                v = v.wrapping_mul(0x100000001b3);
            }
            if v < *slot {
                *slot = v;
            }
        }
    }

    MhfpFingerprint {
        hashes: minhashes,
        num_hashes: config.num_hashes,
    }
}

/// Convenience function for standard MHFP generation.
pub fn mhfp_128(mol: &Molecule) -> MhfpFingerprint {
    mhfp(mol)
}

/// Calculate Tanimoto-like similarity between two molecules using MHFP.
pub fn tanimoto_mhfp(mol1: &Molecule, mol2: &Molecule) -> f64 {
    mhfp(mol1).tanimoto(&mhfp(mol2))
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    #[test]
    fn atom_order_does_not_change_mhfp() {
        for (a, b) in [
            ("C[C@@H](c1ccco1)N1CCCC1", "c1ccoc1[C@@H](N1CCCC1)C"),
            ("C/C=C/CO", "OC/C=C/C"),
        ] {
            let x = mhfp(&parse(a).unwrap());
            let y = mhfp(&parse(b).unwrap());
            assert_eq!(x.hashes, y.hashes, "{a} vs {b}");
        }
    }

    #[test]
    fn explicit_hydrogen_spelling_does_not_change_mhfp() {
        for (a, b) in [
            ("CC(=O)O", "[CH3]C(=O)[OH]"),
            ("Oc1ccccc1", "[OH]c1[cH][cH][cH][cH][cH]1"),
            ("CCN", "[CH3][CH2][NH2]"),
        ] {
            let x = mhfp(&chematic_smiles::parse(a).unwrap());
            let y = mhfp(&chematic_smiles::parse(b).unwrap());
            assert_eq!(x.hashes, y.hashes, "{a} vs {b}");
        }
        // A hydrogen count valence inference would not give stays meaningful.
        let x = mhfp(&chematic_smiles::parse("C[CH2]").unwrap());
        let y = mhfp(&chematic_smiles::parse("CC").unwrap());
        assert_ne!(x.hashes, y.hashes);
    }

    #[test]
    fn cached_fragments_match_uncached_builder() {
        for text in [
            "CC(C)C",
            "c1ccccc1",
            "[13CH3:4][C@H](F)Cl",
            "[Na+].[O-]C=O",
            "C=C/C=C\\C",
            "C1CC1",
        ] {
            let mol = parse(text).unwrap();
            for radius in 0..=3 {
                let mut expected = Vec::new();
                for i in 0..mol.atom_count() {
                    let mut visited = FxHashSet::default();
                    let mut discovered = vec![AtomIdx(i as u32)];
                    visited.insert(discovered[0]);
                    let mut frontier = 0;
                    for level in 0..=radius {
                        let mut builder = MoleculeBuilder::new();
                        let mut old_to_new = FxHashMap::default();
                        for &atom in &discovered {
                            let mut copy = mol.atom(atom).clone();
                            copy.hydrogen_count = shingle_hydrogen_count(&mol, atom);
                            copy.chirality = chematic_core::Chirality::None;
                            copy.cip_code = None;
                            old_to_new.insert(atom, builder.add_atom(copy));
                        }
                        for (_, bond) in mol.bonds() {
                            if let (Some(&a), Some(&b)) =
                                (old_to_new.get(&bond.atom1), old_to_new.get(&bond.atom2))
                            {
                                let order = match bond.order {
                                    BondOrder::Up | BondOrder::Down => BondOrder::Single,
                                    order => order,
                                };
                                let _ = builder.add_bond(a, b, order);
                            }
                        }
                        let smiles = chematic_smiles::canonical_smiles(&builder.build());
                        expected.push(fnv1a_hash(smiles.as_bytes()));
                        if level < radius {
                            let end = discovered.len();
                            for j in frontier..end {
                                for (neighbor, _) in mol.neighbors(discovered[j]) {
                                    if visited.insert(neighbor) {
                                        discovered.push(neighbor);
                                    }
                                }
                            }
                            frontier = end;
                        }
                    }
                }
                assert_eq!(
                    extract_fragment_hashes(&mol, radius),
                    expected,
                    "{text}, radius {radius}"
                );
                assert_eq!(
                    extract_fragment_hashes(&mol, radius),
                    expected,
                    "cached {text}, radius {radius}"
                );
            }
        }
    }

    #[test]
    fn test_mhfp_consistency() {
        let mol = parse("CC").unwrap();
        let fp1 = mhfp(&mol);
        let fp2 = mhfp(&mol);
        assert_eq!(fp1.hashes, fp2.hashes);
        assert!((fp1.tanimoto(&fp2) - 1.0).abs() < 1e-6);
    }

    #[test]
    fn test_mhfp_different_molecules() {
        let mol1 = parse("CC").unwrap();
        let mol2 = parse("CCC").unwrap();
        let fp1 = mhfp(&mol1);
        let fp2 = mhfp(&mol2);
        let similarity = fp1.tanimoto(&fp2);
        assert!((0.0..=1.0).contains(&similarity));
    }

    #[test]
    fn test_mhfp_symmetry() {
        let mol1 = parse("CC").unwrap();
        let mol2 = parse("CCC").unwrap();
        let sim12 = tanimoto_mhfp(&mol1, &mol2);
        let sim21 = tanimoto_mhfp(&mol2, &mol1);
        assert!((sim12 - sim21).abs() < 1e-10);
    }

    #[test]
    fn test_mhfp_config() {
        let mol = parse("CC").unwrap();
        let config = MhfpConfig {
            num_hashes: 64,
            seed: 42,
            radius: 2,
        };
        let fp = mhfp_with_config(&mol, &config);
        assert_eq!(fp.num_hashes, 64);
    }

    #[test]
    fn test_fragment_hashes_count() {
        // For a 4-atom chain at radius=2, we should get 4 atoms × 3 radii = 12 hashes.
        let mol = parse("CCCC").unwrap();
        let hashes = extract_fragment_hashes(&mol, 2);
        assert_eq!(hashes.len(), 4 * 3, "expected 4 centers × 3 radius levels");
    }

    #[test]
    fn test_extract_fragment_hashes() {
        let mol = parse("CC").unwrap();
        let hashes = extract_fragment_hashes(&mol, 2);
        assert!(!hashes.is_empty());
    }

    /// Canonical test: the same molecule parsed from different SMILES orderings
    /// should produce the same fingerprint.
    #[test]
    fn test_mhfp_canonical_same_mol_different_parse() {
        // Ethanol: same molecule, two valid SMILES
        let mol1 = parse("CCO").unwrap();
        let mol2 = parse("OCC").unwrap();
        let fp1 = mhfp(&mol1);
        let fp2 = mhfp(&mol2);
        // With canonical SMILES shingles, identical topology → identical fingerprint
        assert!(
            (fp1.tanimoto(&fp2) - 1.0).abs() < 1e-6,
            "Same molecule with reversed SMILES should have Tanimoto=1.0, got {}",
            fp1.tanimoto(&fp2)
        );
    }

    /// Similar molecules should score higher than dissimilar ones.
    #[test]
    fn test_mhfp_similar_mols_higher_than_dissimilar() {
        let ethane = parse("CC").unwrap();
        let propane = parse("CCC").unwrap();
        let benzene = parse("c1ccccc1").unwrap();

        let sim_ec = tanimoto_mhfp(&ethane, &propane); // similar (aliphatic C chain)
        let sim_eb = tanimoto_mhfp(&ethane, &benzene); // dissimilar (aromatic vs aliphatic)

        assert!(
            sim_ec > sim_eb,
            "ethane~propane ({:.3}) should be > ethane~benzene ({:.3})",
            sim_ec,
            sim_eb
        );
    }

    /// H count in invariants: pyridine (no NH) vs pyrrole (has NH) should differ.
    #[test]
    fn test_mhfp_pyridine_vs_pyrrole() {
        let pyridine = parse("c1ccncc1").unwrap();
        let pyrrole = parse("c1cc[nH]c1").unwrap();
        let sim = tanimoto_mhfp(&pyridine, &pyrrole);
        // They share aromatic ring structure, but pyridine N has no H, pyrrole does
        // Should be similar but NOT identical
        assert!(
            sim < 1.0,
            "pyridine and pyrrole should NOT be identical (got sim={sim:.3})"
        );
    }

    /// H count distinguishes methylamine (NH2) from dimethylamine (NH)
    #[test]
    fn test_mhfp_amine_h_count() {
        let methylamine = parse("CN").unwrap(); // NH2
        let dimethylamine = parse("CNC").unwrap(); // NH
        let trimethylamine = parse("CN(C)C").unwrap(); // N (no H)
        let fp_m = mhfp(&methylamine);
        let fp_dm = mhfp(&dimethylamine);
        let fp_tm = mhfp(&trimethylamine);
        // All three should be distinct fingerprints
        assert!(fp_m.tanimoto(&fp_dm) < 1.0);
        assert!(fp_dm.tanimoto(&fp_tm) < 1.0);
    }

    /// Larger radius should produce finer-grained differentiation for larger molecules.
    #[test]
    fn test_mhfp_radius_effect() {
        let mol = parse("c1ccccc1CC").unwrap(); // toluene-like
        let fp_r1 = mhfp_with_config(
            &mol,
            &MhfpConfig {
                radius: 1,
                ..Default::default()
            },
        );
        let fp_r3 = mhfp_with_config(
            &mol,
            &MhfpConfig {
                radius: 3,
                ..Default::default()
            },
        );
        // Different radii → different fingerprints
        assert_ne!(fp_r1.hashes, fp_r3.hashes);
    }
}
