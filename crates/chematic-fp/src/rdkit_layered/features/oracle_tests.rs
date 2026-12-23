//! Previous implementation retained only as a seed/atom-membership oracle.
use super::*;
impl Prepared<'_> {
    fn frozen_hashes(&self, path: &[u32]) -> ([Option<u32>; NUM_LAYERS], Vec<usize>) {
        let (degrees, atoms, bond_nbrs) = frozen_path_info(self.mol, path);
        let mut layers: [Vec<u32>; NUM_LAYERS] = Default::default();
        for (i, &bidx) in path.iter().enumerate() {
            let bond = self.mol.bond(BondIdx(bidx));
            let a = bond.atom1.0;
            let b = bond.atom2.0;
            let d1 = degrees[&a];
            let d2 = degrees[&b];
            let n = bond_nbrs[i];
            layers[0].push(topology(d1, d2, n));
            let code = if is_bond_aromatic(self.mol, self.aromaticity.as_ref(), BondIdx(bidx)) {
                1
            } else {
                layer2_bond_type_code(bond.order)
            };
            layers[1].push(bond_type(d1, d2, n, code));
            layers[2].push(atom_type(
                self.anums[a as usize],
                self.anums[b as usize],
                d1,
                d2,
                n,
            ));
            if self.ring_info.bond_in_ring[bidx as usize] {
                layers[3].push(1);
            }
            layers[4].push(self.ring_info.bond_min_ring_size[bidx as usize] % 8);
            layers[5].push(aromaticity(
                self.atom_aromatic[a as usize],
                self.atom_aromatic[b as usize],
                n,
            ));
        }
        let mut seeds = [None; NUM_LAYERS];
        for (i, layer) in layers.iter_mut().enumerate() {
            if layer.is_empty() {
                continue;
            }
            layer.sort_unstable();
            layer.push(atoms.len() as u32);
            layer.push((i + 1) as u32);
            seeds[i] = Some(layer.iter().fold(0, |h, &v| hash_combine(h, v)));
        }
        (seeds, atoms)
    }
}
type FrozenPathInfo = (FxHashMap<u32, u32>, Vec<usize>, Vec<u32>);
fn frozen_path_info(mol: &Molecule, path: &[u32]) -> FrozenPathInfo {
    let mut degrees = FxHashMap::default();
    let mut atoms = std::collections::BTreeSet::new();
    for &idx in path {
        let b = mol.bond(BondIdx(idx));
        *degrees.entry(b.atom1.0).or_insert(0) += 1;
        *degrees.entry(b.atom2.0).or_insert(0) += 1;
        atoms.insert(b.atom1.0 as usize);
        atoms.insert(b.atom2.0 as usize);
    }
    let mut nbrs = vec![0; path.len()];
    for i in 0..path.len() {
        let a = mol.bond(BondIdx(path[i]));
        for j in i + 1..path.len() {
            let b = mol.bond(BondIdx(path[j]));
            if a.atom1 == b.atom1 || a.atom1 == b.atom2 || a.atom2 == b.atom1 || a.atom2 == b.atom2
            {
                nbrs[i] += 1;
                nbrs[j] += 1;
            }
        }
    }
    (degrees, atoms.into_iter().collect(), nbrs)
}

#[test]
fn inline_layer_storage_keeps_frozen_seeds_and_atom_membership() {
    let corpus = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
    ));
    let mut paths = 0;
    for text in corpus
        .lines()
        .take(256)
        .map(|s| s.split_whitespace().next().unwrap())
        .chain([
            "[2H]CC([3H])O",
            "C12C3C4C1C5C2C3C45",
            "c1ccccc#1",
            "C1=CC=CC=C1",
            "CC(C)(C)CCCCCCCCCCC",
        ])
    {
        let mol = chematic_smiles::parse_template(text).unwrap();
        let mut prepared = Prepared::new(&mol, false);
        for_each_subgraph(&mol, 9, |path| {
            let candidate = prepared.hashes(path);
            let expected = prepared.frozen_hashes(path);
            assert_eq!(candidate.seeds, expected.0, "{text} {path:?}");
            assert_eq!(candidate.atoms.as_slice(), expected.1, "{text} {path:?}");
            paths += 1;
        });
    }
    assert!(paths > 10000);
    // Configurable paths are not limited to the default seven bonds. Check
    // both inline buffers spilling without imposing a new size limit.
    let mol = chematic_smiles::parse_template("CCCCCCCCCCCCCCCCCCC").unwrap();
    let mut prepared = Prepared::new(&mol, false);
    let path: Vec<_> = (0..mol.bond_count() as u32).collect();
    let candidate = prepared.hashes(&path);
    let expected = prepared.frozen_hashes(&path);
    assert_eq!(candidate.seeds, expected.0);
    assert_eq!(candidate.atoms.as_slice(), expected.1);
}

#[test]
fn cyclic_paths_preserve_distinct_neighbor_counts() {
    let mol = chematic_smiles::parse("C1NO1").unwrap();
    let mut prepared = Prepared::new(&mol, false);
    for path in [[0, 1, 2].as_slice(), [0, 1].as_slice(), [0].as_slice()] {
        let candidate = prepared.hashes(path);
        let expected = prepared.frozen_hashes(path);
        assert_eq!(candidate.seeds, expected.0);
        assert_eq!(candidate.atoms.as_slice(), expected.1);
    }
}

#[test]
fn pairwise_neighbor_counts_match_the_oracle_and_endpoint_degrees() {
    for text in ["CC(C)(C)C", "C1NO1", "C12C3C4C1C5C2C3C45", "CCOc1ccccc1"] {
        let mol = chematic_smiles::parse(text).unwrap();
        for_each_subgraph(&mol, 5, |path| {
            let counts = count_neighbors_pairwise(&mol, path);
            let (degrees, _, expected) = frozen_path_info(&mol, path);
            assert_eq!(counts.as_slice(), expected, "{text} {path:?}");
            // Without self-bonds the degree shortcut gives the same count.
            for (&bond, &count) in path.iter().zip(&counts) {
                let bond = mol.bond(BondIdx(bond));
                let shortcut = degrees[&bond.atom1.0] + degrees[&bond.atom2.0] - 2;
                assert_eq!(count, shortcut, "{text} {path:?}");
            }
        });
    }
}
