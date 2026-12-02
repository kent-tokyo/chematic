//! Shared feature hashing, retaining the existing six-layer bit contract.
use super::*;
use smallvec::SmallVec;

struct BondFacts {
    a: usize,
    b: usize,
    code: u32,
    ring: bool,
    ring_size: u32,
}

pub(super) struct Prepared<'a> {
    mol: &'a Molecule,
    aromaticity: Option<AromaticityModel>,
    anums: Vec<u32>,
    atom_aromatic: Vec<bool>,
    ring_info: RingInfo,
    path_degrees: Vec<u32>,
    has_self_bond: bool,
    bond_facts: Vec<BondFacts>,
}
pub(super) struct Hashes {
    pub seeds: [Option<u32>; NUM_LAYERS],
    pub atoms: SmallVec<[usize; 14]>,
}
impl<'a> Prepared<'a> {
    pub fn new(mol: &'a Molecule, trust_view: bool) -> Self {
        let has_literal_aromatic_bond =
            trust_view || mol.bonds().any(|(_, b)| b.order == BondOrder::Aromatic);
        let aromaticity = if has_literal_aromatic_bond {
            None
        } else {
            Some(assign_aromaticity_ex(mol, AromaticityAlgorithm::RdkitLike))
        };
        let anums = (0..mol.atom_count())
            .map(|i| crate::rdkit_atomic_num(mol, AtomIdx(i as u32)))
            .collect();
        let atom_aromatic = (0..mol.atom_count())
            .map(|i| is_atom_aromatic(mol, aromaticity.as_ref(), AtomIdx(i as u32)))
            .collect();
        let ring_info = compute_ring_info(mol);
        let bond_facts = mol
            .bonds()
            .map(|(idx, bond)| {
                let code = if is_bond_aromatic(mol, aromaticity.as_ref(), idx) {
                    1
                } else {
                    layer2_bond_type_code(bond.order)
                };
                BondFacts {
                    a: bond.atom1.0 as usize,
                    b: bond.atom2.0 as usize,
                    code,
                    ring: ring_info.bond_in_ring[idx.0 as usize],
                    ring_size: ring_info.bond_min_ring_size[idx.0 as usize] % 8,
                }
            })
            .collect();
        Self {
            mol,
            aromaticity,
            anums,
            atom_aromatic,
            ring_info,
            path_degrees: vec![0; mol.atom_count()],
            has_self_bond: mol.bonds().any(|(_, bond)| bond.atom1 == bond.atom2),
            bond_facts,
        }
    }
    pub fn hashes(&mut self, path: &[u32]) -> Hashes {
        self.hashes_impl::<true>(path)
    }

    pub fn hashes_unordered(&mut self, path: &[u32]) -> Hashes {
        self.hashes_impl::<false>(path)
    }

    fn hashes_impl<const SORT_ATOMS: bool>(&mut self, path: &[u32]) -> Hashes {
        let mut atoms: SmallVec<[usize; 14]> = SmallVec::new();
        for &bidx in path {
            let bond = &self.bond_facts[bidx as usize];
            for atom in [bond.a, bond.b] {
                let degree = &mut self.path_degrees[atom];
                if *degree == 0 {
                    atoms.push(atom);
                }
                *degree += 1;
            }
        }
        let loop_neighbors = self
            .has_self_bond
            .then(|| count_neighbors_pairwise(self.mol, path));
        if path.len() <= 7 {
            // Every feature code occupies fewer than 32 bits, so MAX sorts
            // after the actual codes and pads each fixed-size array.
            let mut layers = [[u32::MAX; 7]; NUM_LAYERS];
            let mut counts = [path.len(); NUM_LAYERS];
            counts[3] = 0;
            for (i, &bidx) in path.iter().enumerate() {
                let bond = &self.bond_facts[bidx as usize];
                let a = bond.a;
                let b = bond.b;
                let d1 = self.path_degrees[a];
                let d2 = self.path_degrees[b];
                let n = loop_neighbors.as_ref().map_or(d1 + d2 - 2, |v| v[i]);
                layers[0][i] = topology(d1, d2, n);
                let code = bond.code;
                layers[1][i] = bond_type(d1, d2, n, code);
                layers[2][i] = atom_type(self.anums[a], self.anums[b], d1, d2, n);
                if bond.ring {
                    layers[3][counts[3]] = 1;
                    counts[3] += 1;
                }
                layers[4][i] = bond.ring_size;
                layers[5][i] = aromaticity(self.atom_aromatic[a], self.atom_aromatic[b], n);
            }
            let mut seeds = [None; NUM_LAYERS];
            for i in 0..NUM_LAYERS {
                if counts[i] == 0 {
                    continue;
                }
                if i != 3 {
                    sort_seven(&mut layers[i]);
                }
                let values = &layers[i][..counts[i]];
                let mut hash = values.iter().fold(0, |h, &v| hash_combine(h, v));
                hash = hash_combine(hash, atoms.len() as u32);
                seeds[i] = Some(hash_combine(hash, (i + 1) as u32));
            }
            for &atom in &atoms {
                self.path_degrees[atom] = 0;
            }
            if SORT_ATOMS {
                atoms.sort_unstable();
            }
            return Hashes { seeds, atoms };
        }
        // Default paths have at most seven bonds; configured longer paths spill.
        let mut layers: [SmallVec<[u32; 9]>; NUM_LAYERS] = Default::default();
        for (i, &bidx) in path.iter().enumerate() {
            let bond = self.mol.bond(BondIdx(bidx));
            let a = bond.atom1.0 as usize;
            let b = bond.atom2.0 as usize;
            let d1 = self.path_degrees[a];
            let d2 = self.path_degrees[b];
            // With unique, non-loop bonds, the endpoint degrees count every
            // adjacent bond once, plus the current bond at both ends.
            let n = loop_neighbors
                .as_ref()
                .map_or(d1 + d2 - 2, |counts| counts[i]);
            layers[0].push(topology(d1, d2, n));
            let code = if is_bond_aromatic(self.mol, self.aromaticity.as_ref(), BondIdx(bidx)) {
                1
            } else {
                layer2_bond_type_code(bond.order)
            };
            layers[1].push(bond_type(d1, d2, n, code));
            layers[2].push(atom_type(self.anums[a], self.anums[b], d1, d2, n));
            if self.ring_info.bond_in_ring[bidx as usize] {
                layers[3].push(1);
            }
            layers[4].push(self.ring_info.bond_min_ring_size[bidx as usize] % 8);
            layers[5].push(aromaticity(self.atom_aromatic[a], self.atom_aromatic[b], n));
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
        for &atom in &atoms {
            self.path_degrees[atom] = 0;
        }
        if SORT_ATOMS {
            atoms.sort_unstable();
        }
        Hashes { seeds, atoms }
    }
}
// The legacy API accepts manually constructed self-bonds. Preserve the
// original count of distinct neighboring bonds for those paths.
fn count_neighbors_pairwise(mol: &Molecule, path: &[u32]) -> SmallVec<[u32; 7]> {
    let mut nbrs: SmallVec<[u32; 7]> = std::iter::repeat_n(0, path.len()).collect();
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
    nbrs
}
fn topology(mut a: u32, mut b: u32, n: u32) -> u32 {
    if a < b {
        std::mem::swap(&mut a, &mut b);
    }
    (n % 8) | ((a % 8) << 3) | ((b % 8) << 6)
}
fn bond_type(mut a: u32, mut b: u32, n: u32, code: u32) -> u32 {
    if a < b {
        std::mem::swap(&mut a, &mut b);
    }
    (code % 8) | ((n % 8) << 3) | ((a % 8) << 6) | ((b % 8) << 9)
}
fn atom_type(a: u32, b: u32, mut da: u32, mut db: u32, n: u32) -> u32 {
    let mut a = a % 128;
    let mut b = b % 128;
    if a < b || (a == b && da < db) {
        std::mem::swap(&mut a, &mut b);
        std::mem::swap(&mut da, &mut db);
    }
    a | (b << 7) | ((da % 8) << 14) | ((db % 8) << 17) | ((n % 8) << 20)
}
fn aromaticity(mut a: bool, mut b: bool, n: u32) -> u32 {
    if !a && b {
        std::mem::swap(&mut a, &mut b);
    }
    (a as u32) | ((b as u32) << 1) | ((n % 8) << 5)
}

#[cfg(test)]
mod oracle_tests;

#[inline]
fn sort_seven(values: &mut [u32; 7]) {
    for (a, b) in [
        (0, 6),
        (2, 3),
        (4, 5),
        (0, 2),
        (1, 4),
        (3, 6),
        (0, 1),
        (2, 5),
        (3, 4),
        (1, 2),
        (4, 6),
        (2, 3),
        (4, 5),
        (1, 2),
        (3, 4),
        (5, 6),
    ] {
        let x = values[a];
        let y = values[b];
        values[a] = x.min(y);
        values[b] = x.max(y);
    }
}

#[cfg(test)]
mod sorting_tests {
    use super::sort_seven;

    #[test]
    fn network_sorts_every_binary_input() {
        for bits in 0..128 {
            let mut values = std::array::from_fn(|i| (bits >> i) & 1);
            let mut expected = values;
            expected.sort_unstable();
            sort_seven(&mut values);
            assert_eq!(values, expected, "{bits}");
        }
    }
}
