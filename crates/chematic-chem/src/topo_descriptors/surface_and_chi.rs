//! Labute ASA, outer-electron table and RDKit-compatible chi indices.

use super::*;

/// Covalent (Rb0) radius of an element (Å), from RDKit's ptable.GetRb0.
/// Returns 0.0 for unrecognized elements (they contribute no surface area).
/// Bond radii of the van der Waals volume estimate (unchanged; this
/// descriptor has no RDKit counterpart).
pub(super) fn vdw_volume_rb0(atomic_number: u8) -> f64 {
    match atomic_number {
        1 => 0.33,
        6 => 0.77,
        7 => 0.70,
        8 => 0.66,
        9 => 0.611,
        14 => 1.04,
        15 => 0.89,
        16 => 1.04,
        17 => 0.997,
        33 => 1.21,
        34 => 1.20,
        35 => 1.167,
        53 => 1.387,
        _ => 0.0,
    }
}

pub(super) fn rb0(atom: &chematic_core::Atom) -> f64 {
    // RDKit's getRb0; a dummy atom (atomic number 0) has none.
    if atom.wildcard {
        return 0.0;
    }
    crate::descriptors::RDKIT_RB0
        .get(atom.element.atomic_number() as usize - 1)
        .copied()
        .unwrap_or(0.0)
}

/// Bond-type scale factor used in the Labute formula (Å subtracted from Ri+Rj).
///
/// Shorter bonds (double, triple, aromatic) bring atoms closer, increasing
/// surface overlap.  Single bonds have scale 0 (spheres just touching, no overlap).
pub(super) fn bond_scale(order: BondOrder) -> f64 {
    // RDKit: aromatic bonds 0.1; otherwise by bond type for types < 4
    // (single 0, double 0.2, triple 0.3), nothing for any other type.
    // Aromaticity belongs to the bond type here. In particular, a dative
    // bond between two aromatic atoms remains dative in RDKit and must not
    // receive the 0.1 aromatic overlap adjustment.
    if order == BondOrder::Aromatic {
        return 0.1;
    }
    match order {
        BondOrder::Single | BondOrder::Up | BondOrder::Down => 0.0,
        BondOrder::Double => 0.2,
        BondOrder::Triple => 0.3,
        _ => 0.0,
    }
}

/// Per-atom Labute approximate surface area contributions (Å²) plus the
/// pooled implicit-hydrogen area term, computed together in one pass.
///
/// Implements: P. Labute, 2000, *J. Mol. Graph. Mod.* **18**, 464–477, matching
/// RDKit's `_CalcLabuteASAContribs`: implicit hydrogens are **not** counted
/// per atom. Instead each heavy atom contributes exactly once (regardless of
/// its actual implicit H count) to a single molecule-wide pooled hydrogen
/// term, which is excluded from the per-atom values (RDKit's `ats`) and only
/// added into the whole-molecule total ([`labute_asa`]). This is a faithful,
/// numerically-verified port of RDKit's behavior, not a simplification.
pub(super) fn labute_asa_core(mol: &Molecule, collect_per_atom: bool) -> (Vec<f64>, f64, f64) {
    // RDKit's getLabuteAtomContribs (MolSurf.cpp) with includeHs, operation
    // for operation; bond aromaticity as RDKit perceives it.
    let n = mol.atom_count();
    if n == 0 {
        return (Vec::new(), 0.0, 0.0);
    }
    let view = crate::descriptors::descriptor_aromaticity(mol);
    let view: &Molecule = &view;
    // Radius is read-only while overlap is write-heavy. Store them in two
    // contiguous slices backed by one allocation so the bond loop neither
    // loads an interleaved write field nor pays SmallVec's tagged indexing.
    // RDKit accumulation order remains unchanged.
    let mut atom_data = Vec::with_capacity(n * 2);
    atom_data.extend(mol.atoms().map(|(_, atom)| rb0(atom)));
    atom_data.resize(n * 2, 0.0);
    let (radii, overlap) = atom_data.split_at_mut(n);
    let mut accumulate_bond = |bidx| {
        let bond = view.bond(bidx);
        let i = bond.atom1.0 as usize;
        let j = bond.atom2.0 as usize;
        let (ri, rj) = (radii[i], radii[j]);
        let sum = ri + rj;
        let scale = bond_scale(bond.order);
        // Every positive RDKit Rb0 radius is at least 0.33 Å and the largest
        // bond adjustment is 0.3 Å. Therefore `sum - scale` is already
        // inside [|ri-rj|, sum] whenever both radii are present. Missing
        // radii clamp to `sum`. This is the same result as RDKit's two clamps
        // without three floating comparisons on every ordinary bond.
        let dij = if ri == 0.0 || rj == 0.0 {
            sum
        } else {
            sum - scale
        };
        overlap[i] += rj * rj - (ri - dij) * (ri - dij) / dij;
        overlap[j] += ri * ri - (rj - dij) * (rj - dij) / dij;
    };
    // Bonds in RDKit's numbering (ring closures last), without materializing
    // the complete order vector for every molecule.
    mol.for_each_bond_in_rdkit_order(&mut accumulate_bond);
    // One hydrogen per atom, pooled into a single term (as RDKit does).
    let rh = crate::descriptors::RDKIT_RB0[0];
    let mut h_contrib = 0.0f64;
    for i in 0..n {
        let ri = radii[i];
        // The hydrogen adjustment is zero, so the clamped distance is
        // exactly the radius sum, including the zero-radius fallback.
        let dij = ri + rh;
        overlap[i] += rh * rh - (ri - dij) * (ri - dij) / dij;
        h_contrib += ri * ri - (rh - dij) * (rh - dij) / dij;
    }
    let mut per_atom = if collect_per_atom {
        Vec::with_capacity(n)
    } else {
        Vec::new()
    };
    let mut total = 0.0;
    for i in 0..n {
        let ri = radii[i];
        let contribution = PI * ri * (4.0 * ri - overlap[i]);
        total += contribution;
        if collect_per_atom {
            per_atom.push(contribution);
        }
    }
    let h_pool_area = if h_contrib.abs() > 1e-4 {
        PI * rh * (4.0 * rh - h_contrib)
    } else {
        0.0
    };
    (per_atom, h_pool_area, total + h_pool_area)
}

pub(super) fn labute_asa_parts(mol: &Molecule) -> (Vec<f64>, f64) {
    let (per_atom, h_pool_area, _) = labute_asa_core(mol, true);
    (per_atom, h_pool_area)
}

/// Per-atom Labute approximate surface area contributions (Å²), excluding
/// the pooled implicit-hydrogen term (see [`labute_asa_parts`]). This is the
/// per-atom weight used by the VSA descriptor families
/// ([`crate::vsa`]), matching RDKit's `ats` output.
pub fn labute_asa_per_atom(mol: &Molecule) -> Vec<f64> {
    labute_asa_parts(mol).0
}

// ─── RDKit-exact path enumeration and valence connectivity ───────────────────

/// RDKit's `PeriodicTable::getNouterElecs`, indexed by atomic number - 1.
/// Generated with RDKit 2026.03.1.
pub(crate) const RDKIT_N_OUTER_ELECS: [u8; 118] = [
    1, 2, 1, 2, 3, 4, 5, 6, 7, 8, 1, 2, 3, 4, 5, 6, 7, 8, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 2, 3,
    4, 5, 6, 7, 8, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 2, 3, 4, 5, 6, 7, 8, 1, 2, 3, 4, 3, 4, 5, 6,
    7, 8, 9, 10, 11, 12, 13, 14, 15, 4, 5, 6, 7, 8, 9, 10, 11, 2, 3, 4, 5, 6, 7, 8, 1, 2, 3, 4, 3,
    4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2,
];

/// RDKit's `PeriodicTable::getNouterElecs(atomic_number)`; 0 for a dummy
/// atom (atomic number 0) or an atomic number above 118.
pub fn rdkit_n_outer_elecs(atomic_number: u8) -> u8 {
    match atomic_number {
        1..=118 => RDKIT_N_OUTER_ELECS[atomic_number as usize - 1],
        _ => 0,
    }
}

/// Longest path of [`for_each_rdkit_path`], in atoms.
const MAX_PATH_ATOMS: usize = 5;

/// RDKit's `findAllPathsOfLengthN(mol, n, use_bonds, useHs=false)`
/// (`Subgraphs.cpp`), in RDKit's order: atom paths grown one atom at a time
/// from every start atom (neighbours in ascending index), a ring may close
/// on the last step, and paths with the same bond set keep their first
/// occurrence. `visit` receives each path of `atoms` atoms (3 to
/// [`MAX_PATH_ATOMS`]), that is `atoms - 1` bonds.
/// Sums over these paths add in RDKit's order, so they are bit-identical.
pub(crate) fn for_each_rdkit_path(mol: &Molecule, atoms: usize, visit: &mut dyn FnMut(&[u32])) {
    debug_assert!((3..=MAX_PATH_ATOMS).contains(&atoms));
    let is_h = |i: usize| {
        let a = mol.atom(AtomIdx(i as u32));
        !a.wildcard && a.element.atomic_number() == 1
    };
    // Sorted neighbour lists stand in for RDKit's adjacency-matrix scan.
    let mut adj: Vec<Vec<u32>> = vec![Vec::new(); mol.atom_count()];
    for (_, bond) in mol.bonds() {
        let (a, b) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        if a == b || is_h(a) || is_h(b) {
            continue;
        }
        adj[a].push(b as u32);
        adj[b].push(a as u32);
    }
    for list in &mut adj {
        list.sort_unstable();
        list.dedup();
    }
    let mut walk = PathWalk {
        adj: &adj,
        atoms,
        path: [0; MAX_PATH_ATOMS],
        closed: FxHashSet::default(),
        visit,
    };
    for start in 0..adj.len() as u32 {
        walk.path[0] = start;
        walk.grow(1);
    }
}

/// The number of paths of [`for_each_rdkit_path`].
pub(super) fn rdkit_path_count(mol: &Molecule, atoms: usize) -> usize {
    let mut count = 0;
    for_each_rdkit_path(mol, atoms, &mut |_| count += 1);
    count
}

struct PathWalk<'a> {
    adj: &'a [Vec<u32>],
    atoms: usize,
    path: [u32; MAX_PATH_ATOMS],
    /// Bond sets (sorted atom pairs) of the ring-closing paths seen so far.
    closed: FxHashSet<[(u32, u32); MAX_PATH_ATOMS - 1]>,
    visit: &'a mut dyn FnMut(&[u32]),
}

impl PathWalk<'_> {
    /// Depth first, which visits complete paths in the same order as RDKit's
    /// level-by-level growth.
    fn grow(&mut self, len: usize) {
        let adj = self.adj;
        let end = self.path[len - 1];
        for &other in &adj[end as usize] {
            let closes = self.path[..len].contains(&other);
            if closes && (len != self.atoms - 1 || self.path[len - 2] == other) {
                continue;
            }
            self.path[len] = other;
            if len + 1 < self.atoms {
                self.grow(len + 1);
            } else if self.is_first(closes) {
                (self.visit)(&self.path[..self.atoms]);
            }
        }
    }

    /// Whether no earlier path had the same bonds. An open path only shares
    /// them with its own reverse, which starts at the other end.
    fn is_first(&mut self, closes: bool) -> bool {
        let path = &self.path[..self.atoms];
        if !closes {
            return path[0] < path[path.len() - 1];
        }
        let mut bonds = [(u32::MAX, u32::MAX); MAX_PATH_ATOMS - 1];
        for (slot, w) in bonds.iter_mut().zip(path.windows(2)) {
            *slot = (w[0].min(w[1]), w[0].max(w[1]));
        }
        bonds.sort_unstable();
        self.closed.insert(bonds)
    }
}

/// RDKit's `calcChiNv` / `calcChiNn` for `n` >= 2: products of the atoms'
/// `deltas` over the paths of `n` bonds.
pub(crate) fn rdkit_chi_paths(mol: &Molecule, deltas: &[f64], n: usize) -> f64 {
    let mut res = 0.0;
    for_each_rdkit_path(mol, n + 1, &mut |p| {
        let mut accum = 1.0;
        for &a in &p[..n] {
            accum *= deltas[a as usize];
        }
        // A closed ring path counts its first atom once (RDKit github #463).
        if p[n] != p[0] {
            accum *= deltas[p[n] as usize];
        }
        res += accum;
    });
    res
}

/// RDKit's Hall-Kier valence deltas (`hkDeltas`), already as `1/sqrt(δv)`
/// (0 where δv is 0): `nOuter - H` up to neon, otherwise
/// `(nOuter - H) / (Z - nOuter - 1)`; hydrogen and dummy atoms give 0.
pub(super) fn rdkit_hk_deltas(mol: &Molecule) -> Vec<f64> {
    mol.atoms()
        .map(|(idx, atom)| {
            let n = if atom.wildcard {
                0
            } else {
                atom.element.atomic_number() as i32
            };
            let d = if n <= 1 {
                0.0
            } else {
                let outer = RDKIT_N_OUTER_ELECS[n as usize - 1] as i32;
                // Match the unsigned outer-electron subtraction used by RDKit
                // when hydrogen count exceeds the outer-electron count.
                let num = (outer as u32).wrapping_sub(u32::from(implicit_hcount(mol, idx)));
                if n <= 10 {
                    num as f64
                } else {
                    num as f64 / (n - outer - 1) as f64
                }
            };
            if d != 0.0 { 1.0 / d.sqrt() } else { d }
        })
        .collect()
}

/// RDKit `CalcChi0v` .. `CalcChi4v`, bit-identical.
pub(super) fn rdkit_chi_v(mol: &Molecule) -> [f64; 5] {
    let hk = rdkit_hk_deltas(mol);
    [
        rdkit_chi0v_from(&hk),
        rdkit_chi1v_from(mol, &hk),
        rdkit_chi_paths(mol, &hk, 2),
        rdkit_chi_paths(mol, &hk, 3),
        rdkit_chi_paths(mol, &hk, 4),
    ]
}

/// One of [`rdkit_chi_v`]'s values, without computing the others.
pub(super) fn rdkit_chi_v_order(mol: &Molecule, n: usize) -> f64 {
    let hk = rdkit_hk_deltas(mol);
    match n {
        0 => rdkit_chi0v_from(&hk),
        1 => rdkit_chi1v_from(mol, &hk),
        _ => rdkit_chi_paths(mol, &hk, n),
    }
}

pub(super) fn rdkit_chi0v_from(hk: &[f64]) -> f64 {
    hk.iter().fold(0.0, |acc, x| acc + x)
}

/// Bonds in RDKit's numbering (ring closures last), as RDKit sums them.
pub(super) fn rdkit_chi1v_from(mol: &Molecule, hk: &[f64]) -> f64 {
    let mut chi1v = 0.0;
    for b in mol.rdkit_bond_order() {
        let bond = mol.bond(b);
        chi1v += hk[bond.atom1.0 as usize] * hk[bond.atom2.0 as usize];
    }
    chi1v
}

/// RDKit's Python `GraphDescriptors.Chi0`: `sqrt(1 / degree)` over every
/// atom with a neighbour (graph hydrogens included), summed in atom order.
pub(super) fn rdkit_chi0(mol: &Molecule) -> f64 {
    let mut res = 0.0;
    for (idx, _) in mol.atoms() {
        let d = mol.degree(idx) as f64;
        if d != 0.0 {
            res += (1.0 / d).sqrt();
        }
    }
    res
}

/// RDKit's Python `GraphDescriptors.Chi1`: `sqrt(1 / (deg_i * deg_j))` over
/// the bonds with nonzero product, summed left to right.
pub(super) fn rdkit_chi1(mol: &Molecule) -> f64 {
    let mut res = 0.0;
    for b in mol.rdkit_bond_order() {
        let bond = mol.bond(b);
        let c = (mol.degree(bond.atom1) * mol.degree(bond.atom2)) as f64;
        if c != 0.0 {
            res += (1.0 / c).sqrt();
        }
    }
    res
}

#[cfg(test)]
pub(crate) fn labute_h_pool_area(mol: &Molecule) -> f64 {
    labute_asa_parts(mol).1
}
