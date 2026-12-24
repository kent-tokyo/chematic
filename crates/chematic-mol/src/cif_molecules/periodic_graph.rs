//! Periodic bond graph, component classification and molecule assembly.

use super::*;

/// Bonded neighbour `to`, found at lattice translation `shift` from the
/// cell copy of the atom.
#[derive(Clone, Copy)]
pub(super) struct Edge {
    pub(super) to: usize,
    pub(super) shift: [i32; 3],
    pub(super) length: f64,
}

pub(super) struct PeriodicGraph {
    pub(super) adjacency: Vec<Vec<Edge>>,
}

/// A connected component of the periodic graph.
pub(super) struct Component {
    pub(super) atoms: Vec<usize>,
    /// Lattice translation of each atom (parallel to `atoms`).
    pub(super) shifts: Vec<[i32; 3]>,
    pub(super) dimensionality: u8,
}

impl PeriodicGraph {
    pub(super) fn build(
        atoms: &[CellAtom],
        rows: &[Row],
        lattice: &Lattice,
        tolerance: f64,
    ) -> Self {
        let radius: Vec<f64> = atoms
            .iter()
            .map(|a| f64::from(rows[a.row].element.covalent_radius()))
            .collect();
        let bonding: Vec<bool> = atoms
            .iter()
            .map(|a| max_bonds(rows[a.row].element.atomic_number()) > 0)
            .collect();
        let rmax = radius.iter().copied().fold(0.0, f64::max);
        let cells = CellList::new(lattice, atoms, 2.0 * rmax + tolerance);
        let m = lattice.matrix();
        let mut adjacency = vec![Vec::new(); atoms.len()];
        for i in (0..atoms.len()).filter(|&i| bonding[i]) {
            for (j, shift) in cells.candidates(atoms[i].fractional) {
                // Each pair once: j > i, or the atom's own image (positive shift).
                if !bonding[j] || j < i || (j == i && shift <= [0, 0, 0]) {
                    continue;
                }
                // H–H contacts are overlapping disorder images or riding
                // hydrogens, never bonds in a molecular crystal.
                if rows[atoms[i].row].element == Element::H
                    && rows[atoms[j].row].element == Element::H
                {
                    continue;
                }
                let n = shift.map(f64::from);
                let v = [0, 1, 2].map(|k| {
                    atoms[j].cartesian[k] - atoms[i].cartesian[k]
                        + n[0] * m[0][k]
                        + n[1] * m[1][k]
                        + n[2] * m[2][k]
                });
                let length = norm(v);
                if length <= MIN_BOND || length > radius[i] + radius[j] + tolerance {
                    continue;
                }
                adjacency[i].push(Edge {
                    to: j,
                    shift,
                    length,
                });
                adjacency[j].push(Edge {
                    to: i,
                    shift: shift.map(|s| -s),
                    length,
                });
            }
        }
        // A Cl/Br/I bonded to anything but another Cl/Br/I (C–Cl, C–I)
        // has no halogen–halogen bond: such a contact is an overlapping
        // disorder image (solvent in two orientations) or a halogen bond.
        // Cl2, Br2 and polyiodides keep theirs.
        let heavy_halogen =
            |k: usize| matches!(rows[atoms[k].row].element.atomic_number(), 17 | 35 | 53);
        let substituent: Vec<bool> = (0..atoms.len())
            .map(|k| heavy_halogen(k) && adjacency[k].iter().any(|e: &Edge| !heavy_halogen(e.to)))
            .collect();
        for (k, list) in adjacency.iter_mut().enumerate() {
            if heavy_halogen(k) {
                list.retain(|e| !(heavy_halogen(e.to) && (substituent[k] || substituent[e.to])));
            }
        }
        let mut graph = Self { adjacency };
        graph.trim_overbonded(atoms, rows);
        graph
    }

    /// Remove the longest bonds of atoms bonded past their element maximum
    /// (as the hub does for Cartesian input). A non-metal atom's contacts
    /// to coordination metals become dative bonds and do not count toward
    /// its maximum, so a metal-bound ether, water or alcohol O keeps both
    /// its own bonds and the metal.
    pub(super) fn trim_overbonded(&mut self, atoms: &[CellAtom], rows: &[Row]) {
        let metal = |k: usize| chem::is_coordination_metal(rows[atoms[k].row].element);
        for i in 0..self.adjacency.len() {
            let max = max_bonds(rows[atoms[i].row].element.atomic_number());
            let counted = |e: &Edge| metal(i) || !metal(e.to);
            while self.adjacency[i].iter().filter(|e| counted(e)).count() > max {
                let (k, far) = self.adjacency[i]
                    .iter()
                    .copied()
                    .enumerate()
                    .filter(|(_, e)| counted(e))
                    .max_by(|a, b| {
                        // Longest first; ties broken by partner and
                        // translation so the result does not depend on
                        // search order.
                        a.1.length
                            .total_cmp(&b.1.length)
                            .then(a.1.to.cmp(&b.1.to))
                            .then(a.1.shift.cmp(&b.1.shift))
                    })
                    .expect("non-empty");
                self.adjacency[i].remove(k);
                let back = far.shift.map(|s| -s);
                if let Some(p) = self.adjacency[far.to]
                    .iter()
                    .position(|e| e.to == i && e.shift == back)
                {
                    self.adjacency[far.to].remove(p);
                }
            }
        }
    }

    pub(super) fn components(&self) -> Vec<Component> {
        let n = self.adjacency.len();
        let mut shift: Vec<Option<[i32; 3]>> = vec![None; n];
        let mut out = Vec::new();
        for start in 0..n {
            if shift[start].is_some() {
                continue;
            }
            shift[start] = Some([0, 0, 0]);
            let mut atoms = vec![start];
            let mut cycles = Vec::new();
            let mut k = 0;
            while k < atoms.len() {
                let a = atoms[k];
                let sa = shift[a].expect("visited");
                for e in &self.adjacency[a] {
                    let want = [0, 1, 2].map(|d| sa[d] + e.shift[d]);
                    match shift[e.to] {
                        None => {
                            shift[e.to] = Some(want);
                            atoms.push(e.to);
                        }
                        Some(have) if have != want => {
                            cycles.push([0, 1, 2].map(|d| f64::from(want[d] - have[d])));
                        }
                        Some(_) => {}
                    }
                }
                k += 1;
            }
            let shifts = atoms.iter().map(|&a| shift[a].expect("visited")).collect();
            out.push(Component {
                dimensionality: rank(&cycles),
                atoms,
                shifts,
            });
        }
        out
    }
}

// Bound periodic-bin enumeration before creating any neighbor lists. The
// crystal crate uses the same per-query limit for periodic image searches.
pub(super) fn check_neighbor_search(
    atoms: &[CellAtom],
    rows: &[Row],
    lattice: &Lattice,
    tolerance: f64,
) -> Result<(), CifMoleculeError> {
    let rmax = atoms
        .iter()
        .map(|atom| f64::from(rows[atom.row].element.covalent_radius()))
        .fold(0.0, f64::max);
    let cutoff = 2.0 * rmax + tolerance;
    if !cutoff.is_finite() || cutoff <= 0.0 {
        return Err(CifMoleculeError::NeighborSearchTooLarge);
    }
    let reciprocal = lattice.reciprocal_matrix();
    let mut count = 1.0;
    for vector in reciprocal {
        let spacing = 1.0 / norm(vector);
        let bins = (spacing / cutoff).floor().clamp(1.0, 256.0);
        let reach = (cutoff * bins / spacing).ceil().max(1.0);
        count *= 2.0 * reach + 1.0;
    }
    if !count.is_finite()
        || count > chematic_crystal::neighbor::MAX_NEIGHBOR_IMAGE_CANDIDATES as f64
    {
        return Err(CifMoleculeError::NeighborSearchTooLarge);
    }
    Ok(())
}

/// Fractional-space bins at least `cutoff` wide (perpendicular to each
/// face), so every partner within `cutoff` sits in a bin `reach` steps away;
/// bins past the cell edge are the wrapped bin plus a lattice translation.
pub(super) struct CellList {
    pub(super) bins: [i32; 3],
    pub(super) reach: [i32; 3],
    pub(super) members: Vec<Vec<usize>>,
}

impl CellList {
    pub(super) fn new(lattice: &Lattice, atoms: &[CellAtom], cutoff: f64) -> Self {
        let r = lattice.reciprocal_matrix();
        let spacing = [0, 1, 2].map(|k| 1.0 / norm(r[k]));
        let bins = [0, 1, 2].map(|k| ((spacing[k] / cutoff).floor() as i32).clamp(1, 256));
        let reach =
            [0, 1, 2].map(|k| (cutoff * f64::from(bins[k]) / spacing[k]).ceil().max(1.0) as i32);
        let count = bins.iter().map(|&b| b as usize).product();
        let mut members = vec![Vec::new(); count];
        let mut list = Self {
            bins,
            reach,
            members: Vec::new(),
        };
        for (i, a) in atoms.iter().enumerate() {
            members[list.index(list.bin(a.fractional))].push(i);
        }
        list.members = members;
        list
    }

    pub(super) fn bin(&self, f: [f64; 3]) -> [i32; 3] {
        [0, 1, 2].map(|k| ((f[k] * f64::from(self.bins[k])) as i32).clamp(0, self.bins[k] - 1))
    }

    pub(super) fn index(&self, b: [i32; 3]) -> usize {
        ((b[0] * self.bins[1] + b[1]) * self.bins[2] + b[2]) as usize
    }

    /// Atoms (with the lattice translation of their image) in the bins
    /// around fractional position `f`.
    pub(super) fn candidates(&self, f: [f64; 3]) -> Vec<(usize, [i32; 3])> {
        let c = self.bin(f);
        let mut out = Vec::new();
        for dx in -self.reach[0]..=self.reach[0] {
            for dy in -self.reach[1]..=self.reach[1] {
                for dz in -self.reach[2]..=self.reach[2] {
                    let t = [c[0] + dx, c[1] + dy, c[2] + dz];
                    let shift = [0, 1, 2].map(|k| t[k].div_euclid(self.bins[k]));
                    let wrapped = [0, 1, 2].map(|k| t[k].rem_euclid(self.bins[k]));
                    out.extend(
                        self.members[self.index(wrapped)]
                            .iter()
                            .map(|&j| (j, shift)),
                    );
                }
            }
        }
        out
    }
}

/// Rank of a set of integer cycle vectors (0 to 3).
pub(super) fn rank(vectors: &[[f64; 3]]) -> u8 {
    let mut basis: Vec<[f64; 3]> = Vec::new();
    for v in vectors {
        let mut w = *v;
        for b in &basis {
            let pivot = (0..3).find(|&k| b[k].abs() > 1e-9).expect("non-zero basis");
            let f = w[pivot] / b[pivot];
            for k in 0..3 {
                w[k] -= f * b[k];
            }
        }
        if w.iter().any(|x| x.abs() > 1e-9) {
            basis.push(w);
            if basis.len() == 3 {
                break;
            }
        }
    }
    basis.len() as u8
}

// ---------------------------------------------------------------------------
// Molecules
// ---------------------------------------------------------------------------

/// Group components that are symmetry copies (same multiset of rows), in
/// order of first appearance.
pub(super) fn classify(components: &[Component], atoms: &[CellAtom]) -> Vec<Vec<usize>> {
    let mut classes: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
    let mut by_key: std::collections::HashMap<Vec<usize>, usize> = std::collections::HashMap::new();
    for (c, comp) in components.iter().enumerate() {
        let mut key: Vec<usize> = comp.atoms.iter().map(|&a| atoms[a].row).collect();
        key.sort_unstable();
        match by_key.get(&key) {
            Some(&k) => classes[k].1.push(c),
            None => {
                by_key.insert(key.clone(), classes.len());
                classes.push((key, vec![c]));
            }
        }
    }
    let mut out: Vec<(usize, Vec<usize>)> = classes
        .into_iter()
        .map(|(key, members)| (key[0], members))
        .collect();
    out.sort_by_key(|(first, _)| *first);
    out.into_iter().map(|(_, m)| m).collect()
}

/// The copy holding the most asymmetric-unit atoms in place.
pub(super) fn representative(
    class: &[usize],
    components: &[Component],
    atoms: &[CellAtom],
) -> usize {
    *class
        .iter()
        .max_by_key(|&&c| {
            let comp = &components[c];
            let home = comp.atoms.iter().filter(|&&a| atoms[a].identity).count();
            (home, std::cmp::Reverse(c))
        })
        .expect("non-empty class")
}

pub(super) fn extended_component(
    class: &[usize],
    components: &[Component],
    atoms: &[CellAtom],
    rows: &[Row],
) -> CrystalExtendedComponent {
    let first = &components[class[0]];
    let mut labels: Vec<String> = first
        .atoms
        .iter()
        .map(|&a| rows[atoms[a].row].label.clone())
        .collect();
    labels.sort();
    labels.dedup();
    CrystalExtendedComponent {
        dimensionality: first.dimensionality,
        source_labels: labels,
        atoms_in_cell: class.iter().map(|&c| components[c].atoms.len()).sum(),
    }
}

/// Neighbour lists of a finite component, indexed by position in `order`.
pub(super) fn molecule_neighbors(
    comp: &Component,
    order: &[usize],
    graph: &PeriodicGraph,
) -> Vec<Vec<usize>> {
    let mut position = std::collections::HashMap::with_capacity(order.len());
    for (p, &k) in order.iter().enumerate() {
        position.insert((comp.atoms[k], comp.shifts[k]), p);
    }
    order
        .iter()
        .map(|&k| {
            let s = comp.shifts[k];
            let mut list: Vec<usize> = graph.adjacency[comp.atoms[k]]
                .iter()
                .filter_map(|e| {
                    let at = [0, 1, 2].map(|d| s[d] + e.shift[d]);
                    position.get(&(e.to, at)).copied()
                })
                .collect();
            list.sort_unstable();
            list.dedup();
            list
        })
        .collect()
}

pub(super) fn build_molecule(
    comp: &Component,
    copies: usize,
    atoms: &[CellAtom],
    rows: &[Row],
    lattice: &Lattice,
    graph: &PeriodicGraph,
    may_omit_h: bool,
) -> CrystalMolecule {
    // Atom order: asymmetric-unit row order, in-place atoms first.
    let mut order: Vec<usize> = (0..comp.atoms.len()).collect();
    order.sort_by_key(|&k| {
        let a = &atoms[comp.atoms[k]];
        (a.row, !a.identity, comp.atoms[k])
    });
    // Translate so the first in-place atom sits at its CIF position.
    let anchor = order
        .iter()
        .copied()
        .find(|&k| atoms[comp.atoms[k]].identity)
        .unwrap_or(order[0]);
    let origin = comp.shifts[anchor];
    let m = lattice.matrix();
    let coordinates: Vec<[f64; 3]> = order
        .iter()
        .map(|&k| {
            let a = &atoms[comp.atoms[k]];
            let t = [0, 1, 2].map(|d| f64::from(comp.shifts[k][d] - origin[d]));
            [0, 1, 2].map(|j| a.cartesian[j] + t[0] * m[0][j] + t[1] * m[1][j] + t[2] * m[2][j])
        })
        .collect();
    let elements: Vec<Element> = order
        .iter()
        .map(|&k| rows[atoms[comp.atoms[k]].row].element)
        .collect();
    let neighbors = molecule_neighbors(comp, &order, graph);
    let mut molecule = chem::molecule(&elements, &coordinates, &neighbors, may_omit_h);
    if elements.len() == 1 {
        set_monatomic_ion(&mut molecule);
    }
    CrystalMolecule {
        molecule,
        coordinates,
        source_labels: order
            .iter()
            .map(|&k| rows[atoms[comp.atoms[k]].row].label.clone())
            .collect(),
        copies_in_cell: copies,
    }
}

/// Isolated halogen, alkali or alkaline-earth atoms are ions.
pub(super) fn set_monatomic_ion(m: &mut Molecule) {
    let idx = AtomIdx(0);
    let charge = match m.atom(idx).element.atomic_number() {
        9 | 17 | 35 | 53 => -1,
        3 | 11 | 19 | 37 | 55 => 1,
        12 | 20 | 38 | 56 => 2,
        _ => return,
    };
    m.set_charge(idx, charge);
    m.set_hydrogen_count(idx, Some(0));
}
