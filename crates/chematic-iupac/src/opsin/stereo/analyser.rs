//! `StereoAnalyser`: atoms and bonds whose configuration can be stated.

use std::collections::{HashMap, HashSet};

use super::{CARBON, HYDROGEN, NITROGEN};
use crate::opsin::chem::{AtomId, BondId, FragId, Molecule};

const BORON: u8 = 5;
const SILICON: u8 = 14;
const PHOSPHORUS: u8 = 15;
const SULFUR: u8 = 16;
const GERMANIUM: u8 = 32;
const ARSENIC: u8 = 33;
const SELENIUM: u8 = 34;
const TIN: u8 = 50;

/// `isPossiblyStereogenic`.
pub(in crate::opsin) fn is_possibly_stereogenic(mol: &Molecule, atom: AtomId) -> bool {
    is_known_stereogenic(mol, atom) && !is_achiral_by_resonance(mol, atom)
}

fn is_known_stereogenic(mol: &Molecule, atom: AtomId) -> bool {
    let neighbours = mol.neighbours(atom);
    let a = mol.atom(atom);
    match neighbours.len() {
        4 => matches!(
            a.element,
            BORON
                | CARBON
                | SILICON
                | GERMANIUM
                | TIN
                | NITROGEN
                | PHOSPHORUS
                | ARSENIC
                | SULFUR
                | SELENIUM
        ),
        3 => {
            let valency = mol.incoming_valency(atom);
            match a.element {
                SULFUR | SELENIUM => valency == 4 || (a.charge == 1 && valency == 3),
                NITROGEN => {
                    a.charge == 0
                        && valency == 3
                        && neighbours
                            .iter()
                            .any(|&n| mol.neighbours(n).iter().any(|m| neighbours.contains(m)))
                }
                PHOSPHORUS | ARSENIC => valency == 3,
                _ => false,
            }
        }
        _ => false,
    }
}

fn is_achiral_by_resonance(mol: &Molecule, atom: AtomId) -> bool {
    let a = mol.atom(atom);
    if !matches!(
        a.element,
        NITROGEN | PHOSPHORUS | ARSENIC | SULFUR | SELENIUM
    ) {
        return false;
    }
    let mut seen = HashSet::new();
    for neighbour in mol.neighbours(atom) {
        let element = mol.atom(neighbour).element;
        // O, S, Se, Te, Po or N carrying nothing but hydrogen.
        if matches!(element, 7 | 8 | 16 | 34 | 52 | 84)
            && mol
                .neighbours(neighbour)
                .iter()
                .all(|&n| n == atom || mol.atom(n).element == HYDROGEN)
            && !seen.insert((element, a.isotope))
        {
            return true;
        }
        if element == HYDROGEN && mol.atom(neighbour).bonds.len() == 1 {
            return true;
        }
    }
    false
}

/// Atoms sharing a colour cannot be told apart by their surroundings.
pub(in crate::opsin) struct Analyser<'a> {
    mol: &'a Molecule,
    frag: FragId,
    colour: HashMap<AtomId, usize>,
}

impl<'a> Analyser<'a> {
    pub(in crate::opsin) fn new(mol: &'a Molecule, frag: FragId) -> Self {
        let fragment = mol.frag(frag);
        let atoms = &fragment.atoms;
        let index: HashMap<AtomId, usize> =
            atoms.iter().enumerate().map(|(i, &a)| (a, i)).collect();
        let mut kind: Vec<(u8, Option<u32>)> = atoms
            .iter()
            .map(|&a| (mol.atom(a).element, mol.atom(a).isotope))
            .collect();
        let mut adjacent: Vec<Vec<usize>> = atoms
            .iter()
            .map(|&a| {
                mol.neighbours(a)
                    .iter()
                    .filter_map(|n| index.get(n).copied())
                    .collect()
            })
            .collect();
        // Ghost atoms stand for the extra bonds of multiple bonds.
        for &b in &fragment.bonds {
            let bond = mol.bond(b);
            let (Some(&from), Some(&to)) = (index.get(&bond.from), index.get(&bond.to)) else {
                continue;
            };
            for _ in 1..bond.order {
                for (copied, host) in [(from, to), (to, from)] {
                    let ghost = kind.len();
                    kind.push((kind[copied].0, None));
                    adjacent.push(vec![host]);
                    adjacent[host].push(ghost);
                }
            }
        }
        let colour = refine(&kind, &adjacent);
        Analyser {
            mol,
            frag,
            colour: atoms.iter().map(|&a| (a, colour[index[&a]])).collect(),
        }
    }

    pub(in crate::opsin) fn colour(&self, atom: AtomId) -> usize {
        self.colour.get(&atom).copied().unwrap_or(0)
    }

    pub(super) fn stereo_centres(&self) -> HashSet<AtomId> {
        let potential: Vec<AtomId> = self
            .mol
            .frag(self.frag)
            .atoms
            .iter()
            .copied()
            .filter(|&a| is_possibly_stereogenic(self.mol, a))
            .collect();
        let true_centres: HashSet<AtomId> = potential
            .iter()
            .copied()
            .filter(|&a| self.is_true_centre(a))
            .collect();
        let mut centres = true_centres.clone();
        for &atom in &potential {
            if !true_centres.contains(&atom) && self.is_para_centre(atom, &true_centres) {
                centres.insert(atom);
            }
        }
        centres
    }

    fn neighbour_colours(&self, atom: AtomId) -> Option<[usize; 4]> {
        let neighbours = self.mol.neighbours(atom);
        if !(3..=4).contains(&neighbours.len()) {
            return None;
        }
        let mut colours = [0; 4];
        for (slot, &n) in colours.iter_mut().zip(&neighbours) {
            *slot = self.colour(n);
        }
        Some(colours)
    }

    fn is_true_centre(&self, atom: AtomId) -> bool {
        self.neighbour_colours(atom)
            .is_some_and(|c| (0..4).all(|i| !c[i + 1..].contains(&c[i])))
    }

    fn is_para_centre(&self, atom: AtomId, true_centres: &HashSet<AtomId>) -> bool {
        let neighbours = self.mol.neighbours(atom);
        if neighbours.len() != 4 {
            return false;
        }
        let Some(colours) = self.neighbour_colours(atom) else {
            return false;
        };
        let pairs: Vec<(usize, usize)> = (0..4)
            .filter_map(|i| {
                (i + 1..4)
                    .find(|&j| colours[i] == colours[j])
                    .map(|j| (i, j))
            })
            .collect();
        (1..=2).contains(&pairs.len())
            && pairs.iter().all(|&(i, j)| {
                self.branches_have_centre(neighbours[i], neighbours[j], atom, true_centres)
            })
    }

    fn branches_have_centre(
        &self,
        one: AtomId,
        two: AtomId,
        from: AtomId,
        true_centres: &HashSet<AtomId>,
    ) -> bool {
        let mut visited = HashSet::from([from]);
        let mut level = vec![one, two];
        // The branches converge or run out within one pass over the atoms.
        for _ in 0..=self.colour.len() {
            if level.is_empty() {
                break;
            }
            let mut queue = std::collections::VecDeque::from(level);
            let mut next = Vec::new();
            while let Some(atom) = queue.pop_front() {
                if true_centres.contains(&atom) {
                    return true;
                }
                if queue.contains(&atom) {
                    // The two branches meet here.
                    queue.retain(|&a| a != atom);
                    continue;
                }
                next.extend(
                    self.mol
                        .neighbours(atom)
                        .into_iter()
                        .filter(|n| !visited.contains(n)),
                );
                visited.insert(atom);
            }
            level = next;
        }
        false
    }

    pub(super) fn stereo_bonds(&self) -> HashSet<BondId> {
        let mol = self.mol;
        let side = |atom: AtomId, other: AtomId| {
            let mut neighbours = mol.neighbours(atom);
            if let Some(i) = neighbours.iter().position(|&n| n == other) {
                neighbours.remove(i);
            }
            let a = mol.atom(atom);
            match neighbours.as_slice() {
                [one, two] => self.colour(*one) != self.colour(*two),
                [_] => a.element == NITROGEN && mol.incoming_valency(atom) == 3 && a.charge == 0,
                _ => false,
            }
        };
        mol.frag(self.frag)
            .bonds
            .iter()
            .copied()
            .filter(|&b| {
                let bond = mol.bond(b);
                bond.order == 2 && side(bond.from, bond.to) && side(bond.to, bond.from)
            })
            .collect()
    }

    fn aryl_neighbours(&self, atom: AtomId, skip: BondId) -> usize {
        let mol = self.mol;
        if !mol.is_aryl_d3(atom) {
            return 0;
        }
        let mut count = 0;
        let mut colours = Vec::with_capacity(2);
        let others = || mol.atom(atom).bonds.iter().filter(move |&&b| b != skip);
        for &b in others() {
            let neighbour = mol.bond(b).other(atom);
            if !mol.atom(neighbour).in_cycle {
                return 0;
            }
            colours.push(self.colour(neighbour));
            if mol.is_aryl_d3(neighbour) {
                count += 1;
            }
        }
        if colours.len() != 2 || colours[0] == colours[1] {
            return 0;
        }
        if others().any(|&b| mol.not_in_small_ring(b)) {
            return 0;
        }
        count
    }

    pub(super) fn axial_bonds(&self) -> HashSet<BondId> {
        self.mol
            .frag(self.frag)
            .bonds
            .iter()
            .copied()
            .filter(|&b| {
                let bond = self.mol.bond(b);
                if bond.order != 1 {
                    return false;
                }
                let one = self.aryl_neighbours(bond.from, b);
                let two = self.aryl_neighbours(bond.to, b);
                one >= 1 && two >= 1 && one + two >= 3
            })
            .collect()
    }
}

/// Colour refinement from element and isotope. A colour is the number of
/// atoms ranked at or below its class.
fn refine(kind: &[(u8, Option<u32>)], adjacent: &[Vec<usize>]) -> Vec<usize> {
    let mut order: Vec<usize> = (0..kind.len()).collect();
    order.sort_by_key(|&i| kind[i]);
    let mut colour = vec![0; kind.len()];
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut seen = 0;
    for chunk in order.chunk_by(|&a, &b| kind[a] == kind[b]) {
        seen += chunk.len();
        for &i in chunk {
            colour[i] = seen;
        }
        groups.push(chunk.to_vec());
    }
    loop {
        // Highest neighbour first, so that lexicographic order compares them.
        let around: Vec<Vec<usize>> = adjacent
            .iter()
            .map(|n| {
                let mut c: Vec<usize> = n.iter().map(|&i| colour[i]).collect();
                c.sort_unstable_by(|a, b| b.cmp(a));
                c
            })
            .collect();
        let mut changed = false;
        let mut updated = Vec::with_capacity(groups.len());
        let mut seen = 0;
        for mut group in groups {
            group.sort_by(|&a, &b| around[a].cmp(&around[b]));
            for chunk in group.chunk_by(|&a, &b| around[a] == around[b]) {
                seen += chunk.len();
                for &i in chunk {
                    changed |= colour[i] != seen;
                    colour[i] = seen;
                }
                updated.push(chunk.to_vec());
            }
        }
        groups = updated;
        if !changed {
            return colour;
        }
    }
}
