//! Conservative remaining-atom bounds under the selected atom comparator.
use chematic_core::{BondEntry, BondIdx, BondOrder};
use rustc_hash::FxHashMap;

use super::{
    AtomIdx, McsAtomComparison, McsBondComparison, Molecule, SearchConfig, bond_order_class,
    rdkit_heavy_atom_class,
};
use crate::match_vf2::effective_atomic_number;

const CLASS_COUNT: usize = u8::MAX as usize + 1;

pub(super) fn atom_class(
    atom: &chematic_core::Atom,
    compare: &McsAtomComparison,
    rdkit_heavy: bool,
) -> Option<u8> {
    if rdkit_heavy {
        return Some(rdkit_heavy_atom_class(atom));
    }
    match compare {
        McsAtomComparison::Elements => Some(effective_atomic_number(atom)),
        McsAtomComparison::Any => Some(0),
        McsAtomComparison::AnyHeavyAtom | McsAtomComparison::RdkitAnyHeavyAtom => {
            (effective_atomic_number(atom) > 1).then_some(0)
        }
        // Folding labels into 256 classes only merges classes, which keeps
        // the counts an upper bound; `atoms_compatible` compares labels exactly.
        McsAtomComparison::Isotopes => Some((atom.isotope.unwrap_or(0) & 0xff) as u8),
    }
}

type BondClass = (u8, u8, BondOrder);

/// Upper bond bound from compatible classes across inputs. The include/exclude
/// search removes source bonds, so only that input's class counts need updating.
pub(super) struct BondUpperBound {
    source_classes: Vec<Option<usize>>,
    excluded: Vec<bool>,
    source_counts: Vec<usize>,
    target_minima: Vec<usize>,
    total: usize,
}

/// Every shared bond uses the same unordered pair of atom classes and,
/// when required, the same normalized bond order in each input.
fn bond_class(
    mol: &Molecule,
    bond: &BondEntry,
    config: &SearchConfig,
    rdkit_heavy: bool,
) -> Option<BondClass> {
    let class = |idx| atom_class(mol.atom(idx), &config.atom, rdkit_heavy);
    let (a, b) = (class(bond.atom1)?, class(bond.atom2)?);
    let compare_order = config.match_bonds && config.bond != McsBondComparison::Any;
    let order = if compare_order {
        bond_order_class(bond.order, &config.bond)
    } else {
        BondOrder::QueryAny
    };
    Some((a.min(b), a.max(b), order))
}

impl BondUpperBound {
    pub(super) fn new(mols: &[&Molecule], config: &SearchConfig, rdkit_heavy: bool) -> Self {
        let source = mols[0];
        let mut classes = FxHashMap::default();
        let mut source_counts = Vec::new();
        let source_classes: Vec<_> = source
            .bonds()
            .map(|(_, bond)| {
                let class = bond_class(source, bond, config, rdkit_heavy)?;
                let index = *classes.entry(class).or_insert_with(|| {
                    source_counts.push(0);
                    source_counts.len() - 1
                });
                source_counts[index] += 1;
                Some(index)
            })
            .collect();
        let mut target_minima = vec![usize::MAX; source_counts.len()];
        for &mol in &mols[1..] {
            let mut counts = vec![0; source_counts.len()];
            for (_, bond) in mol.bonds() {
                if let Some(class) = bond_class(mol, bond, config, rdkit_heavy)
                    && let Some(&index) = classes.get(&class)
                {
                    counts[index] += 1;
                }
            }
            for (minimum, count) in target_minima.iter_mut().zip(counts) {
                *minimum = (*minimum).min(count);
            }
        }
        let total = source_counts
            .iter()
            .zip(&target_minima)
            .map(|(&source, &target)| source.min(target))
            .sum();
        let excluded = source_classes
            .iter()
            .map(|class| class.is_none_or(|index| target_minima[index] == 0))
            .collect();
        Self {
            source_classes,
            excluded,
            source_counts,
            target_minima,
            total,
        }
    }

    pub(super) fn total(&self) -> usize {
        self.total
    }

    pub(super) fn is_allowed(&self, bond: BondIdx) -> bool {
        !self.excluded[bond.0 as usize]
    }

    pub(super) fn set_excluded(&mut self, bond: BondIdx, excluded: bool) {
        let idx = bond.0 as usize;
        debug_assert_ne!(self.excluded[idx], excluded);
        self.excluded[idx] = excluded;
        let index = self.source_classes[idx].expect("only compatible bonds can be toggled");
        update_bound(
            &mut self.total,
            &mut self.source_counts[index],
            self.target_minima[index],
            excluded,
        );
    }
}

/// Upper atom bound from per-class minima across all inputs. All atoms in a
/// mapped row have the same class, so subtracting mapped atoms would reduce
/// the bound by exactly the size of the mapping. Only excluding a source atom
/// changes the bound on the final total.
pub(super) struct AtomUpperBound {
    source_classes: Vec<Option<u8>>,
    excluded: Vec<bool>,
    /// `excluded` as a bitset, for [`ReachBound`].
    excluded_words: Vec<u64>,
    source_counts: [usize; CLASS_COUNT],
    target_minima: [usize; CLASS_COUNT],
    total: usize,
}

impl AtomUpperBound {
    pub(super) fn new(mols: &[&Molecule], compare: &McsAtomComparison, rdkit_heavy: bool) -> Self {
        let source = mols[0];
        let source_classes: Vec<_> = source
            .atoms()
            .map(|(_, atom)| atom_class(atom, compare, rdkit_heavy))
            .collect();
        let mut source_counts = [0; CLASS_COUNT];
        for &class in source_classes.iter().flatten() {
            source_counts[class as usize] += 1;
        }
        let mut target_minima = [usize::MAX; CLASS_COUNT];
        for mol in &mols[1..] {
            let mut counts = [0; CLASS_COUNT];
            for (_, atom) in mol.atoms() {
                if let Some(class) = atom_class(atom, compare, rdkit_heavy) {
                    counts[class as usize] += 1;
                }
            }
            for (minimum, count) in target_minima.iter_mut().zip(counts) {
                *minimum = (*minimum).min(count);
            }
        }
        let total = source_counts
            .iter()
            .zip(target_minima.iter())
            .map(|(source, target)| (*source).min(*target))
            .sum();
        Self {
            source_classes,
            excluded: vec![false; source.atom_count()],
            excluded_words: vec![0; source.atom_count().div_ceil(64)],
            source_counts,
            target_minima,
            total,
        }
    }

    pub(super) fn total(&self) -> usize {
        self.total
    }

    pub(super) fn is_excluded(&self, atom: AtomIdx) -> bool {
        self.excluded[atom.0 as usize]
    }

    pub(super) fn set_excluded(&mut self, atom: AtomIdx, excluded: bool) {
        let idx = atom.0 as usize;
        debug_assert_ne!(self.excluded[idx], excluded);
        self.excluded[idx] = excluded;
        self.excluded_words[idx / 64] ^= 1 << (idx % 64);
        let Some(class) = self.source_classes[idx] else {
            return;
        };
        update_bound(
            &mut self.total,
            &mut self.source_counts[class as usize],
            self.target_minima[class as usize],
            excluded,
        );
    }
}

/// Per-class atom bound over the source atoms still reachable from a mapping.
///
/// The atom-objective search excludes only edges between the mapping and a
/// frontier atom, so every edge between two unmapped atoms stays allowed.
/// Reachability is therefore: allowed edges out of the mapping, then plain
/// adjacency among atoms that are neither mapped nor excluded. Bitsets keep
/// the walk to a few word operations per reached atom.
pub(super) struct ReachBound {
    words: usize,
    /// `adjacency[atom * words..][..words]`: neighbour bitset of a source atom.
    adjacency: Vec<u64>,
    /// One bitset per atom class present in the source, and its target minimum.
    class_masks: Vec<u64>,
    class_minima: Vec<usize>,
    reach: Vec<u64>,
    frontier: Vec<u64>,
    next: Vec<u64>,
    /// How often each source atom is currently a kept-alive frontier atom
    /// (its edges to the mapping of that time are excluded).
    kept: Vec<u16>,
    kept_mask: u64,
}

impl ReachBound {
    pub(super) fn new(source: &Molecule, atoms: &AtomUpperBound) -> Self {
        let n = source.atom_count();
        let words = n.div_ceil(64).max(1);
        let mut adjacency = vec![0u64; n * words];
        for (_, bond) in source.bonds() {
            let (a, b) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
            adjacency[a * words + b / 64] |= 1 << (b % 64);
            adjacency[b * words + a / 64] |= 1 << (a % 64);
        }
        let mut classes: Vec<u8> = atoms.source_classes.iter().flatten().copied().collect();
        classes.sort_unstable();
        classes.dedup();
        let mut class_masks = vec![0u64; classes.len() * words];
        for (atom, class) in atoms.source_classes.iter().enumerate() {
            if let Some(class) = class {
                let k = classes.binary_search(class).expect("class collected above");
                class_masks[k * words + atom / 64] |= 1 << (atom % 64);
            }
        }
        let class_minima = classes
            .iter()
            .map(|&class| atoms.target_minima[class as usize])
            .collect();
        Self {
            words,
            adjacency,
            class_masks,
            class_minima,
            reach: vec![0; words],
            frontier: vec![0; words],
            next: vec![0; words],
            kept: vec![0; n],
            kept_mask: 0,
        }
    }

    /// Whether the source fits the single-word fast path.
    pub(super) fn small(&self) -> bool {
        self.words == 1
    }

    pub(super) fn keep(&mut self, atom: AtomIdx) {
        let i = atom.0 as usize;
        self.kept[i] += 1;
        if i < 64 {
            self.kept_mask |= 1 << i;
        }
    }

    pub(super) fn unkeep(&mut self, atom: AtomIdx) {
        let i = atom.0 as usize;
        self.kept[i] -= 1;
        if i < 64 && self.kept[i] == 0 {
            self.kept_mask &= !(1 << i);
        }
    }

    /// Single-word version of [`Self::total`]. `mapped` is the mapped source
    /// atom bitset; `allowed_from_mapping(x)` reports whether a kept-alive
    /// atom `x` still has an allowed edge to the mapping (every other
    /// unmapped neighbour of the mapping does).
    pub(super) fn total_small(
        &self,
        atoms: &AtomUpperBound,
        mapped: u64,
        mut allowed_from_mapping: impl FnMut(usize) -> bool,
    ) -> usize {
        let excluded = atoms.excluded_words[0];
        let mut around = 0u64;
        let mut bits = mapped;
        while bits != 0 {
            around |= self.adjacency[bits.trailing_zeros() as usize];
            bits &= bits - 1;
        }
        let mut frontier = around & !mapped & !excluded;
        let mut kept = frontier & self.kept_mask;
        while kept != 0 {
            let x = kept.trailing_zeros() as usize;
            kept &= kept - 1;
            if !allowed_from_mapping(x) {
                frontier &= !(1 << x);
            }
        }
        let mut reach = mapped | frontier;
        while frontier != 0 {
            let mut next = 0u64;
            let mut bits = frontier;
            while bits != 0 {
                next |= self.adjacency[bits.trailing_zeros() as usize];
                bits &= bits - 1;
            }
            frontier = next & !reach & !excluded;
            reach |= frontier;
        }
        self.class_masks
            .iter()
            .zip(&self.class_minima)
            .map(|(mask, &minimum)| ((mask & reach).count_ones() as usize).min(minimum))
            .sum()
    }

    /// Bound on the final mapping size. `mapped` are the mapped source atoms,
    /// `seeds` the unmapped, unexcluded atoms joined to them by allowed edges.
    pub(super) fn total(
        &mut self,
        atoms: &AtomUpperBound,
        mapped: impl Iterator<Item = AtomIdx>,
        seeds: impl Iterator<Item = AtomIdx>,
    ) -> usize {
        let w = self.words;
        self.reach.fill(0);
        self.frontier.fill(0);
        for atom in mapped {
            let i = atom.0 as usize;
            self.reach[i / 64] |= 1 << (i % 64);
        }
        for atom in seeds {
            let i = atom.0 as usize;
            self.frontier[i / 64] |= 1 << (i % 64);
        }
        for k in 0..w {
            self.frontier[k] &= !self.reach[k];
            self.reach[k] |= self.frontier[k];
        }
        loop {
            self.next.fill(0);
            for k in 0..w {
                let mut bits = self.frontier[k];
                while bits != 0 {
                    let atom = k * 64 + bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    let row = &self.adjacency[atom * w..(atom + 1) * w];
                    for (next, &adj) in self.next.iter_mut().zip(row) {
                        *next |= adj;
                    }
                }
            }
            let mut any = false;
            for k in 0..w {
                let fresh = self.next[k] & !self.reach[k] & !atoms.excluded_words[k];
                self.frontier[k] = fresh;
                self.reach[k] |= fresh;
                any |= fresh != 0;
            }
            if !any {
                break;
            }
        }
        self.class_minima
            .iter()
            .enumerate()
            .map(|(c, &minimum)| {
                let mask = &self.class_masks[c * w..(c + 1) * w];
                let count: usize = mask
                    .iter()
                    .zip(&self.reach)
                    .map(|(m, r)| (m & r).count_ones() as usize)
                    .sum();
                count.min(minimum)
            })
            .sum()
    }
}

fn update_bound(total: &mut usize, count: &mut usize, minimum: usize, excluded: bool) {
    if excluded {
        *total -= usize::from(*count <= minimum);
        *count -= 1;
    } else {
        *total += usize::from(*count < minimum);
        *count += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Export deterministic synthetic branch states for the Lean checker.
    /// Run this test with --nocapture and CHEMATIC_REACH_TRACE set; without
    /// it the states are still built and checked, but not printed.
    #[test]
    fn export_reach_states() {
        let emit = std::env::var_os("CHEMATIC_REACH_TRACE").is_some();
        use chematic_core::{Atom, BondOrder, Element, molecule::MoleculeBuilder};
        let mut rng = 7u64;
        let mut next = || {
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            rng
        };
        for case in 0..520 {
            let n = match case {
                0 => 63,
                1 => 64,
                2 => 65,
                3 => 3,
                _ => 3 + (next() % 18) as usize,
            };
            let mut builder = MoleculeBuilder::new();
            let labels: Vec<_> = (0..n)
                .map(|_| {
                    let element = if case != 3 && next() % 3 == 0 {
                        Element::N
                    } else {
                        Element::C
                    };
                    builder.add_atom(Atom::new(element));
                    element.atomic_number()
                })
                .collect();
            let mut edges = Vec::new();
            for i in 0..n - 1 {
                builder
                    .add_bond(
                        AtomIdx(i as u32),
                        AtomIdx((i + 1) as u32),
                        BondOrder::Single,
                    )
                    .unwrap();
                edges.push((i, i + 1));
            }
            for i in 0..n {
                for j in i + 2..n {
                    if (case == 3 && i == 0 && j == 2) || (case != 3 && next() % 20 == 0) {
                        builder
                            .add_bond(AtomIdx(i as u32), AtomIdx(j as u32), BondOrder::Single)
                            .unwrap();
                        edges.push((i, j));
                    }
                }
            }
            let source = builder.build();
            let mut target_builder = MoleculeBuilder::new();
            let targets: Vec<_> = (0..n)
                .map(|_| {
                    let element = if case == 3 || next() % 2 == 0 {
                        Element::C
                    } else {
                        Element::N
                    };
                    target_builder.add_atom(Atom::new(element));
                    element.atomic_number()
                })
                .collect();
            for &(a, b) in &edges {
                if next() % 3 != 0 {
                    target_builder
                        .add_bond(AtomIdx(a as u32), AtomIdx(b as u32), BondOrder::Single)
                        .unwrap();
                }
            }
            let target = target_builder.build();
            let mut atoms =
                AtomUpperBound::new(&[&source, &target], &McsAtomComparison::Elements, false);
            let mut reach = ReachBound::new(&source, &atoms);
            let mapped = [0usize];
            let mut excluded = Vec::new();
            for i in 1..n {
                if case != 3 && next() % 8 == 0 {
                    atoms.set_excluded(AtomIdx(i as u32), true);
                    excluded.push(i);
                }
            }
            let allowed: Vec<_> = edges
                .iter()
                .copied()
                .filter(|&(a, b)| {
                    if case == 3 {
                        (a, b) != (0, 1)
                    } else {
                        a != 0 && b != 0 || next() % 2 == 0
                    }
                })
                .collect();
            let seeds: Vec<_> = allowed
                .iter()
                .filter_map(|&(a, b)| {
                    if a == 0 && !excluded.contains(&b) {
                        Some(b)
                    } else if b == 0 && !excluded.contains(&a) {
                        Some(a)
                    } else {
                        None
                    }
                })
                .collect();
            let bound = if reach.small() {
                for &(a, b) in &edges {
                    if a == 0 && !allowed.contains(&(a, b)) {
                        reach.keep(AtomIdx(b as u32));
                    }
                }
                reach.total_small(&atoms, 1, |x| seeds.contains(&x))
            } else {
                reach.total(
                    &atoms,
                    mapped.iter().map(|&i| AtomIdx(i as u32)),
                    seeds.iter().map(|&i| AtomIdx(i as u32)),
                )
            };
            let list = |xs: &[usize]| {
                xs.iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(",")
            };
            let bonds = |xs: &[(usize, usize)]| {
                xs.iter()
                    .map(|(a, b)| format!("{a}:{b}"))
                    .collect::<Vec<_>>()
                    .join(",")
            };
            assert!(bound <= n, "case {case}: {bound}");
            let line = format!(
                "REACH {case} {bound} {} {} {} {} {} {}",
                list(&labels.iter().map(|&x| x as usize).collect::<Vec<_>>()),
                list(&targets.iter().map(|&x| x as usize).collect::<Vec<_>>()),
                list(&mapped),
                if excluded.is_empty() {
                    "-".into()
                } else {
                    list(&excluded)
                },
                bonds(&edges),
                bonds(&allowed)
            );
            assert!(line.starts_with("REACH "));
            if emit {
                println!("{line}");
            }
            if (3..100).contains(&case) {
                let config = super::super::McsConfig {
                    max_search_nodes: Some(100),
                    ..Default::default()
                };
                let _ = super::super::find_mcs_with_config_checked(&[&source, &target], &config);
            }
        }
    }

    #[test]
    fn exclusions_change_only_the_limiting_atom_class() {
        let source = chematic_smiles::parse("CC[*]O").unwrap();
        let left = chematic_smiles::parse("CCO").unwrap();
        let right = chematic_smiles::parse("[*]OC").unwrap();
        let mols = [&source, &left, &right];
        for (compare, rdkit_heavy, expected) in [
            (McsAtomComparison::Elements, false, [2, 2, 1, 1]),
            (McsAtomComparison::Any, false, [3, 3, 2, 1]),
            (McsAtomComparison::AnyHeavyAtom, false, [2, 2, 1, 1]),
            (McsAtomComparison::Any, true, [2, 2, 1, 1]),
        ] {
            let mut bound = AtomUpperBound::new(&mols, &compare, rdkit_heavy);
            assert_eq!(bound.total(), expected[0]);
            for (i, &size) in expected[1..].iter().enumerate() {
                let atom = AtomIdx(i as u32);
                bound.set_excluded(atom, true);
                assert!(bound.is_excluded(atom));
                assert_eq!(bound.total(), size);
            }
            for i in (0..3).rev() {
                let atom = AtomIdx(i as u32);
                bound.set_excluded(atom, false);
                assert!(!bound.is_excluded(atom));
                assert_eq!(bound.total(), expected[i]);
            }
        }
    }
}
