//! Bond orders and charges of one completed crystal molecule.
//!
//! Ligand bond orders are perceived with the metal atoms left out, so a
//! donor atom keeps its own valence; each metal–ligand contact then becomes
//! a dative bond (donor → metal) and each metal–metal contact a single
//! bond. A metal takes one positive charge per anionic donor bonded to it,
//! so a neutral complex stays neutral (acac and Cp ligands, for example).

use chematic_core::{Atom, AtomIdx, BondOrder, Element, Molecule, MoleculeBuilder};

use crate::hub::{perceive_bonded_3d, stereo_from_3d};

/// Metals whose contacts are coordination bonds: groups 1–12 with the
/// lanthanides and actinides, except Be, whose four-coordinate complexes
/// are beryllates (see [`ate_charges`]).
pub(super) fn is_coordination_metal(e: Element) -> bool {
    matches!(
        e.atomic_number(),
        3 | 11 | 12 | 19..=30 | 37..=48 | 55..=80 | 87..=112
    )
}

/// Highest neutral valence of the elements that form "ate" anions when
/// bonded past it: Be, group 13, group 14 below C, group 15 below N.
fn ate_valence(e: Element) -> Option<u32> {
    match e.atomic_number() {
        4 => Some(2),
        5 | 13 | 31 | 49 | 81 => Some(3),
        14 | 32 | 50 | 82 => Some(4),
        15 | 33 | 51 | 83 => Some(5),
        _ => None,
    }
}

/// Give a neutral Be, group 13, 14 or 15 centre with more bonds than its
/// highest valence one negative charge per extra bond (BF4-, PF6-, AlR4-,
/// SiO5-, SnS6 2-, BeCl4 2-, AlO6 3-), as RDKit and chemists write them. A dative
/// bond counts for its acceptor only.
fn ate_charges(m: &mut Molecule) {
    let mut used = vec![0u32; m.atom_count()];
    for (_, b) in m.bonds() {
        if b.order == BondOrder::Dative {
            used[b.atom2.0 as usize] += 1;
        } else {
            let order = bond_valence(b.order);
            used[b.atom1.0 as usize] += order;
            used[b.atom2.0 as usize] += order;
        }
    }
    let changes: Vec<(AtomIdx, i8)> = m
        .atoms()
        .filter_map(|(idx, a)| {
            let max = ate_valence(a.element)?;
            let have = used[idx.0 as usize] + u32::from(a.hydrogen_count.unwrap_or(0));
            let extra = have.checked_sub(max).filter(|&x| (1..=3).contains(&x))?;
            (a.charge == 0).then_some((idx, -(extra as i8)))
        })
        .collect();
    for (idx, charge) in changes {
        m.set_charge(idx, charge);
    }
}

/// The molecule on `elements` / `positions` with the given connectivity
/// (sorted neighbour lists).
pub(super) fn molecule(
    elements: &[Element],
    positions: &[[f64; 3]],
    neighbors: &[Vec<usize>],
    may_omit_h: bool,
) -> Molecule {
    let metal: Vec<bool> = elements.iter().map(|&e| is_coordination_metal(e)).collect();
    let ligand: Vec<usize> = (0..elements.len()).filter(|&i| !metal[i]).collect();
    let mut index = vec![usize::MAX; elements.len()];
    for (k, &i) in ligand.iter().enumerate() {
        index[i] = k;
    }
    let sub_neighbors: Vec<Vec<usize>> = ligand
        .iter()
        .map(|&i| {
            neighbors[i]
                .iter()
                .filter(|&&j| !metal[j])
                .map(|&j| index[j])
                .collect()
        })
        .collect();
    let sub_elements: Vec<Element> = ligand.iter().map(|&i| elements[i]).collect();
    let sub_positions: Vec<[f64; 3]> = ligand.iter().map(|&i| positions[i]).collect();
    let metal_bound: Vec<bool> = ligand
        .iter()
        .map(|&i| neighbors[i].iter().any(|&j| metal[j]))
        .collect();
    let organic = perceive_ligands(
        &sub_elements,
        &sub_positions,
        sub_neighbors,
        &metal_bound,
        may_omit_h,
    );
    let mut m = assemble(elements, neighbors, &metal, &index, &organic);
    ate_charges(&mut m);
    if ring_rank(&m) <= MAX_STEREO_RING_RANK {
        stereo_from_3d(&mut m, positions);
    }
    m
}

/// Stereo from coordinates enumerates ring combinations (aromaticity for
/// E/Z, substituent paths for centres), which explodes on large cages and
/// frameworks of fused rings: two COD v2 files ran past 120 s and 4 GB.
/// Molecules with more independent rings than this (C60 has 31) are left
/// without stereo marks.
const MAX_STEREO_RING_RANK: usize = 32;

/// Independent ring count (bonds - atoms + components) over the
/// non-dative bonds.
fn ring_rank(m: &Molecule) -> usize {
    let n = m.atom_count();
    let mut parent: Vec<usize> = (0..n).collect();
    fn root(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    let mut rank = 0;
    for (_, b) in m.bonds() {
        if b.order == BondOrder::Dative {
            continue;
        }
        let (a, c) = (
            root(&mut parent, b.atom1.0 as usize),
            root(&mut parent, b.atom2.0 as usize),
        );
        if a == c {
            rank += 1;
        } else {
            parent[a] = c;
        }
    }
    rank
}

/// Perceive the non-metal part as a neutral species, then settle atoms
/// still short of valence (a crystal holds no radicals): an atom one bond
/// short that is bound to a metal (halide, alkoxide, carboxylate, aryl,
/// cyanide, hydride ligands), or a terminal O/S beside another terminal O/S
/// on the same atom (sulfonate, carboxylate, perchlorate), is an anion;
/// any other O or N short of valence carries hydrogens the structure did
/// not locate (water, alcohols).
fn perceive_ligands(
    elements: &[Element],
    positions: &[[f64; 3]],
    neighbors: Vec<Vec<usize>>,
    metal_bound: &[bool],
    may_omit_h: bool,
) -> Molecule {
    let mut m = perceive_bonded_3d(elements, positions, neighbors.clone(), may_omit_h, Some(0));
    let anionic_site = |k: usize| {
        matches!(elements[k], Element::O | Element::S)
            && (metal_bound[k] || oxoanion(k, elements, &neighbors))
    };
    // A carbon left one bond short inside a chelate (the central CH of a
    // β-diketonate) moves its hole along alternating bonds to a donor O/S.
    for (i, &d) in valence_deficits(&m).iter().enumerate() {
        if d == 1 && elements[i] == Element::C && !metal_bound[i] {
            shift_hole(&mut m, i, &anionic_site);
        }
    }
    let sites: Vec<usize> = (0..elements.len())
        .filter(|&i| anionic_site(i) || metal_bound[i])
        .collect();
    pin_hydrogens(&mut m, &sites);
    let deficits = valence_deficits(&m);
    for (i, &d) in deficits.iter().enumerate() {
        if d == 0 {
            continue;
        }
        let idx = AtomIdx(i as u32);
        if d == 1 && (metal_bound[i] || oxoanion(i, elements, &neighbors)) {
            m.set_charge(idx, -1);
        } else if matches!(elements[i], Element::O | Element::N) {
            let h = m.atom(idx).hydrogen_count.unwrap_or(0);
            m.set_hydrogen_count(idx, Some(h + d as u8));
        }
    }
    raise_oxoanion_valence(&mut m, metal_bound);
    m
}

/// Implicit hydrogens (a structure with no H located) never go on a donor
/// or an oxoanion O: where one would, the atom is pinned to none.
fn pin_hydrogens(m: &mut Molecule, sites: &[usize]) {
    let open: Vec<usize> = sites
        .iter()
        .copied()
        .filter(|&i| m.atom(AtomIdx(i as u32)).hydrogen_count.is_none())
        .collect();
    for &i in &open {
        m.set_hydrogen_count(AtomIdx(i as u32), Some(0));
    }
    let deficits = valence_deficits(m);
    for &i in open.iter().filter(|&&i| deficits[i] == 0) {
        m.set_hydrogen_count(AtomIdx(i as u32), None);
    }
}

/// A central atom with terminal O⁻/S⁻ (not metal-bound) that reaches a
/// normal valence with more bonds takes the fewest of them as double bonds:
/// perchlorate is Cl(=O)3O⁻, not ClO4²⁻ around a hexavalent Cl.
fn raise_oxoanion_valence(m: &mut Molecule, metal_bound: &[bool]) {
    for x in 0..m.atom_count() {
        let center = AtomIdx(x as u32);
        // A charged centre is the hub's charge-separated form (nitro,
        // N-oxide): already a valid structure.
        if m.atom(center).charge != 0 {
            continue;
        }
        let used: u32 = m
            .neighbors(center)
            .map(|(_, b)| bond_valence(m.bond(b).order))
            .sum();
        let anions: Vec<(AtomIdx, chematic_core::BondIdx)> = m
            .neighbors(center)
            .filter(|&(k, b)| {
                let a = m.atom(k);
                a.charge == -1
                    && !metal_bound[k.0 as usize]
                    && m.bond(b).order == BondOrder::Single
                    && m.neighbors(k).count() == 1
            })
            .collect();
        let valences = m.atom(center).element.normal_valences();
        // Fewest conversions that land on a normal valence.
        let Some(k) =
            (1..=anions.len()).find(|&k| valences.iter().any(|&v| u32::from(v) == used + k as u32))
        else {
            continue;
        };
        for &(atom, bond) in &anions[..k] {
            m.set_bond_order(bond, BondOrder::Double);
            m.set_charge(atom, 0);
        }
    }
}

/// Flip single/double bonds along an alternating path from `start` (one
/// bond short) to a doubly bonded atom accepted by `target`, which then
/// carries the hole. Paths up to 12 bonds.
pub(super) fn shift_hole(m: &mut Molecule, start: usize, target: &dyn Fn(usize) -> bool) {
    const MAX_BONDS: usize = 12;
    // (atom, path of bonds) states; even path length: next bond single.
    let mut queue = std::collections::VecDeque::from([(start, Vec::new())]);
    let mut seen = std::collections::HashSet::from([(start, false)]);
    while let Some((atom, path)) = queue.pop_front() {
        if path.len() >= MAX_BONDS {
            continue;
        }
        let want = if path.len() % 2 == 0 {
            BondOrder::Single
        } else {
            BondOrder::Double
        };
        let next: Vec<(AtomIdx, chematic_core::BondIdx)> = m
            .neighbors(AtomIdx(atom as u32))
            .filter(|&(_, b)| m.bond(b).order == want)
            .collect();
        for (nb, b) in next {
            let nb = nb.0 as usize;
            let mut path = path.clone();
            path.push(b);
            if want == BondOrder::Double && target(nb) && m.atom(AtomIdx(nb as u32)).charge == 0 {
                for (k, &bond) in path.iter().enumerate() {
                    let order = if k % 2 == 0 {
                        BondOrder::Double
                    } else {
                        BondOrder::Single
                    };
                    m.set_bond_order(bond, order);
                }
                return;
            }
            if seen.insert((nb, path.len() % 2 == 1)) {
                queue.push_back((nb, path));
            }
        }
    }
}

/// Terminal O/S whose neighbour carries another terminal O/S.
fn oxoanion(i: usize, elements: &[Element], neighbors: &[Vec<usize>]) -> bool {
    let terminal =
        |k: usize| neighbors[k].len() == 1 && matches!(elements[k], Element::O | Element::S);
    terminal(i)
        && neighbors[neighbors[i][0]]
            .iter()
            .any(|&k| k != i && terminal(k))
}

/// Valence a ligand bond uses at each end (ligand molecules hold only
/// single, double and triple bonds).
fn bond_valence(order: BondOrder) -> u32 {
    match order {
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        _ => 1,
    }
}

/// Valence each atom still lacks (radical electrons), from its bonds,
/// hydrogens and charge.
fn valence_deficits(m: &Molecule) -> Vec<u32> {
    let mut used = vec![0u32; m.atom_count()];
    for (_, b) in m.bonds() {
        let order = bond_valence(b.order);
        used[b.atom1.0 as usize] += order;
        used[b.atom2.0 as usize] += order;
    }
    m.atoms()
        .map(|(idx, a)| {
            let Some(h) = a.hydrogen_count else { return 0 };
            if a.charge != 0 {
                return 0;
            }
            let have = used[idx.0 as usize] + u32::from(h);
            a.element
                .normal_valences()
                .iter()
                .map(|&v| u32::from(v))
                .find(|&v| v >= have)
                .map_or(0, |v| v - have)
        })
        .collect()
}

/// The full molecule: ligand atoms and bonds from `organic`, metals added
/// with dative bonds from their donors.
fn assemble(
    elements: &[Element],
    neighbors: &[Vec<usize>],
    metal: &[bool],
    index: &[usize],
    organic: &Molecule,
) -> Molecule {
    let mut metal_charge = vec![0i8; elements.len()];
    for (i, list) in neighbors.iter().enumerate() {
        if metal[i] {
            continue;
        }
        let atom = organic.atom(AtomIdx(index[i] as u32));
        // One positive charge per anionic donor, to the first metal.
        if atom.charge < 0
            && let Some(&j) = list.iter().find(|&&j| metal[j])
        {
            metal_charge[j] = metal_charge[j].saturating_add(-atom.charge);
        }
    }
    let mut builder = MoleculeBuilder::new();
    for (i, &e) in elements.iter().enumerate() {
        let atom = if metal[i] {
            let mut a = Atom::new(e);
            a.charge = metal_charge[i];
            a.hydrogen_count = Some(0);
            a
        } else {
            organic.atom(AtomIdx(index[i] as u32)).clone()
        };
        builder.add_atom(atom);
    }
    let ligand: Vec<usize> = (0..elements.len()).filter(|&i| !metal[i]).collect();
    for (_, b) in organic.bonds() {
        let (a, c) = (ligand[b.atom1.0 as usize], ligand[b.atom2.0 as usize]);
        builder
            .add_bond(AtomIdx(a as u32), AtomIdx(c as u32), b.order)
            .expect("ligand bond endpoints are atoms");
    }
    for (i, list) in neighbors.iter().enumerate() {
        for &j in list {
            if !metal[j] || (metal[i] && j < i) {
                continue;
            }
            // Ligand → metal is dative; metal–metal (each pair once) single.
            let order = if metal[i] {
                BondOrder::Single
            } else {
                BondOrder::Dative
            };
            builder
                .add_bond(AtomIdx(i as u32), AtomIdx(j as u32), order)
                .expect("metal bond endpoints are atoms");
        }
    }
    builder.build()
}
