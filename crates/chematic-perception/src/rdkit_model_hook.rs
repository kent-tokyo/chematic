//! A hook through which an exact port of RDKit's sanitization (registered
//! by chematic-smiles, which depends on this crate) corrects the
//! RDKit-parity aromatic view ([`crate::apply_aromaticity_rdkit_parity_shared`])
//! on molecules where that view may disagree with RDKit.
//!
//! The parity view agrees with RDKit on ordinary molecules (every row of
//! the ChEMBL and rdkit-js corpora), so the hook only runs for molecules
//! [`rdkit_model_may_disagree`] flags: unusual elements or dummy atoms,
//! radicals and valence states RDKit's cleanup rewrites, charged carbon or
//! boron, aromatic atoms outside an aromatic ring system or with exocyclic
//! multiple bonds RDKit's electron counting treats specially, and aromatic
//! systems whose Hückel electron count is not 4n+2 (antiaromatic rings,
//! annulenes). Everything else keeps the parity view's cost.

use std::sync::OnceLock;

use chematic_core::{AtomIdx, BondOrder, Element, Molecule};

/// `hook(mol, view)`: `view` corrected with RDKit's model of `mol`, or
/// `None` when they agree (or the model cannot be computed).
pub type RdkitModelHook = fn(&Molecule, &Molecule) -> Option<Molecule>;

static HOOK: OnceLock<RdkitModelHook> = OnceLock::new();

/// Registers the RDKit-model hook (first registration wins).
pub fn set_rdkit_model_hook(hook: RdkitModelHook) {
    let _ = HOOK.set(hook);
}

/// The registered hook, when `mol` needs it.
pub(crate) fn hook_for(mol: &Molecule) -> Option<RdkitModelHook> {
    let hook = *HOOK.get()?;
    rdkit_model_may_disagree(mol).then_some(hook)
}

fn twice_order(order: BondOrder) -> Option<u32> {
    Some(match order {
        BondOrder::Single | BondOrder::Up | BondOrder::Down => 2,
        BondOrder::Double => 4,
        BondOrder::Triple => 6,
        BondOrder::Aromatic => 3,
        _ => return None,
    })
}

/// Whether the RDKit-parity view of `mol` may differ from RDKit's
/// sanitized molecule (see the module documentation). Linear time.
pub fn rdkit_model_may_disagree(mol: &Molecule) -> bool {
    // Memoized: several consumers ask for one molecule.
    *mol.derived(chematic_core::DerivedSlot::RdkitModelGate, || {
        rdkit_model_may_disagree_uncached(mol)
    })
}

fn rdkit_model_may_disagree_uncached(mol: &Molecule) -> bool {
    let mut has_aromatic_atom = false;
    let mut has_aromatic_oxygen_or_sulfur = false;
    for raw in 0..mol.atom_count() {
        let idx = AtomIdx(raw as u32);
        let atom = mol.atom(idx);
        has_aromatic_oxygen_or_sulfur |=
            atom.aromatic && matches!(atom.element, Element::O | Element::S);
        let (aromatic, may_disagree) = atom_may_disagree(mol, idx);
        if may_disagree {
            return true;
        }
        has_aromatic_atom |= aromatic;
    }
    // RDKit 2026.09 Kekulizes neutral O/S bridges in large aromatic-written
    // rings. Fingerprints and other model consumers need those bond orders.
    if has_aromatic_oxygen_or_sulfur
        && crate::rdkit_parity::has_aromatic_macrocycle_bridge_donor(mol)
    {
        return true;
    }
    // A ring triple bond (`C1=CSC#C1`): RDKit may flag it aromatic while
    // keeping its type, which the parity view does not model.
    if has_cyclic_triple_bond(mol) {
        return true;
    }
    // With no aromatic atoms there is no aromatic component to check.
    // The atom/valence and cyclic-triple checks above still run unchanged.
    has_aromatic_atom && !aromatic_systems_are_huckel(mol)
}

fn atom_may_disagree(mol: &Molecule, idx: AtomIdx) -> (bool, bool) {
    let atom = mol.atom(idx);
    if atom.wildcard {
        return (atom.aromatic, true);
    }
    let mut twice_bond_order = 0u32;
    let mut aromatic_bonds = 0;
    for &(neighbor, bond) in mol.neighbor_slice(idx) {
        let order = mol.bond(bond).order;
        let Some(twice) = twice_order(order) else {
            return (atom.aromatic, true);
        };
        twice_bond_order += twice;
        aromatic_bonds += usize::from(order == BondOrder::Aromatic);
        if atom.aromatic
            && mol.atom(neighbor).aromatic
            && matches!(order, BondOrder::Double | BondOrder::Triple)
        {
            return (true, true);
        }
    }
    let explicit_hydrogens = atom.hydrogen_count.is_some();
    let hydrogens = u32::from(atom.hydrogen_count.unwrap_or(0));
    let disagrees = if atom.aromatic {
        aromatic_atom_may_disagree(
            atom.element,
            i32::from(atom.charge),
            mol.degree(idx) + hydrogens as usize,
            explicit_hydrogens,
            aromatic_bonds,
        )
    } else {
        aliphatic_atom_may_disagree(
            atom.element,
            i32::from(atom.charge),
            (twice_bond_order / 2 + hydrogens) as i32,
            explicit_hydrogens,
            aromatic_bonds,
        )
    };
    (atom.aromatic, disagrees)
}

fn aromatic_atom_may_disagree(
    element: Element,
    charge: i32,
    connectivity: usize,
    bracketed: bool,
    aromatic_bonds: usize,
) -> bool {
    if aromatic_bonds < 2 {
        return true;
    }
    let supported = matches!(
        element,
        Element::C | Element::N | Element::O | Element::S | Element::P | Element::SE | Element::B
    );
    let valid_bracket_valence = !bracketed
        || match (element, charge) {
            (Element::C, 0) | (Element::B, 0) => connectivity == 3,
            (Element::N | Element::P, 0 | 1) => connectivity == 2 || connectivity == 3,
            (Element::N | Element::P, -1) => connectivity == 2,
            (Element::O | Element::S | Element::SE, 0 | 1) => connectivity == 2,
            _ => false,
        };
    !supported || !valid_bracket_valence
}

fn aliphatic_atom_may_disagree(
    element: Element,
    charge: i32,
    valence: i32,
    bracketed: bool,
    aromatic_bonds: usize,
) -> bool {
    if aromatic_bonds > 0 {
        return true;
    }
    match element {
        Element::C => charge != 0 || (bracketed && valence < 4) || valence > 4,
        Element::B => charge != 0 || (bracketed && valence < 3) || valence > 3,
        Element::N | Element::P => {
            let base = 3 + charge;
            (bracketed && valence < base) || (element == Element::N && valence > base)
        }
        Element::O | Element::S | Element::SE => {
            let base = 2 + charge;
            (bracketed && valence < base) || (element == Element::O && valence > base)
        }
        Element::F | Element::CL | Element::BR | Element::I => {
            (bracketed && valence < 1 + charge) || valence > 1 + charge.max(0)
        }
        Element::H => charge != 0,
        // A bracket silicon below valence four carries RDKit radicals
        // (`C1=CC=C[Si]1`), which disqualify it as an aromatic candidate.
        Element::SI => charge != 0 || (bracketed && valence < 4),
        _ => true,
    }
}

fn has_cyclic_triple_bond(mol: &Molecule) -> bool {
    if !mol.bonds().any(|(_, bond)| bond.order == BondOrder::Triple) {
        return false;
    }
    let ring = crate::sssr::ring_bond_flags_shared(mol);
    mol.bonds().any(|(idx, bond)| {
        bond.order == BondOrder::Triple && ring.get(idx.0 as usize).copied().unwrap_or(false)
    })
}

/// Pi electrons an aromatic atom contributes to its ring system, `None`
/// where the count is not obvious.
fn pi_electrons(mol: &Molecule, idx: AtomIdx) -> Option<u32> {
    let atom = mol.atom(idx);
    let degree = mol.degree(idx);
    let hs = atom.hydrogen_count.unwrap_or(0);
    let mut exo_double = false;
    for &(nb, b) in mol.neighbor_slice(idx) {
        let order = mol.bond(b).order;
        if order == BondOrder::Double && !mol.atom(nb).aromatic {
            let nel = mol.atom(nb).element;
            if !matches!(nel, Element::O | Element::S | Element::N) || atom.element != Element::C {
                return None;
            }
            exo_double = true;
        }
    }
    Some(match (atom.element, atom.charge) {
        (Element::C, 0) => {
            if exo_double {
                0
            } else {
                1
            }
        }
        (Element::N | Element::P, 0) => {
            if degree + usize::from(hs) >= 3 {
                2
            } else {
                1
            }
        }
        (Element::N | Element::P, 1) => 1,
        (Element::N | Element::P, -1) => 2,
        (Element::O | Element::S | Element::SE, 0) => {
            if degree > 2 {
                return None;
            }
            2
        }
        (Element::O | Element::S | Element::SE, 1) => 1,
        (Element::B, 0) => 0,
        _ => return None,
    })
}

/// Whether every aromatic component (atoms joined by aromatic bonds) has a
/// Hückel count of 4n+2 pi electrons, is not a tree, and, when fused, has
/// 4n+2-electron smallest rings ([`fused_rings_are_huckel`]).
fn aromatic_systems_are_huckel(mol: &Molecule) -> bool {
    let n = mol.atom_count();
    let mut seen = vec![false; n];
    let mut electrons_of = vec![0u32; n];
    let mut stack = Vec::new();
    let mut comp = Vec::new();
    for start in 0..n {
        if seen[start] || !mol.atom(AtomIdx(start as u32)).aromatic {
            continue;
        }
        seen[start] = true;
        stack.push(start);
        comp.clear();
        let mut electrons = 0u32;
        let mut twice_bonds = 0usize;
        while let Some(a) = stack.pop() {
            let idx = AtomIdx(a as u32);
            match pi_electrons(mol, idx) {
                Some(e) => {
                    electrons += e;
                    electrons_of[a] = e;
                }
                None => return false,
            }
            comp.push(a);
            for &(nb, b) in mol.neighbor_slice(idx) {
                if mol.bond(b).order != BondOrder::Aromatic {
                    continue;
                }
                twice_bonds += 1;
                let j = nb.0 as usize;
                if !seen[j] {
                    seen[j] = true;
                    stack.push(j);
                }
            }
        }
        if electrons < 2 || !(electrons - 2).is_multiple_of(4) {
            return false;
        }
        let bonds = twice_bonds / 2;
        if bonds < comp.len() {
            // a tree: aromatic atoms outside any aromatic ring
            return false;
        }
        if bonds > comp.len() {
            let fused_ok = if bonds == comp.len() + 1 {
                theta_rings_are_huckel(mol, &comp, &electrons_of)
            } else {
                None
            };
            if !fused_ok.unwrap_or_else(|| fused_rings_are_huckel(mol, &comp, &electrons_of)) {
                return false;
            }
        }
    }
    true
}

/// [`fused_rings_are_huckel`] for a two-ring component (one more aromatic
/// bond than atoms) shaped as a theta graph: two branch atoms joined by
/// three disjoint paths, its cycles being the three path pairs. The
/// smallest ring through a bond of one path joins that path with the
/// shorter of the other two; where those two tie, the breadth-first search
/// of [`fused_rings_are_huckel`] could take either, so both must pass (this
/// can only flag more molecules for the exact RDKit model, never fewer).
/// `None` when the component is not a theta graph (two rings joined by a
/// chain, or sharing a single atom).
fn theta_rings_are_huckel(mol: &Molecule, comp: &[usize], electrons_of: &[u32]) -> Option<bool> {
    let aromatic_neighbors = |a: usize| {
        mol.neighbor_slice(AtomIdx(a as u32))
            .iter()
            .filter(|&&(_, b)| mol.bond(b).order == BondOrder::Aromatic)
            .map(|&(nb, _)| nb.0 as usize)
    };
    let mut branches = comp
        .iter()
        .copied()
        .filter(|&a| aromatic_neighbors(a).count() != 2);
    let (p, q) = (branches.next()?, branches.next()?);
    if branches.next().is_some()
        || aromatic_neighbors(p).count() != 3
        || aromatic_neighbors(q).count() != 3
    {
        return None;
    }
    // Each of p's three paths: (bonds, electrons of interior atoms).
    let mut paths = [(0usize, 0u32); 3];
    for (slot, first) in aromatic_neighbors(p).enumerate() {
        let (mut previous, mut current) = (p, first);
        let (mut length, mut interior) = (1usize, 0u32);
        while current != q {
            if current == p {
                return None;
            }
            interior += electrons_of[current];
            let next = aromatic_neighbors(current).find(|&nb| nb != previous)?;
            previous = current;
            current = next;
            length += 1;
        }
        paths[slot] = (length, interior);
    }
    let huckel = |e: u32| e >= 2 && (e - 2).is_multiple_of(4);
    let ends = electrons_of[p] + electrons_of[q];
    for k in 0..3 {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        let cycle = |other: usize| huckel(ends + paths[k].1 + paths[other].1);
        let ok = match paths[i].0.cmp(&paths[j].0) {
            std::cmp::Ordering::Less => cycle(i),
            std::cmp::Ordering::Greater => cycle(j),
            std::cmp::Ordering::Equal => cycle(i) && cycle(j),
        };
        if !ok {
            return Some(false);
        }
    }
    Some(true)
}

/// For a fused aromatic component: the smallest aromatic ring through each
/// aromatic bond (RDKit judges fused systems ring by ring) has 4n+2 pi
/// electrons, and every aromatic bond is in such a ring.
fn fused_rings_are_huckel(mol: &Molecule, comp: &[usize], electrons_of: &[u32]) -> bool {
    let mut local = vec![u32::MAX; mol.atom_count()];
    for (k, &a) in comp.iter().enumerate() {
        local[a] = k as u32;
    }
    // Flat aromatic adjacency of the component in local numbering.
    let mut start = Vec::with_capacity(comp.len() + 1);
    let mut flat: Vec<usize> = Vec::with_capacity(comp.len() * 3);
    for &a in comp {
        start.push(flat.len());
        flat.extend(
            mol.neighbor_slice(AtomIdx(a as u32))
                .iter()
                .filter(|&&(_, b)| mol.bond(b).order == BondOrder::Aromatic)
                .map(|&(nb, _)| local[nb.0 as usize] as usize),
        );
    }
    start.push(flat.len());
    let adj = |x: usize| &flat[start[x]..start[x + 1]];
    let m = comp.len();
    // `parent[x]` is valid only when `stamp[x]` equals the current edge's
    // stamp, which replaces clearing `parent` before every search; the
    // queue is a vector read from `head`. The search order is unchanged.
    let mut parent = vec![usize::MAX; m];
    let mut stamp = vec![0u32; m];
    let mut current = 0u32;
    let mut queue: Vec<usize> = Vec::with_capacity(m);
    for u in 0..m {
        for &v in adj(u) {
            if v < u {
                continue;
            }
            // BFS from u to v without the edge u-v.
            current += 1;
            stamp[u] = current;
            parent[u] = u;
            queue.clear();
            queue.push(u);
            let mut head = 0;
            'bfs: while head < queue.len() {
                let x = queue[head];
                head += 1;
                for &y in adj(x) {
                    if (x == u && y == v) || stamp[y] == current {
                        continue;
                    }
                    stamp[y] = current;
                    parent[y] = x;
                    if y == v {
                        break 'bfs;
                    }
                    queue.push(y);
                }
            }
            if stamp[v] != current {
                return false;
            }
            let mut electrons = 0u32;
            let mut x = v;
            loop {
                electrons += electrons_of[comp[x]];
                if x == u {
                    break;
                }
                x = parent[x];
            }
            if electrons < 2 || !(electrons - 2).is_multiple_of(4) {
                return false;
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The component of the aromatic atoms, with per-atom pi electrons.
    fn component(mol: &Molecule) -> (Vec<usize>, Vec<u32>) {
        let mut electrons = vec![0u32; mol.atom_count()];
        let comp: Vec<usize> = (0..mol.atom_count())
            .filter(|&a| mol.atom(AtomIdx(a as u32)).aromatic)
            .collect();
        for &a in &comp {
            electrons[a] = pi_electrons(mol, AtomIdx(a as u32)).unwrap();
        }
        (comp, electrons)
    }

    #[test]
    fn theta_shortcut_agrees_with_the_breadth_first_check() {
        for smiles in [
            "c1ccc2ccccc2c1",
            "c1ccc2[nH]ccc2c1",
            "c1ccc2ncccc2c1",
            "c1ncc2nc[nH]c2n1",
            "c1ccc2occc2c1",
            "c1cc2sccc2s1",
            "c1ccc2cccccc2c1",
            "c1cc2cccc2c1",
            "O=c1ccc2ccccc2o1",
            "c1ccc2c(c1)cc[nH+]2",
            "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
            "c1ccc2nonc2c1",
        ] {
            let mol = chematic_smiles::parse(smiles).unwrap();
            let (comp, electrons) = component(&mol);
            let theta = theta_rings_are_huckel(&mol, &comp, &electrons)
                .unwrap_or_else(|| panic!("{smiles}: not a theta graph"));
            let bfs = fused_rings_are_huckel(&mol, &comp, &electrons);
            // Equal, or stricter only where the two other paths tie.
            assert!(!theta || bfs, "{smiles}: theta {theta}, bfs {bfs}");
            if smiles != "c1cc2cccc2c1" {
                assert_eq!(theta, bfs, "{smiles}");
            }
        }
    }

    #[test]
    fn theta_shortcut_declines_other_two_ring_shapes() {
        // Two aromatic rings joined by an aromatic bond chain, or sharing one atom.
        for smiles in ["c1ccc(cc1):c1ccccc1"] {
            let mol = chematic_smiles::parse(smiles).unwrap();
            let (comp, electrons) = component(&mol);
            assert_eq!(
                theta_rings_are_huckel(&mol, &comp, &electrons),
                None,
                "{smiles}"
            );
        }
    }
}
