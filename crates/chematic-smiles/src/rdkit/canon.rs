//! `Canon::canonicalizeFragment` (RDKit 2026.03.1 `Canon.cpp`): the
//! canonical DFS, chirality tags relative to the output order and the
//! `/` `\` directions written around stereo double bonds.

use super::RdkitSmilesError;
use super::mol::{BondDir, BondStereo, BondType, ChiralTag, Mol, RingInfo, insert_implicit_nbors};
use super::stereo::is_atom_potential_tetrahedral_center;
use super::write::MinstdRand;
mod directions;
use directions::*;

const MAX_NATOMS: i64 = 5000;
const MAX_CYCLES: usize = 1024;
const MAX_BONDTYPE: i64 = 32;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum StackElem {
    Atom(usize),
    /// A bond and the atom written to its left.
    Bond(usize, usize),
    Ring(u32),
    BranchOpen,
    BranchClose,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Color {
    White,
    Grey,
    Black,
}

struct Traversal<'a> {
    mol: &'a Mol,
    ranks: &'a [u32],
    ring_closures: Vec<Vec<usize>>,
    traversal_bond_order: Vec<Vec<usize>>,
    cycles_available: Vec<bool>,
    /// `_TraversalRingClosureBond`.
    ring_closure_idx: Vec<Option<u32>>,
    stack: Vec<StackElem>,
    /// The sorted destinations of every pending frame, back to back.
    possibles: Vec<Possible>,
    /// `bondsInPlay` (`None`: every bond).
    bonds_in_play: Option<&'a [bool]>,
    /// `doRandom`: RDKit's global generator.
    rng: Option<&'a mut MinstdRand>,
}

type Possible = (i32, usize, usize);

/// A pending `dfsFindCycles` call: its atom, the bond it came in on, its
/// sorted destinations and the next one to look at.
struct CycleFrame {
    atom: usize,
    /// Its destinations are `possibles[start..end]`.
    start: usize,
    end: usize,
    next: usize,
}

/// A pending `dfsBuildStack` call.
struct StackFrame {
    atom: usize,
    /// Its destinations are `possibles[start..end]`.
    start: usize,
    end: usize,
    next: usize,
    /// The bonds in traversal order, kept for chiral atoms only (the only
    /// ones whose order is read).
    trav: Vec<usize>,
    keep_trav: bool,
    /// A branch was opened for the child being visited.
    close_branch: bool,
}

impl Traversal<'_> {
    fn bond_type_value(&self, b: usize) -> i64 {
        self.mol.bonds[b].bt as i64
    }

    /// Appends the destinations `dfsFindCycles` sorts at `atom` to
    /// `possibles`; returns their range.
    fn cycle_possibles(
        &mut self,
        atom: usize,
        in_bond: Option<usize>,
        colors: &[Color],
    ) -> (usize, usize) {
        let start = self.possibles.len();
        for &b in &self.mol.atom_bonds[atom] {
            if self.bonds_in_play.is_some_and(|bp| !bp[b]) {
                continue;
            }
            if Some(b) == in_bond {
                continue;
            }
            let other = self.mol.bonds[b].other(atom);
            let mut rank = i64::from(self.ranks[other]);
            if let Some(rng) = self.rng.as_deref_mut() {
                rank = i64::from(rng.next_u32());
            } else if colors[other] == Color::Grey {
                rank -= (MAX_BONDTYPE + 1) * MAX_NATOMS * MAX_NATOMS;
                rank += (MAX_BONDTYPE - self.bond_type_value(b)) * MAX_NATOMS;
            } else if self.mol.num_bond_rings(b) != 0 {
                rank += (MAX_BONDTYPE - self.bond_type_value(b)) * MAX_NATOMS * MAX_NATOMS;
            }
            // RDKit computes in `unsigned int` and stores an `int`.
            self.possibles.push((rank as i32, other, b));
        }
        self.possibles[start..].sort_by_key(|p| p.0);
        (start, self.possibles.len())
    }

    /// `dfsFindCycles`, with an explicit stack instead of recursion.
    fn find_cycles(&mut self, start: usize, colors: &mut [Color]) {
        colors[start] = Color::Grey;
        let (s0, e0) = self.cycle_possibles(start, None, colors);
        let mut frames = vec![CycleFrame {
            atom: start,
            start: s0,
            end: e0,
            next: s0,
        }];
        while let Some(frame) = frames.last_mut() {
            if frame.next == frame.end {
                colors[frame.atom] = Color::Black;
                self.possibles.truncate(frame.start);
                frames.pop();
                continue;
            }
            let (_, other, b) = self.possibles[frame.next];
            let atom = frame.atom;
            frame.next += 1;
            match colors[other] {
                Color::White => {
                    colors[other] = Color::Grey;
                    let (s, e) = self.cycle_possibles(other, Some(b), colors);
                    frames.push(CycleFrame {
                        atom: other,
                        start: s,
                        end: e,
                        next: s,
                    });
                }
                Color::Grey => {
                    self.ring_closures[other].push(b);
                    self.ring_closures[atom].push(b);
                }
                Color::Black => {}
            }
        }
    }

    /// The opening part of a `dfsBuildStack` call: the atom, its ring
    /// closures and its sorted destinations.
    fn enter_atom(
        &mut self,
        atom: usize,
        in_bond: Option<usize>,
        colors: &mut [Color],
    ) -> Result<StackFrame, RdkitSmilesError> {
        let mol = self.mol;
        self.stack.push(StackElem::Atom(atom));
        colors[atom] = Color::Grey;
        let keep_trav = mol.atoms[atom].chiral != ChiralTag::Unspecified;
        let mut trav: Vec<usize> = if keep_trav {
            Vec::with_capacity(mol.degree(atom))
        } else {
            Vec::new()
        };
        if let Some(b) = in_bond
            && keep_trav
        {
            trav.push(b);
        }
        let closures = std::mem::take(&mut self.ring_closures[atom]);
        if !closures.is_empty() {
            let mut rings_closed = Vec::new();
            for &b in &closures {
                if keep_trav {
                    trav.push(b);
                }
                if let Some(ring_idx) = self.ring_closure_idx[b] {
                    self.stack.push(StackElem::Bond(b, atom));
                    self.stack.push(StackElem::Ring(ring_idx));
                    rings_closed.push(ring_idx as usize - 1);
                } else {
                    let lowest =
                        self.cycles_available
                            .iter()
                            .position(|&x| x)
                            .ok_or_else(|| {
                                RdkitSmilesError::Unsupported(
                                    "Too many rings open at once. SMILES cannot be generated."
                                        .into(),
                                )
                            })?;
                    self.cycles_available[lowest] = false;
                    let ring_idx = lowest as u32 + 1;
                    self.ring_closure_idx[b] = Some(ring_idx);
                    self.stack.push(StackElem::Ring(ring_idx));
                }
            }
            for r in rings_closed {
                self.cycles_available[r] = true;
            }
        }
        let start = self.possibles.len();
        for &b in &mol.atom_bonds[atom] {
            if self.bonds_in_play.is_some_and(|bp| !bp[b]) {
                continue;
            }
            if Some(b) == in_bond {
                continue;
            }
            let other = mol.bonds[b].other(atom);
            // `seenFromHere`: the atom and its ring-closure partners.
            if colors[other] != Color::White
                || other == atom
                || closures.iter().any(|&c| mol.bonds[c].other(atom) == other)
            {
                continue;
            }
            let mut rank = i64::from(self.ranks[other]);
            if let Some(rng) = self.rng.as_deref_mut() {
                rank = i64::from(rng.next_u32());
            } else if mol.num_bond_rings(b) != 0 {
                rank += (MAX_BONDTYPE - self.bond_type_value(b)) * MAX_NATOMS * MAX_NATOMS;
            }
            self.possibles.push((rank as i32, other, b));
        }
        self.possibles[start..].sort_by_key(|p| p.0);
        self.ring_closures[atom] = closures;
        Ok(StackFrame {
            atom,
            start,
            end: self.possibles.len(),
            next: start,
            trav,
            keep_trav,
            close_branch: false,
        })
    }

    /// `dfsBuildStack`, with an explicit stack instead of recursion.
    fn build_stack(&mut self, start: usize, colors: &mut [Color]) -> Result<(), RdkitSmilesError> {
        let first = self.enter_atom(start, None, colors)?;
        let mut frames = Vec::with_capacity(self.mol.atoms.len());
        frames.push(first);
        while let Some(frame) = frames.last_mut() {
            if frame.close_branch {
                self.stack.push(StackElem::BranchClose);
                frame.close_branch = false;
            }
            let np = frame.end;
            let mut child = None;
            while frame.next < np {
                let k = frame.next;
                let (_, other, b) = self.possibles[k];
                frame.next += 1;
                if colors[other] != Color::White {
                    continue;
                }
                if frame.keep_trav {
                    frame.trav.push(b);
                }
                if k + 1 != np {
                    self.stack.push(StackElem::BranchOpen);
                    frame.close_branch = true;
                }
                self.stack.push(StackElem::Bond(b, frame.atom));
                child = Some((other, b));
                break;
            }
            match child {
                Some((other, b)) => {
                    let f = self.enter_atom(other, Some(b), colors)?;
                    frames.push(f);
                }
                None => {
                    let done = frames.pop().expect("frame");
                    self.possibles.truncate(done.start);
                    self.traversal_bond_order[done.atom] = done.trav;
                    colors[done.atom] = Color::Black;
                }
            }
        }
        Ok(())
    }
}

/// Result of [`canonicalize_fragment`].
pub(crate) struct Canonicalized {
    pub stack: Vec<StackElem>,
}

/// Label rings connected by shared bonds. Rings meeting only at a spiro
/// atom retain separate labels.
fn bond_fused_ring_systems(rings: &RingInfo) -> Vec<usize> {
    let mut systems = vec![usize::MAX; rings.bond_rings.len()];
    let mut pending = Vec::new();
    for root in 0..systems.len() {
        if systems[root] != usize::MAX {
            continue;
        }
        systems[root] = root;
        pending.push(root);
        while let Some(ring) = pending.pop() {
            for &bond in &rings.bond_rings[ring] {
                for &neighbor in rings.bond_members(bond) {
                    if systems[neighbor] == usize::MAX {
                        systems[neighbor] = root;
                        pending.push(neighbor);
                    }
                }
            }
        }
    }
    systems
}

fn ring_stereo_group_can_be_normalized(
    atom: usize,
    partners: &[i32],
    rings: &RingInfo,
    systems: &[usize],
) -> bool {
    let any_ring_in_system = |atom: usize, system| {
        rings
            .atom_members(atom)
            .iter()
            .any(|&ring| systems[ring] == system)
    };
    rings.atom_members(atom).iter().any(|&ring| {
        let system = systems[ring];
        partners
            .iter()
            .all(|partner| any_ring_in_system((partner.unsigned_abs() - 1) as usize, system))
    })
}

/// Legacy perception can link centers across spiro junctions. For output,
/// keep those atoms' individual parities instead of choosing a common
/// relative orientation for stereocentres in independent rings (RDKit #9391).
fn prepare_ring_stereo(mol: &mut Mol, isomeric: bool) -> Vec<bool> {
    if isomeric
        // RDKit's SMARTS writer works without ring information and keeps the
        // links as perceived.
        && let Some(rings) = &mol.rings
        && !rings.atom_rings.is_empty()
        && mol
            .atoms
            .iter()
            .any(|atom| atom.ring_stereo_atoms.is_some())
    {
        let systems = bond_fused_ring_systems(rings);
        for (a, atom) in mol.atoms.iter_mut().enumerate() {
            if let Some(linked) = &atom.ring_stereo_atoms
                && !ring_stereo_group_can_be_normalized(a, linked, rings, &systems)
            {
                atom.ring_stereo_atoms = None;
            }
        }
    }
    vec![false; mol.atoms.len()]
}

/// `chiralAtomNeedsTagInversion` with the property cache in place.
fn chiral_atom_needs_tag_inversion(
    mol: &Mol,
    a: usize,
    is_first: bool,
    num_closures: usize,
) -> bool {
    let atom = &mol.atoms[a];
    let fourth_valence = atom.num_explicit_hs == 1
        || (!mol.needs_update_property_cache(a) && mol.implicit_valence(a) == 1)
        || atom.single_h_query;
    let unsaturated = mol.atom_bonds[a]
        .iter()
        .any(|&b| mol.bonds[b].bt.as_double() > 1.0);
    mol.degree(a) == 3
        && ((is_first && fourth_valence) || (!fourth_valence && num_closures == 1 && !unsaturated))
}

/// `Canon::canonicalizeFragment(mol, atomIdx, colors, ranks, molStack, ...,
/// doIsomericSmiles=true, doRandom=false, doChiralInversions=true)` for a
/// whole (connected) molecule. Updates chiral tags and bond directions in
/// `mol` as RDKit does.
pub(crate) fn canonicalize_fragment(
    mol: &mut Mol,
    start: usize,
    ranks: &[u32],
    isomeric: bool,
) -> Result<Canonicalized, RdkitSmilesError> {
    let mut colors = vec![Color::White; mol.atoms.len()];
    canonicalize_fragment_with(
        mol,
        start,
        ranks,
        isomeric,
        &mut colors,
        &FragmentScope::default(),
        None,
    )
}

/// The atoms and bonds `canonicalizeFragment` may use (`atomsInPlay`,
/// `bondsInPlay`; `None`: all).
#[derive(Default, Clone, Copy)]
pub(crate) struct FragmentScope<'a> {
    pub atoms: Option<&'a [bool]>,
    pub bonds: Option<&'a [bool]>,
}

/// `Canon::canonicalizeFragment` with the caller's `colors` (atoms the
/// traversal visits end up black), `atomsInPlay`/`bondsInPlay` and, for
/// `doRandom`, RDKit's random generator.
/// Tetrahedral atom `a` keeps its parity through the output order. The
/// reference atom of an OR/AND group is instead written `@` (CCW) and the
/// group's other atoms follow it (RDKit `canonicalizeFragment`).
fn orient_tetrahedral(mol: &mut Mol, a: usize, swaps_odd: bool) {
    let Some(sg) = mol.atoms[a]
        .stereo_group_ref
        .filter(|&sg| sg < mol.stereo_groups.len())
    else {
        if swaps_odd {
            mol.atoms[a].invert_chirality();
        }
        return;
    };
    let swap_it = mol.atoms[a].chiral == ChiralTag::Cw;
    if swap_it {
        mol.atoms[a].invert_chirality();
    }
    if swap_it || swaps_odd {
        for other in mol.stereo_groups[sg].atoms.clone() {
            if other != a {
                mol.atoms[other].invert_chirality();
            }
        }
    }
}

// At a cubane-like vertex three four-membered faces meet. Choosing an
// arbitrary reference for its linked group can invert individual centers.
fn ring_stereo_includes_cubane_vertex(mol: &Mol, atom: usize, linked: &[i32]) -> bool {
    let Some(rings) = &mol.rings else {
        return false;
    };
    std::iter::once(atom)
        .chain(linked.iter().map(|link| (link.unsigned_abs() - 1) as usize))
        .any(|index| {
            let faces: Vec<usize> = rings
                .atom_members(index)
                .iter()
                .copied()
                .filter(|&ring| rings.atom_rings[ring].len() == 4)
                .take(3)
                .collect();
            // Bicyclo[1.1.1]pentane also has three four-rings at a bridgehead,
            // but they span only five atoms (a cube corner spans seven), and
            // RDKit does orient its two bridgeheads together.
            let atoms: std::collections::HashSet<usize> = faces
                .iter()
                .flat_map(|&ring| rings.atom_rings[ring].iter().copied())
                .collect();
            faces.len() == 3 && atoms.len() > 5
        })
}

fn orient_linked_ring_centers(
    mol: &mut Mol,
    atom: usize,
    linked: &[i32],
    swaps_odd: &[bool],
    atom_visit: &[usize],
    adjusted: &mut [bool],
) {
    if ring_stereo_includes_cubane_vertex(mol, atom, linked) {
        if swaps_odd[atom] {
            mol.atoms[atom].invert_chirality();
        }
        return;
    }

    if !adjusted[atom] {
        mol.atoms[atom].chiral = ChiralTag::Ccw;
        adjusted[atom] = true;
    }
    for &link in linked {
        let neighbor = (link.unsigned_abs() - 1) as usize;
        if adjusted[neighbor] || atom_visit[neighbor] <= atom_visit[atom] {
            continue;
        }
        mol.atoms[neighbor].chiral = mol.atoms[atom].chiral;
        if (link < 0) ^ swaps_odd[atom] ^ swaps_odd[neighbor] {
            mol.atoms[neighbor].invert_chirality();
        }
        adjusted[neighbor] = true;
    }
}

pub(crate) fn canonicalize_fragment_with(
    mol: &mut Mol,
    start: usize,
    ranks: &[u32],
    isomeric: bool,
    colors: &mut [Color],
    scope: &FragmentScope<'_>,
    rng: Option<&mut MinstdRand>,
) -> Result<Canonicalized, RdkitSmilesError> {
    let n = mol.atoms.len();
    let nb = mol.bonds.len();
    let (stack, ring_closures, traversal_bond_order, ring_closure_idx) = {
        let mut t = Traversal {
            mol,
            ranks,
            ring_closures: vec![Vec::new(); n],
            traversal_bond_order: vec![Vec::new(); n],
            cycles_available: vec![true; MAX_CYCLES],
            ring_closure_idx: vec![None; nb],
            stack: Vec::with_capacity(4 * n),
            possibles: Vec::with_capacity(2 * nb + 2),
            bonds_in_play: scope.bonds,
            rng,
        };
        let mut tcolors = colors.to_vec();
        t.find_cycles(start, &mut tcolors);
        t.build_stack(start, colors)?;
        (
            t.stack,
            t.ring_closures,
            t.traversal_bond_order,
            t.ring_closure_idx,
        )
    };

    // Traversal-order parity of every chiral atom.
    let first_idx = match stack.first() {
        Some(StackElem::Atom(a)) => *a,
        _ => return Err(RdkitSmilesError::Unsupported("empty traversal".into())),
    };
    let mut num_swaps_odd = vec![false; n];
    let mut permutation = vec![0u32; n];
    for a in 0..n {
        if !isomeric || scope.atoms.is_some_and(|ap| !ap[a]) {
            continue;
        }
        if mol.atoms[a].chiral == ChiralTag::Unspecified {
            continue;
        }
        if let Some(bp) = scope.bonds
            && mol.atom_bonds[a].iter().any(|&b| !bp[b])
        {
            mol.atoms[a].broken_chirality = true;
        }
        if mol.atoms[a].broken_chirality {
            continue;
        }
        let nontet = mol.atoms[a].chiral.nontet();
        if !is_atom_potential_tetrahedral_center(mol, a) && nontet.is_none() {
            continue;
        }
        let perm = if nontet.is_some() {
            mol.atoms[a].chiral_perm
        } else {
            0
        };
        let first_in_part = a == first_idx;
        let mut order = traversal_bond_order[a].clone();
        if order.len() < mol.degree(a) {
            for &b in &mol.atom_bonds[a] {
                if !order.contains(&b) {
                    order.push(b);
                }
            }
        }
        if perm != 0 {
            // The permutation relative to the output order (with implicit
            // ligands where SMILES puts them).
            let mut probe: Vec<Option<usize>> = order.iter().map(|&b| Some(b)).collect();
            insert_implicit_nbors(&mut probe, nontet.expect("non-tetrahedral"), first_in_part);
            permutation[a] = mol.chiral_permutation(a, &probe, false);
            continue;
        }
        let mut odd = mol.perturbation_is_odd(a, &order);
        if chiral_atom_needs_tag_inversion(mol, a, first_in_part, ring_closures[a].len()) {
            odd = !odd;
        }
        num_swaps_odd[a] = odd;
    }

    let mut atom_visit = vec![0usize; n];
    let mut bond_visit = vec![0usize; nb];
    // Positions start at 1: RDKit 2026.09 uses 0 for atoms and bonds
    // outside the traversal.
    for (pos, e) in stack.iter().enumerate().map(|(i, e)| (i + 1, e)) {
        match *e {
            StackElem::Atom(a) => atom_visit[a] = pos,
            StackElem::Bond(b, _) => {
                bond_visit[b] = pos;
                mol.bonds[b].dir = BondDir::None;
            }
            _ => {}
        }
    }

    let mut st = DirState {
        bond_dir_counts: vec![0i8; nb],
        atom_dir_counts: vec![0i8; n],
        bond_visit,
        atom_visit,
        ring_closure: ring_closure_idx.iter().map(|x| x.is_some()).collect(),
    };
    canonicalize_double_bonds(mol, &mut st, &stack)?;

    // Chirality relative to the output order (incl. ring stereo).
    let mut ring_adjusted = prepare_ring_stereo(mol, isomeric);
    for e in &stack {
        let StackElem::Atom(a) = *e else { continue };
        if !isomeric
            || mol.atoms[a].chiral == ChiralTag::Unspecified
            || mol.atoms[a].broken_chirality
        {
            continue;
        }
        if let Some(linked) = mol.atoms[a].ring_stereo_atoms.clone() {
            orient_linked_ring_centers(
                mol,
                a,
                &linked,
                &num_swaps_odd,
                &st.atom_visit,
                &mut ring_adjusted,
            );
        } else if mol.atoms[a].chiral.is_tetrahedral() {
            orient_tetrahedral(mol, a, num_swaps_odd[a]);
        } else if permutation[a] != 0 {
            mol.atoms[a].chiral_perm = permutation[a];
        }
    }

    remove_unwanted_bond_dir_specs(mol, &mut st, &stack);
    remove_redundant_bond_dir_specs(mol, &mut st, &stack);
    Ok(Canonicalized { stack })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn canonical(text: &str) -> Result<String, RdkitSmilesError> {
        let molecule = crate::parse(text).expect("test SMILES parses");
        super::super::rdkit_canonical_smiles(&molecule)
    }

    #[test]
    fn smarts_orients_linked_ring_centres() {
        let molecule = crate::parse("C[C@@H]1CC[C@H](C)CC1").unwrap();
        assert_eq!(
            super::super::rdkit_smarts(&molecule, true, None).unwrap(),
            "[#6]-[#6@H]1-[#6]-[#6]-[#6@@H](-[#6])-[#6]-[#6]-1"
        );
    }

    #[test]
    fn bicyclopentane_bridgeheads_are_oriented_together() {
        // Three four-rings meet at a bridgehead, as at a cube corner, but
        // RDKit 2026.09.3 still orients the pair.
        let written = canonical("F[C@@]12C[C@@](Cl)(C1)C2").unwrap();
        assert_eq!(written, "F[C@]12C[C@](Cl)(C1)C2");
    }

    #[test]
    fn cubane_ring_centers_keep_their_configuration_on_write() {
        // RDKit #9907: the cage tags must stay attached to the same
        // configurations even when the output changes traversal order.
        let input = "CN[C@]12[C@H]3[C@@H]4[C@H]1[C@H]1[C@@H]2[C@H]3[C@@]41[C@@H](C)C(=O)O";
        let molecule = crate::parse(input).unwrap();
        let expected = crate::canonical_smiles(&molecule);
        let first = canonical(input).unwrap();
        assert_eq!(canonical(&first).unwrap(), first);

        let random =
            super::super::rdkit_random_smiles(&molecule, 16, 42, &Default::default()).unwrap();
        for written in std::iter::once(first).chain(random) {
            assert_eq!(
                crate::canonical_smiles(&crate::parse(&written).unwrap()),
                expected,
                "{written}"
            );
        }
    }

    #[test]
    fn conjugated_and_branched_direction_conflicts_are_canonicalized() {
        let cases = [
            "F/C(Cl)=C(/Br)I",
            "F/C(Cl)=C(\\Br)I",
            "F/C(Cl)=C(/Br)\\C=C(/I)N",
            "F/C=C/C=C/F",
            "F/C=C\\C=C/F",
            "C/C=C1\\CCCC/C1=C/C",
            "C/C=C(/C)\\C(=C(/F)Cl)Br",
            "F/C=C(/Cl)C(/Br)=C(/I)N",
            "F/C=C(/Cl)C(\\Br)=C(\\I)N",
            "C1(/F)=C(/Cl)C(/Br)=C(/I)C1",
        ];
        for text in cases {
            let first = canonical(text).unwrap_or_else(|e| panic!("{text}: {e}"));
            let second = canonical(&first).unwrap_or_else(|e| panic!("{text} -> {first}: {e}"));
            assert_eq!(first, second, "{text}");
        }
    }

    #[test]
    fn rooted_bridgeheads_round_trip_with_implicit_or_explicit_hydrogen() {
        // RDKit #9646. Maps keep correspondence at the two bridgeheads.
        let input = "[CH:1]1=[CH:2][C@H:3]2[O:4][C@@H:5]1[CH2:6][CH2:7]2";
        for implicit in [false, true] {
            let mut molecule = crate::parse(input).unwrap();
            if implicit {
                for atom in [chematic_core::AtomIdx(2), chematic_core::AtomIdx(4)] {
                    molecule.set_hydrogen_count(atom, None);
                }
            }
            let expected = super::super::rdkit_canonical_smiles(&molecule).unwrap();
            for root in [0, 2, 4] {
                let options = super::super::RdkitSmilesParams {
                    canonical: false,
                    rooted_at_atom: Some(root),
                    ..Default::default()
                };
                let written = super::super::rdkit_smiles(&molecule, &options).unwrap();
                assert_eq!(canonical(&written).unwrap(), expected, "{written}");
            }
        }
    }

    #[test]
    fn spiro_stereoisomers_are_stable_under_rdkit_compatible_writing() {
        // RDKit #9391 is also reproducible with carbon in place of nitrogen.
        for input in [
            "C[N@+]1(F)CCC2(CC[C@H](Cl)CC2)CC1",
            "C[C@]1(F)CCC2(CC[C@H](Cl)CC2)CC1",
        ] {
            let first = canonical(input).unwrap();
            let second = canonical(&first).unwrap();
            assert_eq!(first, second, "{input}");
            let original = crate::parse(input).unwrap();
            let written = crate::parse(&first).unwrap();
            assert_eq!(
                crate::canonical_smiles(&original),
                crate::canonical_smiles(&written),
                "{input} -> {first}"
            );
            assert_eq!(
                first
                    .split(']')
                    .filter(|bracket| bracket.contains('@'))
                    .count(),
                2,
                "{first}"
            );
        }
    }

    #[test]
    fn low_level_direction_helpers_cover_conflict_and_cleanup_states() {
        let molecule = crate::parse("F/C(Cl)=C(/Br)I").unwrap();
        let mut mol = super::super::parse::from_chematic(&molecule).unwrap();
        let mut st = DirState {
            bond_dir_counts: vec![1; mol.bonds.len()],
            atom_dir_counts: vec![2; mol.atoms.len()],
            bond_visit: (0..mol.bonds.len()).collect(),
            atom_visit: (0..mol.atoms.len()).collect(),
            ring_closure: vec![false; mol.bonds.len()],
        };
        let directional = mol
            .bonds
            .iter()
            .enumerate()
            .filter_map(|(i, b)| b.can_have_direction().then_some(i))
            .collect::<Vec<_>>();
        assert!(directional.len() >= 2);
        let first = Side {
            bond: directional[0],
            flipped: false,
        };
        let second = Side {
            bond: directional[1],
            flipped: true,
        };
        let before = mol.bonds[second.bond].dir;
        set_direction_from_neighboring_bond(&mut mol, first, second);
        assert_ne!(mol.bonds[second.bond].dir, before);
        let _ = same_side_dirs_are_compatible(&mol, first, second);

        let stack = directional
            .iter()
            .copied()
            .map(|b| StackElem::Bond(b, mol.bonds[b].begin))
            .collect::<Vec<_>>();
        remove_unwanted_bond_dir_specs(&mut mol, &mut st, &stack);
        remove_redundant_bond_dir_specs(&mut mol, &mut st, &stack);
    }

    #[test]
    fn double_bond_conflict_solver_covers_all_consistency_combinations() {
        let molecule = crate::parse("F/C(Cl)=C(/Br)I").unwrap();
        let mut mol = super::super::parse::from_chematic(&molecule).unwrap();
        let dbl = mol
            .bonds
            .iter()
            .position(|bond| bond.bt == BondType::Double)
            .expect("test molecule has a double bond");
        let atom1 = mol.bonds[dbl].begin;
        let atom2 = mol.bonds[dbl].end;
        let sides = |atom: usize| {
            let mut bonds = mol.atom_bonds[atom]
                .iter()
                .copied()
                .filter(|&bond| bond != dbl)
                .map(|bond| Side {
                    bond,
                    flipped: mol.bonds[bond].end == atom,
                })
                .collect::<Vec<_>>();
            bonds.sort_by_key(|side| side.bond);
            assert_eq!(bonds.len(), 2);
            (bonds[0], bonds[1])
        };
        let (first1, second1) = sides(atom1);
        let (first2, second2) = sides(atom2);
        mol.bonds[dbl].stereo = BondStereo::E;
        mol.bonds[dbl].stereo_atoms = vec![
            mol.bonds[first1.bond].other(atom1),
            mol.bonds[first2.bond].other(atom2),
        ];
        mol.bonds[first1.bond].dir = BondDir::EndUpRight;
        mol.bonds[second1.bond].dir = BondDir::EndDownRight;
        mol.bonds[first2.bond].dir = BondDir::EndUpRight;
        mol.bonds[second2.bond].dir = BondDir::EndDownRight;

        for (consistent1, consistent2) in
            [(true, true), (true, false), (false, true), (false, false)]
        {
            let mut st = DirState {
                bond_dir_counts: vec![1; mol.bonds.len()],
                atom_dir_counts: vec![2; mol.atoms.len()],
                bond_visit: (0..mol.bonds.len()).collect(),
                atom_visit: (1..=mol.atoms.len()).collect(),
                ring_closure: vec![false; mol.bonds.len()],
            };
            let result = handle_dir_conflicts_across_double_bond(
                &mol,
                &mut st,
                dbl,
                atom1,
                consistent1,
                first1,
                (!consistent1).then_some(second1),
                atom2,
                consistent2,
                first2,
                (!consistent2).then_some(second2),
            );
            assert!(result.is_ok(), "{consistent1}/{consistent2}: {result:?}");
        }

        let mut unstereo = mol.clone();
        unstereo.bonds[dbl].stereo = BondStereo::None;
        assert!(get_reference_direction(&unstereo, dbl, atom1, atom2, first1, first2).is_err());

        let mut unvisited = DirState {
            bond_dir_counts: vec![0; mol.bonds.len()],
            atom_dir_counts: vec![0; mol.atoms.len()],
            bond_visit: vec![0; mol.bonds.len()],
            atom_visit: vec![0; mol.atoms.len()],
            ring_closure: vec![false; mol.bonds.len()],
        };
        let mut copy = mol.clone();
        assert!(canonicalize_double_bond(&mut copy, &mut unvisited, dbl).is_err());
    }
}

#[cfg(test)]
#[path = "canon_direction_tests.rs"]
mod direction_tests;
