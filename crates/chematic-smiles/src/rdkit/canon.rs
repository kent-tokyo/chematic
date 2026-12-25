//! `Canon::canonicalizeFragment` (RDKit 2026.03.1 `Canon.cpp`): the
//! canonical DFS, chirality tags relative to the output order and the
//! `/` `\` directions written around stereo double bonds.

use super::RdkitSmilesError;
use super::mol::{BondDir, BondStereo, BondType, ChiralTag, Mol, RingInfo, insert_implicit_nbors};
use super::stereo::is_atom_potential_tetrahedral_center;
use super::write::MinstdRand;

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

struct DirState {
    bond_dir_counts: Vec<i8>,
    atom_dir_counts: Vec<i8>,
    bond_visit: Vec<usize>,
    atom_visit: Vec<usize>,
    /// Bonds carrying `_TraversalRingClosureBond`.
    ring_closure: Vec<bool>,
}

/// A bond around a double bond with its "flipped" status.
#[derive(Clone, Copy)]
struct Side {
    bond: usize,
    flipped: bool,
}

fn set_direction_from_neighboring_bond(mol: &mut Mol, source: Side, target: Side) {
    let mut dir = mol.bonds[source.bond].dir;
    if source.flipped == target.flipped {
        dir = dir.flipped();
    }
    mol.bonds[target.bond].dir = dir;
}

fn get_reference_direction(
    mol: &Mol,
    dbl: usize,
    ref_atom: usize,
    target_atom: usize,
    ref_ctrl: Side,
    target: Side,
) -> Result<BondDir, RdkitSmilesError> {
    let dbond = &mol.bonds[dbl];
    let mut dir = match dbond.stereo {
        BondStereo::E => mol.bonds[ref_ctrl.bond].dir,
        BondStereo::Z => mol.bonds[ref_ctrl.bond].dir.flipped(),
        _ => BondDir::None,
    };
    if dir == BondDir::None {
        return Err(RdkitSmilesError::Unsupported("stereo not set".into()));
    }
    let stereo_atoms = &dbond.stereo_atoms;
    if mol.degree(ref_atom) == 3
        && !stereo_atoms.contains(&mol.bonds[ref_ctrl.bond].other(ref_atom))
    {
        dir = dir.flipped();
    }
    if mol.degree(target_atom) == 3
        && !stereo_atoms.contains(&mol.bonds[target.bond].other(target_atom))
    {
        dir = dir.flipped();
    }
    if ref_ctrl.flipped != target.flipped {
        dir = dir.flipped();
    }
    Ok(dir)
}

/// `fixConflictAcrossDoubleBond`. RDKit iterates over copies of the two
/// bonds, so its "other bond" is always the first one.
#[allow(clippy::too_many_arguments)]
fn fix_conflict_across_double_bond(
    mol: &Mol,
    st: &mut DirState,
    dbl: usize,
    atom: usize,
    first: Side,
    second: Side,
    ref_atom: usize,
    ref_bond: Side,
) -> Result<bool, RdkitSmilesError> {
    for side in [first, second] {
        let other_bond = first.bond;
        let other_idx = mol.bonds[other_bond].other(atom);
        if st.atom_dir_counts[other_idx] != 2 {
            continue;
        }
        let expected = get_reference_direction(mol, dbl, ref_atom, atom, ref_bond, side)?;
        if expected == mol.bonds[side.bond].dir {
            st.bond_dir_counts[other_bond] = 0;
            st.atom_dir_counts[atom] -= 1;
            st.atom_dir_counts[other_idx] -= 1;
            return Ok(true);
        }
    }
    Ok(false)
}

#[allow(clippy::too_many_arguments)]
fn handle_dir_conflicts_across_double_bond(
    mol: &Mol,
    st: &mut DirState,
    dbl: usize,
    atom1: usize,
    atom1_consistent: bool,
    first1: Side,
    second1: Option<Side>,
    atom2: usize,
    atom2_consistent: bool,
    first2: Side,
    second2: Option<Side>,
) -> Result<bool, RdkitSmilesError> {
    if atom1_consistent && atom2_consistent {
        let expected = get_reference_direction(mol, dbl, atom1, atom2, first1, first2)?;
        Ok(expected == mol.bonds[first2.bond].dir)
    } else if !atom2_consistent && atom1_consistent {
        let second2 = second2.expect("inconsistent side has two bonds");
        fix_conflict_across_double_bond(mol, st, dbl, atom2, first2, second2, atom1, first1)
    } else if !atom1_consistent && atom2_consistent {
        let second1 = second1.expect("inconsistent side has two bonds");
        fix_conflict_across_double_bond(mol, st, dbl, atom1, first1, second1, atom2, first2)
    } else {
        let second1 = second1.expect("inconsistent side has two bonds");
        let second2 = second2.expect("inconsistent side has two bonds");
        for a1b in [first1, second1] {
            for a2b in [first2, second2] {
                let expected = get_reference_direction(mol, dbl, atom1, atom2, a1b, a2b)?;
                if expected == mol.bonds[a2b.bond].dir {
                    // Copies again: the "other" bonds are the first ones.
                    let a1_other = first1.bond;
                    let a1_other_idx = mol.bonds[a1_other].other(atom1);
                    if st.atom_dir_counts[a1_other_idx] != 2 {
                        continue;
                    }
                    let a2_other = first2.bond;
                    let a2_other_idx = mol.bonds[a2_other].other(atom2);
                    if a1_other_idx == a2_other_idx {
                        continue;
                    }
                    if st.atom_dir_counts[a2_other_idx] != 2 {
                        continue;
                    }
                    st.bond_dir_counts[a1_other] = 0;
                    st.atom_dir_counts[atom1] -= 1;
                    st.atom_dir_counts[a1_other_idx] -= 1;
                    st.bond_dir_counts[a2_other] = 0;
                    st.atom_dir_counts[atom2] -= 1;
                    st.atom_dir_counts[a2_other_idx] -= 1;
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
}

/// Count the neighbouring single bonds of one double-bond end when both ends
/// already carry directions: a still-undirected bond copies its direction
/// from the other neighbour. False when both neighbours were directed and
/// disagree.
fn count_side_with_both_set(
    mol: &mut Mol,
    st: &mut DirState,
    atom: usize,
    first: Side,
    second: Option<Side>,
) -> bool {
    let mut consistent = true;
    if let Some(sec) = second {
        if st.bond_dir_counts[first.bond] == 0 {
            set_direction_from_neighboring_bond(mol, sec, first);
        } else if st.bond_dir_counts[sec.bond] == 0 {
            set_direction_from_neighboring_bond(mol, first, sec);
        } else {
            consistent = same_side_dirs_are_compatible(mol, first, sec);
        }
        st.bond_dir_counts[sec.bond] += 1;
        st.atom_dir_counts[atom] += 1;
    }
    st.bond_dir_counts[first.bond] += 1;
    st.atom_dir_counts[atom] += 1;
    consistent
}

/// Count the neighbouring single bonds of the one double-bond end that
/// already carries a direction, and return the bond that controls it.
fn count_directed_side(
    mol: &mut Mol,
    st: &mut DirState,
    atom: usize,
    first: Side,
    second: Option<Side>,
) -> Result<Side, RdkitSmilesError> {
    if st.bond_dir_counts[first.bond] > 0 {
        st.bond_dir_counts[first.bond] += 1;
        st.atom_dir_counts[atom] += 1;
        if let Some(sec) = second
            && st.bond_dir_counts[sec.bond] != 0
        {
            // Incompatible directions only log a warning in RDKit.
            st.bond_dir_counts[sec.bond] += 1;
            st.atom_dir_counts[atom] += 1;
        }
        return Ok(first);
    }
    let sec = second
        .ok_or_else(|| RdkitSmilesError::Unsupported("inconsistent double bond state".into()))?;
    set_direction_from_neighboring_bond(mol, sec, first);
    st.bond_dir_counts[sec.bond] += 1;
    st.bond_dir_counts[first.bond] += 1;
    st.atom_dir_counts[atom] += 2;
    Ok(sec)
}

fn same_side_dirs_are_compatible(mol: &Mol, first: Side, second: Side) -> bool {
    let should_match = first.flipped != second.flipped;
    let dirs_match = mol.bonds[first.bond].dir == mol.bonds[second.bond].dir;
    dirs_match == should_match
}

/// `Canon::canonicalizeDoubleBond`.
fn canonicalize_double_bond(
    mol: &mut Mol,
    st: &mut DirState,
    dbl: usize,
) -> Result<(), RdkitSmilesError> {
    let mut atom1 = mol.bonds[dbl].begin;
    let mut atom2 = mol.bonds[dbl].end;
    if st.atom_visit[atom1] == 0 && st.atom_visit[atom2] == 0 {
        // RDKit's precondition (raised as a RuntimeError): a stereo double
        // bond next to the fragment with neither atom after the first.
        return Err(RdkitSmilesError::Unsupported(
            "Pre-condition Violation: neither end atom traversed".into(),
        ));
    }
    if !matches!(mol.degree(atom1), 2 | 3) || !matches!(mol.degree(atom2), 2 | 3) {
        return Ok(());
    }
    if st.atom_visit[atom1] >= st.atom_visit[atom2] {
        std::mem::swap(&mut atom1, &mut atom2);
    }
    let num_bonds = mol.bonds.len();
    let find = |mol: &Mol, st: &DirState, atom: usize| {
        let mut first: Option<usize> = None;
        let mut second: Option<usize> = None;
        let mut dir_set = false;
        let mut first_visit = num_bonds + 1;
        for &b in &mol.atom_bonds[atom] {
            if b == dbl || !mol.bonds[b].can_set_double_bond_stereo() {
                continue;
            }
            if st.bond_dir_counts[b] > 0 {
                dir_set = true;
            }
            if first.is_none() || st.bond_visit[b] < first_visit {
                if first.is_some() {
                    second = first;
                }
                first = Some(b);
                first_visit = st.bond_visit[b];
            } else {
                second = Some(b);
            }
        }
        (first, second, dir_set)
    };
    let (f1, s1, dir1_set) = find(mol, st, atom1);
    let (f2, s2, dir2_set) = find(mol, st, atom2);
    let (Some(f1), Some(f2)) = (f1, f2) else {
        return Ok(());
    };
    // "Flipped": the anchor is written after atom1, or before atom2.
    let flipped1 = |b: usize| {
        let anchor = mol.bonds[b].other(atom1);
        (st.atom_visit[atom1] < st.atom_visit[anchor]) != st.ring_closure[b]
    };
    let flipped2 = |b: usize| {
        let anchor = mol.bonds[b].other(atom2);
        (st.atom_visit[anchor] < st.atom_visit[atom2]) != st.ring_closure[b]
    };
    let first1 = Side {
        bond: f1,
        flipped: flipped1(f1),
    };
    let second1 = s1.map(|b| Side {
        bond: b,
        flipped: flipped1(b),
    });
    let first2 = Side {
        bond: f2,
        flipped: flipped2(f2),
    };
    let second2 = s2.map(|b| Side {
        bond: b,
        flipped: flipped2(b),
    });

    if dir1_set && dir2_set {
        let atom1_consistent = count_side_with_both_set(mol, st, atom1, first1, second1);

        let atom2_consistent = count_side_with_both_set(mol, st, atom2, first2, second2);

        // A failure only logs a warning in RDKit.
        let _ = handle_dir_conflicts_across_double_bond(
            mol,
            st,
            dbl,
            atom1,
            atom1_consistent,
            first1,
            second1,
            atom2,
            atom2_consistent,
            first2,
            second2,
        )?;
        return Ok(());
    }

    let mut set_from_bond1 = true;
    let mut atom1_ctrl = first1;
    let mut atom2_ctrl = first2;
    if !dir1_set && !dir2_set {
        mol.bonds[first1.bond].dir = BondDir::EndUpRight;
        st.bond_dir_counts[first1.bond] += 1;
        st.atom_dir_counts[atom1] += 1;
    } else if !dir2_set {
        atom1_ctrl = count_directed_side(mol, st, atom1, first1, second1)?;
    } else {
        set_from_bond1 = false;
        atom2_ctrl = count_directed_side(mol, st, atom2, first2, second2)?;
    }

    if set_from_bond1 {
        let dir = get_reference_direction(mol, dbl, atom1, atom2, atom1_ctrl, first2)?;
        mol.bonds[first2.bond].dir = dir;
        st.bond_dir_counts[first2.bond] += 1;
        st.atom_dir_counts[atom2] += 1;
    } else {
        let dir = get_reference_direction(mol, dbl, atom2, atom1, atom2_ctrl, first1)?;
        mol.bonds[first1.bond].dir = dir;
        st.bond_dir_counts[first1.bond] += 1;
        st.atom_dir_counts[atom1] += 1;
    }

    if mol.degree(atom1) == 3
        && let Some(sec) = second1
        && st.bond_dir_counts[sec.bond] == 0
    {
        set_direction_from_neighboring_bond(mol, first1, sec);
        st.bond_dir_counts[sec.bond] += 1;
        st.atom_dir_counts[atom1] += 1;
    }
    if mol.degree(atom2) == 3
        && let Some(sec) = second2
        && st.bond_dir_counts[sec.bond] == 0
    {
        set_direction_from_neighboring_bond(mol, first2, sec);
        st.bond_dir_counts[sec.bond] += 1;
        st.atom_dir_counts[atom2] += 1;
    }
    Ok(())
}

fn is_stereo_double(mol: &Mol, b: usize) -> bool {
    mol.bonds[b].bt == BondType::Double && mol.bonds[b].stereo > BondStereo::Any
}

/// `isCanonicalizableStereoDoubleBond` (RDKit 2026.09): a double bond with
/// cis/trans stereo and exactly two stereo atoms.
fn canonicalizable_stereo_double(mol: &Mol, b: usize) -> bool {
    is_stereo_double(mol, b) && mol.bonds[b].stereo_atoms.len() == 2
}

/// Drops a double bond's stereo and its stereo atoms.
fn clear_bond_stereo(mol: &mut Mol, b: usize) {
    mol.bonds[b].stereo = BondStereo::None;
    mol.bonds[b].stereo_atoms.clear();
}

/// `Canon::canonicalizeDoubleBonds`.
fn canonicalize_double_bonds(
    mol: &mut Mol,
    st: &mut DirState,
    stack: &[StackElem],
) -> Result<(), RdkitSmilesError> {
    let neighboring_stereo_bond = |mol: &Mol, dbl_atom: usize, nbr_bond: usize| -> Option<usize> {
        let other = mol.bonds[nbr_bond].other(dbl_atom);
        mol.atom_bonds[other]
            .iter()
            .copied()
            .find(|&b| b != nbr_bond && canonicalizable_stereo_double(mol, b))
    };
    let mut stereo_nbrs: Vec<Vec<usize>> = vec![Vec::new(); mol.bonds.len()];
    let mut queue: Vec<usize> = Vec::new();
    for e in stack {
        let StackElem::Bond(b, _) = *e else { continue };
        mol.bonds[b].dir = BondDir::None;
        // RDKit 2026.09 also drops the stereo when a stereo atom is not
        // traversed (a fragment that leaves it out).
        if !canonicalizable_stereo_double(mol, b)
            || mol.bonds[b]
                .stereo_atoms
                .iter()
                .any(|&a| st.atom_visit[a] == 0)
        {
            clear_bond_stereo(mol, b);
            continue;
        }
        let mut current = Vec::new();
        for dbl_atom in [mol.bonds[b].begin, mol.bonds[b].end] {
            for &nbr_bond in &mol.atom_bonds[dbl_atom] {
                if !mol.bonds[nbr_bond].can_have_direction() {
                    continue;
                }
                if let Some(nd) = neighboring_stereo_bond(mol, dbl_atom, nbr_bond) {
                    current.push(nd);
                }
            }
        }
        current.sort_by_key(|&x| st.bond_visit[x]);
        stereo_nbrs[b] = current;
        queue.push(b);
    }
    // std::priority_queue: most stereo neighbours first, then the lowest
    // position in the stack.
    queue.sort_by(|&x, &y| {
        stereo_nbrs[y]
            .len()
            .cmp(&stereo_nbrs[x].len())
            .then(st.bond_visit[x].cmp(&st.bond_visit[y]))
    });
    let mut seen = vec![false; mol.bonds.len()];
    for b in queue {
        if seen[b] {
            continue;
        }
        let mut connected = std::collections::VecDeque::from([b]);
        while let Some(cur) = connected.pop_front() {
            if seen[cur] || st.bond_visit[cur] == 0 {
                continue;
            }
            if !canonicalizable_stereo_double(mol, cur) {
                clear_bond_stereo(mol, cur);
                seen[cur] = true;
                continue;
            }
            canonicalize_double_bond(mol, st, cur)?;
            seen[cur] = true;
            for &nbr in &stereo_nbrs[cur] {
                if !seen[nbr] {
                    connected.push_back(nbr);
                }
            }
        }
    }
    Ok(())
}

/// `Canon::removeUnwantedBondDirSpecs`.
fn remove_unwanted_bond_dir_specs(mol: &mut Mol, st: &mut DirState, stack: &[StackElem]) {
    for e in stack {
        let StackElem::Bond(b, _) = *e else { continue };
        if mol.bonds[b].bt != BondType::Double || mol.bonds[b].stereo > BondStereo::Any {
            continue;
        }
        let first_atom = mol.bonds[b].begin;
        let second_atom = mol.bonds[b].end;
        if mol.degree(first_atom) == 1 || mol.degree(second_atom) == 1 {
            continue;
        }
        let mut candidates: Vec<usize> = mol.atom_bonds[first_atom]
            .iter()
            .copied()
            .filter(|&x| st.bond_dir_counts[x] != 0)
            .collect();
        if candidates.is_empty() {
            continue;
        }
        if st.atom_dir_counts[first_atom] != 0 {
            candidates.clear();
        }
        let mut on_second = 0;
        for &x in &mol.atom_bonds[second_atom] {
            if st.bond_dir_counts[x] != 0 {
                candidates.push(x);
                on_second += 1;
            }
        }
        if on_second == 0 {
            continue;
        }
        if st.atom_dir_counts[second_atom] != 0 {
            continue;
        }
        candidates.sort_by_key(|&x| st.bond_visit[x]);
        for cand in candidates {
            let cb = &mol.bonds[cand];
            let other = if cb.begin == first_atom || cb.end == first_atom {
                cb.other(first_atom)
            } else {
                cb.other(second_atom)
            };
            if st.atom_dir_counts[other] == 2 {
                st.bond_dir_counts[cand] = 0;
                mol.bonds[cand].dir = BondDir::None;
                st.atom_dir_counts[other] -= 1;
                break;
            }
        }
    }
}

/// `Canon::clearBondDirs`.
fn clear_bond_dirs(mol: &mut Mol, st: &mut DirState, ref_bond: usize, from_atom: usize) {
    let clear_direction = |mol: &mut Mol, st: &mut DirState, bond: usize| {
        st.bond_dir_counts[bond] -= 1;
        if st.bond_dir_counts[bond] == 0 {
            mol.bonds[bond].dir = BondDir::None;
            st.atom_dir_counts[from_atom] -= 1;
            let other = mol.bonds[bond].other(from_atom);
            if st.atom_dir_counts[other] != 0 {
                st.atom_dir_counts[other] -= 1;
            }
        }
    };
    for o_bond in mol.atom_bonds[from_atom].clone() {
        if o_bond != ref_bond && mol.bonds[o_bond].can_have_direction() {
            let (ob, oe) = (mol.bonds[o_bond].begin, mol.bonds[o_bond].end);
            let (rb, re) = (mol.bonds[ref_bond].begin, mol.bonds[ref_bond].end);
            if st.bond_dir_counts[o_bond] >= st.bond_dir_counts[ref_bond]
                && st.atom_dir_counts[ob] != 1
                && st.atom_dir_counts[oe] != 1
            {
                clear_direction(mol, st, o_bond);
            } else if st.atom_dir_counts[rb] != 1 && st.atom_dir_counts[re] != 1 {
                clear_direction(mol, st, ref_bond);
            }
            break;
        }
    }
}

/// `Canon::removeRedundantBondDirSpecs`.
fn remove_redundant_bond_dir_specs(mol: &mut Mol, st: &mut DirState, stack: &[StackElem]) {
    let clear_from_atom = |mol: &mut Mol, st: &mut DirState, t_bond: usize, atom: usize| {
        if st.atom_dir_counts[atom] < 2 {
            return;
        }
        let has_stereo_double = mol.atom_bonds[atom]
            .iter()
            .any(|&b| b != t_bond && is_stereo_double(mol, b));
        if has_stereo_double {
            clear_bond_dirs(mol, st, t_bond, atom);
        }
    };
    for e in stack {
        let StackElem::Bond(t_bond, left) = *e else {
            continue;
        };
        let right = mol.bonds[t_bond].other(left);
        if mol.bonds[t_bond].can_have_direction() && st.bond_dir_counts[t_bond] != 0 {
            clear_from_atom(mol, st, t_bond, left);
            clear_from_atom(mol, st, t_bond, right);
        } else if mol.bonds[t_bond].dir != BondDir::None {
            mol.bonds[t_bond].dir = BondDir::None;
        }
    }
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
