//! `/` `\` direction bookkeeping around stereo double bonds.

use super::*;

pub(super) struct DirState {
    pub(super) bond_dir_counts: Vec<i8>,
    pub(super) atom_dir_counts: Vec<i8>,
    pub(super) bond_visit: Vec<usize>,
    pub(super) atom_visit: Vec<usize>,
    /// Bonds carrying `_TraversalRingClosureBond`.
    pub(super) ring_closure: Vec<bool>,
}

/// A bond around a double bond with its "flipped" status.
#[derive(Clone, Copy)]
pub(super) struct Side {
    pub(super) bond: usize,
    pub(super) flipped: bool,
}

pub(super) fn set_direction_from_neighboring_bond(mol: &mut Mol, source: Side, target: Side) {
    let mut dir = mol.bonds[source.bond].dir;
    if source.flipped == target.flipped {
        dir = dir.flipped();
    }
    mol.bonds[target.bond].dir = dir;
}

pub(super) fn get_reference_direction(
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
pub(super) fn fix_conflict_across_double_bond(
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
pub(super) fn handle_dir_conflicts_across_double_bond(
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
pub(super) fn count_side_with_both_set(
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
pub(super) fn count_directed_side(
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

pub(super) fn same_side_dirs_are_compatible(mol: &Mol, first: Side, second: Side) -> bool {
    let should_match = first.flipped != second.flipped;
    let dirs_match = mol.bonds[first.bond].dir == mol.bonds[second.bond].dir;
    dirs_match == should_match
}

/// `Canon::canonicalizeDoubleBond`.
pub(super) fn canonicalize_double_bond(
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

pub(super) fn is_stereo_double(mol: &Mol, b: usize) -> bool {
    mol.bonds[b].bt == BondType::Double && mol.bonds[b].stereo > BondStereo::Any
}

/// `isCanonicalizableStereoDoubleBond` (RDKit 2026.09): a double bond with
/// cis/trans stereo and exactly two stereo atoms.
pub(super) fn canonicalizable_stereo_double(mol: &Mol, b: usize) -> bool {
    is_stereo_double(mol, b) && mol.bonds[b].stereo_atoms.len() == 2
}

/// Drops a double bond's stereo and its stereo atoms.
pub(super) fn clear_bond_stereo(mol: &mut Mol, b: usize) {
    mol.bonds[b].stereo = BondStereo::None;
    mol.bonds[b].stereo_atoms.clear();
}

/// `Canon::canonicalizeDoubleBonds`.
pub(super) fn canonicalize_double_bonds(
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
pub(super) fn remove_unwanted_bond_dir_specs(
    mol: &mut Mol,
    st: &mut DirState,
    stack: &[StackElem],
) {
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
pub(super) fn clear_bond_dirs(mol: &mut Mol, st: &mut DirState, ref_bond: usize, from_atom: usize) {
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
pub(super) fn remove_redundant_bond_dir_specs(
    mol: &mut Mol,
    st: &mut DirState,
    stack: &[StackElem],
) {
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
