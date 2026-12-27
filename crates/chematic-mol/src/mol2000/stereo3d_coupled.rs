//! Bounded, fail-closed recovery of ring- and alkene-coupled 3D stereo.
use super::*;

// Two identical terminal methyls or halogens cannot be distinguished by
// stereo elsewhere in the molecule. Keep isotopically different ligands.
fn duplicate_terminal_ligands(mol: &Molecule, center: AtomIdx) -> bool {
    let terminals: Vec<_> = mol
        .neighbors(center)
        .filter_map(|(idx, bond)| {
            let atom = mol.atom(idx);
            if mol.degree(idx) != 1
                || atom.wildcard
                || atom.aromatic
                || atom.charge != 0
                || mol.bond(bond).order != BondOrder::Single
                || !matches!(
                    atom.element,
                    Element::C | Element::F | Element::CL | Element::BR | Element::I
                )
            {
                return None;
            }
            let hydrogens = chematic_core::implicit_hcount(mol, idx);
            if (atom.element == Element::C && hydrogens != 3)
                || (atom.element != Element::C && hydrogens != 0)
            {
                return None;
            }
            Some((atom.element, atom.isotope, hydrogens))
        })
        .collect();
    terminals
        .iter()
        .enumerate()
        .any(|(i, a)| terminals[..i].contains(a))
}

/// Keep only potential tetrahedral centres resolved by the accurate CIP engine.
/// Failure or an unresolved comparison never authorizes a geometry assignment.
///
/// RDKit does not list every stereocentre as potential, so spiro, ring-fusion
/// and symmetric-ligand atoms are also considered. A lower-case r or s on an
/// unlisted atom depends on other centres: it is kept only if inverting that
/// atom alone gives a different molecule.
fn resolved_potential_centers(mol: &Molecule, wanted: &[AtomIdx]) -> Option<Vec<usize>> {
    use chematic_core::CipCode;
    let potential = chematic_smiles::rdkit_potential_tetrahedral_indices(mol).ok()?;
    let ring_flags = chematic_perception::ring_bond_flags(mol);
    let ring_bond_count = |idx: AtomIdx| {
        mol.neighbors(idx)
            .filter(|(_, bond)| ring_flags[bond.0 as usize])
            .count()
    };
    let inversion = InversionTest::new(mol, &ring_flags);
    let classes = std::cell::OnceCell::new();
    // Other unlisted carbons can only be r or s: two branched ligands of one
    // topological class that differ in stereo alone.
    let paired_stereo_branches = |idx: AtomIdx| {
        if mol.atom(idx).element != Element::C {
            return false;
        }
        let branches: Vec<AtomIdx> = mol
            .neighbors(idx)
            .filter(|&(n, _)| mol.degree(n) > 1 && branch_has_stereo(mol, n, idx))
            .map(|(n, _)| n)
            .collect();
        if branches.len() < 2 {
            return false;
        }
        let classes = classes.get_or_init(|| chematic_smiles::topological_equivalence_classes(mol));
        branches.iter().enumerate().any(|(i, a)| {
            branches[..i]
                .iter()
                .any(|b| classes[a.0 as usize] == classes[b.0 as usize])
        })
    };
    let candidates: Vec<(usize, bool)> = wanted
        .iter()
        .filter_map(|&idx| {
            let listed = potential.contains(&(idx.0 as usize));
            (listed
                || ring_bond_count(idx) >= 3
                || (paired_stereo_branches(idx) && inversion.changes_molecule(idx)))
            .then_some((idx.0 as usize, listed))
        })
        .collect();
    if candidates.is_empty() {
        return Some(Vec::new());
    }
    let ids: Vec<AtomIdx> = candidates.iter().map(|&(i, _)| AtomIdx(i as u32)).collect();
    let labels = chematic_chem::cip::assign_accurate_cip_for(mol, &ids).ok()?;
    Some(
        candidates
            .into_iter()
            .filter(|&(index, listed)| {
                let atom = AtomIdx(index as u32);
                match labels.iter().find(|&&(a, _)| a == atom) {
                    Some(&(_, CipCode::R | CipCode::S)) => true,
                    Some(&(_, CipCode::LowerR | CipCode::LowerS)) => {
                        listed || inversion.changes_molecule(atom)
                    }
                    Some(_) => false,
                    // Two ring centres joined by an alkene can each depend on
                    // the other, so neither gets a label. A bridgehead (three
                    // ring bonds, as in bicyclo[1.1.1]pentane) stays rejected.
                    None => {
                        listed && ring_bond_count(atom) == 2 && inversion.changes_molecule(atom)
                    }
                }
            })
            .map(|(index, _)| index)
            .collect(),
    )
}

fn branch_has_stereo(mol: &Molecule, start: AtomIdx, without: AtomIdx) -> bool {
    let mut seen = vec![false; mol.atom_count()];
    seen[without.0 as usize] = true;
    seen[start.0 as usize] = true;
    let mut stack = vec![start];
    while let Some(atom) = stack.pop() {
        if mol.atom(atom).chirality.is_tetrahedral() {
            return true;
        }
        for (next, _) in mol.neighbors(atom) {
            if !std::mem::replace(&mut seen[next.0 as usize], true) {
                stack.push(next);
            }
        }
    }
    false
}

/// Decides whether inverting one tagged atom gives a different molecule.
///
/// The trial molecule tags every sp3 atom that has a geometry, including the
/// CH2 and CH3 groups of a file with explicit hydrogens. Those tags say
/// nothing, but each one hides a symmetry from the canonical search, whose
/// cost then doubles per group. They are removed first; the answer is the same.
struct InversionTest<'a> {
    mol: &'a Molecule,
    ring_flags: &'a [bool],
    // Without the redundant tags, and its canonical SMILES. Costly, so both
    // are built only for the first atom that needs them.
    plain: std::cell::OnceCell<(Molecule, String)>,
}

impl<'a> InversionTest<'a> {
    fn new(mol: &'a Molecule, ring_flags: &'a [bool]) -> Self {
        Self {
            mol,
            ring_flags,
            plain: std::cell::OnceCell::new(),
        }
    }

    fn changes_molecule(&self, idx: AtomIdx) -> bool {
        if !self.mol.atom(idx).chirality.is_tetrahedral() {
            return false;
        }
        let (plain, smiles) = self.plain.get_or_init(|| {
            let mut plain = self.mol.clone();
            remove_redundant_tags(&mut plain, self.ring_flags);
            let smiles = chematic_smiles::canonical_smiles(&plain);
            (plain, smiles)
        });
        let flipped = match plain.atom(idx).chirality {
            Chirality::Clockwise => Chirality::CounterClockwise,
            Chirality::CounterClockwise => Chirality::Clockwise,
            _ => return false,
        };
        let mut other = plain.clone();
        other.set_chirality(idx, flipped);
        *smiles != chematic_smiles::canonical_smiles(&other)
    }
}

/// Clear the tag of every atom that carries two identical ligands. Swapping
/// them maps the molecule onto the one with that atom inverted, so the tag
/// cannot tell two molecules apart. Clearing one tag can make the ligands of
/// the next atom identical (methyl, then isopropyl), hence the loop.
fn remove_redundant_tags(mol: &mut Molecule, ring_flags: &[bool]) {
    loop {
        let redundant: Vec<AtomIdx> = mol
            .atoms()
            .filter(|(_, atom)| atom.chirality.is_tetrahedral())
            .map(|(idx, _)| idx)
            .filter(|&center| has_identical_ligands(mol, ring_flags, center))
            .collect();
        if redundant.is_empty() {
            return;
        }
        for idx in redundant {
            mol.set_chirality(idx, Chirality::None);
            mol.clear_stereo_neighbor_order(idx);
        }
    }
}

const MAX_LIGAND_ATOMS: usize = 32;

/// Whether two of `center`'s ligands have the same description. Ligands with
/// different first atoms differ, so only matching ones are walked.
fn has_identical_ligands(mol: &Molecule, ring_flags: &[bool], center: AtomIdx) -> bool {
    let head = |(n, bond): (AtomIdx, BondIdx)| ligand_head(mol, n, bond);
    let neighbors: Vec<(AtomIdx, BondIdx)> = mol.neighbors(center).collect();
    let mut ligands: Vec<(usize, Option<Vec<u8>>)> = Vec::new();
    let mut signature = |i: usize| {
        if let Some((_, known)) = ligands.iter().find(|(j, _)| *j == i) {
            return known.clone();
        }
        let (n, bond) = neighbors[i];
        let mut budget = MAX_LIGAND_ATOMS;
        let found = ligand_signature(mol, ring_flags, n, center, bond, &mut budget);
        ligands.push((i, found.clone()));
        found
    };
    (1..neighbors.len()).any(|i| {
        (0..i).any(|j| {
            head(neighbors[i]) == head(neighbors[j]) && {
                let first = signature(i);
                first.is_some() && first == signature(j)
            }
        })
    })
}

/// Whether two of `center`'s ligands are equal and can never carry a tag of
/// their own: then [`remove_redundant_tags`] clears `center`'s tag, after
/// clearing any tags inside those ligands.
pub(super) fn has_identical_inert_ligands(
    mol: &Molecule,
    ring_flags: &[bool],
    center: AtomIdx,
) -> bool {
    let neighbors: Vec<(AtomIdx, BondIdx)> = mol.neighbors(center).collect();
    let mut seen: Vec<Vec<u8>> = Vec::with_capacity(neighbors.len());
    for &(n, bond) in &neighbors {
        let mut budget = MAX_LIGAND_ATOMS;
        let Some(found) = ligand_signature(mol, ring_flags, n, center, bond, &mut budget) else {
            continue;
        };
        if seen.contains(&found) {
            if is_inert(mol, ring_flags, n, center) {
                return true;
            }
        } else {
            seen.push(found);
        }
    }
    false
}

/// Whether no atom of the acyclic ligand at `start` can keep a tag: each is
/// not a tetrahedral centre, or carries two equal ligands itself.
fn is_inert(mol: &Molecule, ring_flags: &[bool], start: AtomIdx, parent: AtomIdx) -> bool {
    let total = mol.degree(start) + usize::from(chematic_core::implicit_hcount(mol, start));
    let element = mol.atom(start).element;
    let lone_pair = matches!(element, Element::S | Element::SE) && total == 3;
    let may_be_tagged = mol.degree(start) >= 3 && (total >= 4 || lone_pair);
    if may_be_tagged && !has_identical_ligands(mol, ring_flags, start) {
        return false;
    }
    mol.neighbors(start)
        .all(|(next, _)| next == parent || is_inert(mol, ring_flags, next, start))
}

/// Whether a direction or wedge on `bond` can describe a double bond. On any
/// other bond it says nothing about the ligand: the wedges of a 3D file only
/// repeat what the tags hold.
fn borders_double_bond(mol: &Molecule, bond: BondIdx) -> bool {
    let entry = mol.bond(bond);
    [entry.atom1, entry.atom2].into_iter().any(|end| {
        mol.neighbors(end)
            .any(|(_, b)| mol.bond(b).order == BondOrder::Double)
    })
}

/// What a ligand's description says about its first atom and bond.
fn ligand_head(mol: &Molecule, atom_idx: AtomIdx, bond: BondIdx) -> [u64; 2] {
    let atom = mol.atom(atom_idx);
    let mut order = mol.bond(bond).order;
    if matches!(order, BondOrder::Up | BondOrder::Down) && !borders_double_bond(mol, bond) {
        order = BondOrder::Single;
    }
    let small = u64::from(order as u8)
        | u64::from(atom.element.atomic_number()) << 8
        | u64::from(atom.charge as u8) << 16
        | u64::from(chematic_core::implicit_hcount(mol, atom_idx)) << 24
        | u64::from(atom.aromatic) << 32
        | u64::from(atom.hydrogen_count.map_or(0, |h| 1 + u16::from(h))) << 40;
    let wide = atom.isotope.map_or(0, |i| 1 + u64::from(i))
        | atom.atom_map.map_or(0, |m| 1 + u64::from(m)) << 24;
    [small, wide]
}

/// Order-independent description of a small acyclic ligand without stereo.
/// Equal descriptions mean isomorphic ligands. `None` when the ligand has a
/// ring, a tag or a bond direction, or is too large.
fn ligand_signature(
    mol: &Molecule,
    ring_flags: &[bool],
    atom_idx: AtomIdx,
    parent: AtomIdx,
    bond: BondIdx,
    budget: &mut usize,
) -> Option<Vec<u8>> {
    let atom = mol.atom(atom_idx);
    if *budget == 0
        || ring_flags[bond.0 as usize]
        || atom.chirality != Chirality::None
        || atom.wildcard
        || ((mol.bond_direction(bond).is_some()
            || matches!(mol.bond(bond).order, BondOrder::Up | BondOrder::Down))
            && borders_double_bond(mol, bond))
    {
        return None;
    }
    *budget -= 1;
    let mut children = Vec::new();
    for (next, next_bond) in mol.neighbors(atom_idx) {
        if next != parent {
            children.push(ligand_signature(
                mol, ring_flags, next, atom_idx, next_bond, budget,
            )?);
        }
    }
    children.sort_unstable();
    // A fixed-width head and a counted list of children read back uniquely.
    let mut signature = Vec::new();
    for word in ligand_head(mol, atom_idx, bond) {
        signature.extend_from_slice(&word.to_le_bytes());
    }
    signature.push(children.len() as u8);
    for child in children {
        signature.extend_from_slice(&child);
    }
    Some(signature)
}

/// Find legacy-rejected centres that geometry, stereo symmetry, and accurate
/// CIP all support. Explicit unknowns and existing directions take precedence.
pub(super) fn candidate_centers(
    mol: &Molecule,
    conformer: &Coords3D,
    trial: &Molecule,
    assigned: &[(AtomIdx, Vec<u32>, Chirality)],
    checked: &[AtomIdx],
    kept_tags: Option<&[bool]>,
) -> Vec<AtomIdx> {
    let Some(tags) = kept_tags else {
        return Vec::new();
    };
    let mut rejected: Vec<_> = assigned
        .iter()
        .filter(|(idx, _, chirality)| {
            chirality.is_tetrahedral() && tags.get(idx.0 as usize) == Some(&false)
        })
        .map(|(idx, _, _)| *idx)
        .chain(
            checked
                .iter()
                .copied()
                .filter(|idx| tags.get(idx.0 as usize) == Some(&false)),
        )
        .collect();
    rejected.retain(|&idx| !duplicate_terminal_ligands(mol, idx));
    if rejected.is_empty()
        || mol.bonds().any(|(idx, _)| {
            mol.bond_stereo_is_unspecified(idx) || mol.bond_direction(idx).is_some()
        })
    {
        return Vec::new();
    }
    let has_double = mol.bonds().any(|(_, bond)| bond.order == BondOrder::Double);
    let ring_flags = chematic_perception::ring_bond_flags(mol);
    // Most rejected atoms of a file with explicit hydrogens are CH2 and CH3
    // groups. Two identical ligands settle them without the checks below.
    let mut refinement_trial = trial.clone();
    remove_redundant_tags(&mut refinement_trial, &ring_flags);
    rejected.retain(|&idx| {
        trial.atom(idx).chirality == Chirality::None
            || refinement_trial.atom(idx).chirality != Chirality::None
    });
    if rejected.is_empty() {
        return Vec::new();
    }
    let in_ring = |idx: AtomIdx| {
        mol.neighbors(idx)
            .filter(|(_, bond)| ring_flags[bond.0 as usize])
            .take(2)
            .count()
            == 2
    };
    // Acyclic centres can become stereogenic when two ligand branches differ
    // only in already-retained tetrahedral stereo. They still have to pass
    // both symmetry/CIP checks below, including rechecking the final molecule.
    let has_retained_stereo = tags.iter().filter(|&&tag| tag).take(2).count() == 2;
    if !has_double && !rejected.iter().copied().any(in_ring) && !has_retained_stereo {
        return Vec::new();
    }
    if has_double {
        let xyz: Vec<_> = conformer.points.iter().map(|p| (p.x, p.y, p.z)).collect();
        apply_ez_directions_from_3d(&mut refinement_trial, &xyz);
    }
    // Without alkene directions or retained tetrahedral stereo, only a
    // ring-coupled centre can be resolved by the available evidence.
    let ring_evidence_only = !has_retained_stereo
        && !refinement_trial
            .bonds()
            .any(|(idx, _)| refinement_trial.bond_direction(idx).is_some());
    if ring_evidence_only && !rejected.iter().copied().any(in_ring) {
        return Vec::new();
    }
    let Some(resolved) = resolved_potential_centers(&refinement_trial, &rejected) else {
        return Vec::new();
    };
    rejected.retain(|idx| resolved.contains(&(idx.0 as usize)));
    if ring_evidence_only {
        // An acyclic carbon can depend on a ring centre, so it is kept only
        // next to a resolved one. Other acyclic elements stay rejected: RDKit
        // does not mark, for example, a charged sulfur there.
        let ring_resolved = rejected.iter().copied().any(in_ring);
        rejected
            .retain(|&idx| in_ring(idx) || (ring_resolved && mol.atom(idx).element == Element::C));
    }
    rejected
}

/// Remove fallback centres if they depend on provisional tags not retained.
pub(super) fn verify_centers(mol: &mut Molecule, conformer: &Coords3D, centers: &[AtomIdx]) {
    if centers.is_empty() {
        return;
    }
    let mut verified = mol.clone();
    let xyz: Vec<_> = conformer.points.iter().map(|p| (p.x, p.y, p.z)).collect();
    apply_ez_directions_from_3d(&mut verified, &xyz);
    let stable = resolved_potential_centers(&verified, centers).is_some_and(|indices| {
        centers
            .iter()
            .all(|idx| indices.contains(&(idx.0 as usize)))
    });
    if !stable {
        for &idx in centers {
            mol.set_chirality(idx, Chirality::None);
            mol.clear_stereo_neighbor_order(idx);
        }
    }
}

#[cfg(test)]
mod terminal_tests {
    use super::*;

    #[test]
    fn identical_terminals_are_skipped_but_isotopes_remain_distinct() {
        for (smiles, duplicate) in [
            ("CC(C)O", true),
            ("[13CH3]C(C)O", false),
            ("FC(F)(F)Cl", true),
            ("[18F]C(F)(Cl)Br", false),
        ] {
            let mol = chematic_smiles::parse(smiles).unwrap();
            assert_eq!(
                duplicate_terminal_ligands(&mol, AtomIdx(1)),
                duplicate,
                "{smiles}"
            );
        }
    }

    fn inverted_differs(smiles: &str, center: u32) -> bool {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let flags = chematic_perception::ring_bond_flags(&mol);
        InversionTest::new(&mol, &flags).changes_molecule(AtomIdx(center))
    }

    // One doubling of the canonical search per tagged CH2 would never finish.
    #[test]
    fn tagged_methylenes_do_not_multiply_the_canonical_search() {
        let tail = "[C@]([H])([H])".repeat(60);
        assert!(inverted_differs(&format!("F[C@]([H])(Cl){tail}Br"), 1));
        // Centre with two identical chains: inverting it changes nothing.
        let arm = "[C@]([H])([H])[C@]([H])([H])[H]";
        assert!(!inverted_differs(&format!("F[C@](Cl)({arm}){arm}"), 1));
        assert!(!inverted_differs(&format!("FC(Cl)({arm}){arm}"), 1));
    }

    // A 3D file puts wedges on hydrogens; they must not keep a CH2 tag alive.
    #[test]
    fn wedges_away_from_double_bonds_do_not_tell_ligands_apart() {
        let has_two = |smiles: &str, center: u32| {
            let mol = chematic_smiles::parse(smiles).unwrap();
            let flags = chematic_perception::ring_bond_flags(&mol);
            has_identical_ligands(&mol, &flags, AtomIdx(center))
        };
        assert!(has_two("CC(/[H])([H])O", 1));
        assert!(!has_two("CC(/[2H])([H])O", 1));
        // Next to a double bond the direction still counts.
        assert!(!has_two("C=C(/C)C", 1));
    }

    #[test]
    fn only_tags_with_two_identical_plain_ligands_are_removed() {
        for (smiles, left) in [
            // CH3, then the isopropyl carbon that carries two of them.
            ("F[C@]([H])([C@]([H])([H])[H])[C@]([H])([H])[H]", 0),
            ("F[C@]([H])([2H])Cl", 1),
            ("F[C@]([13CH3])(C)Cl", 1),
            // Ligands that differ in stereo, or that form a ring, stay.
            ("F[C@](Cl)([C@H](F)Cl)[C@@H](F)Cl", 3),
            ("C1C[C@]1(F)Cl", 1),
            ("F[C@](Cl)(/C=C/F)/C=C\\F", 1),
        ] {
            let mut mol = chematic_smiles::parse(smiles).unwrap();
            let flags = chematic_perception::ring_bond_flags(&mol);
            remove_redundant_tags(&mut mol, &flags);
            let tagged = mol
                .atoms()
                .filter(|(_, a)| a.chirality.is_tetrahedral())
                .count();
            assert_eq!(tagged, left, "{smiles}");
        }
    }
}
