//! Layout with some atoms held at given coordinates (RDKit's
//! `GenerateDepictionMatching2DStructure`): the rest grow outward from them.

use super::*;

/// A 2D layout of `mol` in which the atoms of `fixed` sit at the given
/// points (layout units, [`BOND_LEN`] per bond), and every other atom is
/// grown from them as [`compute_layout`] grows chains and ring systems.
///
/// Returns `None`, so a caller can fall back to [`compute_layout`], when
/// the request cannot be honoured cleanly: `mol` has more than one
/// connected component, the fixed atoms are not connected by bonds among
/// themselves, a fixed bond is not about one bond long, a ring system is
/// only partly fixed, or the grown drawing has more clashes and crossings
/// than `mol`'s own layout.
pub fn compute_layout_with_template(mol: &Molecule, fixed: &[(AtomIdx, Point)]) -> Option<Layout> {
    let n = mol.atom_count();
    if fixed.is_empty() || n == 0 {
        return None;
    }
    let components = connected_components(mol);
    if components.len() != 1 {
        return None;
    }
    let atoms = &components[0];
    let mut placed = place_fixed(mol, fixed)?;
    let is_fixed = |a: AtomIdx| placed[a.0 as usize].is_some();

    let ring_set = chematic_perception::find_sssr_shared(mol);
    let rings: Vec<Vec<AtomIdx>> = ring_set.rings().to_vec();
    let ring_systems = group_ring_systems(&rings);
    let mut atom_to_system: HashMap<AtomIdx, usize> = HashMap::default();
    let mut system_placed = vec![false; ring_systems.len()];
    for (sys_idx, system) in ring_systems.iter().enumerate() {
        let members: HashSet<AtomIdx> = system.iter().flatten().copied().collect();
        let fixed_members = members.iter().filter(|&&a| is_fixed(a)).count();
        if fixed_members == members.len() {
            system_placed[sys_idx] = true;
        } else if fixed_members > 0 {
            return None;
        }
        for a in members {
            atom_to_system.insert(a, sys_idx);
        }
    }

    let component_set: HashSet<AtomIdx> = atoms.iter().copied().collect();
    let forks = vec![0.0; n];
    grow_layout(
        mol,
        &component_set,
        &ring_systems,
        &atom_to_system,
        &mut system_placed,
        &mut placed,
        NarrowForks { angles: &forks },
    );
    if placed.iter().any(Option::is_none) {
        return None;
    }
    finish(mol, atoms, fixed, placed)
}

/// `placed` with each fixed atom at its point, or `None` when an atom is
/// out of range or repeated, a point is not finite, the fixed atoms are not
/// connected by bonds among themselves, or such a bond is not about one bond
/// long.
fn place_fixed(mol: &Molecule, fixed: &[(AtomIdx, Point)]) -> Option<Vec<Option<Point>>> {
    let n = mol.atom_count();
    let mut placed: Vec<Option<Point>> = vec![None; n];
    for &(a, p) in fixed {
        let slot = placed.get_mut(a.0 as usize)?;
        if slot.is_some() || !p.x.is_finite() || !p.y.is_finite() {
            return None;
        }
        *slot = Some(p);
    }
    let mut seen = vec![false; n];
    let mut queue = VecDeque::from([fixed[0].0]);
    seen[fixed[0].0.0 as usize] = true;
    let mut reached = 0;
    while let Some(a) = queue.pop_front() {
        reached += 1;
        for (b, _) in mol.neighbors(a) {
            let Some(pb) = placed[b.0 as usize] else {
                continue;
            };
            let d = placed[a.0 as usize]?.dist(&pb);
            if (d - BOND_LEN).abs() > 0.15 * BOND_LEN {
                return None;
            }
            if !seen[b.0 as usize] {
                seen[b.0 as usize] = true;
                queue.push_back(b);
            }
        }
    }
    (reached == fixed.len()).then_some(placed)
}

/// Clash relief that keeps the fixed atoms, declared E/Z, and the check
/// against `mol`'s own layout, on a fully grown `placed`.
fn finish(
    mol: &Molecule,
    atoms: &[AtomIdx],
    fixed: &[(AtomIdx, Point)],
    mut placed: Vec<Option<Point>>,
) -> Option<Layout> {
    let bonds = component_bonds(mol, atoms);
    let defects = |p: &[Option<Point>]| {
        let (c, x) = layout_defects(atoms, &bonds, &Bonded(mol), p);
        c + x
    };
    let held = |p: &[Option<Point>]| {
        fixed
            .iter()
            .all(|&(a, q)| p[a.0 as usize].is_some_and(|r| r.dist(&q) < 1e-6))
    };
    if defects(&placed) > 0 {
        // Relief may move fixed atoms; it is kept only when they stay.
        let mut relieved = placed.clone();
        relieve_clashes(mol, atoms, &mut relieved, true);
        if held(&relieved) {
            placed = relieved;
        }
    }
    // Declared E/Z drawn as declared; a fixed atom must not move for it.
    let facts = alkene::direction_facts(mol);
    if !facts.is_empty() {
        let refs: Vec<_> = facts.iter().collect();
        alkene::match_alkene_geometry(mol, &refs, atoms, &bonds, &mut placed);
        if !held(&placed) {
            return None;
        }
    }
    let own = compute_layout(mol);
    let own_placed: Vec<Option<Point>> = own.coords.iter().copied().map(Some).collect();
    if defects(&placed) > defects(&own_placed) {
        return None;
    }
    Some(Layout {
        coords: placed
            .into_iter()
            .map(|p| p.unwrap_or(Point::new(0.0, 0.0)))
            .collect(),
    })
}

/// Clashes plus bond crossings of a whole layout of `mol` (every
/// component), as the layout counts them.
pub(crate) fn defect_count(mol: &Molecule, layout: &Layout) -> usize {
    if layout.coords.len() < mol.atom_count() {
        return usize::MAX;
    }
    let placed: Vec<Option<Point>> = layout.coords.iter().copied().map(Some).collect();
    connected_components(mol)
        .iter()
        .map(|atoms| {
            let bonds = component_bonds(mol, atoms);
            let (c, x) = layout_defects(atoms, &bonds, &Bonded(mol), &placed);
            c + x
        })
        .sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mol(s: &str) -> Molecule {
        chematic_smiles::parse(s).unwrap()
    }

    #[test]
    fn fixed_atoms_stay_and_the_rest_grows_at_bond_length() {
        let m = mol("CCCCC(=O)N");
        let own = compute_layout(&m);
        // Hold the first four atoms where a turned copy of the layout puts them.
        let fixed: Vec<(AtomIdx, Point)> = (0..4)
            .map(|i| {
                let p = own.coords[i];
                (AtomIdx(i as u32), Point::new(-p.y + 100.0, p.x - 50.0))
            })
            .collect();
        let l = compute_layout_with_template(&m, &fixed).unwrap();
        for &(a, p) in &fixed {
            assert!(l.get(a).dist(&p) < 1e-9);
        }
        for (_, b) in m.bonds() {
            let d = l.get(b.atom1).dist(&l.get(b.atom2));
            assert!((d - BOND_LEN).abs() < 1.0, "{d}");
        }
    }

    #[test]
    fn whole_ring_systems_can_be_fixed() {
        let m = mol("c1ccccc1CCN");
        let own = compute_layout(&m);
        let fixed: Vec<(AtomIdx, Point)> = (0..6)
            .map(|i| (AtomIdx(i), own.coords[i as usize]))
            .collect();
        let l = compute_layout_with_template(&m, &fixed).unwrap();
        assert!(l.get(AtomIdx(8)).dist(&l.get(AtomIdx(0))) > BOND_LEN);
    }

    #[test]
    fn requests_it_cannot_honour_are_refused() {
        let m = mol("c1ccccc1CCN");
        let p = |x: f64, y: f64| Point::new(x, y);
        // Empty, out of range, repeated, not finite.
        assert!(compute_layout_with_template(&m, &[]).is_none());
        assert!(compute_layout_with_template(&m, &[(AtomIdx(99), p(0.0, 0.0))]).is_none());
        let twice = [(AtomIdx(6), p(0.0, 0.0)), (AtomIdx(6), p(1.0, 0.0))];
        assert!(compute_layout_with_template(&m, &twice).is_none());
        assert!(compute_layout_with_template(&m, &[(AtomIdx(6), p(f64::NAN, 0.0))]).is_none());
        // Part of a ring.
        let part = [(AtomIdx(0), p(0.0, 0.0)), (AtomIdx(1), p(BOND_LEN, 0.0))];
        assert!(compute_layout_with_template(&m, &part).is_none());
        // A fixed bond far from one bond long, and fixed atoms not bonded.
        let long = [
            (AtomIdx(6), p(0.0, 0.0)),
            (AtomIdx(7), p(3.0 * BOND_LEN, 0.0)),
        ];
        assert!(compute_layout_with_template(&m, &long).is_none());
        let apart = [(AtomIdx(6), p(0.0, 0.0)), (AtomIdx(8), p(BOND_LEN, 0.0))];
        assert!(compute_layout_with_template(&m, &apart).is_none());
        // Two components.
        let salt = mol("CC[O-].[Na+]");
        assert!(compute_layout_with_template(&salt, &[(AtomIdx(0), p(0.0, 0.0))]).is_none());
        // Fixed atoms on top of each other's neighbours draw a clash: refused.
        let crowded = mol("CC(C)(C)C");
        let bad = [
            (AtomIdx(0), p(0.0, 0.0)),
            (AtomIdx(1), p(BOND_LEN, 0.0)),
            (AtomIdx(2), p(0.0, 1.0)),
        ];
        assert!(compute_layout_with_template(&crowded, &bad).is_none());
        let drawn = Layout {
            coords: bad
                .iter()
                .map(|x| x.1)
                .chain([p(0.0, -BOND_LEN), p(2.0 * BOND_LEN, 0.0)])
                .collect(),
        };
        assert!(defect_count(&crowded, &drawn) >= 1);
        assert_eq!(
            defect_count(&crowded, &Layout { coords: vec![] }),
            usize::MAX
        );
    }

    #[test]
    fn declared_double_bonds_are_drawn_as_declared() {
        // Hold the acid end; the E alkene grows from it.
        for smi in ["OC(=O)C/C=C/C", "OC(=O)C/C=C\\C"] {
            let m = mol(smi);
            let own = compute_layout(&m);
            let fixed: Vec<(AtomIdx, Point)> = (0..4)
                .map(|i| (AtomIdx(i), own.coords[i as usize]))
                .collect();
            let l = compute_layout_with_template(&m, &fixed).unwrap();
            // C3 and C6 on opposite sides of C4=C5 for E, same side for Z.
            let side = |p: Point| {
                let (a, b) = (l.get(AtomIdx(4)), l.get(AtomIdx(5)));
                ((b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x)).signum()
            };
            let same = side(l.get(AtomIdx(3))) == side(l.get(AtomIdx(6)));
            assert_eq!(same, smi.contains('\\'), "{smi}");
        }
    }
}
