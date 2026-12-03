use super::*;

#[derive(Clone, Copy)]
enum Path14BoundsKind {
    Cis { extra_distance: f64 },
    Trans { extra_distance: f64 },
    Flexible,
    Custom { torsion: f64 },
}

fn path14_bounds(
    mol: &RdkitMolView,
    m: &BoundsMatrix,
    atoms: [usize; 4],
    angles: [f64; 2],
    kind: Path14BoundsKind,
) -> (f64, f64) {
    let [aid1, atm2, atm3, aid4] = atoms;
    let lower_bonds = [
        m.lower(aid1, atm2),
        m.lower(atm2, atm3),
        m.lower(atm3, aid4),
    ];
    let upper_bonds = [
        m.upper(aid1, atm2),
        m.upper(atm2, atm3),
        m.upper(atm3, aid4),
    ];
    let (angle_lower_12, angle_upper_12) =
        angle_range(angles[0], scaled_angle_tolerance(mol, [aid1, atm2, atm3]));
    let (angle_lower_23, angle_upper_23) =
        angle_range(angles[1], scaled_angle_tolerance(mol, [atm2, atm3, aid4]));

    let (mut lower, mut upper) = match kind {
        Path14BoundsKind::Cis { extra_distance } => (
            compute14_dist_cis(
                lower_bonds[0],
                lower_bonds[1],
                lower_bonds[2],
                angle_lower_12,
                angle_lower_23,
            ) + extra_distance,
            compute14_dist_cis(
                upper_bonds[0],
                upper_bonds[1],
                upper_bonds[2],
                angle_upper_12,
                angle_upper_23,
            ) + extra_distance,
        ),
        Path14BoundsKind::Trans { extra_distance } => (
            compute14_dist_trans(
                lower_bonds[0],
                lower_bonds[1],
                lower_bonds[2],
                angle_lower_12,
                angle_lower_23,
            ) + extra_distance,
            compute14_dist_trans(
                upper_bonds[0],
                upper_bonds[1],
                upper_bonds[2],
                angle_upper_12,
                angle_upper_23,
            ) + extra_distance,
        ),
        Path14BoundsKind::Flexible => (
            compute14_dist_cis(
                lower_bonds[0],
                lower_bonds[1],
                lower_bonds[2],
                angle_lower_12,
                angle_lower_23,
            ),
            compute14_dist_trans(
                upper_bonds[0],
                upper_bonds[1],
                upper_bonds[2],
                angle_upper_12,
                angle_upper_23,
            ),
        ),
        Path14BoundsKind::Custom { torsion } => (
            compute14_dist_3d(
                lower_bonds[0],
                lower_bonds[1],
                lower_bonds[2],
                angle_lower_12,
                angle_lower_23,
                torsion,
            ),
            compute14_dist_3d(
                upper_bonds[0],
                upper_bonds[1],
                upper_bonds[2],
                angle_upper_12,
                angle_upper_23,
                torsion,
            ),
        ),
    };
    if matches!(kind, Path14BoundsKind::Flexible) && upper < lower {
        std::mem::swap(&mut upper, &mut lower);
    }
    if (upper - lower).abs() < DIST12_DELTA {
        lower -= GEN_DIST_TOL;
        upper += GEN_DIST_TOL;
    }
    (lower, upper)
}

fn check_amide_ester14(
    mol: &RdkitMolView,
    bnd1: usize,
    bnd3: usize,
    a2: usize,
    a3: usize,
    a4: usize,
) -> bool {
    let n = |a: usize| mol.atoms[a].atomic_num;
    n(a3) == 6
        && mol.bonds[bnd3].bond_type == DOUBLE
        && (n(a4) == 8 || n(a4) == 7)
        && mol.bonds[bnd1].bond_type == SINGLE
        && (n(a2) == 8 || (n(a2) == 7 && mol.atoms[a2].total_num_hs_with_neighbors == 1))
        && (has_carbon_neighbor(mol, a3) || n(a2) == 8)
}

/// RDKit 2026.09.2 `_atomHasCarbonNeighbors`: a carbonyl carbon with no
/// carbon neighbour (urea, carbamate N side) is not treated as an amide.
fn has_carbon_neighbor(mol: &RdkitMolView, a: usize) -> bool {
    mol.neighbors(a).any(|nbr| mol.atoms[nbr].atomic_num == 6)
}

fn check_macrocycle_all_in_same_ring_amide_ester14(
    mol: &RdkitMolView,
    a1: usize,
    a2: usize,
    a3: usize,
    a4: usize,
) -> bool {
    let n = |a: usize| mol.atoms[a].atomic_num;
    if n(a3) != 6 || (n(a2) == 7 && !has_carbon_neighbor(mol, a3)) {
        return false;
    }
    if (n(a2) == 7 || n(a2) == 8) && mol.degree(a2) == 3 && mol.degree(a3) == 3 {
        for nbr in mol.neighbors(a2) {
            if nbr != a1 && nbr != a3 {
                let b = mol.bond_between(a2, nbr).expect("bond");
                if (n(nbr) != 6 && n(nbr) != 1) || mol.bonds[b].bond_type != SINGLE {
                    return false;
                }
                break;
            }
        }
        for nbr in mol.neighbors(a3) {
            if nbr != a2 && nbr != a4 {
                let b = mol.bond_between(a3, nbr).expect("bond");
                if n(nbr) != 8 || mol.bonds[b].bond_type != DOUBLE {
                    return false;
                }
                break;
            }
        }
        return true;
    }
    false
}

fn is_carbonyl(mol: &RdkitMolView, a: usize) -> bool {
    if mol.atoms[a].atomic_num == 6 && mol.degree(a) > 2 {
        for nbr in mol.neighbors(a) {
            let n = mol.atoms[nbr].atomic_num;
            if (n == 8 || n == 7)
                && mol.bonds[mol.bond_between(a, nbr).expect("bond")].bond_type == DOUBLE
            {
                return true;
            }
        }
    }
    false
}

fn check_amide_ester15(mol: &RdkitMolView, bnd1: usize, bnd3: usize, a2: usize, a3: usize) -> bool {
    let n2 = mol.atoms[a2].atomic_num;
    (n2 == 8 || (n2 == 7 && mol.atoms[a2].total_num_hs_with_neighbors == 1))
        && mol.bonds[bnd1].bond_type == SINGLE
        && mol.atoms[a3].atomic_num == 6
        && mol.bonds[bnd3].bond_type == SINGLE
        && is_carbonyl(mol, a3)
        && (has_carbon_neighbor(mol, a3) || n2 == 8)
}

/// RDKit 2026.09.2 `TorsionType` (CIS, TRANS, FLEXIBLE, CUSTOM, CISTRANS).
#[derive(Clone, Copy, PartialEq, Debug)]
enum TorsionKind {
    Cis,
    Trans,
    Flexible,
    Custom(f64),
    CisTrans,
}

/// RDKit 2026.09.2 `TorsionValue`.
#[derive(Clone, Copy, Debug)]
struct TorsionValue {
    kind: TorsionKind,
    extra_distance: f64,
    forced: bool,
}

impl TorsionValue {
    fn plain(kind: TorsionKind) -> Self {
        TorsionValue {
            kind,
            extra_distance: 0.0,
            forced: false,
        }
    }
    fn forced(kind: TorsionKind) -> Self {
        TorsionValue {
            kind,
            extra_distance: 0.0,
            forced: true,
        }
    }
}

/// RDKit 2026.09.2 `Path14Configuration` (bond and atom ids plus torsion).
#[derive(Clone, Copy, Debug)]
struct PathConfig {
    bonds: [usize; 3],
    atoms: [usize; 4],
    value: TorsionValue,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Type14 {
    InChain { force_trans_amides: bool },
    InRing { ring_size: usize },
    MacrocycleAllInSameRing,
}

fn secondary_amide_h(mol: &RdkitMolView, hydrogen: usize, nitrogen: usize) -> bool {
    mol.atoms[hydrogen].atomic_num == 1
        && mol.atoms[nitrogen].atomic_num == 7
        && mol.degree(nitrogen) == 3
        && mol.atoms[nitrogen].total_num_hs_with_neighbors == 1
}

fn is_s_s(mol: &RdkitMolView, atm2: usize, atm3: usize) -> bool {
    mol.atoms[atm2].atomic_num == 16
        && mol.atoms[atm3].atomic_num == 16
        && mol.degree(atm2) == 2
        && mol.degree(atm3) == 2
}

/// The `Bond::DOUBLE` branch shared by `_getChain14Type` and
/// `_getMacrocycleAllInSameRing14Type`.
fn double_bond14_type(mol: &RdkitMolView, bonds: [usize; 3], atoms: [usize; 4]) -> TorsionValue {
    let [aid1, atm2, atm3, aid4] = atoms;
    if mol.bonds[bonds[0]].bond_type == DOUBLE || mol.bonds[bonds[2]].bond_type == DOUBLE {
        TorsionValue::plain(TorsionKind::Cis)
    } else if mol.bonds[bonds[1]].stereo > STEREO_ANY {
        if atom_stereo(mol, bonds[1], aid1, aid4) == STEREO_Z {
            TorsionValue::plain(TorsionKind::Cis)
        } else {
            TorsionValue::plain(TorsionKind::Trans)
        }
    } else if mol.atoms[atm2].hybridization == HYB_SP2 && mol.atoms[atm3].hybridization == HYB_SP2 {
        TorsionValue::plain(TorsionKind::CisTrans)
    } else {
        TorsionValue::plain(TorsionKind::Flexible)
    }
}

/// `_getInRing14Type`.
fn in_ring14_type(
    mol: &RdkitMolView,
    b2: usize,
    atoms: [usize; 4],
    ring_size: usize,
) -> TorsionValue {
    let [aid1, atm2, atm3, aid4] = atoms;
    let sp2 = mol.atoms[atm2].hybridization == HYB_SP2 && mol.atoms[atm3].hybridization == HYB_SP2;
    let stype = atom_stereo(mol, b2, aid1, aid4);
    if (ring_size <= 8 && sp2 && stype != STEREO_E) || stype == STEREO_Z {
        TorsionValue::plain(TorsionKind::Cis)
    } else if stype == STEREO_E {
        TorsionValue::plain(TorsionKind::Trans)
    } else if sp2 {
        TorsionValue::plain(TorsionKind::CisTrans)
    } else {
        TorsionValue::plain(TorsionKind::Flexible)
    }
}

/// `_getChain14Type`.
fn chain14_type(
    mol: &RdkitMolView,
    bonds: [usize; 3],
    atoms: [usize; 4],
    force_trans_amides: bool,
) -> TorsionValue {
    let [aid1, atm2, atm3, aid4] = atoms;
    match mol.bonds[bonds[1]].bond_type {
        DOUBLE => double_bond14_type(mol, bonds, atoms),
        SINGLE => {
            if is_s_s(mol, atm2, atm3) {
                return TorsionValue::plain(TorsionKind::Custom(M_PI / 2.0));
            }
            let secondary =
                secondary_amide_h(mol, aid1, atm2) || secondary_amide_h(mol, aid4, atm3);
            if check_amide_ester14(mol, bonds[0], bonds[2], atm2, atm3, aid4)
                || check_amide_ester14(mol, bonds[2], bonds[0], atm3, atm2, aid1)
            {
                return if !force_trans_amides {
                    TorsionValue::plain(TorsionKind::CisTrans)
                } else if secondary {
                    TorsionValue::forced(TorsionKind::Trans)
                } else {
                    TorsionValue::forced(TorsionKind::Cis)
                };
            }
            if check_amide_ester15(mol, bonds[0], bonds[2], atm2, atm3)
                || check_amide_ester15(mol, bonds[2], bonds[0], atm3, atm2)
            {
                return if !force_trans_amides {
                    TorsionValue::plain(TorsionKind::CisTrans)
                } else if secondary {
                    TorsionValue::forced(TorsionKind::Cis)
                } else {
                    TorsionValue::forced(TorsionKind::Trans)
                };
            }
            TorsionValue::plain(TorsionKind::Flexible)
        }
        _ => TorsionValue::plain(TorsionKind::Flexible),
    }
}

/// `_getMacrocycleAllInSameRing14Type` with `useMacrocycle14config` true
/// (the only way RDKit reaches it).
fn macrocycle_all_in_same_ring14_type(
    mol: &RdkitMolView,
    bonds: [usize; 3],
    atoms: [usize; 4],
) -> TorsionValue {
    let [aid1, atm2, atm3, aid4] = atoms;
    match mol.bonds[bonds[1]].bond_type {
        DOUBLE => double_bond14_type(mol, bonds, atoms),
        SINGLE => {
            if is_s_s(mol, atm2, atm3) {
                return TorsionValue::plain(TorsionKind::Custom(M_PI / 2.0));
            }
            if check_macrocycle_all_in_same_ring_amide_ester14(mol, aid1, atm2, atm3, aid4)
                || check_macrocycle_all_in_same_ring_amide_ester14(mol, aid4, atm3, atm2, aid1)
            {
                return TorsionValue {
                    kind: TorsionKind::Trans,
                    extra_distance: 0.1,
                    forced: true,
                };
            }
            if check_amide_ester15(mol, bonds[0], bonds[2], atm2, atm3)
                || check_amide_ester15(mol, bonds[2], bonds[0], atm3, atm2)
            {
                // RDKit checks only the aid1/atm2 side for the secondary H.
                return if mol.atoms[atm2].atomic_num == 7
                    && mol.degree(atm2) == 3
                    && mol.atoms[aid1].atomic_num == 1
                    && mol.atoms[atm2].total_num_hs_with_neighbors == 1
                {
                    TorsionValue::forced(TorsionKind::Cis)
                } else {
                    TorsionValue::forced(TorsionKind::Trans)
                };
            }
            TorsionValue::plain(TorsionKind::Flexible)
        }
        _ => TorsionValue::plain(TorsionKind::Flexible),
    }
}

/// `_get14Config`.
fn get14_config(
    cx: &Ctx,
    acc: &ComputedData,
    b1: usize,
    b2: usize,
    b3: usize,
    ty: Type14,
) -> PathConfig {
    let (aid1, atm2, atm3, aid4) = path_atoms(cx, acc, b1, b2, b3);
    let bonds = [b1, b2, b3];
    let atoms = [aid1, atm2, atm3, aid4];
    let value = match ty {
        Type14::InChain { force_trans_amides } => {
            chain14_type(cx.mol, bonds, atoms, force_trans_amides)
        }
        Type14::InRing { ring_size } => in_ring14_type(cx.mol, b2, atoms, ring_size),
        Type14::MacrocycleAllInSameRing => macrocycle_all_in_same_ring14_type(cx.mol, bonds, atoms),
    };
    PathConfig {
        bonds,
        atoms,
        value,
    }
}

fn path14_type(kind: TorsionKind) -> Path14Type {
    match kind {
        TorsionKind::Cis => Path14Type::Cis,
        TorsionKind::Trans => Path14Type::Trans,
        _ => Path14Type::Other,
    }
}

/// `_record14Path`: paths in rings of at most five bonds only record the
/// torsion type; their 1-4 distances come from the 1-3 ring geometry.
fn record14_path(cx: &Ctx, b1: usize, b2: usize, b3: usize, acc: &mut ComputedData) -> PathConfig {
    let (aid1, atm2, atm3, aid4) = path_atoms(cx, acc, b1, b2, b3);
    let kind = if cx.mol.atoms[atm2].hybridization == HYB_SP2
        && cx.mol.atoms[atm3].hybridization == HYB_SP2
    {
        ComputedData::add_path(&mut acc.cis_paths, cx.nb, b1, b2, b3);
        TorsionKind::Cis
    } else {
        TorsionKind::Flexible
    };
    acc.paths14.push(Path14 {
        bid1: b1,
        bid2: b2,
        bid3: b3,
        ty: path14_type(kind),
        forced: false,
    });
    PathConfig {
        bonds: [b1, b2, b3],
        atoms: [aid1, atm2, atm3, aid4],
        value: TorsionValue::plain(kind),
    }
}

/// `_collectBondsFrom14Path`.
fn collect_from_path(
    cx: &Ctx,
    path: &PathConfig,
    acc: &mut ComputedData,
    m: &BoundsMatrix,
    collected: &mut HashMap<usize, Vec<Collected14Bounds>>,
) -> Result<(), BoundsInvariant> {
    let mol = cx.mol;
    let [b1, b2, b3] = path.bonds;
    let [aid1, atm2, atm3, aid4] = path.atoms;
    let angles = path_angles(acc, b1, b2, b3)?;
    let extra_distance = path.value.extra_distance;
    let kind = match path.value.kind {
        TorsionKind::Cis => {
            ComputedData::add_path(&mut acc.cis_paths, cx.nb, b1, b2, b3);
            Path14BoundsKind::Cis { extra_distance }
        }
        TorsionKind::Trans => {
            ComputedData::add_path(&mut acc.trans_paths, cx.nb, b1, b2, b3);
            Path14BoundsKind::Trans { extra_distance }
        }
        TorsionKind::CisTrans | TorsionKind::Flexible => Path14BoundsKind::Flexible,
        TorsionKind::Custom(torsion) => Path14BoundsKind::Custom { torsion },
    };
    let (dl, du) = path14_bounds(mol, m, path.atoms, [angles.0, angles.1], kind);
    let p = pid(aid1, aid4, cx.na);
    acc.paths14.push(Path14 {
        bid1: b1,
        bid2: b2,
        bid3: b3,
        ty: path14_type(path.value.kind),
        forced: path.value.forced,
    });
    acc.visited14[p] = true;
    // With fused rings this may not be a real 1-4 contact (sf.net 2835784).
    if !acc.visited_bound(p, DistType::D13)
        && mol.bond_between(aid1, atm3).is_none()
        && mol.bond_between(aid4, atm2).is_none()
    {
        collected.entry(p).or_default().push(Collected14Bounds {
            lower: dl,
            upper: du,
            aid1,
            aid4,
        });
    }
    Ok(())
}

/// `_findNonExcludedNeighbor`: the first bond of `atom` (RDKit adjacency
/// order) other than the two excluded ones.
fn non_excluded_bond(mol: &RdkitMolView, atom: usize, ex1: usize, ex2: usize) -> Option<usize> {
    mol.atom_bonds[atom]
        .iter()
        .copied()
        .find(|&bond| bond != ex1 && bond != ex2)
}

/// `getConstrainedPaths`: a cis/trans path also fixes the paths through the
/// neighbouring substituents of the central bond.
fn constrained_paths(cx: &Ctx, path: &PathConfig) -> Vec<PathConfig> {
    let reversed = match path.value.kind {
        TorsionKind::Cis => TorsionKind::Trans,
        TorsionKind::Trans => TorsionKind::Cis,
        _ => return Vec::new(),
    };
    let reversed = TorsionValue {
        kind: reversed,
        ..path.value
    };
    let [b1, b2, b3] = path.bonds;
    let [aid1, aid2, aid3, aid4] = path.atoms;
    let left = non_excluded_bond(cx.mol, aid2, b1, b2);
    let right = non_excluded_bond(cx.mol, aid3, b2, b3);
    let mut paths = Vec::with_capacity(3);
    if let (Some(l), Some(r)) = (left, right) {
        paths.push(PathConfig {
            bonds: [l, b2, r],
            atoms: [
                cx.mol.other_atom(l, aid2),
                aid2,
                aid3,
                cx.mol.other_atom(r, aid3),
            ],
            value: path.value,
        });
    }
    if let Some(l) = left {
        paths.push(PathConfig {
            bonds: [l, b2, b3],
            atoms: [cx.mol.other_atom(l, aid2), aid2, aid3, aid4],
            value: reversed,
        });
    }
    if let Some(r) = right {
        paths.push(PathConfig {
            bonds: [b1, b2, r],
            atoms: [aid1, aid2, aid3, cx.mol.other_atom(r, aid3)],
            value: reversed,
        });
    }
    paths
}

fn unified_path_id(nb: u64, b1: usize, b2: usize, b3: usize) -> u64 {
    let (lo, hi) = if b1 < b3 { (b1, b3) } else { (b3, b1) };
    lo as u64 * nb * nb + b2 as u64 * nb + hi as u64
}

fn collect_constrained(
    cx: &Ctx,
    path: &PathConfig,
    acc: &mut ComputedData,
    m: &BoundsMatrix,
    done_paths: &mut HashSet<u64>,
    collected: &mut HashMap<usize, Vec<Collected14Bounds>>,
) -> Result<(), BoundsInvariant> {
    for constrained in constrained_paths(cx, path) {
        collect_from_path(cx, &constrained, acc, m, collected)?;
        let [c1, c2, c3] = constrained.bonds;
        done_paths.insert(unified_path_id(cx.nb, c1, c2, c3));
    }
    Ok(())
}

/// RDKit 2026.09.2 `set14Bounds`.
pub(super) fn set14_bounds(
    cx: &Ctx,
    acc: &mut ComputedData,
    m: &mut BoundsMatrix,
    macro14: bool,
    force_trans_amides: bool,
) -> Result<(), BoundsInvariant> {
    let mol = cx.mol;
    let nb = cx.nb;
    let mut macrocycle_bonds = vec![false; mol.num_bonds()];
    let mut done_paths: HashSet<u64> = HashSet::new();
    let mut collected: HashMap<usize, Vec<Collected14Bounds>> = HashMap::new();
    let mut bond_rings = mol.bond_rings.clone();
    bond_rings.sort_by_key(|ring| std::cmp::Reverse(ring.len()));
    for ring in &bond_rings {
        let r_size = ring.len();
        if r_size < 3 {
            continue;
        }
        let mut bid1 = ring[r_size - 1];
        for position in 0..r_size {
            let bid2 = ring[position];
            let bid3 = ring[(position + 1) % r_size];
            done_paths.insert(unified_path_id(nb, bid1, bid2, bid3));
            let path = if r_size > 5 {
                macrocycle_bonds[bid2] = r_size >= MIN_MACROCYCLE_RING_SIZE;
                let ty = if macro14 && r_size >= MIN_MACROCYCLE_RING_SIZE {
                    Type14::MacrocycleAllInSameRing
                } else {
                    Type14::InRing { ring_size: r_size }
                };
                let path = get14_config(cx, acc, bid1, bid2, bid3, ty);
                collect_from_path(cx, &path, acc, m, &mut collected)?;
                path
            } else {
                record14_path(cx, bid1, bid2, bid3, acc)
            };
            collect_constrained(cx, &path, acc, m, &mut done_paths, &mut collected)?;
            bid1 = bid2;
        }
    }
    for bid2 in 0..mol.num_bonds() {
        let aid2 = mol.bonds[bid2].begin;
        let aid3 = mol.bonds[bid2].end;
        for &bid1 in &mol.atom_bonds[aid2] {
            if bid1 == bid2 {
                continue;
            }
            for &bid3 in &mol.atom_bonds[aid3] {
                if bid3 == bid2 || done_paths.contains(&unified_path_id(nb, bid1, bid2, bid3)) {
                    continue;
                }
                let force_trans_amides = if macrocycle_bonds[bid2] {
                    macro14
                } else {
                    force_trans_amides
                };
                let path = get14_config(
                    cx,
                    acc,
                    bid1,
                    bid2,
                    bid3,
                    Type14::InChain { force_trans_amides },
                );
                collect_from_path(cx, &path, acc, m, &mut collected)?;
                collect_constrained(cx, &path, acc, m, &mut done_paths, &mut collected)?;
            }
        }
    }
    for bounds in collected.into_values() {
        let merged = merge_14_bounds(bounds);
        check_and_set_bounds(merged.aid1, merged.aid4, merged.lower, merged.upper, m)?;
    }
    Ok(())
}

#[cfg(test)]
mod coverage_boundary_tests {
    use super::*;

    fn path(kind: TorsionKind) -> PathConfig {
        PathConfig {
            bonds: [0, 1, 2],
            atoms: [0, 1, 2, 3],
            value: TorsionValue {
                kind,
                extra_distance: 0.1,
                forced: true,
            },
        }
    }

    #[test]
    fn unified_path_id_ignores_end_bond_order() {
        assert_eq!(unified_path_id(7, 1, 2, 5), unified_path_id(7, 5, 2, 1));
        assert_ne!(unified_path_id(7, 1, 2, 5), unified_path_id(7, 1, 3, 5));
    }

    #[test]
    fn path14_type_maps_only_cis_and_trans() {
        assert!(path14_type(TorsionKind::Cis) == Path14Type::Cis);
        assert!(path14_type(TorsionKind::Trans) == Path14Type::Trans);
        for kind in [
            TorsionKind::Flexible,
            TorsionKind::CisTrans,
            TorsionKind::Custom(M_PI / 2.0),
        ] {
            assert!(path14_type(kind) == Path14Type::Other);
        }
        let p = path(TorsionKind::Custom(1.0));
        assert!(p.value.forced && p.value.extra_distance == 0.1);
        assert!(!TorsionValue::plain(TorsionKind::Cis).forced);
        assert!(TorsionValue::forced(TorsionKind::Cis).forced);
    }
}
