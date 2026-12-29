//! Chemical comparison of two molecules, aspect by aspect.
//!
//! [`diff_molecules`] answers "what changed between `source` and `target`"
//! for a conversion check or a file comparison: elements, connectivity,
//! bond orders, formal charges, hydrogen counts, isotopes, tetrahedral and
//! double-bond stereo, and atom maps. Each aspect gets one
//! [`DiffStatus`]:
//!
//! * `preserved`: the same in both.
//! * `normalized`: chemically the same, written differently (aromatic vs
//!   Kekulé bonds, explicit hydrogen atoms vs hydrogen counts).
//! * `inferred`: present in `target` but not in `source` (for example stereo
//!   perceived from coordinates).
//! * `changed`: present in both and different.
//! * `lost`: present in `source` and missing from `target`.
//! * `unverified`: could not be compared (no atom correspondence).
//!
//! Comparisons are on hydrogen-suppressed graphs and canonical forms, so
//! atom order does not matter. Verdicts come from canonical strings; the
//! per-atom details (which atoms) come from a canonical atom
//! correspondence and are diagnostic only.

use chematic_core::{AtomIdx, BondIdx, BondOrder, CipCode, Molecule};
use serde::Serialize;

/// Outcome of one compared aspect.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum DiffStatus {
    Preserved,
    Normalized,
    Inferred,
    Unverified,
    Lost,
    Changed,
}

impl DiffStatus {
    /// Lower-case name used in reports.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Preserved => "preserved",
            Self::Normalized => "normalized",
            Self::Inferred => "inferred",
            Self::Unverified => "unverified",
            Self::Lost => "lost",
            Self::Changed => "changed",
        }
    }
}

/// One compared aspect.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct DiffAspect {
    /// `atoms`, `connectivity`, `bond_orders`, `charges`, `hydrogens`,
    /// `isotopes`, `tetrahedral_stereo`, `double_bond_stereo`, `atom_maps`.
    pub aspect: &'static str,
    pub status: DiffStatus,
    /// What differs, in words (empty when preserved).
    pub detail: String,
    /// Source atom indices involved (0-based), when known.
    pub source_atoms: Vec<usize>,
}

/// Result of [`diff_molecules`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct MolDiff {
    /// Every aspect preserved or normalized.
    pub same: bool,
    /// Canonical isomeric SMILES of each side (hydrogen-suppressed), when
    /// it could be written.
    pub source_smiles: Option<String>,
    pub target_smiles: Option<String>,
    pub aspects: Vec<DiffAspect>,
}

impl MolDiff {
    /// Most severe status over all aspects.
    pub fn worst(&self) -> DiffStatus {
        self.aspects
            .iter()
            .map(|a| a.status)
            .max()
            .unwrap_or(DiffStatus::Preserved)
    }

    /// Status of one aspect.
    pub fn status(&self, aspect: &str) -> Option<DiffStatus> {
        self.aspects
            .iter()
            .find(|a| a.aspect == aspect)
            .map(|a| a.status)
    }

    /// Aspects that are not preserved or normalized.
    pub fn differences(&self) -> impl Iterator<Item = &DiffAspect> {
        self.aspects
            .iter()
            .filter(|a| a.status > DiffStatus::Normalized)
    }
}

/// Hydrogen-suppressed view and, per kept atom, its index in the input.
struct Side {
    mol: Molecule,
    to_input: Vec<usize>,
    explicit_h: bool,
    aromatic_bonds: bool,
    /// Canonical isomeric SMILES of `mol`, when it could be written.
    smiles: Option<String>,
}

fn side(mol: &Molecule) -> Side {
    let explicit_h = mol
        .atoms()
        .any(|(_, a)| a.element == chematic_core::Element::H && !a.wildcard);
    let mut heavy = if explicit_h {
        chematic_chem::remove_hydrogens(mol)
    } else {
        mol.clone()
    };
    // Readers of drawing formats store stereo as CIP labels, which the
    // RDKit-compatible writer refuses; their own SMILES spelling, read
    // back, carries the same stereo as parities.
    let mut order: Option<Vec<AtomIdx>> = None;
    let mut smiles = chematic_smiles::rdkit_canonical_smiles(&heavy).ok();
    if smiles.is_none() {
        let (text, written) = chematic_smiles::write_with_atom_order(&heavy);
        if let Ok(reread) = chematic_smiles::parse(&text)
            && reread.atom_count() == heavy.atom_count()
            && written.len() == heavy.atom_count()
            && let Ok(reread_smiles) = chematic_smiles::rdkit_canonical_smiles(&reread)
        {
            smiles = Some(reread_smiles);
            heavy = reread;
            order = Some(written);
        }
    }
    let kept: Vec<usize> = mol
        .atoms()
        .filter(|(_, a)| a.element != chematic_core::Element::H || a.wildcard)
        .map(|(i, _)| i.0 as usize)
        .collect();
    let to_input = if kept.len() == heavy.atom_count() {
        match order {
            // Atom k of the re-read molecule is atom order[k] of the view.
            Some(order) => order.iter().map(|a| kept[a.0 as usize]).collect(),
            None => kept,
        }
    } else {
        // Some hydrogens (isotopic, bridging, charged) were kept: the
        // kept atoms are still in input order, but which ones is not
        // known here; fall back to the identity where it fits.
        (0..heavy.atom_count()).collect()
    };
    let aromatic_bonds = mol.bonds().any(|(_, b)| b.order == BondOrder::Aromatic);
    Side {
        mol: heavy,
        to_input,
        explicit_h,
        aromatic_bonds,
        smiles,
    }
}

fn total_h(mol: &Molecule, i: usize) -> u32 {
    let idx = AtomIdx(i as u32);
    let explicit = mol
        .neighbors(idx)
        .filter(|(n, _)| mol.atom(*n).element == chematic_core::Element::H)
        .count() as u32;
    let atom = mol.atom(idx);
    let non_node = if atom.wildcard {
        atom.hydrogen_count.unwrap_or(0)
    } else {
        mol.implicit_hydrogen_count(idx)
    };
    explicit + u32::from(non_node)
}

fn strip_stereo(mol: &mut Molecule) {
    for i in 0..mol.atom_count() {
        mol.set_chirality(AtomIdx(i as u32), chematic_core::Chirality::None);
    }
    for j in 0..mol.bond_count() {
        let b = BondIdx(j as u32);
        if matches!(mol.bond(b).order, BondOrder::Up | BondOrder::Down) {
            mol.set_bond_order(b, BondOrder::Single);
        }
        mol.clear_bond_direction(b);
    }
    mol.set_stereo_groups(Vec::new());
}

/// Elements and connectivity only.
fn skeleton(mol: &Molecule) -> Molecule {
    let mut m = mol.clone();
    strip_stereo(&mut m);
    for i in 0..m.atom_count() {
        let a = AtomIdx(i as u32);
        m.set_charge(a, 0);
        m.set_isotope(a, None);
        m.set_hydrogen_count(a, Some(0));
        m.set_atom_aromatic(a, false);
    }
    for j in 0..m.bond_count() {
        m.set_bond_order(BondIdx(j as u32), BondOrder::Single);
    }
    m
}

// For atom correspondence, retain dative arrows while ignoring other bond
// orders and atom properties. This disambiguates symmetric skeletons when a
// different aspect (for example charge) changed.
fn directional_skeleton(mol: &Molecule) -> Molecule {
    let mut result = skeleton(mol);
    for (idx, bond) in mol.bonds() {
        if bond.order == BondOrder::Dative {
            result.set_bond_order(idx, BondOrder::Dative);
        }
    }
    result
}

fn rdkit(mol: &Molecule, isomeric: bool) -> Option<String> {
    let params = chematic_smiles::RdkitSmilesParams {
        isomeric,
        ..Default::default()
    };
    chematic_smiles::rdkit_smiles(mol, &params).ok()
}

/// Constitution: orders, charges and hydrogen counts; no isotopes, no stereo.
fn native_constitution(mol: &Molecule) -> String {
    let mut m = mol.clone();
    strip_stereo(&mut m);
    for i in 0..m.atom_count() {
        m.set_isotope(AtomIdx(i as u32), None);
    }
    chematic_smiles::canonical_smiles(&m)
}

fn constitution(mol: &Molecule) -> String {
    rdkit(mol, false).unwrap_or_else(|| format!("native:{}", native_constitution(mol)))
}

/// Constitution plus stereo; isotopes removed only when they differ, so
/// an isotope change is not also reported as a stereo change.
fn stereo_form(side: &Side, keep_isotopes: bool) -> Option<String> {
    if keep_isotopes {
        return side.smiles.clone();
    }
    let mut m = side.mol.clone();
    for i in 0..m.atom_count() {
        m.set_isotope(AtomIdx(i as u32), None);
    }
    rdkit(&m, true)
}

/// Atom correspondence source atom -> target atom (heavy-view indices).
fn correspondence(src: &Side, tgt: &Side, same_constitution: bool) -> Option<Vec<usize>> {
    if src.mol.atom_count() != tgt.mol.atom_count() {
        return None;
    }
    if same_constitution {
        let mut params = chematic_smiles::RdkitRankParams::default();
        params.include_chirality = false;
        params.include_isotopes = false;
        let ranks = |m: &Molecule| chematic_smiles::rdkit_canonical_rank_atoms(m, &params).ok();
        if let (Some(a), Some(b)) = (ranks(&src.mol), ranks(&tgt.mol)) {
            let mut by_rank = vec![usize::MAX; b.len()];
            for (i, r) in b.iter().enumerate() {
                *by_rank.get_mut(*r as usize)? = i;
            }
            let map: Option<Vec<usize>> = a
                .iter()
                .map(|r| by_rank.get(*r as usize).copied())
                .collect();
            if let Some(map) = map.filter(|m| !m.contains(&usize::MAX)) {
                return Some(map);
            }
        }
    }
    let (undirected_a, undirected_b) = (skeleton(&src.mol), skeleton(&tgt.mol));
    if chematic_smiles::canonical_smiles(&undirected_a)
        != chematic_smiles::canonical_smiles(&undirected_b)
    {
        return None;
    }
    let has_dative = [&src.mol, &tgt.mol]
        .iter()
        .any(|m| m.bonds().any(|(_, b)| b.order == BondOrder::Dative));
    let (sa, sb) = if has_dative {
        let (a, b) = (
            directional_skeleton(&src.mol),
            directional_skeleton(&tgt.mol),
        );
        if chematic_smiles::canonical_smiles(&a) == chematic_smiles::canonical_smiles(&b) {
            (a, b)
        } else {
            (undirected_a, undirected_b)
        }
    } else {
        (undirected_a, undirected_b)
    };
    let (oa, ob) = (
        chematic_smiles::canonical_atom_order(&sa),
        chematic_smiles::canonical_atom_order(&sb),
    );
    if oa.len() != src.mol.atom_count() || ob.len() != oa.len() {
        return None;
    }
    let mut map = vec![0; oa.len()];
    for (a, b) in oa.iter().zip(&ob) {
        map[*a] = *b;
    }
    Some(map)
}

fn aspect(name: &'static str, status: DiffStatus, detail: String, atoms: Vec<usize>) -> DiffAspect {
    DiffAspect {
        aspect: name,
        status,
        detail,
        source_atoms: atoms,
    }
}

fn element_counts(mol: &Molecule) -> std::collections::BTreeMap<String, usize> {
    let mut counts = std::collections::BTreeMap::new();
    for (_, a) in mol.atoms() {
        let key = if a.wildcard {
            "*".to_string()
        } else {
            a.element.symbol().to_string()
        };
        *counts.entry(key).or_insert(0) += 1;
    }
    counts
}

fn format_counts(c: &std::collections::BTreeMap<String, usize>) -> String {
    c.iter()
        .map(|(k, v)| format!("{k}{v}"))
        .collect::<Vec<_>>()
        .join(" ")
}

/// Per-atom value comparison through `map`; returns differing source atoms.
fn atom_changes<T: PartialEq>(
    src: &Side,
    tgt: &Side,
    map: &[usize],
    value: impl Fn(&Molecule, usize) -> T,
) -> Vec<usize> {
    map.iter()
        .enumerate()
        .filter(|(a, b)| value(&src.mol, *a) != value(&tgt.mol, **b))
        .map(|(a, _)| src.to_input[a])
        .collect()
}

fn bond_order_changes(src: &Side, tgt: &Side, map: &[usize]) -> (Vec<usize>, Vec<usize>) {
    let class = |o: BondOrder| match o {
        BondOrder::Up | BondOrder::Down => BondOrder::Single,
        o => o,
    };
    let mut changed = Vec::new();
    let mut unverified = Vec::new();
    let src_aromatic = std::cell::OnceCell::new();
    let tgt_aromatic = std::cell::OnceCell::new();
    for (source_bond, b) in src.mol.bonds() {
        let (a1, a2) = (b.atom1.0 as usize, b.atom2.0 as usize);
        let other = tgt
            .mol
            .bond_between(AtomIdx(map[a1] as u32), AtomIdx(map[a2] as u32));
        let mine = class(b.order);
        let status = match other {
            None => DiffStatus::Changed,
            Some((target_bond, t))
                if (mine == BondOrder::Aromatic
                    && matches!(class(t.order), BondOrder::Single | BondOrder::Double))
                    || (class(t.order) == BondOrder::Aromatic
                        && matches!(mine, BondOrder::Single | BondOrder::Double)) =>
            {
                // A single/double bond is equivalent to an aromatic bond only
                // if both full graphs perceive that mapped bond as aromatic.
                let left = src_aromatic.get_or_init(|| {
                    chematic_perception::assign_aromaticity_rdkit_parity_experimental(&src.mol).ok()
                });
                let right = tgt_aromatic.get_or_init(|| {
                    chematic_perception::assign_aromaticity_rdkit_parity_experimental(&tgt.mol).ok()
                });
                match (left, right) {
                    (Some(left), Some(right))
                        if left.is_bond_aromatic(source_bond)
                            && right.is_bond_aromatic(target_bond) =>
                    {
                        DiffStatus::Preserved
                    }
                    (Some(_), Some(_)) => DiffStatus::Changed,
                    _ => DiffStatus::Unverified,
                }
            }
            Some((_, t)) if class(t.order) != mine => DiffStatus::Changed,
            Some((_, t)) if mine == BondOrder::Dative && t.atom1.0 as usize != map[a1] => {
                DiffStatus::Changed
            }
            Some(_) => DiffStatus::Preserved,
        };
        let atoms = match status {
            DiffStatus::Changed => &mut changed,
            DiffStatus::Unverified => &mut unverified,
            _ => continue,
        };
        atoms.extend([src.to_input[a1], src.to_input[a2]]);
    }
    changed.sort_unstable();
    changed.dedup();
    unverified.sort_unstable();
    unverified.dedup();
    (changed, unverified)
}

/// R/S per heavy atom, and E/Z per double bond keyed by its atom pair.
struct StereoLabels {
    tetrahedral: std::collections::BTreeMap<usize, CipCode>,
    double_bonds: std::collections::BTreeMap<(usize, usize), CipCode>,
}

fn stereo_labels(mol: &Molecule) -> StereoLabels {
    let mut labels = StereoLabels {
        tetrahedral: Default::default(),
        double_bonds: Default::default(),
    };
    for (idx, code) in chematic_chem::assign_cip_legacy(mol).assignments {
        let i = idx.0 as usize;
        match code {
            CipCode::E | CipCode::Z => {
                if let Some((n, _)) = mol
                    .neighbors(idx)
                    .find(|(_, b)| mol.bond(*b).order == BondOrder::Double)
                {
                    let j = n.0 as usize;
                    labels.double_bonds.insert((i.min(j), i.max(j)), code);
                }
            }
            _ => {
                labels.tetrahedral.insert(i, code);
            }
        }
    }
    labels
}

/// Classify per-key stereo labels into lost / inferred / changed.
fn stereo_status<K: Ord + Copy>(
    src: &std::collections::BTreeMap<K, CipCode>,
    tgt: &std::collections::BTreeMap<K, CipCode>,
    source_atoms: impl Fn(K) -> Vec<usize>,
) -> (DiffStatus, String, Vec<usize>) {
    let (mut lost, mut inferred, mut changed, mut atoms) = (0, 0, 0, Vec::new());
    for (k, code) in src {
        match tgt.get(k) {
            None => lost += 1,
            Some(c) if c != code => changed += 1,
            Some(_) => continue,
        }
        atoms.extend(source_atoms(*k));
    }
    for k in tgt.keys().filter(|k| !src.contains_key(k)) {
        inferred += 1;
        atoms.extend(source_atoms(*k));
    }
    let status = if changed > 0 {
        DiffStatus::Changed
    } else if lost > 0 {
        DiffStatus::Lost
    } else if inferred > 0 {
        DiffStatus::Inferred
    } else {
        DiffStatus::Changed
    };
    (
        status,
        format!("{changed} changed, {lost} lost, {inferred} added"),
        atoms,
    )
}

fn compare_stereo(
    src: &Side,
    tgt: &Side,
    map: Option<&[usize]>,
    same_isotopes: bool,
    out: &mut Vec<DiffAspect>,
) {
    let form = stereo_form(src, same_isotopes);
    let rdkit_same = form.is_some() && form == stereo_form(tgt, same_isotopes);
    let has_dative = [&src.mol, &tgt.mol]
        .iter()
        .any(|m| m.bonds().any(|(_, bond)| bond.order == BondOrder::Dative));
    let native_form = |mol: &Molecule| {
        let mut m = mol.clone();
        if !same_isotopes {
            for i in 0..m.atom_count() {
                m.set_isotope(AtomIdx(i as u32), None);
            }
        }
        chematic_smiles::canonical_smiles(&m)
    };
    let same = rdkit_same || (has_dative && native_form(&src.mol) == native_form(&tgt.mol));
    if same {
        out.push(aspect(
            "tetrahedral_stereo",
            DiffStatus::Preserved,
            String::new(),
            vec![],
        ));
        out.push(aspect(
            "double_bond_stereo",
            DiffStatus::Preserved,
            String::new(),
            vec![],
        ));
        return;
    }
    let (a, b) = (stereo_labels(&src.mol), stereo_labels(&tgt.mol));
    let Some(map) = map else {
        let unverified = |n: &'static str| {
            aspect(
                n,
                DiffStatus::Unverified,
                "no atom correspondence".into(),
                vec![],
            )
        };
        out.push(unverified("tetrahedral_stereo"));
        out.push(unverified("double_bond_stereo"));
        return;
    };
    // Re-key the source labels into target atom numbering.
    let mut inverse = vec![usize::MAX; map.len()];
    for (s, t) in map.iter().enumerate() {
        inverse[*t] = s;
    }
    let tet_src: std::collections::BTreeMap<usize, CipCode> =
        a.tetrahedral.iter().map(|(k, v)| (map[*k], *v)).collect();
    let db_src: std::collections::BTreeMap<(usize, usize), CipCode> = a
        .double_bonds
        .iter()
        .map(|((i, j), v)| {
            let (x, y) = (map[*i], map[*j]);
            ((x.min(y), x.max(y)), *v)
        })
        .collect();
    let back = |t: usize| src.to_input[inverse[t]];
    let mut tet = if tet_src == b.tetrahedral {
        (DiffStatus::Preserved, String::new(), vec![])
    } else {
        stereo_status(&tet_src, &b.tetrahedral, |t| vec![back(t)])
    };
    let db = if db_src == b.double_bonds {
        (DiffStatus::Preserved, String::new(), vec![])
    } else {
        stereo_status(&db_src, &b.double_bonds, |(x, y)| vec![back(x), back(y)])
    };
    if tet.0 == DiffStatus::Preserved && db.0 == DiffStatus::Preserved {
        // The canonical forms differ but every CIP label agrees: stereo
        // at a centre CIP does not label (S=O, P, N+). Count the marks.
        // `@@` is one mark: count the runs of `@`, not the characters.
        let marks = |m: &Side| {
            stereo_form(m, same_isotopes).map_or(0, |s| s.replace("@@", "@").matches('@').count())
        };
        let (a, b) = (marks(src), marks(tgt));
        let status = match a.cmp(&b) {
            std::cmp::Ordering::Greater => DiffStatus::Lost,
            std::cmp::Ordering::Less => DiffStatus::Inferred,
            std::cmp::Ordering::Equal => DiffStatus::Changed,
        };
        tet = (
            status,
            "stereo differs at a centre without a CIP label".into(),
            vec![],
        );
    }
    out.push(aspect("tetrahedral_stereo", tet.0, tet.1, tet.2));
    out.push(aspect("double_bond_stereo", db.0, db.1, db.2));
}

fn compare_isotopes(raw_src: &Molecule, raw_tgt: &Molecule) -> DiffAspect {
    let labelled = |m: &Molecule| {
        let mut v: Vec<(String, u16)> = m
            .atoms()
            .filter_map(|(_, a)| a.isotope.map(|i| (a.element.symbol().to_string(), i)))
            .collect();
        v.sort();
        v
    };
    let (a, b) = (labelled(raw_src), labelled(raw_tgt));
    if a == b {
        aspect("isotopes", DiffStatus::Preserved, String::new(), vec![])
    } else if b.is_empty() {
        aspect(
            "isotopes",
            DiffStatus::Lost,
            format!("{} isotope labels dropped", a.len()),
            vec![],
        )
    } else if a.is_empty() {
        aspect(
            "isotopes",
            DiffStatus::Inferred,
            format!("{} isotope labels added", b.len()),
            vec![],
        )
    } else {
        aspect(
            "isotopes",
            DiffStatus::Changed,
            format!("{a:?} -> {b:?}"),
            vec![],
        )
    }
}

fn compare_maps(raw_src: &Molecule, raw_tgt: &Molecule) -> DiffAspect {
    let maps = |m: &Molecule| {
        let mut v: Vec<u16> = m.atoms().filter_map(|(_, a)| a.atom_map).collect();
        v.sort_unstable();
        v
    };
    let (a, b) = (maps(raw_src), maps(raw_tgt));
    let status = if a == b {
        DiffStatus::Preserved
    } else if b.is_empty() {
        DiffStatus::Lost
    } else if a.is_empty() {
        DiffStatus::Inferred
    } else {
        DiffStatus::Changed
    };
    let detail = if a == b {
        String::new()
    } else {
        format!("{} atom maps in source, {} in target", a.len(), b.len())
    };
    aspect("atom_maps", status, detail, vec![])
}

/// Constitution aspects (bond orders, charges, hydrogens).
fn compare_constitution(
    src: &Side,
    tgt: &Side,
    same: bool,
    map: Option<&[usize]>,
    out: &mut Vec<DiffAspect>,
) {
    if same {
        let orders = if src.aromatic_bonds != tgt.aromatic_bonds {
            (
                DiffStatus::Normalized,
                "aromatic and Kekulé bonds".to_string(),
            )
        } else {
            (DiffStatus::Preserved, String::new())
        };
        let hs = if src.explicit_h != tgt.explicit_h {
            (
                DiffStatus::Normalized,
                "explicit hydrogen atoms vs counts".to_string(),
            )
        } else {
            (DiffStatus::Preserved, String::new())
        };
        out.push(aspect("bond_orders", orders.0, orders.1, vec![]));
        out.push(aspect(
            "charges",
            DiffStatus::Preserved,
            String::new(),
            vec![],
        ));
        out.push(aspect("hydrogens", hs.0, hs.1, vec![]));
        return;
    }
    let Some(map) = map else {
        for name in ["bond_orders", "charges", "hydrogens"] {
            out.push(aspect(
                name,
                DiffStatus::Unverified,
                "no atom correspondence".into(),
                vec![],
            ));
        }
        return;
    };
    let changed = |name: &'static str, atoms: Vec<usize>, what: &str| {
        if atoms.is_empty() {
            aspect(name, DiffStatus::Preserved, String::new(), atoms)
        } else {
            aspect(
                name,
                DiffStatus::Changed,
                format!("{} {what}", atoms.len()),
                atoms,
            )
        }
    };
    let (bond_changes, bond_unverified) = bond_order_changes(src, tgt, map);
    if !bond_changes.is_empty() {
        out.push(changed(
            "bond_orders",
            bond_changes,
            "atoms on changed bonds",
        ));
    } else if !bond_unverified.is_empty() {
        out.push(aspect(
            "bond_orders",
            DiffStatus::Unverified,
            "aromatic bond equivalence could not be verified".into(),
            bond_unverified,
        ));
    } else {
        out.push(aspect(
            "bond_orders",
            DiffStatus::Preserved,
            String::new(),
            vec![],
        ));
    }
    out.push(changed(
        "charges",
        atom_changes(src, tgt, map, |m, i| m.atom(AtomIdx(i as u32)).charge),
        "atoms with a different charge",
    ));
    out.push(changed(
        "hydrogens",
        atom_changes(src, tgt, map, total_h),
        "atoms with a different hydrogen count",
    ));
}

/// Compare `target` against `source`, aspect by aspect.
pub fn diff_molecules(source: &Molecule, target: &Molecule) -> MolDiff {
    let (src, tgt) = (side(source), side(target));
    let mut aspects = Vec::new();
    let (ca, cb) = (element_counts(&src.mol), element_counts(&tgt.mol));
    aspects.push(if ca == cb {
        aspect("atoms", DiffStatus::Preserved, String::new(), vec![])
    } else {
        let status = if cb.values().sum::<usize>() < ca.values().sum::<usize>() {
            DiffStatus::Lost
        } else {
            DiffStatus::Changed
        };
        aspect(
            "atoms",
            status,
            format!("{} -> {}", format_counts(&ca), format_counts(&cb)),
            vec![],
        )
    });
    let same_skeleton = chematic_smiles::canonical_smiles(&skeleton(&src.mol))
        == chematic_smiles::canonical_smiles(&skeleton(&tgt.mol));
    aspects.push(if same_skeleton {
        aspect("connectivity", DiffStatus::Preserved, String::new(), vec![])
    } else {
        aspect(
            "connectivity",
            DiffStatus::Changed,
            "different bond graph".into(),
            vec![],
        )
    });
    let has_dative = [&src.mol, &tgt.mol]
        .iter()
        .any(|mol| mol.bonds().any(|(_, bond)| bond.order == BondOrder::Dative));
    // The RDKit-compatible spelling can orient a symmetric dative bond
    // differently under atom renumbering. The native canonical form preserves
    // its direction and resolves that equivalent representation.
    let same_constitution = same_skeleton
        && (constitution(&src.mol) == constitution(&tgt.mol)
            || (has_dative && native_constitution(&src.mol) == native_constitution(&tgt.mol)));
    let map = same_skeleton
        .then(|| correspondence(&src, &tgt, same_constitution))
        .flatten();
    compare_constitution(&src, &tgt, same_constitution, map.as_deref(), &mut aspects);
    let isotopes = compare_isotopes(source, target);
    let same_isotopes = isotopes.status == DiffStatus::Preserved;
    aspects.push(isotopes);
    if same_constitution {
        compare_stereo(&src, &tgt, map.as_deref(), same_isotopes, &mut aspects);
    } else {
        for name in ["tetrahedral_stereo", "double_bond_stereo"] {
            let (a, b) = (stereo_labels(&src.mol), stereo_labels(&tgt.mol));
            let count = |l: &StereoLabels| {
                if name == "tetrahedral_stereo" {
                    l.tetrahedral.len()
                } else {
                    l.double_bonds.len()
                }
            };
            let status = match (count(&a), count(&b)) {
                (0, 0) => DiffStatus::Preserved,
                (x, 0) if x > 0 => DiffStatus::Lost,
                _ => DiffStatus::Unverified,
            };
            let detail = if status == DiffStatus::Preserved {
                String::new()
            } else {
                format!("{} labelled in source, {} in target", count(&a), count(&b))
            };
            aspects.push(aspect(name, status, detail, vec![]));
        }
    }
    aspects.push(compare_maps(source, target));
    let same = aspects.iter().all(|a| a.status <= DiffStatus::Normalized);
    MolDiff {
        same,
        source_smiles: src.smiles,
        target_smiles: tgt.smiles,
        aspects,
    }
}

#[cfg(test)]
mod tests;
