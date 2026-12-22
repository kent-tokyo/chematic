//! Compiled SMARTS collections: many patterns against a stream of molecules.
//!
//! [`SmartsSet`] answers "which of these patterns occur in this molecule?"
//! — the reaction-template applicability and structural-alert workload, where
//! thousands of fixed patterns are tested against each incoming molecule.
//! Its answer is exactly what calling [`has_match_with_config`] once per
//! pattern returns; it is faster because
//!
//! - each pattern's search plan and screening facts are built once, when the
//!   set is compiled, instead of on every call;
//! - per-molecule facts (element and bonded-element-pair counts, lazily
//!   derived rings, hybridization, cycle flags) are computed once per
//!   molecule and shared by every pattern;
//! - two exact screens reject most patterns before any search: the molecule
//!   must have at least as many atoms of each element, and at least as many
//!   bonds between each pair of elements, as the pattern pins down.
//!
//! Both screens are necessary conditions for an embedding (an embedding is
//! injective on atoms and therefore on bonds), so they never change a result.

use std::sync::Arc;

use super::*;
use crate::parser::{SmartsError, parse_smarts};

/// One compiled pattern.
#[derive(Debug, Clone)]
struct Entry {
    query: QueryMolecule,
    /// Search plan for the unseeded existence search (shared, immutable).
    plan: Arc<PlanInfo>,
    /// `(atomic number, atoms needed)` for every element the pattern pins.
    need_elements: Box<[(u8, u16)]>,
    allowed_elements: Box<[u128]>,
    need_hetero: u16,
    need_hetero_h: u16,
    need_ch2: u16,
    need_ring: bool,
    wildcard_path: Option<(usize, usize, usize)>,
    tail_constraint_path: Option<(usize, usize, usize)>,
    /// `(label id, atoms needed)`: query atoms whose top-level conjunction
    /// pins element / aromaticity / charge / H count / degree.
    need_labels: Box<[(u32, u16)]>,
    /// `(edge key, bonds needed)` for query bonds between two labelled atoms.
    need_edges: Box<[(u64, u16)]>,
    /// `need_edges` with each key replaced by its dense slot in
    /// [`LabelIndex::edge_slots`].
    need_edge_slots: Box<[(u32, u16)]>,
    /// Bloom-style signature of every label and edge the pattern needs; a
    /// molecule lacking any of its bits lacks a needed feature.
    sig: [u64; SIG_WORDS],
}

impl std::fmt::Debug for PlanInfo {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("PlanInfo")
            .field("plan", &self.plan)
            .finish_non_exhaustive()
    }
}

// Packed per-atom properties a query atom label can pin. A label is a
// `(mask, value)` pair: the target atom satisfies it when
// `props & mask == value`. Every field is read with the same function the
// matcher uses for the corresponding primitive, so a label is a necessary
// condition of the atom query it was taken from.
const Z_FIELD: u64 = 0xFF;
const AROM_SHIFT: u32 = 8;
const CHARGE_SHIFT: u32 = 16;
const H_SHIFT: u32 = 24;
const D_SHIFT: u32 = 32;
/// Feature-key tag for atom labels (edge keys never set bit 63).
const LABEL_TAG: u64 = 1 << 63;
/// Label ids must fit the edge-key layout of [`edge_key`].
const MAX_LABELS: usize = 1 << 28;
/// Bond classes: 0 = any bond, 1..=4 = `-` `=` `#` `:`, 5 = unspecified
/// (single or aromatic).
const BOND_CLASSES: [BondQuery; 5] = [
    BondQuery::Primitive(BondPrimitive::Single),
    BondQuery::Primitive(BondPrimitive::Double),
    BondQuery::Primitive(BondPrimitive::Triple),
    BondQuery::Primitive(BondPrimitive::Aromatic),
    BondQuery::Any,
];

pub(super) fn target_props(mol: &Molecule, idx: AtomIdx) -> u64 {
    let atom = mol.atom(idx);
    // One neighbour pass for the degree and the explicit-H part of
    // `smarts_total_hcount`.
    let (mut degree, mut explicit_h) = (0usize, 0usize);
    for (nb, _) in mol.neighbors(idx) {
        degree += 1;
        explicit_h += usize::from(mol.atom(nb).element.atomic_number() == 1);
    }
    let bracket_h = if atom.wildcard {
        atom.hydrogen_count.unwrap_or(0)
    } else {
        chematic_core::valence::implicit_hcount(mol, idx)
    };
    let hcount = (explicit_h as u8).wrapping_add(bracket_h);
    debug_assert_eq!(hcount, smarts_total_hcount(mol, idx));
    u64::from(effective_atomic_number(atom))
        | (u64::from(atom.aromatic) << AROM_SHIFT)
        | (u64::from(atom.charge as u8) << CHARGE_SHIFT)
        | (u64::from(hcount) << H_SHIFT)
        | (u64::from(degree as u8) << D_SHIFT)
}

/// Fold the label pinned by the top-level conjunction of `q` into
/// `(mask, value)`. Branches under `Or` / `Not` pin nothing.
fn query_label(q: &AtomQuery, mask: &mut u64, value: &mut u64) {
    match q {
        AtomQuery::And(a, b) => {
            query_label(a, mask, value);
            query_label(b, mask, value);
        }
        AtomQuery::Primitive(p) => {
            let (field, v) = match p {
                AtomPrimitive::AtomicNum(_) | AtomPrimitive::Symbol(_) => {
                    match implied_atomic_number(q) {
                        Some(z) => (Z_FIELD, u64::from(z)),
                        None => return,
                    }
                }
                AtomPrimitive::Aromatic(a) => (1 << AROM_SHIFT, u64::from(*a) << AROM_SHIFT),
                AtomPrimitive::Charge(c) => {
                    (0xFF << CHARGE_SHIFT, u64::from(*c as u8) << CHARGE_SHIFT)
                }
                AtomPrimitive::HCount(h) => (0xFF << H_SHIFT, u64::from(*h) << H_SHIFT),
                AtomPrimitive::Degree(d) => (0xFF << D_SHIFT, u64::from(*d) << D_SHIFT),
                _ => return,
            };
            // A contradiction (`[C&N]`) makes the atom unmatchable; keeping
            // the first value is then still a necessary condition.
            if *mask & field == 0 {
                *mask |= field;
                *value |= v;
            }
        }
        AtomQuery::Or(..) | AtomQuery::Not(_) => {}
    }
}

/// `(mask, value, complete)` for a query atom: the label its top-level
/// conjunction pins, and whether the atom query is exactly that label (a
/// conjunction of label primitives without contradictions), so that
/// `props & mask == value` decides it on its own.
pub(super) fn atom_label(q: &AtomQuery) -> (u64, u64, bool) {
    let (mut mask, mut value) = (0, 0);
    query_label(q, &mut mask, &mut value);
    (mask, value, label_is_complete(q, &mut 0, &mut 0))
}

fn label_is_complete(q: &AtomQuery, mask: &mut u64, value: &mut u64) -> bool {
    match q {
        AtomQuery::And(a, b) => {
            label_is_complete(a, mask, value) && label_is_complete(b, mask, value)
        }
        AtomQuery::Primitive(p) => {
            let (field, v) = match p {
                AtomPrimitive::AtomicNum(_) | AtomPrimitive::Symbol(_) => {
                    match implied_atomic_number(q) {
                        Some(z) => (Z_FIELD, u64::from(z)),
                        None => return false,
                    }
                }
                AtomPrimitive::Aromatic(a) => (1 << AROM_SHIFT, u64::from(*a) << AROM_SHIFT),
                AtomPrimitive::Charge(c) => {
                    (0xFF << CHARGE_SHIFT, u64::from(*c as u8) << CHARGE_SHIFT)
                }
                AtomPrimitive::HCount(h) => (0xFF << H_SHIFT, u64::from(*h) << H_SHIFT),
                AtomPrimitive::Degree(d) => (0xFF << D_SHIFT, u64::from(*d) << D_SHIFT),
                _ => return false,
            };
            if *mask & field != 0 && *value & field != v {
                return false;
            }
            *mask |= field;
            *value |= v;
            true
        }
        AtomQuery::Or(..) | AtomQuery::Not(_) => false,
    }
}

// An element set implied by an atom query. None means no safe restriction.
fn allowed_elements(query: &AtomQuery) -> Option<u128> {
    match query {
        AtomQuery::Primitive(AtomPrimitive::AtomicNum(z)) => {
            Some(if *z < 128 { 1u128 << z } else { 0 })
        }
        AtomQuery::Primitive(AtomPrimitive::Symbol(_)) => {
            implied_atomic_number(query).map(|z| if z < 128 { 1u128 << z } else { 0 })
        }
        AtomQuery::And(a, b) => match (allowed_elements(a), allowed_elements(b)) {
            (Some(x), Some(y)) => Some(x & y),
            (Some(x), None) | (None, Some(x)) => Some(x),
            (None, None) => None,
        },
        AtomQuery::Or(a, b) => Some(allowed_elements(a)? | allowed_elements(b)?),
        _ => None,
    }
}

// Necessary atom properties for common heteroatom and hydrogen queries.
fn hetero_requirements(query: &AtomQuery) -> u8 {
    match query {
        AtomQuery::And(a, b) => hetero_requirements(a) | hetero_requirements(b),
        AtomQuery::Or(a, b) => hetero_requirements(a) & hetero_requirements(b),
        AtomQuery::Not(inner) => match &**inner {
            AtomQuery::Primitive(AtomPrimitive::AtomicNum(6)) => 1,
            AtomQuery::Primitive(AtomPrimitive::AtomicNum(1)) => 2,
            AtomQuery::Primitive(AtomPrimitive::HCount(0)) => 4,
            _ => 0,
        },
        AtomQuery::Primitive(AtomPrimitive::AtomicNum(z)) if *z != 1 && *z != 6 => 3,
        AtomQuery::Primitive(AtomPrimitive::HCount(h)) if *h > 0 => 4,
        _ => 0,
    }
}

// Recursive SMARTS embeddings are injective within each subquery, but may
// overlap embeddings of other atoms. Take the maximum across those subqueries.
fn recursive_requirements(query: &QueryMolecule) -> [u16; 3] {
    fn nested(atom: &AtomQuery) -> [u16; 3] {
        match atom {
            AtomQuery::And(a, b) => {
                let left = nested(a);
                let right = nested(b);
                std::array::from_fn(|i| left[i].max(right[i]))
            }
            AtomQuery::Or(a, b) => {
                let left = nested(a);
                let right = nested(b);
                std::array::from_fn(|i| left[i].min(right[i]))
            }
            AtomQuery::Primitive(AtomPrimitive::Recursive(inner)) => recursive_requirements(inner),
            _ => [0; 3],
        }
    }
    let mut direct = [0u16; 3];
    let mut recursive = [0u16; 3];
    for atom in &query.atoms {
        let required = hetero_requirements(&atom.query);
        if required & 3 == 3 {
            direct[0] = direct[0].saturating_add(1);
            if required & 4 != 0 {
                direct[1] = direct[1].saturating_add(1);
            }
        }
        let (mask, value, _) = atom_label(&atom.query);
        let fields = Z_FIELD | (0xff << H_SHIFT);
        if mask & fields == fields && value & fields == (6 | (2 << H_SHIFT)) {
            direct[2] = direct[2].saturating_add(1);
        }
        let inner = nested(&atom.query);
        for i in 0..3 {
            recursive[i] = recursive[i].max(inner[i]);
        }
    }
    std::array::from_fn(|i| direct[i].max(recursive[i]))
}

// Positive ring predicates imply that the target graph contains a cycle.
fn query_requires_ring(query: &QueryMolecule) -> bool {
    fn atom(query: &AtomQuery) -> bool {
        match query {
            AtomQuery::And(a, b) => atom(a) || atom(b),
            AtomQuery::Or(a, b) => atom(a) && atom(b),
            AtomQuery::Primitive(AtomPrimitive::RingMembership(true))
            | AtomQuery::Primitive(AtomPrimitive::RingSize(_))
            | AtomQuery::Primitive(AtomPrimitive::MinRingSize(_)) => true,
            AtomQuery::Primitive(AtomPrimitive::RingCount(n))
            | AtomQuery::Primitive(AtomPrimitive::RingBondCount(n)) => *n > 0,
            AtomQuery::Primitive(AtomPrimitive::Recursive(inner)) => query_requires_ring(inner),
            _ => false,
        }
    }
    fn bond(query: &BondQuery) -> bool {
        match query {
            BondQuery::Primitive(BondPrimitive::Ring) => true,
            BondQuery::And(a, b) => bond(a) || bond(b),
            BondQuery::Or(a, b) => bond(a) && bond(b),
            _ => false,
        }
    }
    query.atoms.iter().any(|a| atom(&a.query)) || query.bonds.iter().any(|b| bond(&b.query))
}

fn graph_has_cycle(mol: &Molecule) -> bool {
    let mut parent: Vec<usize> = (0..mol.atom_count()).collect();
    fn root(parent: &mut [usize], mut index: usize) -> usize {
        while parent[index] != index {
            parent[index] = parent[parent[index]];
            index = parent[index];
        }
        index
    }
    for (_, bond) in mol.bonds() {
        let a = root(&mut parent, bond.atom1.0 as usize);
        let b = root(&mut parent, bond.atom2.0 as usize);
        if a == b {
            return true;
        }
        parent[a] = b;
    }
    false
}

// Recognize connected paths with unrestricted interior atoms and ~ bonds.
fn wildcard_path(query: &QueryMolecule) -> Option<(usize, usize, usize)> {
    let n = query.atoms.len();
    if !(3..=7).contains(&n)
        || query.bonds.len() != n - 1
        || query.adj.len() != n
        || query
            .bonds
            .iter()
            .any(|bond| !matches!(bond.query, BondQuery::Primitive(BondPrimitive::Any)))
    {
        return None;
    }
    let endpoints: Vec<usize> = query
        .adj
        .iter()
        .enumerate()
        .filter_map(|(i, neighbors)| (neighbors.len() == 1).then_some(i))
        .collect();
    if endpoints.len() != 2
        || query.adj.iter().enumerate().any(|(i, neighbors)| {
            if endpoints.contains(&i) {
                return false;
            }
            neighbors.len() != 2
                || !matches!(
                    query.atoms[i].query,
                    AtomQuery::Primitive(AtomPrimitive::Wildcard)
                )
        })
    {
        return None;
    }
    let mut visited = vec![false; n];
    let mut current = endpoints[0];
    let mut previous = None;
    for step in 0..n {
        if visited[current] {
            return None;
        }
        visited[current] = true;
        if step == n - 1 {
            return (current == endpoints[1]).then_some((endpoints[0], endpoints[1], n - 1));
        }
        let &(bond_index, next) = query.adj[current]
            .iter()
            .find(|(_, atom)| Some(*atom) != previous)?;
        let bond = query.bonds.get(bond_index)?;
        if next >= n
            || !((bond.atom1 == current && bond.atom2 == next)
                || (bond.atom2 == current && bond.atom1 == next))
            || query.adj[next]
                .iter()
                .filter(|&&(edge, atom)| edge == bond_index && atom == current)
                .count()
                != 1
        {
            return None;
        }
        previous = Some(current);
        current = next;
    }
    None
}

// A short path with a single constrained interior atom next to a
// wildcard end can be searched from its other end, checking that the
// constrained atom has a spare neighbor for the final wildcard.
fn tail_constraint_path(query: &QueryMolecule) -> Option<(usize, usize, usize)> {
    if !(5..=7).contains(&query.atoms.len()) || query.adj.len() != query.atoms.len() {
        return None;
    }
    let constrained: Vec<_> = query
        .adj
        .iter()
        .enumerate()
        .filter_map(|(i, edges)| {
            (edges.len() == 2
                && !matches!(
                    query.atoms[i].query,
                    AtomQuery::Primitive(AtomPrimitive::Wildcard)
                ))
            .then_some(i)
        })
        .collect();
    if constrained.len() != 1 {
        return None;
    }
    let middle = constrained[0];
    let end = query.adj[middle].iter().map(|&(_, i)| i).find(|&i| {
        i < query.atoms.len()
            && query.adj[i].len() == 1
            && matches!(
                query.atoms[i].query,
                AtomQuery::Primitive(AtomPrimitive::Wildcard)
            )
    })?;
    let mut relaxed = query.clone();
    relaxed.atoms[middle].query = AtomQuery::Primitive(AtomPrimitive::Wildcard);
    let (a, b, length) = wildcard_path(&relaxed)?;
    let start = if a == end {
        b
    } else if b == end {
        a
    } else {
        return None;
    };
    Some((start, middle, length))
}

fn has_tail_constraint_path(
    query: &QueryMolecule,
    ctx: &EvalCtx<'_>,
    plan: (usize, usize, usize),
) -> bool {
    let (start, middle, length) = plan;
    let starts: Vec<bool> = ctx
        .mol
        .atoms()
        .map(|(i, _)| eval_atom_query(&query.atoms[start].query, i, ctx))
        .collect();
    let constraints: Vec<bool> = ctx
        .mol
        .atoms()
        .map(|(i, _)| eval_atom_query(&query.atoms[middle].query, i, ctx))
        .collect();
    if !constraints.iter().any(|&x| x) {
        return false;
    }
    fn walk(
        mol: &Molecule,
        atom: AtomIdx,
        remaining: usize,
        constraints: &[bool],
        visited: &mut [bool],
    ) -> bool {
        if remaining == 1 {
            return constraints[atom.0 as usize]
                && mol
                    .neighbors(atom)
                    .any(|(next, _)| !visited[next.0 as usize]);
        }
        for (next, _) in mol.neighbors(atom) {
            let index = next.0 as usize;
            if !visited[index] {
                visited[index] = true;
                let found = walk(mol, next, remaining - 1, constraints, visited);
                visited[index] = false;
                if found {
                    return true;
                }
            }
        }
        false
    }
    let mut visited = vec![false; ctx.mol.atom_count()];
    for (i, &start) in starts.iter().enumerate() {
        if start {
            visited[i] = true;
            let found = walk(
                ctx.mol,
                AtomIdx(i as u32),
                length,
                &constraints,
                &mut visited,
            );
            visited[i] = false;
            if found {
                return true;
            }
        }
    }
    false
}

fn has_wildcard_path(
    query: &QueryMolecule,
    ctx: &EvalCtx<'_>,
    plan: (usize, usize, usize),
) -> bool {
    let (first, last, length) = plan;
    let first_matches: Vec<bool> = ctx
        .mol
        .atoms()
        .map(|(i, _)| eval_atom_query(&query.atoms[first].query, i, ctx))
        .collect();
    let last_matches: Vec<bool> = if query.atoms[first].query == query.atoms[last].query {
        first_matches.clone()
    } else {
        ctx.mol
            .atoms()
            .map(|(i, _)| eval_atom_query(&query.atoms[last].query, i, ctx))
            .collect()
    };
    let (starts, ends) = if first_matches.iter().filter(|&&x| x).count()
        <= last_matches.iter().filter(|&&x| x).count()
    {
        (&first_matches, &last_matches)
    } else {
        (&last_matches, &first_matches)
    };
    if !ends.iter().any(|&matched| matched) {
        return false;
    }
    fn walk(
        mol: &Molecule,
        atom: AtomIdx,
        remaining: usize,
        ends: &[bool],
        visited: &mut [bool],
    ) -> bool {
        if remaining == 0 {
            return ends[atom.0 as usize];
        }
        for (next, _) in mol.neighbors(atom) {
            let index = next.0 as usize;
            if !visited[index] {
                visited[index] = true;
                let found = walk(mol, next, remaining - 1, ends, visited);
                visited[index] = false;
                if found {
                    return true;
                }
            }
        }
        false
    }
    let mut visited = vec![false; ctx.mol.atom_count()];
    for (i, &matches) in starts.iter().enumerate() {
        if matches {
            visited[i] = true;
            let found = walk(ctx.mol, AtomIdx(i as u32), length, ends, &mut visited);
            visited[i] = false;
            if found {
                return true;
            }
        }
    }
    false
}

/// Bond class (see [`BOND_CLASSES`]) a query bond pins, 0 when none.
fn query_bond_class(q: &BondQuery) -> u8 {
    match q {
        BondQuery::Any => 5,
        BondQuery::Primitive(BondPrimitive::Single) => 1,
        BondQuery::Primitive(BondPrimitive::Double) => 2,
        BondQuery::Primitive(BondPrimitive::Triple) => 3,
        BondQuery::Primitive(BondPrimitive::Aromatic) => 4,
        BondQuery::And(a, b) => match query_bond_class(a) {
            0 => query_bond_class(b),
            c => c,
        },
        _ => 0,
    }
}

/// Feature-key tag for two-bond paths over coarse (element + aromaticity)
/// labels. Edge keys stay below bit 62.
const PATH_TAG: u64 = 1 << 62;
const COARSE_FIELDS: u64 = Z_FIELD | (1 << AROM_SHIFT);

/// Key of the path `a -x- b -y- c` over coarse labels and bond classes,
/// the same for both directions. Distinct paths may share a key (it is a
/// hash), which only weakens the screen.
#[inline]
fn path_key(a: u64, x: u8, b: u64, y: u8, c: u64) -> u64 {
    let (a, x, y, c) = if (a, x) <= (c, y) {
        (a, x, y, c)
    } else {
        (c, y, x, a)
    };
    let packed = a | (u64::from(x) << 9) | (b << 12) | (u64::from(y) << 21) | (c << 24);
    PATH_TAG | (packed.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 3)
}

/// Words in a feature signature (512 bits).
const SIG_WORDS: usize = 8;

/// Set the signature bit of feature `key`.
#[inline]
fn sig_set(sig: &mut [u64; SIG_WORDS], key: u64) {
    let h = key.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 55; // 9 bits
    sig[(h >> 6) as usize] |= 1 << (h & 63);
}

/// Bond classes (see [`BOND_CLASSES`]) of every target bond, evaluated once
/// for both the edge and the two-bond path features.
///
/// Every class in [`BOND_CLASSES`] depends on the bond order alone, so each
/// distinct order is evaluated once per molecule.
fn target_bond_classes(mol: &Molecule, ctx: &EvalCtx<'_>) -> Vec<([u8; 6], usize)> {
    let mut by_order: [Option<([u8; 6], usize)>; 16] = [None; 16];
    mol.bonds()
        .map(|(_, bond)| {
            let eval = || {
                let mut classes = [0u8; 6];
                let mut n = 1;
                for (c, q) in BOND_CLASSES.iter().enumerate() {
                    if eval_bond_query(q, bond.order, bond.atom1, bond.atom2, true, ctx) {
                        classes[n] = c as u8 + 1;
                        n += 1;
                    }
                }
                (classes, n)
            };
            match by_order.get_mut(bond.order as usize) {
                Some(slot) => *slot.get_or_insert_with(eval),
                None => eval(),
            }
        })
        .collect()
}

/// 512-bit set over coarse labels (`Z_FIELD | aromatic`, below 512).
#[derive(Debug, Clone, Copy, Default)]
struct CoarseSet([u64; 8]);

impl CoarseSet {
    #[inline]
    fn insert(&mut self, c: u64) {
        self.0[(c >> 6) as usize & 7] |= 1 << (c & 63);
    }

    #[inline]
    fn contains(&self, c: u64) -> bool {
        self.0[(c >> 6) as usize & 7] & (1 << (c & 63)) != 0
    }
}

/// Count the edge keys of one target bond: every label pair of its ends
/// (`ida` x `idb`) under each of its bond `classes`.
fn count_label_pairs(
    index: &LabelIndex,
    edges: &mut [u16],
    ida: &[u32],
    idb: &[u32],
    classes: &[u8],
) {
    let nlabels = index.ids.len();
    for &x in ida {
        for &y in idb {
            if index.edge_dense.is_empty() {
                for &c in classes {
                    count_edge(index, edges, edge_key(x, y, c));
                }
                continue;
            }
            let (lo, hi) = if x <= y { (x, y) } else { (y, x) };
            let base = (lo as usize * nlabels + hi as usize) * 6;
            for &c in classes {
                let slot = index.edge_dense[base + c as usize];
                if slot != u32::MAX {
                    let n = &mut edges[slot as usize];
                    *n = n.saturating_add(1);
                }
            }
        }
    }
}

/// Count target feature `key` when some pattern needs it.
#[inline]
fn count_edge(index: &LabelIndex, edges: &mut [u16], key: u64) {
    if let Some(&slot) = index.edge_slots.get(&key) {
        let n = &mut edges[slot as usize];
        *n = n.saturating_add(1);
    }
}

#[inline]
fn edge_key(a: u32, b: u32, class: u8) -> u64 {
    let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
    (u64::from(lo) << 34) | (u64::from(hi) << 3) | u64::from(class)
}

/// Interned atom labels and the inverted index from features to patterns.
#[derive(Debug, Clone, Default)]
struct LabelIndex {
    /// Distinct label masks.
    masks: Vec<u64>,
    /// `(mask position, value)` → label id.
    ids: FxHashMap<(u8, u64), u32>,
    /// `true` for label ids some pattern bond uses (edge enumeration skips
    /// the rest).
    in_edges: Vec<bool>,
    /// Feature key → patterns anchored on it. Each pattern is listed under
    /// exactly one feature it requires, or in `unscreened`.
    postings: FxHashMap<u64, Vec<u32>>,
    unscreened: Vec<u32>,
    /// Some pattern needs a two-bond path feature.
    uses_paths: bool,
    /// Every edge/path key some pattern needs → dense slot. A target
    /// feature no pattern needs can neither admit nor reject a pattern, so
    /// targets count only these.
    edge_slots: FxHashMap<u64, u32>,
    /// Slot → key (inverse of `edge_slots`).
    edge_keys: Vec<u64>,
    /// Coarse labels of the middle atoms / end atoms of every two-bond path
    /// some pattern needs; target paths through other atoms are not counted.
    path_centers: CoarseSet,
    path_ends: CoarseSet,
    /// Dense `edge_slots` for label-pair edge keys: index
    /// `(lo * labels + hi) * 6 + class`, `u32::MAX` when no pattern needs the
    /// key. Empty when the label count makes the table too large.
    edge_dense: Vec<u32>,
}

impl LabelIndex {
    /// Label id for `(mask, value)`, interning it. `None` once the id space
    /// is full (the label is then just not used for screening).
    fn intern(&mut self, mask: u64, value: u64) -> Option<u32> {
        let pos = match self.masks.iter().position(|&m| m == mask) {
            Some(p) => p,
            None if self.masks.len() < 255 => {
                self.masks.push(mask);
                self.masks.len() - 1
            }
            None => return None,
        } as u8;
        if let Some(&id) = self.ids.get(&(pos, value)) {
            return Some(id);
        }
        if self.ids.len() >= MAX_LABELS {
            return None;
        }
        let id = self.ids.len() as u32;
        self.ids.insert((pos, value), id);
        self.in_edges.push(false);
        Some(id)
    }

    /// Fill `entry`'s label and edge requirements.
    fn fill(&mut self, entry: &mut Entry) {
        let query = &entry.query;
        let mut atom_label: Vec<Option<u32>> = Vec::with_capacity(query.atoms.len());
        for atom in &query.atoms {
            let (mut mask, mut value) = (0, 0);
            query_label(&atom.query, &mut mask, &mut value);
            atom_label.push(if mask == 0 {
                None
            } else {
                self.intern(mask, value)
            });
        }
        let mut labels: FxHashMap<u32, u16> = FxHashMap::default();
        for id in atom_label.iter().flatten() {
            let slot = labels.entry(*id).or_insert(0);
            *slot = slot.saturating_add(1);
        }
        let mut edges: FxHashMap<u64, u16> = FxHashMap::default();
        for bond in &query.bonds {
            let (Some(a), Some(b)) = (atom_label[bond.atom1], atom_label[bond.atom2]) else {
                continue;
            };
            let slot = edges
                .entry(edge_key(a, b, query_bond_class(&bond.query)))
                .or_insert(0);
            *slot = slot.saturating_add(1);
            self.in_edges[a as usize] = true;
            self.in_edges[b as usize] = true;
        }
        // Two-bond paths between atoms with known coarse labels.
        let coarse: Vec<Option<u64>> = query
            .atoms
            .iter()
            .map(|atom| {
                let (mut mask, mut value) = (0, 0);
                query_label(&atom.query, &mut mask, &mut value);
                (mask & COARSE_FIELDS == COARSE_FIELDS).then_some(value & COARSE_FIELDS)
            })
            .collect();
        for (b, nbrs) in query.adj.iter().enumerate() {
            let Some(cb) = coarse[b] else { continue };
            for (i, &(bond_x, a)) in nbrs.iter().enumerate() {
                let Some(ca) = coarse[a] else { continue };
                for &(bond_y, c) in &nbrs[i + 1..] {
                    let Some(cc) = coarse[c] else { continue };
                    let x = query_bond_class(&query.bonds[bond_x].query);
                    let y = query_bond_class(&query.bonds[bond_y].query);
                    let slot = edges.entry(path_key(ca, x, cb, y, cc)).or_insert(0);
                    *slot = slot.saturating_add(1);
                    self.path_centers.insert(cb);
                    self.path_ends.insert(ca);
                    self.path_ends.insert(cc);
                }
            }
        }
        if edges.keys().any(|k| k & PATH_TAG != 0) {
            self.uses_paths = true;
        }
        let mut need_labels: Vec<_> = labels.into_iter().collect();
        need_labels.sort_unstable();
        let mut need_edges: Vec<_> = edges.into_iter().collect();
        need_edges.sort_unstable();
        let mut sig = [0; SIG_WORDS];
        for &(id, _) in &need_labels {
            sig_set(&mut sig, LABEL_TAG | u64::from(id));
        }
        for &(key, _) in &need_edges {
            sig_set(&mut sig, key);
        }
        entry.sig = sig;
        entry.need_labels = need_labels.into_boxed_slice();
        entry.need_edges = need_edges.into_boxed_slice();
    }

    /// Give every edge key `entry` needs a dense slot.
    fn assign_edge_slots(&mut self, entry: &mut Entry) {
        entry.need_edge_slots = entry
            .need_edges
            .iter()
            .map(|&(key, need)| {
                let next = self.edge_keys.len() as u32;
                let slot = *self.edge_slots.entry(key).or_insert(next);
                if slot == next {
                    self.edge_keys.push(key);
                }
                (slot, need)
            })
            .collect();
    }

    /// Fill [`Self::edge_dense`] from the label-pair keys in `edge_slots`.
    fn build_edge_dense(&mut self) {
        let labels = self.ids.len();
        if labels == 0 || labels * labels * 6 > 1 << 16 {
            return;
        }
        let mut dense = vec![u32::MAX; labels * labels * 6];
        for (&key, &slot) in &self.edge_slots {
            if key & PATH_TAG != 0 {
                continue;
            }
            let (lo, hi, class) = (
                (key >> 34) as usize,
                ((key >> 3) & 0x7FFF_FFFF) as usize,
                (key & 7) as usize,
            );
            if lo < labels && hi < labels && class < 6 {
                dense[(lo * labels + hi) * 6 + class] = slot;
            }
        }
        self.edge_dense = dense;
    }

    /// Index every entry under the requirement fewest patterns share (a
    /// proxy for rarity in the molecules the set is built for).
    fn build_postings(&mut self, entries: &[Entry]) {
        let keys = |e: &Entry| {
            e.need_labels
                .iter()
                .map(|&(id, _)| LABEL_TAG | u64::from(id))
                .chain(e.need_edges.iter().map(|&(k, _)| k))
                .collect::<Vec<u64>>()
        };
        let mut df: FxHashMap<u64, u32> = FxHashMap::default();
        for e in entries {
            for k in keys(e) {
                *df.entry(k).or_insert(0) += 1;
            }
        }
        for (i, e) in entries.iter().enumerate() {
            match keys(e)
                .into_iter()
                .min_by_key(|k| (df[k], *k & LABEL_TAG != 0))
            {
                Some(key) => self.postings.entry(key).or_default().push(i as u32),
                None => self.unscreened.push(i as u32),
            }
        }
    }
}

/// Label and edge counts of one target molecule.
struct TargetFeatures {
    /// Atom count per label id (dense).
    labels: Vec<u16>,
    /// Count per needed edge/path key, by [`LabelIndex::edge_slots`] slot.
    edges: Vec<u16>,
    sig: [u64; SIG_WORDS],
    hetero: u16,
    hetero_h: u16,
    ch2: u16,
}

impl TargetFeatures {
    fn new(index: &LabelIndex, mol: &Molecule, ctx: &EvalCtx<'_>) -> Self {
        let m = index.masks.len();
        let n = mol.atom_count();
        let mut atom_ids = vec![u32::MAX; n * m];
        let mut labels: Vec<u16> = vec![0; index.ids.len()];
        let all_props: Vec<u64> = (0..n)
            .map(|a| target_props(mol, AtomIdx(a as u32)))
            .collect();
        for (a, &props) in all_props.iter().enumerate() {
            for (pos, &mask) in index.masks.iter().enumerate() {
                if let Some(&id) = index.ids.get(&(pos as u8, props & mask)) {
                    atom_ids[a * m + pos] = id;
                    labels[id as usize] = labels[id as usize].saturating_add(1);
                }
            }
        }
        let mut edges: Vec<u16> = vec![0; index.edge_keys.len()];
        let mut ida: Vec<u32> = Vec::with_capacity(m);
        let mut idb: Vec<u32> = Vec::with_capacity(m);
        let bonds = if index.edge_keys.is_empty() {
            0
        } else {
            mol.bond_count()
        };
        let bond_classes = if bonds == 0 {
            Vec::new()
        } else {
            target_bond_classes(mol, ctx)
        };
        for (bond_idx, bond) in mol.bonds().take(bonds) {
            let (a, b) = (bond.atom1, bond.atom2);
            ida.clear();
            idb.clear();
            ida.extend(
                atom_ids[a.0 as usize * m..(a.0 as usize + 1) * m]
                    .iter()
                    .copied()
                    .filter(|&id| id != u32::MAX && index.in_edges[id as usize]),
            );
            if ida.is_empty() {
                continue;
            }
            idb.extend(
                atom_ids[b.0 as usize * m..(b.0 as usize + 1) * m]
                    .iter()
                    .copied()
                    .filter(|&id| id != u32::MAX && index.in_edges[id as usize]),
            );
            if idb.is_empty() {
                continue;
            }
            let (classes, nclasses) = bond_classes[bond_idx.0 as usize];
            count_label_pairs(index, &mut edges, &ida, &idb, &classes[..nclasses]);
        }
        if index.uses_paths && bonds > 0 {
            Self::add_path_keys(index, mol, &bond_classes, &all_props, &mut edges);
        }
        let mut sig = [0; SIG_WORDS];
        for (id, &n) in labels.iter().enumerate() {
            if n > 0 {
                sig_set(&mut sig, LABEL_TAG | id as u64);
            }
        }
        for (slot, &n) in edges.iter().enumerate() {
            if n > 0 {
                sig_set(&mut sig, index.edge_keys[slot]);
            }
        }
        let mut hetero = 0u16;
        let mut hetero_h = 0u16;
        let mut ch2 = 0u16;
        for &properties in &all_props {
            let z = properties & Z_FIELD;
            if z == 6 && (properties >> H_SHIFT) & 0xff == 2 {
                ch2 = ch2.saturating_add(1);
            }
            if z != 1 && z != 6 {
                hetero = hetero.saturating_add(1);
                if (properties >> H_SHIFT) & 0xff != 0 {
                    hetero_h = hetero_h.saturating_add(1);
                }
            }
        }
        let _ = ctx.props.set(std::sync::Arc::new(all_props));
        Self {
            labels,
            edges,
            sig,
            hetero,
            hetero_h,
            ch2,
        }
    }

    /// Count two-bond coarse paths (a-b-c) keyed by atom and bond classes.
    fn add_path_keys(
        index: &LabelIndex,
        mol: &Molecule,
        bond_classes: &[([u8; 6], usize)],
        all_props: &[u64],
        edges: &mut [u16],
    ) {
        let mut nb: Vec<(u64, [u8; 6], usize)> = Vec::new();
        for b in 0..mol.atom_count() {
            let cb = all_props[b] & COARSE_FIELDS;
            if !index.path_centers.contains(cb) {
                continue;
            }
            nb.clear();
            for (t, bid) in mol.neighbors(AtomIdx(b as u32)) {
                let ct = all_props[t.0 as usize] & COARSE_FIELDS;
                if !index.path_ends.contains(ct) {
                    continue;
                }
                let (classes, k) = bond_classes[bid.0 as usize];
                nb.push((ct, classes, k));
            }
            for i in 0..nb.len() {
                for j in i + 1..nb.len() {
                    let (ca, xs, xn) = nb[i];
                    let (cc, ys, yn) = nb[j];
                    for &x in &xs[..xn] {
                        for &y in &ys[..yn] {
                            count_edge(index, edges, path_key(ca, x, cb, y, cc));
                        }
                    }
                }
            }
        }
    }

    #[inline]
    fn admits(&self, entry: &Entry) -> bool {
        self.ch2 >= entry.need_ch2
            && self.hetero >= entry.need_hetero
            && self.hetero_h >= entry.need_hetero_h
            && entry
                .sig
                .iter()
                .zip(&self.sig)
                .all(|(need, have)| need & !have == 0)
            && entry
                .need_labels
                .iter()
                .all(|&(id, need)| self.labels[id as usize] >= need)
            && entry
                .need_edge_slots
                .iter()
                .all(|&(slot, need)| self.edges[slot as usize] >= need)
    }
}

impl Entry {
    fn compile(query: QueryMolecule) -> Self {
        let plan = Arc::new(PlanInfo::build(&query, None));
        let mut elements: FxHashMap<u8, u16> = FxHashMap::default();
        for z in plan.implied.iter().flatten() {
            if *z < 128 {
                let slot = elements.entry(*z).or_insert(0);
                *slot = slot.saturating_add(1);
            }
        }
        let mut need_elements: Vec<_> = elements.into_iter().collect();
        need_elements.sort_unstable();
        let [need_hetero, need_hetero_h, need_ch2] = recursive_requirements(&query);
        let need_ring = query_requires_ring(&query);
        let wildcard_path = wildcard_path(&query);
        let tail_constraint_path = tail_constraint_path(&query);
        let allowed_elements = query
            .atoms
            .iter()
            .filter_map(|atom| allowed_elements(&atom.query))
            .filter(|mask| mask.count_ones() != 1)
            .collect::<Vec<_>>()
            .into_boxed_slice();
        Self {
            query,
            plan,
            need_elements: need_elements.into_boxed_slice(),
            allowed_elements,
            need_ch2,
            need_ring,
            wildcard_path,
            tail_constraint_path,
            need_hetero,
            need_hetero_h,
            need_labels: Box::new([]),
            need_edges: Box::new([]),
            need_edge_slots: Box::new([]),
            sig: [0; SIG_WORDS],
        }
    }
}

/// Facts about one target molecule shared by every pattern of a set.
struct TargetFacts {
    atom_count: usize,
    element_counts: [u16; 128],
    present_elements: u128,
    has_cycle: bool,
}

impl TargetFacts {
    fn new(mol: &Molecule) -> Self {
        let mut element_counts = [0u16; 128];
        let mut present_elements = 0u128;
        for (_, atom) in mol.atoms() {
            let z = effective_atomic_number(atom) as usize;
            if z < 128 {
                element_counts[z] = element_counts[z].saturating_add(1);
                present_elements |= 1u128 << z;
            }
        }
        Self {
            atom_count: mol.atom_count(),
            element_counts,
            present_elements,
            has_cycle: graph_has_cycle(mol),
        }
    }

    /// Necessary conditions for `entry` to embed; `false` proves no match.
    #[inline]
    fn admits(&self, entry: &Entry) -> bool {
        let n = entry.query.atoms.len();
        n != 0
            && n <= self.atom_count
            && (!entry.need_ring || self.has_cycle)
            && entry
                .allowed_elements
                .iter()
                .all(|mask| self.present_elements & mask != 0)
            && entry
                .need_elements
                .iter()
                .all(|&(z, need)| self.element_counts[z as usize] >= need)
    }
}

/// A set of SMARTS patterns compiled once and matched against many molecules.
///
/// `set.matching_indices(mol)` returns, in ascending order, the index of every
/// pattern for which [`has_match_with_config`]`(pattern, mol, set.config())`
/// is `true` — the same answer, computed with shared per-molecule work and
/// exact screens (see the [module docs](self)).
///
/// The set is immutable once built and `Sync`, so one set can serve many
/// threads, each matching its own molecules.
///
/// ```
/// use chematic_smarts::SmartsSet;
///
/// let set = SmartsSet::from_smarts(["[OX2H]", "C(=O)[OH]", "c1ccccc1", "[N+](=O)[O-]"]).unwrap();
/// let aspirin = chematic_smiles::parse("CC(=O)Oc1ccccc1C(=O)O").unwrap();
/// assert_eq!(set.matching_indices(&aspirin), vec![0, 1, 2]);
/// ```
#[derive(Debug, Clone)]
pub struct SmartsSet {
    entries: Vec<Entry>,
    index: LabelIndex,
    config: MatchConfig,
}

/// A pattern that failed to parse while building a [`SmartsSet`].
#[derive(Debug, Clone, PartialEq)]
pub struct SmartsSetError {
    /// Position of the pattern in the input sequence.
    pub index: usize,
    /// The parser's error for that pattern.
    pub error: SmartsError,
}

impl std::fmt::Display for SmartsSetError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "SMARTS pattern {}: {}", self.index, self.error)
    }
}

impl std::error::Error for SmartsSetError {}

/// Per-molecule screening statistics from [`SmartsSet::matching_indices_with_stats`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SmartsSetStats {
    /// Patterns in the set.
    pub patterns: usize,
    /// Patterns that passed the screens and were searched.
    pub searched: usize,
    /// Patterns that matched.
    pub matched: usize,
}

impl SmartsSet {
    /// Compile already-parsed patterns, matched with [`MatchConfig::default`].
    pub fn new(queries: impl IntoIterator<Item = QueryMolecule>) -> Self {
        let mut entries: Vec<Entry> = queries.into_iter().map(Entry::compile).collect();
        let mut index = LabelIndex::default();
        for entry in &mut entries {
            index.fill(entry);
        }
        for entry in &mut entries {
            index.assign_edge_slots(entry);
        }
        index.build_edge_dense();
        index.build_postings(&entries);
        Self {
            entries,
            index,
            config: MatchConfig::default(),
        }
    }

    /// Parse and compile SMARTS strings. Fails on the first pattern that does
    /// not parse, reporting its position.
    pub fn from_smarts<I, S>(patterns: I) -> Result<Self, SmartsSetError>
    where
        I: IntoIterator<Item = S>,
        S: AsRef<str>,
    {
        let queries = patterns
            .into_iter()
            .enumerate()
            .map(|(index, s)| {
                parse_smarts(s.as_ref()).map_err(|error| SmartsSetError { index, error })
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self::new(queries))
    }

    /// Use `config` for every match (chirality, isotopes, visit budget).
    /// `max_matches` and `uniquify` do not affect existence and are ignored,
    /// as in [`has_match_with_config`].
    pub fn with_config(mut self, config: MatchConfig) -> Self {
        self.config = config;
        self
    }

    /// The configuration matches use.
    pub fn config(&self) -> &MatchConfig {
        &self.config
    }

    /// Number of patterns.
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// `true` when the set has no patterns.
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// The compiled pattern at `index`.
    pub fn query(&self, index: usize) -> Option<&QueryMolecule> {
        self.entries.get(index).map(|e| &e.query)
    }

    /// Indices (ascending) of the patterns that occur in `mol`.
    pub fn matching_indices(&self, mol: &Molecule) -> Vec<usize> {
        let mut out = Vec::new();
        self.for_each_match(mol, |i| out.push(i));
        out
    }

    /// Like [`matching_indices`](Self::matching_indices), also reporting how
    /// many patterns the screens let through to a search.
    pub fn matching_indices_with_stats(&self, mol: &Molecule) -> (Vec<usize>, SmartsSetStats) {
        let mut out = Vec::new();
        let searched = self.run(mol, |i| {
            out.push(i);
            true
        });
        out.sort_unstable();
        let stats = SmartsSetStats {
            patterns: self.len(),
            searched,
            matched: out.len(),
        };
        (out, stats)
    }

    /// `true` when at least one pattern occurs in `mol`.
    pub fn any_match(&self, mol: &Molecule) -> bool {
        let mut found = false;
        self.run(mol, |_| {
            found = true;
            false
        });
        found
    }

    /// Call `f` with the index of every pattern that occurs in `mol`, in
    /// ascending order.
    pub fn for_each_match(&self, mol: &Molecule, mut f: impl FnMut(usize)) {
        let mut hits = Vec::new();
        self.run(mol, |i| {
            hits.push(i);
            true
        });
        hits.sort_unstable();
        hits.into_iter().for_each(&mut f);
    }

    /// One [`MatchOutcome`] per pattern, in pattern order, like
    /// [`has_match_bounded`] on each.
    ///
    /// A pattern the screens rule out is `NotFound` without a search, so it
    /// never reports `BudgetExhausted`.
    pub fn outcomes(&self, mol: &Molecule) -> Vec<MatchOutcome> {
        let mut out = vec![MatchOutcome::NotFound; self.len()];
        let ctx = new_ctx(mol, &self.config);
        let facts = TargetFacts::new(mol);
        let features = TargetFeatures::new(&self.index, mol, &ctx);
        self.for_each_candidate(&facts, &features, |i, entry| {
            // `search` returns early for some patterns without resetting it.
            ctx.budget_exhausted.set(false);
            out[i] = if self.search(entry, mol, &facts, &ctx) {
                MatchOutcome::Found
            } else if ctx.budget_exhausted.get() {
                MatchOutcome::BudgetExhausted
            } else {
                MatchOutcome::NotFound
            };
            true
        });
        out
    }

    /// Patterns that pass every screen for `mol`, ascending: a superset of
    /// [`matching_indices`](Self::matching_indices) computed without any
    /// search. Useful to measure or reuse the screen on its own.
    pub fn candidates(&self, mol: &Molecule) -> Vec<usize> {
        let ctx = new_ctx(mol, &self.config);
        let facts = TargetFacts::new(mol);
        let features = TargetFeatures::new(&self.index, mol, &ctx);
        let mut out = Vec::new();
        self.for_each_candidate(&facts, &features, |i, _| {
            out.push(i);
            true
        });
        out.sort_unstable();
        out
    }

    fn for_each_candidate(
        &self,
        facts: &TargetFacts,
        features: &TargetFeatures,
        mut f: impl FnMut(usize, &Entry) -> bool,
    ) {
        let mut visit = |i: u32| {
            let entry = &self.entries[i as usize];
            if features.admits(entry) && facts.admits(entry) {
                f(i as usize, entry)
            } else {
                true
            }
        };
        for &i in &self.index.unscreened {
            if !visit(i) {
                return;
            }
        }
        let keys = features
            .labels
            .iter()
            .enumerate()
            .filter(|&(_, &n)| n > 0)
            .map(|(id, _)| LABEL_TAG | id as u64)
            .chain(
                features
                    .edges
                    .iter()
                    .enumerate()
                    .filter(|&(_, &n)| n > 0)
                    .map(|(slot, _)| self.index.edge_keys[slot]),
            );
        for key in keys {
            if let Some(list) = self.index.postings.get(&key) {
                for &i in list {
                    if !visit(i) {
                        return;
                    }
                }
            }
        }
    }

    /// Searches every screened candidate, calling `f` (unordered) on each
    /// match until it returns `false`; returns how many were searched.
    fn run(&self, mol: &Molecule, mut f: impl FnMut(usize) -> bool) -> usize {
        let ctx = new_ctx(mol, &self.config);
        let facts = TargetFacts::new(mol);
        let features = TargetFeatures::new(&self.index, mol, &ctx);
        let mut searched = 0;
        self.for_each_candidate(&facts, &features, |i, entry| {
            searched += 1;
            !self.search(entry, mol, &facts, &ctx) || f(i)
        });
        searched
    }

    /// [`has_match_with_config`] for one compiled pattern, reusing the
    /// molecule-level context.
    fn search(
        &self,
        entry: &Entry,
        mol: &Molecule,
        facts: &TargetFacts,
        ctx: &EvalCtx<'_>,
    ) -> bool {
        let query = &entry.query;
        if query.atoms.is_empty() || query.atoms.len() > facts.atom_count {
            return false;
        }
        if let [atom] = query.atoms.as_slice()
            && query.bonds.is_empty()
        {
            if let AtomQuery::Primitive(AtomPrimitive::AtomicNum(z)) = &atom.query {
                return mol.atoms().any(|(_, a)| effective_atomic_number(a) == *z);
            }
            if self.config.max_visit_budget.is_none() && !self.config.use_chirality {
                return mol
                    .atoms()
                    .any(|(idx, _)| eval_atom_query(&atom.query, idx, ctx));
            }
        }
        if self.config.max_visit_budget.is_none()
            && !self.config.use_chirality
            && let Some(plan) = entry.wildcard_path
        {
            return has_wildcard_path(query, ctx, plan);
        }
        if self.config.max_visit_budget.is_none()
            && !self.config.use_chirality
            && let Some(plan) = entry.tail_constraint_path
        {
            return has_tail_constraint_path(query, ctx, plan);
        }
        // Per-search state; molecule-level memos in `ctx` are kept.
        ctx.visit_budget
            .set(self.config.max_visit_budget.unwrap_or(u64::MAX));
        ctx.budget_exhausted.set(false);
        ctx.prune_warmup.set(0);
        let mut st = MapState::with_plan(query, mol.atom_count(), entry.plan.clone(), ctx);
        let found = has_match_recursive(query, ctx, &mut st);
        st.recycle(ctx);
        found
    }
}

impl FromIterator<QueryMolecule> for SmartsSet {
    fn from_iter<T: IntoIterator<Item = QueryMolecule>>(iter: T) -> Self {
        Self::new(iter)
    }
}

pub(super) fn new_ctx<'a>(mol: &'a Molecule, config: &'a MatchConfig) -> EvalCtx<'a> {
    EvalCtx {
        mol,
        rings_given: None,
        rings_lazy: std::cell::OnceCell::new(),
        ring_atoms_lazy: std::cell::OnceCell::new(),
        hybridization_lazy: std::cell::OnceCell::new(),
        ez_facts_lazy: std::sync::OnceLock::new(),
        config,
        visit_budget: std::cell::Cell::new(u64::MAX),
        budget_exhausted: std::cell::Cell::new(false),
        min_ring_size_by_atom: std::cell::RefCell::new(None),
        ring_counts: std::cell::OnceCell::new(),
        cycle_atoms: std::cell::OnceCell::new(),
        prune_warmup: std::cell::Cell::new(0),
        plans: std::cell::RefCell::new(FxHashMap::default()),
        scratch: std::cell::RefCell::new(Vec::new()),
        props: std::cell::OnceCell::new(),
    }
}

#[cfg(test)]
#[path = "set_tests.rs"]
mod tests;
