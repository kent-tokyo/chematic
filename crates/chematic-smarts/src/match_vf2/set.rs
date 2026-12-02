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
    /// `(label id, atoms needed)`: query atoms whose top-level conjunction
    /// pins element / aromaticity / charge / H count / degree.
    need_labels: Box<[(u32, u16)]>,
    /// `(edge key, bonds needed)` for query bonds between two labelled atoms.
    need_edges: Box<[(u64, u16)]>,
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
    u64::from(effective_atomic_number(atom))
        | (u64::from(atom.aromatic) << AROM_SHIFT)
        | (u64::from(atom.charge as u8) << CHARGE_SHIFT)
        | (u64::from(smarts_total_hcount(mol, idx)) << H_SHIFT)
        | (u64::from(mol.neighbors(idx).count() as u8) << D_SHIFT)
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
    edges: FxHashMap<u64, u16>,
    sig: [u64; SIG_WORDS],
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
        let mut edges: FxHashMap<u64, u16> = FxHashMap::default();
        let mut ida: Vec<u32> = Vec::with_capacity(m);
        let mut idb: Vec<u32> = Vec::with_capacity(m);
        for (_, bond) in mol.bonds() {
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
            let mut classes = [0u8; 6];
            let mut nclasses = 1;
            for (c, q) in BOND_CLASSES.iter().enumerate() {
                if eval_bond_query(q, bond.order, a, b, true, ctx) {
                    classes[nclasses] = c as u8 + 1;
                    nclasses += 1;
                }
            }
            for &x in &ida {
                for &y in &idb {
                    for &c in &classes[..nclasses] {
                        let slot = edges.entry(edge_key(x, y, c)).or_insert(0);
                        *slot = slot.saturating_add(1);
                    }
                }
            }
        }
        if index.uses_paths {
            let mut nb: Vec<(u64, [u8; 6], usize)> = Vec::new();
            for b in 0..n {
                let cb = all_props[b] & COARSE_FIELDS;
                nb.clear();
                for (t, bid) in mol.neighbors(AtomIdx(b as u32)) {
                    let order = mol.bond(bid).order;
                    let mut classes = [0u8; 6];
                    let mut k = 1;
                    for (c, q) in BOND_CLASSES.iter().enumerate() {
                        if eval_bond_query(q, order, AtomIdx(b as u32), t, true, ctx) {
                            classes[k] = c as u8 + 1;
                            k += 1;
                        }
                    }
                    nb.push((all_props[t.0 as usize] & COARSE_FIELDS, classes, k));
                }
                for i in 0..nb.len() {
                    for j in i + 1..nb.len() {
                        let (ca, xs, xn) = nb[i];
                        let (cc, ys, yn) = nb[j];
                        for &x in &xs[..xn] {
                            for &y in &ys[..yn] {
                                let slot = edges.entry(path_key(ca, x, cb, y, cc)).or_insert(0);
                                *slot = slot.saturating_add(1);
                            }
                        }
                    }
                }
            }
        }
        let _ = ctx.props.set(std::sync::Arc::new(all_props));
        let mut sig = [0; SIG_WORDS];
        for (id, &n) in labels.iter().enumerate() {
            if n > 0 {
                sig_set(&mut sig, LABEL_TAG | id as u64);
            }
        }
        for &key in edges.keys() {
            sig_set(&mut sig, key);
        }
        Self { labels, edges, sig }
    }

    #[inline]
    fn admits(&self, entry: &Entry) -> bool {
        entry
            .sig
            .iter()
            .zip(&self.sig)
            .all(|(need, have)| need & !have == 0)
            && entry
                .need_labels
                .iter()
                .all(|&(id, need)| self.labels[id as usize] >= need)
            && entry
                .need_edges
                .iter()
                .all(|(key, need)| self.edges.get(key).is_some_and(|n| n >= need))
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
        Self {
            query,
            plan,
            need_elements: need_elements.into_boxed_slice(),
            need_labels: Box::new([]),
            need_edges: Box::new([]),
            sig: [0; SIG_WORDS],
        }
    }
}

/// Facts about one target molecule shared by every pattern of a set.
struct TargetFacts {
    atom_count: usize,
    element_counts: [u16; 128],
}

impl TargetFacts {
    fn new(mol: &Molecule) -> Self {
        let mut element_counts = [0u16; 128];
        for (_, atom) in mol.atoms() {
            let z = effective_atomic_number(atom) as usize;
            if z < 128 {
                element_counts[z] = element_counts[z].saturating_add(1);
            }
        }
        Self {
            atom_count: mol.atom_count(),
            element_counts,
        }
    }

    /// Necessary conditions for `entry` to embed; `false` proves no match.
    #[inline]
    fn admits(&self, entry: &Entry) -> bool {
        let n = entry.query.atoms.len();
        n != 0
            && n <= self.atom_count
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
            .chain(features.edges.keys().copied());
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

fn new_ctx<'a>(mol: &'a Molecule, config: &'a MatchConfig) -> EvalCtx<'a> {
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
        cycle_atoms: std::cell::OnceCell::new(),
        prune_warmup: std::cell::Cell::new(0),
        plans: std::cell::RefCell::new(FxHashMap::default()),
        scratch: std::cell::RefCell::new(Vec::new()),
        props: std::cell::OnceCell::new(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn assert_sync<T: Send + Sync>() {}

    #[test]
    fn set_is_send_and_sync() {
        assert_sync::<SmartsSet>();
    }

    const PATTERNS: &[&str] = &[
        "[OX2H]",
        "C(=O)[OH]",
        "c1ccccc1",
        "[N+](=O)[O-]",
        "[#6]",
        "[#7]",
        "[Cl,Br,I]",
        "[R2]",
        "[r5]",
        "[$(C=O)]-[#8]",
        "C-[C&H2&D2&+0]-O",
        "[c&H0&D3&+0]1:c:c:c:c:c:1",
        "*~*~*~*~*~*~*",
        "[C@H](N)C(=O)O",
        "F-C(-F)-F",
        "[!#1]",
        "C.C",
        "[13C]",
        "c:n",
        "C#N",
    ];
    const MOLS: &[&str] = &[
        "CC(=O)Oc1ccccc1C(=O)O",
        "N[C@@H](C)C(=O)O",
        "c1ccc2[nH]ccc2c1",
        "C1CC2CCC1C2",
        "[O-][N+](=O)c1ccc(Cl)cc1",
        "FC(F)(F)c1ccccn1",
        "[13CH4]",
        "CC#N",
        "O",
        "[Na+].[Cl-]",
        "C1CCC2(CC1)CCCC2",
    ];

    #[test]
    fn agrees_with_per_pattern_matching() {
        for config in [
            MatchConfig::default(),
            MatchConfig {
                use_chirality: true,
                ..MatchConfig::default()
            },
            MatchConfig {
                use_isotopes: false,
                ..MatchConfig::default()
            },
            MatchConfig {
                max_visit_budget: Some(10_000),
                ..MatchConfig::default()
            },
        ] {
            let set = SmartsSet::from_smarts(PATTERNS)
                .unwrap()
                .with_config(config.clone());
            for smi in MOLS {
                let mol = chematic_smiles::parse(smi).unwrap();
                let expected: Vec<usize> = (0..set.len())
                    .filter(|&i| has_match_with_config(set.query(i).unwrap(), &mol, &config))
                    .collect();
                assert_eq!(set.matching_indices(&mol), expected, "{smi} {config:?}");
                assert_eq!(set.any_match(&mol), !expected.is_empty());
                let (hits, stats) = set.matching_indices_with_stats(&mol);
                assert_eq!(hits, expected);
                assert!(stats.searched >= stats.matched && stats.searched <= stats.patterns);
            }
        }
    }

    #[test]
    fn pair_screen_rejects_missing_bond_type() {
        // Ethanol has C, O and a C-O bond but no O-O bond.
        let set = SmartsSet::from_smarts(["OO", "CO", "C~O~C"]).unwrap();
        let mol = chematic_smiles::parse("CCO").unwrap();
        let (hits, stats) = set.matching_indices_with_stats(&mol);
        assert_eq!(hits, vec![1]);
        assert_eq!(stats.searched, 1);
    }

    #[test]
    fn reports_bad_pattern_index() {
        let err = SmartsSet::from_smarts(["C", "C(", "N"]).unwrap_err();
        assert_eq!(err.index, 1);
    }
}
