//! Label index and per-target features of the SmartsSet screen.

use super::*;

/// Interned atom labels and the inverted index from features to patterns.
#[derive(Debug, Clone, Default)]
pub(super) struct LabelIndex {
    /// Distinct label masks.
    pub(super) masks: Vec<u64>,
    /// `(mask position, value)` → label id.
    pub(super) ids: FxHashMap<(u8, u64), u32>,
    /// `true` for label ids some pattern bond uses (edge enumeration skips
    /// the rest).
    pub(super) in_edges: Vec<bool>,
    /// Feature key → patterns anchored on it. Each pattern is listed under
    /// exactly one feature it requires, or in `unscreened`.
    pub(super) postings: FxHashMap<u64, Vec<u32>>,
    pub(super) unscreened: Vec<u32>,
    /// Some pattern needs a two-bond path feature.
    pub(super) uses_paths: bool,
    /// Every edge/path key some pattern needs → dense slot. A target
    /// feature no pattern needs can neither admit nor reject a pattern, so
    /// targets count only these.
    pub(super) edge_slots: FxHashMap<u64, u32>,
    /// Slot → key (inverse of `edge_slots`).
    pub(super) edge_keys: Vec<u64>,
    /// Coarse labels of the middle atoms / end atoms of every two-bond path
    /// some pattern needs; target paths through other atoms are not counted.
    pub(super) path_centers: CoarseSet,
    pub(super) path_ends: CoarseSet,
    /// Dense `edge_slots` for label-pair edge keys: index
    /// `(lo * labels + hi) * 6 + class`, `u32::MAX` when no pattern needs the
    /// key. Empty when the label count makes the table too large.
    pub(super) edge_dense: Vec<u32>,
}

impl LabelIndex {
    /// Label id for `(mask, value)`, interning it. `None` once the id space
    /// is full (the label is then just not used for screening).
    pub(super) fn intern(&mut self, mask: u64, value: u64) -> Option<u32> {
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
    pub(super) fn fill(&mut self, entry: &mut Entry) {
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
    pub(super) fn assign_edge_slots(&mut self, entry: &mut Entry) {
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
    pub(super) fn build_edge_dense(&mut self) {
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
    pub(super) fn build_postings(&mut self, entries: &[Entry]) {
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
pub(super) struct TargetFeatures {
    /// Atom count per label id (dense).
    pub(super) labels: Vec<u16>,
    /// Count per needed edge/path key, by [`LabelIndex::edge_slots`] slot.
    pub(super) edges: Vec<u16>,
    pub(super) sig: [u64; SIG_WORDS],
    pub(super) hetero: u16,
    pub(super) hetero_h: u16,
    pub(super) ch2: u16,
}

impl TargetFeatures {
    pub(super) fn new(index: &LabelIndex, mol: &Molecule, ctx: &EvalCtx<'_>) -> Self {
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
    pub(super) fn add_path_keys(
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
    pub(super) fn admits(&self, entry: &Entry) -> bool {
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
