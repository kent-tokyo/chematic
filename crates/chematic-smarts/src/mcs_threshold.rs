//! RDKit FMCS `Threshold < 1`: the MCS need only occur in a query input and
//! a number of the other inputs (`ThresholdCount`). Also used for three or
//! more inputs with every input needed (see `search_with_options`).
//!
//! RDKit grows bond seeds on the query input and counts the targets that
//! contain each seed. This module does the same exhaustively: it enumerates
//! the connected bond subgraphs of each candidate query input once (include /
//! exclude on frontier bonds), prunes a branch when too few targets contain
//! it (containment is inherited by smaller subgraphs) or when the reachable
//! bonds cannot beat the best result, and builds the result query from the
//! query input and every target that contains the winner.

use super::*;

/// RDKit `ThresholdCount`: targets besides the query input that must contain
/// the MCS, `min(n - 1, max(1, ceil(n * threshold) - 1))`.
pub(super) fn threshold_targets(n: usize, threshold: f64) -> usize {
    if n < 2 {
        return 0;
    }
    let needed = ((n as f64) * threshold).ceil() as i64 - 1;
    needed.clamp(1, n as i64 - 1) as usize
}

struct Search<'a> {
    mols: &'a [&'a Molecule],
    config: &'a SearchConfig,
    rdkit_heavy: bool,
    objective: McsObjective,
    valences: Option<Vec<Vec<u8>>>,
    ring_sets: Vec<RingSet>,
    needed: usize,
    query: usize,
    targets: Vec<usize>,
    sub_bonds: Vec<BondIdx>,
    in_sub: Vec<bool>,
    atom_uses: Vec<u32>,
    excluded: Vec<bool>,
    best: Option<(usize, Vec<BondIdx>)>,
    best_score: (usize, usize),
    deadline: Option<Instant>,
    nodes: usize,
    timed_out: bool,
    limited: bool,
}

pub(super) fn find_threshold_mcs(
    mols: &[&Molecule],
    config: &SearchConfig,
    rdkit_heavy: bool,
    objective: McsObjective,
    valences: Option<Vec<Vec<u8>>>,
    needed: usize,
) -> McsOutcome {
    // No candidate can be searched under an already exhausted bound.
    if mols.iter().any(|mol| mol.bond_count() > 0) {
        if config.max_search_nodes == Some(0) {
            return McsOutcome::ResourceLimited(QueryMolecule::new());
        }
        if config.timeout_ms == Some(0) {
            return McsOutcome::TimedOut(QueryMolecule::new());
        }
    }
    let ring_sets = if config.ring_matches_ring_only {
        mols.iter().map(|mol| find_sssr(mol)).collect()
    } else {
        Vec::new()
    };
    let mut search = Search {
        mols,
        config,
        rdkit_heavy,
        objective,
        valences,
        ring_sets,
        needed,
        query: 0,
        targets: Vec::new(),
        sub_bonds: Vec::new(),
        in_sub: Vec::new(),
        atom_uses: Vec::new(),
        excluded: Vec::new(),
        best: None,
        best_score: (0, 0),
        deadline: config
            .timeout_ms
            .and_then(|ms| Instant::now().checked_add(std::time::Duration::from_millis(ms))),
        nodes: 0,
        timed_out: false,
        limited: false,
    };
    // RDKit sorts inputs by bond count (stable) and tries the first
    // `n - ThresholdCount` as query; any input set of size
    // `ThresholdCount + 1` meets that range.
    let mut order: Vec<usize> = (0..mols.len()).collect();
    order.sort_by_key(|&index| mols[index].bond_count());
    for &query in order.iter().take(mols.len() - needed) {
        if mols[query].atom_count() == 0 {
            continue;
        }
        // RDKit stops at the first query input none of whose bonds occurs
        // in enough targets, even when a later input would have some.
        if !search.has_seed(query) {
            break;
        }
        search.search_query(query);
        if search.timed_out || search.limited {
            break;
        }
    }
    // No candidate was established before interruption. In particular, do
    // not start the potentially expensive single-atom fallback after the
    // deadline or a zero-node budget has already stopped the search.
    let result = if search.best.is_none() && (search.limited || search.timed_out) {
        QueryMolecule::new()
    } else {
        search.result(&order)
    };
    if search.limited {
        McsOutcome::ResourceLimited(result)
    } else if search.timed_out {
        McsOutcome::TimedOut(result)
    } else {
        McsOutcome::Exhaustive(result)
    }
}

impl Search<'_> {
    fn select_query(&mut self, query: usize) {
        let mol = self.mols[query];
        self.query = query;
        self.targets = (0..self.mols.len())
            .filter(|&index| index != query)
            .collect();
        self.in_sub = vec![false; mol.bond_count()];
        self.excluded = vec![false; mol.bond_count()];
        self.atom_uses = vec![0; mol.atom_count()];
        self.sub_bonds.clear();
    }

    /// RDKit `makeInitialSeeds` found a bond seed on this query input.
    fn has_seed(&mut self, query: usize) -> bool {
        self.select_query(query);
        let all = self.targets.clone();
        (0..self.mols[query].bond_count()).any(|index| {
            if self
                .deadline
                .is_some_and(|deadline| Instant::now() >= deadline)
            {
                self.timed_out = true;
                return true;
            }
            let bond = BondIdx(index as u32);
            self.add(bond);
            let found = self.containing(&all).is_some();
            self.remove(bond);
            if self
                .deadline
                .is_some_and(|deadline| Instant::now() >= deadline)
            {
                self.timed_out = true;
                return true;
            }
            found
        })
    }

    fn search_query(&mut self, query: usize) {
        if self.timed_out || self.limited {
            return;
        }
        self.select_query(query);
        let all: Vec<usize> = self.targets.clone();
        for index in 0..self.mols[query].bond_count() {
            let bond = BondIdx(index as u32);
            if self.stopped() || !self.can_improve() {
                break;
            }
            self.add(bond);
            if let Some(alive) = self.containing(&all) {
                self.grow(&alive);
            }
            self.remove(bond);
            self.excluded[index] = true;
        }
    }

    fn stopped(&mut self) -> bool {
        if let Some(limit) = self.config.max_search_nodes {
            if self.nodes >= limit {
                self.limited = true;
            }
            self.nodes += 1;
        }
        if let Some(deadline) = self.deadline
            && Instant::now() >= deadline
        {
            self.timed_out = true;
        }
        self.timed_out || self.limited
    }

    fn add(&mut self, bond: BondIdx) {
        let b = self.mols[self.query].bond(bond);
        self.in_sub[bond.0 as usize] = true;
        self.sub_bonds.push(bond);
        self.atom_uses[b.atom1.0 as usize] += 1;
        self.atom_uses[b.atom2.0 as usize] += 1;
    }

    fn remove(&mut self, bond: BondIdx) {
        let b = self.mols[self.query].bond(bond);
        self.in_sub[bond.0 as usize] = false;
        self.sub_bonds.pop();
        self.atom_uses[b.atom1.0 as usize] -= 1;
        self.atom_uses[b.atom2.0 as usize] -= 1;
    }

    fn score(&self, bonds: usize, atoms: usize) -> (usize, usize) {
        match self.objective {
            McsObjective::BondCount => (bonds, atoms),
            McsObjective::AtomCount if self.config.maximize_bonds => (atoms, bonds),
            McsObjective::AtomCount => (atoms, 0),
        }
    }

    fn grow(&mut self, alive: &[usize]) {
        let atoms = self.atom_uses.iter().filter(|&&uses| uses > 0).count();
        let score = self.score(self.sub_bonds.len(), atoms);
        if atoms >= self.config.min_atoms && (self.best.is_none() || score > self.best_score) {
            self.best = Some((self.query, self.sub_bonds.clone()));
            self.best_score = score;
        }
        let mut undo = Vec::new();
        while !self.stopped() && self.can_improve() {
            let Some(frontier) = self.next_frontier() else {
                break;
            };
            self.add(frontier);
            if let Some(next) = self.containing(alive) {
                self.grow(&next);
            }
            self.remove(frontier);
            self.excluded[frontier.0 as usize] = true;
            undo.push(frontier);
        }
        for bond in undo {
            self.excluded[bond.0 as usize] = false;
        }
    }

    fn next_frontier(&self) -> Option<BondIdx> {
        let mol = self.mols[self.query];
        let mut best: Option<BondIdx> = None;
        for &bond in &self.sub_bonds {
            let b = mol.bond(bond);
            for atom in [b.atom1, b.atom2] {
                for (_, next) in mol.neighbors(atom) {
                    let i = next.0 as usize;
                    if !self.in_sub[i] && !self.excluded[i] && best.is_none_or(|b| next < b) {
                        best = Some(next);
                    }
                }
            }
        }
        best
    }

    /// Bonds and atoms reachable from the subgraph (or anywhere, when empty)
    /// through bonds that are not excluded bound every extension.
    fn can_improve(&self) -> bool {
        if self.best.is_none() {
            return true;
        }
        let mol = self.mols[self.query];
        let mut seen = vec![false; mol.atom_count()];
        let mut stack: Vec<AtomIdx> = Vec::new();
        if self.sub_bonds.is_empty() {
            stack.extend((0..mol.atom_count()).map(|i| AtomIdx(i as u32)));
        } else {
            for &bond in &self.sub_bonds {
                stack.push(mol.bond(bond).atom1);
            }
        }
        let (mut atoms, mut bonds) = (0usize, 0usize);
        let mut counted = vec![false; mol.bond_count()];
        while let Some(atom) = stack.pop() {
            if seen[atom.0 as usize] {
                continue;
            }
            seen[atom.0 as usize] = true;
            atoms += 1;
            for (next, bond) in mol.neighbors(atom) {
                let i = bond.0 as usize;
                if (self.in_sub[i] || !self.excluded[i]) && !counted[i] {
                    counted[i] = true;
                    bonds += 1;
                    stack.push(next);
                }
            }
        }
        self.score(bonds, atoms) > self.best_score
    }

    /// Targets among `alive` containing the subgraph, or `None` when fewer
    /// than `needed` can. Stops testing once `needed` have matched; untested
    /// targets stay candidates for larger subgraphs.
    fn containing(&self, alive: &[usize]) -> Option<Vec<usize>> {
        if alive.len() < self.needed {
            return None;
        }
        let mut kept = Vec::with_capacity(alive.len());
        let mut passed = 0;
        for (position, &target) in alive.iter().enumerate() {
            if passed >= self.needed {
                kept.extend_from_slice(&alive[position..]);
                break;
            }
            if self.embed(target).is_some() {
                passed += 1;
                kept.push(target);
            } else if kept.len() + (alive.len() - position - 1) < self.needed {
                return None;
            }
        }
        (passed >= self.needed).then_some(kept)
    }

    fn atom_ok(&self, query: usize, qa: AtomIdx, target: usize, ta: AtomIdx) -> bool {
        let (q, t) = (self.mols[query], self.mols[target]);
        let config = self.config;
        atoms_compatible(
            q.atom(qa),
            t.atom(ta),
            &config.atom,
            self.rdkit_heavy,
            false,
            config.match_charge,
            config.match_isotope,
        ) && self
            .valences
            .as_ref()
            .is_none_or(|v| v[query][qa.0 as usize] == v[target][ta.0 as usize])
            && (!config.ring_matches_ring_only
                || self.ring_sets[query].contains_atom(qa)
                    == self.ring_sets[target].contains_atom(ta))
    }

    fn bond_ok(&self, qb: BondIdx, target: usize, ta: AtomIdx, tb: AtomIdx) -> bool {
        let (q, t) = (self.mols[self.query], self.mols[target]);
        let Some((_, bond)) = t.bond_between(ta, tb) else {
            return false;
        };
        let qbond = q.bond(qb);
        (!self.config.match_bonds || bonds_compatible(qbond.order, bond.order, &self.config.bond))
            && (!self.config.bond_ring_matches_ring_only()
                || bond_in_ring(q, &self.ring_sets[self.query], qbond.atom1, qbond.atom2)
                    == bond_in_ring(t, &self.ring_sets[target], ta, tb))
    }

    /// An embedding of the subgraph into `target`: query atom -> target atom.
    fn embed(&self, target: usize) -> Option<Vec<Option<AtomIdx>>> {
        let q = self.mols[self.query];
        let mut order: Vec<AtomIdx> = Vec::new();
        let mut placed = vec![false; q.atom_count()];
        let first = q.bond(self.sub_bonds[0]).atom1;
        placed[first.0 as usize] = true;
        order.push(first);
        let mut cursor = 0;
        while cursor < order.len() {
            let atom = order[cursor];
            cursor += 1;
            for (next, bond) in q.neighbors(atom) {
                if self.in_sub[bond.0 as usize] && !placed[next.0 as usize] {
                    placed[next.0 as usize] = true;
                    order.push(next);
                }
            }
        }
        let mut image = vec![None; q.atom_count()];
        let mut used = vec![false; self.mols[target].atom_count()];
        self.extend_embedding(target, &order, 0, &mut image, &mut used)
            .then_some(image)
    }

    fn extend_embedding(
        &self,
        target: usize,
        order: &[AtomIdx],
        depth: usize,
        image: &mut [Option<AtomIdx>],
        used: &mut [bool],
    ) -> bool {
        let Some(&qa) = order.get(depth) else {
            return true;
        };
        let q = self.mols[self.query];
        let t = self.mols[target];
        let mapped: Vec<(BondIdx, AtomIdx)> = q
            .neighbors(qa)
            .filter(|(n, b)| self.in_sub[b.0 as usize] && image[n.0 as usize].is_some())
            .map(|(n, b)| (b, image[n.0 as usize].expect("filtered")))
            .collect();
        let candidates: Vec<AtomIdx> = match mapped.first() {
            Some(&(_, parent)) => t.neighbors(parent).map(|(n, _)| n).collect(),
            None => (0..t.atom_count()).map(|i| AtomIdx(i as u32)).collect(),
        };
        for ta in candidates {
            if used[ta.0 as usize]
                || !self.atom_ok(self.query, qa, target, ta)
                || !mapped
                    .iter()
                    .all(|&(qb, tn)| self.bond_ok(qb, target, ta, tn))
            {
                continue;
            }
            image[qa.0 as usize] = Some(ta);
            used[ta.0 as usize] = true;
            if self.extend_embedding(target, order, depth + 1, image, used) {
                return true;
            }
            image[qa.0 as usize] = None;
            used[ta.0 as usize] = false;
        }
        false
    }

    /// The result query: the query input and every target containing it.
    fn result(&mut self, order: &[usize]) -> QueryMolecule {
        let Some((query, bonds)) = self.best.clone() else {
            return self.single_atom_result(order);
        };
        let mol = self.mols[query];
        self.select_query(query);
        for &bond in &bonds {
            self.add(bond);
        }
        let mut views: Vec<&Molecule> = vec![mol];
        let mut images: Vec<Vec<Option<AtomIdx>>> = Vec::new();
        let mut rings: Vec<RingSet> = Vec::new();
        if self.config.ring_matches_ring_only {
            rings.push(self.ring_sets[query].clone());
        }
        for target in (0..self.mols.len()).filter(|&index| index != query) {
            if let Some(image) = self.embed(target) {
                views.push(self.mols[target]);
                images.push(image);
                if self.config.ring_matches_ring_only {
                    rings.push(self.ring_sets[target].clone());
                }
            }
        }
        let atoms: Vec<AtomIdx> = (0..mol.atom_count())
            .map(|i| AtomIdx(i as u32))
            .filter(|atom| self.atom_uses[atom.0 as usize] > 0)
            .collect();
        let rows: Vec<Vec<AtomIdx>> = atoms
            .iter()
            .map(|&atom| {
                std::iter::once(atom)
                    .chain(
                        images
                            .iter()
                            .map(|image| image[atom.0 as usize].expect("embedded")),
                    )
                    .collect()
            })
            .collect();
        let mut omitted: Vec<BondIdx> = (0..mol.bond_count())
            .map(|i| BondIdx(i as u32))
            .filter(|&bond| {
                let b = mol.bond(bond);
                !self.in_sub[bond.0 as usize]
                    && self.atom_uses[b.atom1.0 as usize] > 0
                    && self.atom_uses[b.atom2.0 as usize] > 0
            })
            .collect();
        omitted.sort_unstable();
        let mapping = mapping_from_rows(&views, rows, bonds.len(), omitted);
        build_query(&views, &mapping, self.config, &rings)
    }

    /// RDKit's single-atom fallback: on the first query input (no bond seed
    /// means RDKit stopped there), among atoms compatible with an atom of at
    /// least `needed` targets, the highest (degree, charge, atomic number,
    /// index).
    fn single_atom_result(&self, order: &[usize]) -> QueryMolecule {
        if self.config.min_atoms > 1 {
            return QueryMolecule::new();
        }
        let first = order
            .iter()
            .take(self.mols.len() - self.needed)
            .find(|&&query| self.mols[query].atom_count() > 0);
        if let Some(&query) = first {
            let mol = self.mols[query];
            let mut chosen: Option<(AtomIdx, Vec<usize>, Vec<AtomIdx>)> = None;
            for (qa, _) in mol.atoms() {
                let mut hits = Vec::new();
                let mut images = Vec::new();
                for target in (0..self.mols.len()).filter(|&t| t != query) {
                    if let Some(ta) = self.mols[target]
                        .atoms()
                        .map(|(ta, _)| ta)
                        .find(|&ta| self.atom_ok(query, qa, target, ta))
                    {
                        hits.push(target);
                        images.push(ta);
                    }
                }
                if hits.len() < self.needed {
                    continue;
                }
                let key = |a: AtomIdx| {
                    let at = mol.atom(a);
                    (mol.degree(a), at.charge, at.element.atomic_number(), a.0)
                };
                if chosen.as_ref().is_none_or(|(c, _, _)| key(qa) > key(*c)) {
                    chosen = Some((qa, hits, images));
                }
            }
            if let Some((qa, hits, images)) = chosen {
                let mut views: Vec<&Molecule> = vec![mol];
                views.extend(hits.iter().map(|&t| self.mols[t]));
                let mut rings = Vec::new();
                if self.config.ring_matches_ring_only {
                    rings.push(self.ring_sets[query].clone());
                    rings.extend(hits.iter().map(|&t| self.ring_sets[t].clone()));
                }
                let row = std::iter::once(qa).chain(images).collect();
                let mapping = mapping_from_rows(&views, vec![row], 0, Vec::new());
                return build_query(&views, &mapping, self.config, &rings);
            }
        }
        QueryMolecule::new()
    }
}

pub(super) fn mapping_from_rows(
    mols: &[&Molecule],
    rows: Vec<Vec<AtomIdx>>,
    bond_count: usize,
    omitted_bonds: Vec<BondIdx>,
) -> PartialMapping {
    let mut mol_map: Vec<Vec<Option<usize>>> = mols
        .iter()
        .map(|mol| vec![None; mol.atom_count()])
        .collect();
    for (q, row) in rows.iter().enumerate() {
        for (mi, atom) in row.iter().enumerate() {
            mol_map[mi][atom.0 as usize] = Some(q);
        }
    }
    PartialMapping {
        mol_map,
        size: rows.len(),
        query_to_mol: rows,
        bond_count,
        omitted_bonds,
        spare_rows: Vec::new(),
    }
}
