//! Relevant cycles: the union of all minimum cycle bases (Vismara 1997).
//!
//! A cycle is relevant when it is not the GF(2) sum of strictly shorter
//! cycles. Unlike an SSSR, the set does not depend on atom order or on a
//! choice between equally short rings, so every atom's count of relevant
//! cycles is an invariant. RDKit 2026.09.1 counts rings this way for
//! `[R<n>]` (RingDecomposerLib): on the 310,000-cell exposed-10k SMARTS grid
//! its 12 changed cells (six bis-quinolinium macrocycles) are exactly the
//! atoms whose relevant-cycle count differs from RDKit 2026.03.6's ring list.
//!
//! Vismara's algorithm: for every vertex `r`, a breadth-first search over
//! the vertices not after `r` (atom index order) gives shortest paths from
//! `r`; an edge `(y, z)` with `d(y) = d(z)` closes an odd candidate and two
//! predecessors `p`, `q` of a vertex `y` close an even one, when the two
//! shortest paths meet only at `r`. Candidates are taken by length; one is
//! relevant when it is independent of all shorter candidates. Each relevant
//! candidate stands for its family: every cycle formed by any pair of
//! shortest paths to the same two vertices that meet only at `r`.

use chematic_core::{AtomIdx, BondOrder, Molecule};
use smallvec::{SmallVec, smallvec};

/// An edge bitset; molecules up to 128 ring-eligible bonds need no heap.
type Bits = SmallVec<[u64; 2]>;

/// More relevant cycles than the caller's cap (families of equally short
/// rings in large fused or cage systems can grow combinatorially).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RelevantCyclesTooMany {
    /// The cap that was exceeded.
    pub cap: usize,
}

impl std::fmt::Display for RelevantCyclesTooMany {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "more than {} relevant cycles", self.cap)
    }
}

impl std::error::Error for RelevantCyclesTooMany {}

#[derive(Clone, Copy)]
enum Closure {
    /// Odd cycle: paths to `y` and `z`, edge `y`-`z`.
    Odd { y: usize, z: usize },
    /// Even cycle: paths to `p` and `q`, both bonded to `y`.
    Even { p: usize, y: usize, q: usize },
}

struct Candidate {
    r: usize,
    closure: Closure,
    len: usize,
    edges: Bits,
}

/// Per-root shortest-path data.
struct RootSearch {
    dist: Vec<usize>,
    preds: Vec<SmallVec<[usize; 2]>>,
}

// The first predecessor of each vertex defines one rooted tree. Two fixed
// paths meet only at the root exactly when their first branches differ.
// Cache each path's edge vector once; candidate generation then uses XOR.
struct FixedTreePaths {
    words: usize,
    rows: Vec<usize>,
    edges: Vec<u64>,
    branches: Vec<usize>,
}

impl FixedTreePaths {
    fn union(&self, a: usize, b: usize) -> Bits {
        let a = self.rows[a] * self.words;
        let b = self.rows[b] * self.words;
        self.edges[a..a + self.words]
            .iter()
            .zip(&self.edges[b..b + self.words])
            .map(|(left, right)| left ^ right)
            .collect()
    }
}

const UNREACHED: usize = usize::MAX;

struct CycleGraph {
    adj: Vec<SmallVec<[(usize, usize); 4]>>,
    alive: Vec<bool>,
    edge_count: usize,
    /// Biconnected block of every edge of the 2-core (`UNREACHED` for
    /// edges outside it). Every simple cycle, and every shortest path
    /// between two vertices of one block, stays inside that block, so a
    /// root's search only needs the blocks through the root.
    edge_block: Vec<usize>,
}

impl CycleGraph {
    fn from_molecule(mol: &Molecule) -> Self {
        let bonds: Vec<_> = mol
            .bonds()
            .map(|(_, bond)| {
                (
                    bond.atom1.0 as usize,
                    bond.atom2.0 as usize,
                    !matches!(bond.order, BondOrder::Zero | BondOrder::Dative),
                )
            })
            .collect();
        Self::from_bonds(mol.atom_count(), &bonds)
    }

    fn from_bonds(n_atoms: usize, bonds: &[(usize, usize, bool)]) -> Self {
        let mut adj: Vec<SmallVec<[(usize, usize); 4]>> = vec![SmallVec::new(); n_atoms];
        let mut edge_count = 0usize;
        for &(a, b, eligible) in bonds {
            if !eligible || a == b {
                continue;
            }
            adj[a].push((b, edge_count));
            adj[b].push((a, edge_count));
            edge_count += 1;
        }

        // Retain the 2-core: only atoms on a cycle (or on a path between
        // cycles) can contribute a relevant cycle.
        let mut alive = vec![true; n_atoms];
        let mut degree: Vec<usize> = adj.iter().map(|a| a.len()).collect();
        let mut stack: Vec<usize> = (0..n_atoms).filter(|&vertex| degree[vertex] < 2).collect();
        while let Some(vertex) = stack.pop() {
            if !alive[vertex] {
                continue;
            }
            alive[vertex] = false;
            for &(other, _) in &adj[vertex] {
                if alive[other] {
                    degree[other] -= 1;
                    if degree[other] < 2 {
                        stack.push(other);
                    }
                }
            }
        }

        let edge_block = biconnected_edge_blocks(&adj, &alive, edge_count);
        Self {
            adj,
            alive,
            edge_count,
            edge_block,
        }
    }

    fn has_cycles(&self) -> bool {
        self.alive.iter().any(|&alive| alive)
    }

    fn words(&self) -> usize {
        self.edge_count.div_ceil(64)
    }

    fn edge_between(&self, a: usize, b: usize) -> usize {
        self.adj[a]
            .iter()
            .find(|&&(other, _)| other == b)
            .map(|&(_, edge)| edge)
            .expect("bonded")
    }

    fn search_from(&self, root: usize) -> RootSearch {
        let mut dist = vec![UNREACHED; self.adj.len()];
        let mut preds: Vec<SmallVec<[usize; 2]>> = vec![SmallVec::new(); self.adj.len()];
        let mut queue = std::collections::VecDeque::new();
        // The blocks through the root. A vertex outside them is reached
        // only through an articulation vertex other than the root, so its
        // two shortest paths share a first branch and it closes no
        // candidate; leaving it unreached changes no candidate.
        let mut root_blocks: Vec<usize> = self.adj[root]
            .iter()
            .map(|&(_, edge)| self.edge_block[edge])
            .filter(|&block| block != UNREACHED)
            .collect();
        root_blocks.sort_unstable();
        root_blocks.dedup();
        dist[root] = 0;
        queue.push_back(root);
        while let Some(vertex) = queue.pop_front() {
            for &(other, edge) in &self.adj[vertex] {
                if other > root
                    || !self.alive[other]
                    || !root_blocks.contains(&self.edge_block[edge])
                {
                    continue;
                }
                if dist[other] == UNREACHED {
                    dist[other] = dist[vertex] + 1;
                    queue.push_back(other);
                }
                if dist[other] == dist[vertex] + 1 {
                    preds[other].push(vertex);
                }
            }
        }
        for predecessors in &mut preds {
            predecessors.sort_unstable();
        }
        RootSearch { dist, preds }
    }

    fn fixed_tree_paths(&self, root: usize, search: &RootSearch) -> FixedTreePaths {
        let words = self.words();
        let mut order: Vec<_> = (0..self.adj.len())
            .filter(|&vertex| search.dist[vertex] != UNREACHED)
            .collect();
        order.sort_unstable_by_key(|&vertex| search.dist[vertex]);
        let mut paths = FixedTreePaths {
            words,
            rows: vec![UNREACHED; self.adj.len()],
            // Allocate bitsets only for reached vertices in the 2-core.
            // Long acyclic tails and other components need no path rows.
            edges: vec![0; order.len() * words],
            branches: vec![UNREACHED; self.adj.len()],
        };
        for (row, &vertex) in order.iter().enumerate() {
            paths.rows[vertex] = row;
        }
        for vertex in order {
            if vertex == root {
                continue;
            }
            let parent = search.preds[vertex][0];
            paths.branches[vertex] = if parent == root {
                vertex
            } else {
                paths.branches[parent]
            };
            let parent_row = paths.rows[parent] * words;
            let row = paths.rows[vertex] * words;
            paths.edges.copy_within(parent_row..parent_row + words, row);
            let edge = self.edge_between(vertex, parent);
            paths.edges[row + edge / 64] ^= 1 << (edge % 64);
        }
        paths
    }

    // A candidate's root is its highest-index vertex, so it must have two
    // eligible neighbours with smaller indices. Other roots cannot close
    // a candidate and need neither BFS nor fixed-tree path storage.
    fn can_close_candidate(&self, root: usize) -> bool {
        self.adj[root]
            .iter()
            .filter(|&&(other, _)| other < root && self.alive[other])
            .take(2)
            .count()
            == 2
    }

    fn collect_candidates(&self) -> (Vec<Candidate>, Vec<Option<RootSearch>>) {
        let mut candidates = Vec::new();
        let mut searches: Vec<Option<RootSearch>> = (0..self.adj.len()).map(|_| None).collect();
        for (root, search_slot) in searches.iter_mut().enumerate() {
            if !self.alive[root] || !self.can_close_candidate(root) {
                continue;
            }
            let search = self.search_from(root);
            self.collect_root_candidates(root, &search, &mut candidates);
            *search_slot = Some(search);
        }
        candidates.sort_by_key(|candidate| candidate.len);
        (candidates, searches)
    }

    fn collect_root_candidates(
        &self,
        root: usize,
        search: &RootSearch,
        candidates: &mut Vec<Candidate>,
    ) {
        if !self.can_close_candidate(root) {
            return;
        }
        let paths = self.fixed_tree_paths(root, search);
        for y in 0..=root {
            if y == root || !self.alive[y] || search.dist[y] == UNREACHED {
                continue;
            }
            self.collect_odd_candidates(root, y, search, &paths, candidates);
            self.collect_even_candidates(root, y, search, &paths, candidates);
        }
    }

    fn collect_odd_candidates(
        &self,
        root: usize,
        y: usize,
        search: &RootSearch,
        paths: &FixedTreePaths,
        candidates: &mut Vec<Candidate>,
    ) {
        for &(z, edge) in &self.adj[y] {
            if z >= y || z > root || !self.alive[z] || search.dist[z] != search.dist[y] {
                continue;
            }
            if paths.branches[y] == paths.branches[z] {
                continue;
            }
            let mut edges = paths.union(y, z);
            edges[edge / 64] ^= 1 << (edge % 64);
            candidates.push(Candidate {
                r: root,
                closure: Closure::Odd { y, z },
                len: 2 * search.dist[y] + 1,
                edges,
            });
        }
    }

    fn collect_even_candidates(
        &self,
        root: usize,
        y: usize,
        search: &RootSearch,
        paths: &FixedTreePaths,
        candidates: &mut Vec<Candidate>,
    ) {
        let predecessors = &search.preds[y];
        for left in 0..predecessors.len() {
            for right in (left + 1)..predecessors.len() {
                let (p, q) = (predecessors[left], predecessors[right]);
                if paths.branches[p] == paths.branches[q] {
                    continue;
                }
                let mut edges = paths.union(p, q);
                for edge in [self.edge_between(p, y), self.edge_between(q, y)] {
                    edges[edge / 64] ^= 1 << (edge % 64);
                }
                candidates.push(Candidate {
                    r: root,
                    closure: Closure::Even { p, y, q },
                    len: 2 * search.dist[y],
                    edges,
                });
            }
        }
    }
}

/// The biconnected block of every edge between two `alive` vertices
/// (iterative Hopcroft-Tarjan); `UNREACHED` for the other edges.
fn biconnected_edge_blocks(
    adj: &[SmallVec<[(usize, usize); 4]>],
    alive: &[bool],
    edge_count: usize,
) -> Vec<usize> {
    let n = adj.len();
    let mut block = vec![UNREACHED; edge_count];
    let mut disc = vec![UNREACHED; n];
    let mut low = vec![0usize; n];
    let mut time = 0usize;
    let mut blocks = 0usize;
    let mut edge_stack: Vec<usize> = Vec::new();
    // (vertex, edge to parent, next adjacency position)
    let mut stack: Vec<(usize, usize, usize)> = Vec::new();
    for start in 0..n {
        if !alive[start] || disc[start] != UNREACHED {
            continue;
        }
        disc[start] = time;
        low[start] = time;
        time += 1;
        stack.push((start, UNREACHED, 0));
        while let Some(frame) = stack.last_mut() {
            let (v, parent_edge, pos) = *frame;
            if pos < adj[v].len() {
                frame.2 += 1;
                let (w, edge) = adj[v][pos];
                if edge == parent_edge || !alive[w] {
                    continue;
                }
                if disc[w] == UNREACHED {
                    edge_stack.push(edge);
                    disc[w] = time;
                    low[w] = time;
                    time += 1;
                    stack.push((w, edge, 0));
                } else if disc[w] < disc[v] {
                    edge_stack.push(edge);
                    low[v] = low[v].min(disc[w]);
                }
                continue;
            }
            stack.pop();
            let Some(&(u, _, _)) = stack.last() else {
                continue;
            };
            low[u] = low[u].min(low[v]);
            if low[v] >= disc[u] {
                while let Some(edge) = edge_stack.pop() {
                    block[edge] = blocks;
                    if edge == parent_edge {
                        break;
                    }
                }
                blocks += 1;
            }
        }
    }
    block
}

fn meet_only_at_root(a: &[usize], b: &[usize]) -> bool {
    let (a, b) = (&a[..a.len() - 1], &b[..b.len() - 1]);
    a.iter().all(|vertex| !b.contains(vertex))
}

fn reduce_by_basis(basis: &[(usize, Bits)], vector: &mut [u64]) {
    for (pivot, row) in basis {
        if vector[pivot / 64] >> (pivot % 64) & 1 == 1 {
            for (value, basis_value) in vector.iter_mut().zip(row) {
                *value ^= basis_value;
            }
        }
    }
}

fn leading_bit(vector: &[u64]) -> Option<usize> {
    vector
        .iter()
        .enumerate()
        .find(|(_, word)| **word != 0)
        .map(|(index, word)| index * 64 + word.trailing_zeros() as usize)
}

fn relevant_candidate_indices(candidates: &[Candidate]) -> Vec<usize> {
    let mut basis: Vec<(usize, Bits)> = Vec::new();
    let mut relevant = Vec::new();
    let mut first = 0;
    while first < candidates.len() {
        let len = candidates[first].len;
        let mut end = first;
        while end < candidates.len() && candidates[end].len == len {
            end += 1;
        }

        let shorter_basis_len = basis.len();
        for (index, candidate) in candidates.iter().enumerate().take(end).skip(first) {
            let mut vector = candidate.edges.clone();
            reduce_by_basis(&basis[..shorter_basis_len], &mut vector);
            if leading_bit(&vector).is_some() {
                relevant.push(index);
            }
        }

        for candidate in &candidates[first..end] {
            let mut vector = candidate.edges.clone();
            reduce_by_basis(&basis, &mut vector);
            if let Some(pivot) = leading_bit(&vector) {
                for (_, row) in &mut basis {
                    if row[pivot / 64] >> (pivot % 64) & 1 == 1 {
                        for (value, candidate_value) in row.iter_mut().zip(&vector) {
                            *value ^= candidate_value;
                        }
                    }
                }
                basis.push((pivot, vector));
            }
        }
        first = end;
    }
    relevant
}

fn expand_relevant_families(
    graph: &CycleGraph,
    candidates: &[Candidate],
    searches: &[Option<RootSearch>],
    relevant: &[usize],
    max_cycles: usize,
) -> Result<Vec<Vec<AtomIdx>>, RelevantCyclesTooMany> {
    let mut seen = std::collections::HashSet::new();
    let mut rings = Vec::new();
    for &candidate_index in relevant {
        let candidate = &candidates[candidate_index];
        let search = searches[candidate.r].as_ref().expect("searched");
        let (a, b, middle) = match candidate.closure {
            Closure::Odd { y, z } => (y, z, None),
            Closure::Even { p, y, q } => (p, q, Some(y)),
        };
        let paths_a = all_shortest_paths(search, a, max_cycles)
            .ok_or(RelevantCyclesTooMany { cap: max_cycles })?;
        let paths_b = all_shortest_paths(search, b, max_cycles)
            .ok_or(RelevantCyclesTooMany { cap: max_cycles })?;
        for path_a in &paths_a {
            for path_b in &paths_b {
                if !meet_only_at_root(path_a, path_b) {
                    continue;
                }
                let mut ring = path_a.clone();
                ring.extend(path_b.iter().rev().skip(1));
                if let Some(middle) = middle {
                    ring.push(middle);
                }
                let mut bits: Bits = smallvec![0u64; graph.words()];
                for index in 0..ring.len() {
                    let edge = graph.edge_between(ring[index], ring[(index + 1) % ring.len()]);
                    bits[edge / 64] ^= 1 << (edge % 64);
                }
                if seen.insert(bits) {
                    if rings.len() >= max_cycles {
                        return Err(RelevantCyclesTooMany { cap: max_cycles });
                    }
                    rings.push(
                        ring.into_iter()
                            .map(|vertex| AtomIdx(vertex as u32))
                            .collect(),
                    );
                }
            }
        }
    }
    Ok(rings)
}

/// The relevant cycles of `mol` as atom rings (each in ring order), at most
/// `max_cycles` of them. Bonds of order zero and dative bonds are not part
/// of any ring; bonds to metals otherwise are (as in RDKit's ring finding).
pub fn relevant_cycles(
    mol: &Molecule,
    max_cycles: usize,
) -> Result<Vec<Vec<AtomIdx>>, RelevantCyclesTooMany> {
    let graph = CycleGraph::from_molecule(mol);
    relevant_cycle_indices(&graph, max_cycles).map(|rings| {
        rings
            .into_iter()
            .map(|ring| {
                ring.into_iter()
                    .map(|vertex| AtomIdx(vertex as u32))
                    .collect()
            })
            .collect()
    })
}

/// Relevant cycles for a graph already expressed in atom and bond-index
/// order. The boolean marks ring-eligible bonds; zero-order and dative bonds
/// should be passed as `false`. This is the graph-level counterpart of
/// [`relevant_cycles`] used by compatibility views after sanitization.
pub fn relevant_cycles_from_graph(
    n_atoms: usize,
    bonds: &[(usize, usize, bool)],
    max_cycles: usize,
) -> Result<Vec<Vec<usize>>, RelevantCyclesTooMany> {
    let graph = CycleGraph::from_bonds(n_atoms, bonds);
    relevant_cycle_indices(&graph, max_cycles)
}

fn relevant_cycle_indices(
    graph: &CycleGraph,
    max_cycles: usize,
) -> Result<Vec<Vec<usize>>, RelevantCyclesTooMany> {
    if !graph.has_cycles() {
        return Ok(Vec::new());
    }
    let (candidates, searches) = graph.collect_candidates();
    let relevant = relevant_candidate_indices(&candidates);
    expand_relevant_families(graph, &candidates, &searches, &relevant, max_cycles).map(|rings| {
        rings
            .into_iter()
            .map(|ring| ring.into_iter().map(|atom| atom.0 as usize).collect())
            .collect()
    })
}

/// The number of relevant cycles of `mol`, the count [`relevant_cycles`]
/// returns, computed without listing them.
///
/// A family's cycles are the ordered pairs of shortest paths from its root
/// to its two closing vertices that meet only at the root. They are counted
/// by inclusion-exclusion over the first vertex the two paths share, so time
/// and memory are polynomial even where the cycles themselves are
/// exponentially many (rdkit/rdkit#9756: RDKit 2026.09 needs about 40 GiB to
/// list the 16.8 million (2^24 + 24) relevant cycles of a 24-unit bicyclo[2.2.2] chain).
/// `None` only when the count does not fit in a `u128`.
pub fn relevant_cycle_count(mol: &Molecule) -> Option<u128> {
    let graph = CycleGraph::from_molecule(mol);
    relevant_cycle_count_in(&graph)
}

/// [`relevant_cycle_count`] for a graph in atom and bond-index order (see
/// [`relevant_cycles_from_graph`]).
pub fn relevant_cycle_count_from_graph(
    n_atoms: usize,
    bonds: &[(usize, usize, bool)],
) -> Option<u128> {
    relevant_cycle_count_in(&CycleGraph::from_bonds(n_atoms, bonds))
}

fn relevant_cycle_count_in(graph: &CycleGraph) -> Option<u128> {
    if !graph.has_cycles() {
        return Some(0);
    }
    let (candidates, searches) = graph.collect_candidates();
    let relevant = relevant_candidate_indices(&candidates);
    let mut by_root: std::collections::BTreeMap<usize, Vec<(usize, usize)>> = Default::default();
    for &index in &relevant {
        let candidate = &candidates[index];
        let pair = match candidate.closure {
            Closure::Odd { y, z } => (y, z),
            Closure::Even { p, q, .. } => (p, q),
        };
        by_root.entry(candidate.r).or_default().push(pair);
    }
    let mut total: u128 = 0;
    for (root, pairs) in by_root {
        let search = searches[root].as_ref().expect("searched");
        let counter = DisjointPathPairs::new(search, root)?;
        for (a, b) in pairs {
            total = total.checked_add(counter.count(a, b)?)?;
        }
    }
    Some(total)
}

/// Counts of shortest paths in one root's search DAG.
struct DisjointPathPairs {
    /// Reached vertices in BFS-depth order (root first).
    order: Vec<usize>,
    /// `paths[u][v]`: shortest paths from `u` down to `v` (`u` at depth >= 1).
    paths: std::collections::HashMap<usize, Vec<u128>>,
    /// Shortest paths from the root.
    from_root: Vec<u128>,
    /// `meet[w]`: ordered pairs of root-to-`w` paths sharing only the root and `w`.
    meet: Vec<u128>,
}

impl DisjointPathPairs {
    fn new(search: &RootSearch, root: usize) -> Option<Self> {
        let n = search.dist.len();
        let mut order: Vec<usize> = (0..n).filter(|&v| search.dist[v] != UNREACHED).collect();
        order.sort_by_key(|&v| search.dist[v]);
        let count_from = |source: usize| -> Option<Vec<u128>> {
            let mut c = vec![0u128; n];
            c[source] = 1;
            for &v in &order {
                if search.dist[v] <= search.dist[source] {
                    continue;
                }
                let mut sum: u128 = 0;
                for &p in &search.preds[v] {
                    sum = sum.checked_add(c[p])?;
                }
                c[v] = sum;
            }
            Some(c)
        };
        let from_root = count_from(root)?;
        let mut paths = std::collections::HashMap::new();
        for &u in &order {
            if u != root {
                paths.insert(u, count_from(u)?);
            }
        }
        let mut meet = vec![0u128; n];
        for &w in &order {
            if w == root {
                continue;
            }
            let mut shared: u128 = 0;
            for &u in &order {
                if u == root || search.dist[u] >= search.dist[w] {
                    continue;
                }
                let k = paths[&u][w];
                if k != 0 {
                    shared = shared.checked_add(meet[u].checked_mul(k.checked_mul(k)?)?)?;
                }
            }
            meet[w] = from_root[w]
                .checked_mul(from_root[w])?
                .checked_sub(shared)?;
        }
        Some(Self {
            order,
            paths,
            from_root,
            meet,
        })
    }

    /// Ordered pairs of root-to-`a` and root-to-`b` paths that meet only at the root.
    fn count(&self, a: usize, b: usize) -> Option<u128> {
        let mut shared: u128 = 0;
        for &u in &self.order {
            let Some(row) = self.paths.get(&u) else {
                continue;
            };
            let (ka, kb) = (row[a], row[b]);
            if ka != 0 && kb != 0 {
                shared = shared.checked_add(self.meet[u].checked_mul(ka.checked_mul(kb)?)?)?;
            }
        }
        self.from_root[a]
            .checked_mul(self.from_root[b])?
            .checked_sub(shared)
    }
}

/// Every shortest path from `v` back to the search root (root last), or
/// `None` past `cap` paths.
fn all_shortest_paths(s: &RootSearch, v: usize, cap: usize) -> Option<Vec<Vec<usize>>> {
    let mut unique: SmallVec<[usize; 32]> = smallvec![v];
    loop {
        let last = *unique.last().expect("non-empty");
        if s.dist[last] == 0 {
            return (cap > 0).then(|| vec![unique.to_vec()]);
        }
        if let [parent] = s.preds[last].as_slice() {
            unique.push(*parent);
        } else {
            break;
        }
    }
    let mut done: Vec<Vec<usize>> = Vec::new();
    let mut path: SmallVec<[usize; 32]> = smallvec![v];
    let mut positions: SmallVec<[usize; 32]> = smallvec![0];
    while !path.is_empty() {
        let last = *path.last().expect("non-empty");
        if s.dist[last] == 0 {
            done.push(path.to_vec());
            if done.len() > cap {
                return None;
            }
            path.pop();
            positions.pop();
            continue;
        }
        let index = positions.last_mut().expect("non-empty");
        if *index == s.preds[last].len() {
            path.pop();
            positions.pop();
        } else {
            let next = s.preds[last][*index];
            *index += 1;
            path.push(next);
            positions.push(0);
        }
    }
    done.sort();
    Some(done)
}

/// Per atom, the number of relevant cycles through it (see
/// [`relevant_cycles`]).
pub fn relevant_cycle_counts(
    mol: &Molecule,
    max_cycles: usize,
) -> Result<Vec<usize>, RelevantCyclesTooMany> {
    let mut counts = vec![0usize; mol.atom_count()];
    for ring in relevant_cycles(mol, max_cycles)? {
        for a in ring {
            counts[a.0 as usize] += 1;
        }
    }
    Ok(counts)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shortest_path_enumeration_preserves_order_and_cap() {
        fn original(s: &RootSearch, v: usize, cap: usize) -> Option<Vec<Vec<usize>>> {
            let mut done = Vec::new();
            let mut stack = vec![vec![v]];
            while let Some(path) = stack.pop() {
                let last = *path.last().unwrap();
                if s.dist[last] == 0 {
                    done.push(path);
                    if done.len() > cap {
                        return None;
                    }
                } else {
                    for &parent in &s.preds[last] {
                        let mut next = path.clone();
                        next.push(parent);
                        stack.push(next);
                    }
                }
            }
            done.sort();
            Some(done)
        }
        for layers in 1..=8 {
            // Two vertices per layer and two parents per vertex exercise
            // both unique and exponentially branching shortest paths.
            let mut dist = vec![0];
            let mut preds = vec![SmallVec::new()];
            for layer in 1..=layers {
                for _ in 0..2 {
                    dist.push(layer);
                    preds.push(if layer == 1 {
                        smallvec![0]
                    } else {
                        smallvec![2 * layer - 3, 2 * layer - 2]
                    });
                }
            }
            let search = RootSearch { dist, preds };
            for vertex in 0..search.dist.len() {
                for cap in [0, 1, 2, 7, 64, 256] {
                    assert_eq!(
                        all_shortest_paths(&search, vertex, cap),
                        original(&search, vertex, cap)
                    );
                }
            }
        }
    }

    fn counts(smiles: &str) -> Vec<usize> {
        let mol = chematic_smiles_free_parse(smiles);
        relevant_cycle_counts(&mol, 10_000).unwrap()
    }

    // chematic-perception cannot depend on chematic-smiles; build graphs.
    fn chematic_smiles_free_parse(spec: &str) -> Molecule {
        use chematic_core::{Atom, Element, MoleculeBuilder};
        // spec: "n;a-b,c-d,..."
        let (n, edges) = spec.split_once(';').unwrap();
        let n: usize = n.parse().unwrap();
        let mut b = MoleculeBuilder::new();
        for _ in 0..n {
            b.add_atom(Atom::new(Element::C));
        }
        for e in edges.split(',') {
            let (x, y) = e.split_once('-').unwrap();
            b.add_bond(
                AtomIdx(x.parse().unwrap()),
                AtomIdx(y.parse().unwrap()),
                BondOrder::Single,
            )
            .unwrap();
        }
        b.build()
    }

    #[test]
    fn cyclohexane_and_naphthalene_skeleton() {
        assert_eq!(counts("6;0-1,1-2,2-3,3-4,4-5,5-0"), vec![1; 6]);
        // decalin skeleton: two 6-rings sharing 0-5; the 10-ring is the sum.
        let c = counts("10;0-1,1-2,2-3,3-4,4-5,5-0,5-6,6-7,7-8,8-9,9-0");
        assert_eq!(c[0], 2);
        assert_eq!(c[5], 2);
        assert_eq!(c[1], 1);
        assert_eq!(c[7], 1);
    }

    #[test]
    fn cubane_has_six_relevant_four_rings() {
        // Cube: SSSR has 5 rings, all six faces are relevant.
        let c = counts("8;0-1,1-2,2-3,3-0,4-5,5-6,6-7,7-4,0-4,1-5,2-6,3-7");
        assert_eq!(c, vec![3; 8]);
    }

    #[test]
    fn bicyclo_222_has_three_relevant_six_rings() {
        // Bridgeheads 0 and 1, three two-atom bridges.
        let c = counts("8;0-2,2-3,3-1,0-4,4-5,5-1,0-6,6-7,7-1");
        assert_eq!(c[0], 3);
        assert_eq!(c[1], 3);
        assert_eq!(c[2], 2);
    }

    #[test]
    fn atom_order_does_not_change_counts() {
        // K4 relabelled: every triangle is relevant (4), each atom in 3.
        assert_eq!(counts("4;0-1,0-2,0-3,1-2,1-3,2-3"), vec![3; 4]);
        assert_eq!(counts("4;3-2,3-1,3-0,2-1,2-0,1-0"), vec![3; 4]);
    }

    #[test]
    fn count_matches_enumeration() {
        for spec in [
            "C1CCCCC1",
            "c1ccc2ccccc2c1",
            "C12C3C4C1C5C2C3C45",
            "C1CC2CCC1CC2",
            "C1CC2CC1C1CCC2C1",
            "C1CCC2(CC1)CCCC2",
            "C1CCCCCCCCCCC1",
            "C1(CC2)CCC2C(CC2)CCC2C(CC2)CCC21",
        ] {
            let mol = chematic_smiles::parse(spec).unwrap();
            let listed = relevant_cycles(&mol, 1_000_000).unwrap().len() as u128;
            assert_eq!(relevant_cycle_count(&mol), Some(listed), "{spec}");
        }
    }

    #[test]
    fn count_grows_without_listing() {
        // rdkit/rdkit#9756: 2^n + n relevant cycles for n bicyclo[2.2.2] units
        // (RDKit 2026.09.2 lists 65,552 at n = 16 and 1,048,596 at n = 20).
        let mut spec = String::from("C1(CC2)CCC2");
        for _ in 1..24 {
            spec.push_str("C(CC2)CCC2");
        }
        spec.push('1');
        let mol = chematic_smiles::parse(&spec).unwrap();
        assert_eq!(relevant_cycle_count(&mol), Some((1u128 << 24) + 24));
    }

    // Ring systems joined by a chain, through a shared atom (spiro) and
    // through a shared bond: each root's search covers only its own blocks,
    // and the rings are those of a whole-graph search.
    #[test]
    fn rings_of_separate_and_spiro_blocks() {
        // two triangles joined by a 2-atom chain, then a spiro square at atom 5
        let mol = chematic_smiles_free_parse("10;0-1,1-2,2-0,2-3,3-4,4-5,5-6,6-4,5-7,7-8,8-9,9-5");
        let graph = CycleGraph::from_molecule(&mol);
        let blocks = &graph.edge_block;
        // the chain bonds 2-3 and 3-4 are bridges: blocks of their own
        assert_ne!(blocks[3], blocks[4]);
        assert!(![0, 1, 2, 5, 6, 7].contains(&blocks[3]));
        assert_eq!(blocks[0], blocks[1]);
        assert_eq!(blocks[5], blocks[6]);
        assert_ne!(blocks[5], blocks[0]);
        assert_ne!(blocks[8], blocks[5]);
        let rings = relevant_cycles(&mol, 100).unwrap();
        let mut sets: Vec<Vec<u32>> = rings
            .iter()
            .map(|r| {
                let mut s: Vec<u32> = r.iter().map(|a| a.0).collect();
                s.sort_unstable();
                s
            })
            .collect();
        sets.sort();
        assert_eq!(sets, vec![vec![0, 1, 2], vec![4, 5, 6], vec![5, 7, 8, 9]]);
        assert_eq!(relevant_cycle_count(&mol), Some(3));
        // fused bicyclo[2.2.2]: three 6-rings through the two bridgeheads
        let cage = chematic_smiles_free_parse("8;0-2,2-3,3-1,0-4,4-5,5-1,0-6,6-7,7-1");
        assert_eq!(relevant_cycles(&cage, 100).unwrap().len(), 3);
        assert_eq!(relevant_cycle_count(&cage), Some(3));
    }

    #[test]
    fn cap_is_a_typed_error() {
        let mol = chematic_smiles_free_parse("8;0-1,1-2,2-3,3-0,4-5,5-6,6-7,7-4,0-4,1-5,2-6,3-7");
        assert_eq!(
            relevant_cycles(&mol, 3),
            Err(RelevantCyclesTooMany { cap: 3 })
        );
    }

    #[test]
    fn graph_level_count_matches_molecule_count() {
        // Cube: six relevant four-rings, with or without a Molecule.
        let edges = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 0),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 4),
            (0, 4),
            (1, 5),
            (2, 6),
            (3, 7),
        ];
        let bonds: Vec<(usize, usize, bool)> = edges.iter().map(|&(a, b)| (a, b, true)).collect();
        assert_eq!(relevant_cycle_count_from_graph(8, &bonds), Some(6));
        let mol = chematic_smiles_free_parse("8;0-1,1-2,2-3,3-0,4-5,5-6,6-7,7-4,0-4,1-5,2-6,3-7");
        assert_eq!(relevant_cycle_count(&mol), Some(6));
        // Ineligible bonds do not close rings.
        let open: Vec<_> = bonds.iter().map(|&(a, b, _)| (a, b, false)).collect();
        assert_eq!(relevant_cycle_count_from_graph(8, &open), Some(0));
    }
}
