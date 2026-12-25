//! Exact colored-graph automorphism checking.
//!
//! `has_colored_automorphism_mapping` decides, via a real bijection search
//! (never a substructure/subgraph match, never a hash-based shortcut),
//! whether an automorphism of the current search node's colored graph
//! exists mapping `from` to `to`. Molecules handled by this crate are small
//! (even cage/cubane/coronene fixtures are well under 100 atoms), so a
//! pairwise exact backtracking search is used, per the task's own guidance
//! to prefer correctness over unproven speedups.
//!
//! Absolute invariant: a `false` result may cost performance (a missed
//! prune); a `true` result must always be a genuine automorphism. Every
//! candidate mapping is re-verified in full (`verify_full_bijection`) after
//! backtracking finds a complete assignment, independent of the incremental
//! `feasible` pruning used during search.

use chematic_core::AtomIdx;
use smallvec::{SmallVec, smallvec};

use crate::canonical_partition::{CanonicalColoredGraph, Partition};

/// Does a color-preserving, edge-color-preserving bijection of the whole
/// graph exist that maps `from` to `to` and keeps every already-singleton
/// (individualized) cell fixed?
///
/// `coloring` must already reflect the current search node's individualized
/// and refined state (see `canonical_search::search_canonical`). Atoms in a
/// singleton cell can only ever map to themselves, since the candidate
/// search below is restricted to same-cell atoms and a singleton's only
/// same-cell candidate is itself. That is exactly what "keep
/// already-individualized singletons fixed" means in practice.
/// Hard, always-on ceiling on total backtracking steps within one
/// [`has_colored_automorphism_mapping`] call (issue #421). `extend_mapping`'s
/// candidate-vertex backtracking has no depth bound of its own: `feasible`
/// only checks edges to already-assigned neighbors (a purely local,
/// one-hop-away consistency check), so on a molecule with several
/// simultaneously-unresolved large symmetric regions (e.g. 3+ near-identical
/// repeated substituent arms, all still non-singleton cells at the same
/// search node) it can explore a combinatorially large space. Observed to
/// still be running after 100+ seconds (never confirmed to terminate) on a
/// real 94-atom ChEMBL molecule reordered into `canonical_atom_order`'s own
/// output order -- the outer `SearchBudget` in `canonical_search.rs` only
/// counts *calls* to this function, not work done *inside* one call, so it
/// could not catch this.
///
/// Exceeding this ceiling makes [`extend_mapping`] return `false` (via
/// `steps` below), which is always a *safe* fallback per this module's own
/// documented invariant ("a false result may cost performance... a true
/// result must always be a genuine automorphism"): it can only ever cost a
/// missed prune (redundant-but-still-correct exploration one level up in
/// `canonical_search.rs`), never a wrong canonical answer. Chosen generously
/// relative to this crate's actual fixtures/corpus (the entire cage/cubane/
/// coronene test suite in this module needs a tiny fraction of this per
/// call) while still bounding wall-clock to a small fraction of a second even
/// in an unoptimized debug build.
const MAX_EXTEND_MAPPING_STEPS: usize = 200_000;
const UNMAPPED: u32 = u32::MAX;

#[cfg(test)]
pub(crate) fn has_colored_automorphism_mapping(
    graph: &CanonicalColoredGraph,
    coloring: &Partition,
    from: AtomIdx,
    to: AtomIdx,
) -> bool {
    if from == to {
        return true;
    }
    if graph.vertex_color(from) != graph.vertex_color(to) {
        return false;
    }
    if coloring.cell_of[from.0 as usize] != coloring.cell_of[to.0 as usize] {
        return false;
    }

    let n = graph.n();
    let mut image: SmallVec<[u32; 64]> = smallvec![UNMAPPED; n];
    let mut preimage: SmallVec<[u32; 64]> = smallvec![UNMAPPED; n];
    image[from.0 as usize] = to.0;
    preimage[to.0 as usize] = from.0;

    let mut steps = 0usize;
    if !extend_mapping(
        graph,
        coloring,
        &mut image,
        &mut preimage,
        &mut steps,
        MAX_EXTEND_MAPPING_STEPS,
        None,
    ) {
        return false;
    }

    verify_full_bijection(graph, &image)
}

/// [`has_colored_automorphism_mapping`] with at most `max_steps` search
/// steps: `Some(answer)` when the search finished within them, `None` when
/// it ran out (the answer is then unknown).
pub(crate) fn colored_automorphism_mapping_within(
    graph: &CanonicalColoredGraph,
    coloring: &Partition,
    from: AtomIdx,
    to: AtomIdx,
    max_steps: usize,
) -> Option<bool> {
    if from == to {
        return Some(true);
    }
    if graph.vertex_color(from) != graph.vertex_color(to)
        || coloring.cell_of[from.0 as usize] != coloring.cell_of[to.0 as usize]
    {
        return Some(false);
    }
    if !graph.is_connected() {
        return component_mapping_within(graph, coloring, from, to, max_steps);
    }
    let n = graph.n();
    let mut image: SmallVec<[u32; 64]> = smallvec![UNMAPPED; n];
    let mut preimage: SmallVec<[u32; 64]> = smallvec![UNMAPPED; n];
    image[from.0 as usize] = to.0;
    preimage[to.0 as usize] = from.0;
    let mut steps = 0usize;
    let found = extend_mapping(
        graph,
        coloring,
        &mut image,
        &mut preimage,
        &mut steps,
        max_steps,
        None,
    );
    if found {
        Some(verify_full_bijection(graph, &image))
    } else if steps > max_steps {
        None
    } else {
        Some(false)
    }
}

/// [`colored_automorphism_mapping_within`] for a disconnected graph, decided
/// on the components of `from` and `to` alone.
///
/// An automorphism taking `from` to `to` maps the one component onto the
/// other, and that isomorphism, its inverse the other way round and the
/// identity elsewhere are an automorphism too. So one exists exactly when the
/// components have such an isomorphism, whatever the other components are.
fn component_mapping_within(
    graph: &CanonicalColoredGraph,
    coloring: &Partition,
    from: AtomIdx,
    to: AtomIdx,
    max_steps: usize,
) -> Option<bool> {
    let (source, target) = (graph.component(from), graph.component(to));
    if source.len() != target.len() {
        return Some(false);
    }
    let n = graph.n();
    let mut image: SmallVec<[u32; 64]> = smallvec![UNMAPPED; n];
    let mut preimage: SmallVec<[u32; 64]> = smallvec![UNMAPPED; n];
    image[from.0 as usize] = to.0;
    preimage[to.0 as usize] = from.0;
    let state = MappingState::new(graph, &image, source);
    let mut steps = 0usize;
    if !extend_mapping_from(
        graph,
        coloring,
        &mut image,
        &mut preimage,
        &mut steps,
        max_steps,
        None,
        state,
    ) {
        return if steps > max_steps { None } else { Some(false) };
    }
    if source != target {
        for &atom in source {
            let target_atom = image[atom as usize];
            image[target_atom as usize] = atom;
        }
    }
    let touched = || source.iter().chain(target).copied();
    Some(
        touched().all(|atom| image[atom as usize] != UNMAPPED)
            && touched().all(|atom| preserves_atom(graph, &image, atom)),
    )
}

/// Backtracking search extending the partial bijection `image` /
/// `preimage` to a full colored-graph automorphism.
///
/// Iterative (explicit frame stack): the search depth equals the number of
/// atoms still to be mapped, so a recursive formulation overflowed the
/// native stack on long chains that the parser accepts
/// (GHSA-54g7-x72h-p42v). The explored tree, candidate order and `steps`
/// accounting are those of the former recursive search: one step per
/// search node, the next vertex `u` is the lowest-index unmapped vertex
/// with a mapped neighbour (else the lowest-index unmapped vertex), and
/// candidates are filtered on entry but `feasible`-checked lazily against
/// the mapping as it stands when each is tried. The frontier is maintained
/// incrementally (`MappingState`) instead of rescanned per node, so a node
/// costs O(degree * log n) rather than O(n).
///
/// On `false` the contents of `image` / `preimage` are unspecified; every
/// caller discards them.
fn extend_mapping(
    graph: &CanonicalColoredGraph,
    coloring: &Partition,
    image: &mut [u32],
    preimage: &mut [u32],
    steps: &mut usize,
    max_steps: usize,
    keys: Option<(&[u64], &[u64])>,
) -> bool {
    let all: SmallVec<[u32; 64]> = (0..image.len() as u32).collect();
    let state = MappingState::new(graph, image, &all);
    extend_mapping_from(
        graph, coloring, image, preimage, steps, max_steps, keys, state,
    )
}

/// [`extend_mapping`] over the atoms `state` was built for.
#[allow(clippy::too_many_arguments)]
fn extend_mapping_from(
    graph: &CanonicalColoredGraph,
    coloring: &Partition,
    image: &mut [u32],
    preimage: &mut [u32],
    steps: &mut usize,
    max_steps: usize,
    keys: Option<(&[u64], &[u64])>,
    mut state: MappingState,
) -> bool {
    struct Frame {
        u: usize,
        candidates: SmallVec<[u32; 8]>,
        next: usize,
        assigned: Option<u32>,
    }
    let mut stack: SmallVec<[Frame; 16]> = SmallVec::new();

    'node: loop {
        *steps += 1;
        if *steps > max_steps {
            return false;
        }
        let Some((u, anchor_image)) = state.next_vertex(graph, image) else {
            return true;
        };
        let cell = coloring.cell_of[u];
        let u_color = graph.vertex_color(AtomIdx(u as u32));
        // Filter candidates by BOTH partition cell (respects the current search
        // node's individualization state -- e.g. keeps already-individualized
        // singletons fixed) AND raw vertex color directly. In production,
        // `coloring` always comes from `initial_partition` (which bakes vertex
        // color into the composite cell key), so the two filters agree and this
        // is redundant defense-in-depth. But this function must not silently
        // rely on that caller invariant: without the explicit color check here,
        // a coarser partition (e.g. a single-cell "ignore individualization"
        // partition, as used by several of this module's own unit tests) could
        // let the search commit to a color-mismatched candidate, which
        // `verify_full_bijection` would then reject -- and since this function
        // does not backtrack past a `verify_full_bijection` failure, that could
        // spuriously report `false` for a genuinely automorphic pair reachable
        // via a different candidate. Checking color directly here removes that
        // dependency entirely.
        let candidate = |v: u32| {
            preimage[v as usize] == UNMAPPED
                && coloring.cell_of[v as usize] == cell
                && graph.vertex_color(AtomIdx(v)) == u_color
                && keys.is_none_or(|(dom, cod)| dom[u] == cod[v as usize])
        };
        let candidates: SmallVec<[u32; 8]> = match anchor_image {
            Some(img) => graph
                .neighbors(AtomIdx(img))
                .map(|(nb, _)| nb.0)
                .filter(|&v| candidate(v))
                .collect(),
            None => (0..image.len() as u32).filter(|&v| candidate(v)).collect(),
        };
        stack.push(Frame {
            u,
            candidates,
            next: 0,
            assigned: None,
        });

        // Try the next feasible candidate of the innermost open node,
        // unwinding exhausted nodes (a recursive call returning `false`).
        loop {
            let Some(frame) = stack.last_mut() else {
                return false;
            };
            if let Some(v) = frame.assigned.take() {
                state.unassign(graph, image, preimage, frame.u, v);
            }
            while let Some(&v) = frame.candidates.get(frame.next) {
                frame.next += 1;
                if feasible(graph, image, preimage, frame.u as u32, v) {
                    frame.assigned = Some(v);
                    state.assign(graph, image, preimage, frame.u, v);
                    continue 'node;
                }
            }
            stack.pop();
        }
    }
}

/// Incrementally maintained vertex-selection state for [`extend_mapping`]:
/// which unmapped vertices touch the mapped region (`frontier`), and which
/// are unmapped at all, as bitsets so "lowest index" is a word scan.
struct MappingState {
    mapped_neighbors: SmallVec<[u32; 64]>,
    frontier: BitSet,
    unmapped: BitSet,
}

/// Fixed-size bitset over atom indices; `first` returns the lowest member.
struct BitSet(SmallVec<[u64; 2]>);

impl BitSet {
    fn new(n: usize) -> Self {
        Self(smallvec![0; n.div_ceil(64)])
    }
    fn insert(&mut self, i: usize) {
        self.0[i / 64] |= 1 << (i % 64);
    }
    fn remove(&mut self, i: usize) {
        self.0[i / 64] &= !(1 << (i % 64));
    }
    fn first(&self) -> Option<usize> {
        self.0
            .iter()
            .enumerate()
            .find(|(_, word)| **word != 0)
            .map(|(w, word)| w * 64 + word.trailing_zeros() as usize)
    }
}

impl MappingState {
    /// `atoms` are the vertices to map, in ascending order.
    fn new(graph: &CanonicalColoredGraph, image: &[u32], atoms: &[u32]) -> Self {
        let n = image.len();
        let mut mapped_neighbors: SmallVec<[u32; 64]> = smallvec![0; n];
        let mut unmapped = BitSet::new(n);
        for &atom in atoms {
            let i = atom as usize;
            if image[i] == UNMAPPED {
                unmapped.insert(i);
            } else {
                for (nb, _) in graph.neighbors(AtomIdx(i as u32)) {
                    mapped_neighbors[nb.0 as usize] += 1;
                }
            }
        }
        let mut frontier = BitSet::new(n);
        for &atom in atoms {
            let i = atom as usize;
            if image[i] == UNMAPPED && mapped_neighbors[i] > 0 {
                frontier.insert(i);
            }
        }
        Self {
            mapped_neighbors,
            frontier,
            unmapped,
        }
    }

    /// The next vertex to map and, when it is anchored, the image of its
    /// first mapped neighbour (in `neighbors` order). `None` once every
    /// vertex is mapped.
    fn next_vertex(
        &self,
        graph: &CanonicalColoredGraph,
        image: &[u32],
    ) -> Option<(usize, Option<u32>)> {
        if let Some(u) = self.frontier.first() {
            let anchor = graph
                .neighbors(AtomIdx(u as u32))
                .find(|(nb, _)| image[nb.0 as usize] != UNMAPPED)
                .map(|(nb, _)| image[nb.0 as usize]);
            debug_assert!(anchor.is_some());
            return Some((u, anchor));
        }
        self.unmapped.first().map(|u| (u, None))
    }

    fn assign(
        &mut self,
        graph: &CanonicalColoredGraph,
        image: &mut [u32],
        preimage: &mut [u32],
        u: usize,
        v: u32,
    ) {
        image[u] = v;
        preimage[v as usize] = u as u32;
        self.unmapped.remove(u);
        self.frontier.remove(u);
        for (nb, _) in graph.neighbors(AtomIdx(u as u32)) {
            let w = nb.0 as usize;
            self.mapped_neighbors[w] += 1;
            if image[w] == UNMAPPED && self.mapped_neighbors[w] == 1 {
                self.frontier.insert(w);
            }
        }
    }

    fn unassign(
        &mut self,
        graph: &CanonicalColoredGraph,
        image: &mut [u32],
        preimage: &mut [u32],
        u: usize,
        v: u32,
    ) {
        image[u] = UNMAPPED;
        preimage[v as usize] = UNMAPPED;
        for (nb, _) in graph.neighbors(AtomIdx(u as u32)) {
            let w = nb.0 as usize;
            self.mapped_neighbors[w] -= 1;
            if image[w] == UNMAPPED && self.mapped_neighbors[w] == 0 {
                self.frontier.remove(w);
            }
        }
        self.unmapped.insert(u);
        if self.mapped_neighbors[u] > 0 {
            self.frontier.insert(u);
        }
    }
}

/// Incremental feasibility check for tentatively mapping `u -> v`: every
/// edge from `u` to an already-assigned neighbor must correspond to an
/// edge of the same color from `v` to that neighbor's image (and,
/// symmetrically, every edge from `v` to an already-assigned vertex's image
/// must correspond to an edge from `u` to that vertex) -- both directions,
/// so a missing/extra edge relative to any already-committed part of the
/// mapping is caught immediately rather than only at final verification.
fn feasible(
    graph: &CanonicalColoredGraph,
    image: &[u32],
    preimage: &[u32],
    u: u32,
    v: u32,
) -> bool {
    let ua = AtomIdx(u);
    let va = AtomIdx(v);

    for (nb, bidx) in graph.neighbors(ua) {
        let mapped = image[nb.0 as usize];
        if mapped != UNMAPPED {
            let want = graph.edge_color(ua, bidx);
            let has = graph
                .mol()
                .bond_between(va, AtomIdx(mapped))
                .map(|(bidx2, _)| graph.edge_color(va, bidx2));
            if has != Some(want) {
                return false;
            }
        }
    }

    for (nb, bidx) in graph.neighbors(va) {
        let preimage = preimage[nb.0 as usize];
        if preimage != UNMAPPED {
            let want = graph.edge_color(va, bidx);
            let has = graph
                .mol()
                .bond_between(ua, AtomIdx(preimage))
                .map(|(bidx2, _)| graph.edge_color(ua, bidx2));
            if has != Some(want) {
                return false;
            }
        }
    }

    true
}

/// Full, from-scratch re-verification of a complete candidate mapping:
/// bijectivity, vertex-color preservation, and edge existence + edge-color
/// preservation checked from every vertex's own perspective (so both
/// directions of every edge are independently checked). Never accepts a
/// partial or subgraph match -- every vertex of the graph must be mapped.
/// [`has_colored_automorphism_mapping`] restricted to maps that send every
/// atom `u` to an atom `v` with `to_keys[v] == from_keys[u]`. With the
/// refined ranks of the branches individualizing `from` and `to` as keys this
/// loses no automorphism mapping `from` to `to` (refinement is invariant), and
/// on vertex-transitive cages it cuts the search from seconds to
/// microseconds.
pub(crate) fn has_colored_automorphism_mapping_keyed(
    graph: &CanonicalColoredGraph,
    coloring: &Partition,
    from: AtomIdx,
    to: AtomIdx,
    from_keys: &[u64],
    to_keys: &[u64],
) -> bool {
    if from == to {
        return true;
    }
    if graph.vertex_color(from) != graph.vertex_color(to)
        || coloring.cell_of[from.0 as usize] != coloring.cell_of[to.0 as usize]
        || from_keys[from.0 as usize] != to_keys[to.0 as usize]
    {
        return false;
    }
    let n = graph.n();
    let mut image: SmallVec<[u32; 64]> = smallvec![UNMAPPED; n];
    let mut preimage: SmallVec<[u32; 64]> = smallvec![UNMAPPED; n];
    image[from.0 as usize] = to.0;
    preimage[to.0 as usize] = from.0;
    let mut steps = 0usize;
    extend_mapping(
        graph,
        coloring,
        &mut image,
        &mut preimage,
        &mut steps,
        MAX_EXTEND_MAPPING_STEPS,
        Some((from_keys, to_keys)),
    ) && verify_full_bijection(graph, &image)
}

/// Whether `image` (a full map, atom -> atom) is an automorphism of the
/// colored graph that also keeps every atom in its `coloring` cell.
pub(crate) fn is_cell_preserving_automorphism(
    graph: &CanonicalColoredGraph,
    coloring: &Partition,
    image: &[u32],
) -> bool {
    image.len() == graph.n()
        && image.iter().enumerate().all(|(i, &v)| {
            (v as usize) < image.len() && coloring.cell_of[i] == coloring.cell_of[v as usize]
        })
        && verify_full_bijection(graph, image)
}

pub(crate) fn verify_full_bijection(graph: &CanonicalColoredGraph, image: &[u32]) -> bool {
    let n = image.len();
    let mut seen: SmallVec<[bool; 64]> = smallvec![false; n];
    for &v in image {
        if v == UNMAPPED || v as usize >= n {
            return false;
        }
        if seen[v as usize] {
            return false; // not injective
        }
        seen[v as usize] = true;
    }
    if seen.iter().any(|&s| !s) {
        return false; // not surjective
    }

    (0..n).all(|i| preserves_atom(graph, image, i as u32))
}

/// Whether `image` keeps the color, the degree and the bonds of `atom`.
fn preserves_atom(graph: &CanonicalColoredGraph, image: &[u32], atom: u32) -> bool {
    let (from, to) = (AtomIdx(atom), AtomIdx(image[atom as usize]));
    graph.vertex_color(from) == graph.vertex_color(to)
        && graph.mol().degree(from) == graph.mol().degree(to)
        && graph.neighbors(from).all(|(neighbor, bond)| {
            graph
                .mol()
                .bond_between(to, AtomIdx(image[neighbor.0 as usize]))
                .is_some_and(|(other, _)| {
                    graph.edge_color(to, other) == graph.edge_color(from, bond)
                })
        })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parser::parse;
    use chematic_core::{Chirality, Molecule, MoleculeBuilder};

    fn trivial_partition(graph: &CanonicalColoredGraph) -> Partition {
        // A partition with every atom in the same single cell (used by
        // tests that want the automorphism checker to consider the whole
        // vertex color / edge structure alone, not any current-search-node
        // individualization state).
        Partition {
            cell_of: vec![0; graph.n()],
        }
    }

    // --- Positive controls -------------------------------------------------

    #[test]
    fn benzene_ring_rotation_is_automorphic() {
        let mol = parse("c1ccccc1").unwrap();
        let graph = CanonicalColoredGraph::new(&mol);
        let part = trivial_partition(&graph);
        for i in 1..6 {
            assert!(
                has_colored_automorphism_mapping(&graph, &part, AtomIdx(0), AtomIdx(i)),
                "benzene atom 0 and atom {i} must be automorphic"
            );
        }
    }

    #[test]
    fn cf3_fluorines_are_automorphic() {
        // FC(F)(F)C -- the three fluorines of a CF3 group are a true-twin
        // orbit (identical neighbor set), the exact shape RENKIN's
        // regression corpus hits repeatedly (docs/rfcs/reaction_transform_perf.md).
        let mol = parse("FC(F)(F)C").unwrap();
        let graph = CanonicalColoredGraph::new(&mol);
        let part = trivial_partition(&graph);
        assert!(has_colored_automorphism_mapping(
            &graph,
            &part,
            AtomIdx(0),
            AtomIdx(2)
        ));
        assert!(has_colored_automorphism_mapping(
            &graph,
            &part,
            AtomIdx(0),
            AtomIdx(3)
        ));
    }

    // --- Negative controls (section 19: must be provably breakable) --------

    #[test]
    fn different_element_never_automorphic() {
        let mol = parse("FC(Cl)(Br)C").unwrap();
        let graph = CanonicalColoredGraph::new(&mol);
        let part = trivial_partition(&graph);
        assert!(!has_colored_automorphism_mapping(
            &graph,
            &part,
            AtomIdx(0),
            AtomIdx(2)
        ));
    }

    #[test]
    fn isotope_difference_never_automorphic() {
        // Two otherwise-identical fluorines, one isotope-labeled.
        let mol = parse("[19F]C(F)(F)C").unwrap();
        let graph = CanonicalColoredGraph::new(&mol);
        let part = trivial_partition(&graph);
        assert!(!has_colored_automorphism_mapping(
            &graph,
            &part,
            AtomIdx(0),
            AtomIdx(2)
        ));
    }

    #[test]
    fn charge_difference_never_automorphic() {
        let mut b = MoleculeBuilder::new();
        // Two terminal N atoms off a central C, one charged +1 (as NH3+),
        // one neutral -- otherwise same degree/element.
        let c = b.add_atom(chematic_core::Atom::organic(chematic_core::Element::C));
        let mut n1 = chematic_core::Atom::organic(chematic_core::Element::N);
        n1.charge = 1;
        let n1i = b.add_atom(n1);
        let n2 = b.add_atom(chematic_core::Atom::organic(chematic_core::Element::N));
        b.add_bond(c, n1i, chematic_core::BondOrder::Single)
            .unwrap();
        b.add_bond(c, n2, chematic_core::BondOrder::Single).unwrap();
        let mol: Molecule = b.build();
        let graph = CanonicalColoredGraph::new(&mol);
        let part = trivial_partition(&graph);
        assert!(!has_colored_automorphism_mapping(&graph, &part, n1i, n2));
    }

    #[test]
    fn stereo_difference_never_automorphic() {
        // A tetrahedral stereocenter is always stereo_unique -- never
        // automorphic with anything, even a chemically-identical-looking
        // atom, per this PR's conservative stereo-handling judgment call.
        let mol = parse("C[C@H](N)O").unwrap();
        let graph = CanonicalColoredGraph::new(&mol);
        let part = trivial_partition(&graph);
        // Atom 1 is the stereocenter; no other atom shares its color.
        for other in [0u32, 2, 3] {
            assert!(!has_colored_automorphism_mapping(
                &graph,
                &part,
                AtomIdx(1),
                AtomIdx(other)
            ));
        }
        assert_eq!(mol.atom(AtomIdx(1)).chirality, Chirality::CounterClockwise);
    }

    #[test]
    fn partial_mapping_never_accepted() {
        // Manually construct an `image` that is deliberately incomplete
        // (only maps 0 -> 1) and confirm verify_full_bijection rejects it.
        let mol = parse("c1ccccc1").unwrap();
        let graph = CanonicalColoredGraph::new(&mol);
        let mut image = vec![UNMAPPED; graph.n()];
        image[0] = 1;
        assert!(!verify_full_bijection(&graph, &image));
    }

    #[test]
    fn non_bijective_mapping_never_accepted() {
        // Two source atoms mapped to the SAME target atom.
        let mol = parse("c1ccccc1").unwrap();
        let graph = CanonicalColoredGraph::new(&mol);
        let mut image: Vec<u32> = (0..graph.n() as u32).collect();
        image[1] = 0; // 0 -> 0 and 1 -> 0: not injective
        assert!(!verify_full_bijection(&graph, &image));
    }

    #[test]
    fn out_of_range_mapping_never_panics_or_is_accepted() {
        let mol = parse("CC").unwrap();
        let graph = CanonicalColoredGraph::new(&mol);
        assert!(!verify_full_bijection(&graph, &[0, graph.n() as u32]));
    }

    #[test]
    fn different_cell_never_automorphic_even_if_color_matches() {
        // Force a partition that pins atom 0 into its own singleton cell
        // (simulating "already individualized") -- atom 0 must then never
        // be considered automorphic with any other same-colored atom, even
        // though a trivial (single-cell) partition would allow it.
        let mol = parse("c1ccccc1").unwrap();
        let graph = CanonicalColoredGraph::new(&mol);
        let mut cell_of = vec![1u32; graph.n()];
        cell_of[0] = 0; // atom 0 alone in cell 0, everyone else in cell 1
        let part = Partition { cell_of };
        assert!(!has_colored_automorphism_mapping(
            &graph,
            &part,
            AtomIdx(0),
            AtomIdx(1)
        ));
    }

    // --- Exhaustive small-graph checks (section 13) -------------------------

    /// Build an unlabeled (all-same-color) cycle graph C_n as a Molecule
    /// (single bonds only -- color content is irrelevant to this check, only
    /// topology is exercised).
    fn cycle_molecule(n: usize) -> Molecule {
        let mut b = MoleculeBuilder::new();
        let atoms: Vec<_> = (0..n)
            .map(|_| b.add_atom(chematic_core::Atom::organic(chematic_core::Element::C)))
            .collect();
        for i in 0..n {
            b.add_bond(
                atoms[i],
                atoms[(i + 1) % n],
                chematic_core::BondOrder::Single,
            )
            .unwrap();
        }
        b.build()
    }

    #[test]
    fn cycles_up_to_8_are_fully_vertex_transitive() {
        for n in 3..=8 {
            let mol = cycle_molecule(n);
            let graph = CanonicalColoredGraph::new(&mol);
            let part = trivial_partition(&graph);
            for i in 0..n as u32 {
                for j in 0..n as u32 {
                    assert!(
                        has_colored_automorphism_mapping(&graph, &part, AtomIdx(i), AtomIdx(j)),
                        "C{n}: {i} and {j} must be automorphic (rotation)"
                    );
                }
            }
        }
    }

    fn complete_graph(n: usize) -> Molecule {
        let mut b = MoleculeBuilder::new();
        let atoms: Vec<_> = (0..n)
            .map(|_| b.add_atom(chematic_core::Atom::organic(chematic_core::Element::C)))
            .collect();
        for i in 0..n {
            for j in (i + 1)..n {
                b.add_bond(atoms[i], atoms[j], chematic_core::BondOrder::Single)
                    .unwrap();
            }
        }
        b.build()
    }

    #[test]
    fn complete_graphs_up_to_6_are_fully_vertex_transitive() {
        for n in 2..=6 {
            let mol = complete_graph(n);
            let graph = CanonicalColoredGraph::new(&mol);
            let part = trivial_partition(&graph);
            for i in 0..n as u32 {
                for j in 0..n as u32 {
                    assert!(has_colored_automorphism_mapping(
                        &graph,
                        &part,
                        AtomIdx(i),
                        AtomIdx(j)
                    ));
                }
            }
        }
    }

    fn complete_bipartite(a: usize, b: usize) -> Molecule {
        let mut bld = MoleculeBuilder::new();
        let left: Vec<_> = (0..a)
            .map(|_| bld.add_atom(chematic_core::Atom::organic(chematic_core::Element::C)))
            .collect();
        let right: Vec<_> = (0..b)
            .map(|_| bld.add_atom(chematic_core::Atom::organic(chematic_core::Element::N)))
            .collect();
        for &l in &left {
            for &r in &right {
                bld.add_bond(l, r, chematic_core::BondOrder::Single)
                    .unwrap();
            }
        }
        bld.build()
    }

    #[test]
    fn complete_bipartite_respects_the_two_sides() {
        let mol = complete_bipartite(3, 4);
        let graph = CanonicalColoredGraph::new(&mol);
        let part = trivial_partition(&graph);
        // Any two atoms on the same (differently-colored, C vs N) side are automorphic...
        assert!(has_colored_automorphism_mapping(
            &graph,
            &part,
            AtomIdx(0),
            AtomIdx(1)
        ));
        assert!(has_colored_automorphism_mapping(
            &graph,
            &part,
            AtomIdx(3),
            AtomIdx(4)
        ));
        // ...but never across sides (different element => different color).
        assert!(!has_colored_automorphism_mapping(
            &graph,
            &part,
            AtomIdx(0),
            AtomIdx(3)
        ));
    }

    /// The section-13 positive-control witness: a graph where 1-WL /
    /// Morgan-style refinement puts two vertices in the same cell, but they
    /// are in *different* automorphism orbits -- i.e. a graph that is
    /// regular (so plain degree/neighbor-hash refinement never splits it)
    /// but NOT vertex-transitive.
    ///
    /// The disjoint union of a triangle (C3) and a square (C4) is exactly
    /// this: every vertex is degree 2 with degree-2 neighbors, so 1-WL /
    /// Morgan-rank refinement (which only ever looks at local neighbor
    /// colors, never global path length or component identity) can never
    /// split the two components apart -- this is the textbook fact that
    /// 1-WL cannot distinguish regular graphs of different girth/size. A
    /// naive Morgan-rank-only pruning scheme would therefore treat all 7
    /// vertices as one orbit and wrongly merge e.g. a triangle vertex with a
    /// square vertex. But no automorphism can map a component of order 3 to
    /// a component of order 4 (an automorphism must map connected
    /// components to connected components of the same order); the true
    /// orbit structure is `{0,1,2}` (triangle) and `{3,4,5,6}` (square).
    ///
    /// (An earlier draft of this test used two disjoint *triangles*
    /// instead -- that premise was actually wrong: `Aut(C3 |_| C3)` DOES
    /// include a whole-component swap, since the two components are
    /// isomorphic, so it IS transitive on all 6 vertices. C3 |_| C4 has no
    /// such swap since the components differ in size, which is exactly why
    /// it works as a same-WL-cell/different-orbit witness and two
    /// isomorphic components do not.)
    #[test]
    fn triangle_and_square_same_wl_cell_different_orbits() {
        let mut b = MoleculeBuilder::new();
        let atoms: Vec<_> = (0..7)
            .map(|_| b.add_atom(chematic_core::Atom::organic(chematic_core::Element::C)))
            .collect();
        // Triangle: 0-1-2-0. Square: 3-4-5-6-3.
        for &(i, j) in &[(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 6), (6, 3)] {
            b.add_bond(atoms[i], atoms[j], chematic_core::BondOrder::Single)
                .unwrap();
        }
        let mol = b.build();

        // Verify the WL/Morgan-rank premise empirically (don't assert what
        // we want -- read it off the actual implementation): all 7 atoms
        // must tie under plain Morgan refinement.
        let ranks = crate::canonical::morgan_ranks(&mol);
        assert_eq!(
            ranks.iter().collect::<std::collections::HashSet<_>>().len(),
            1,
            "triangle and square must tie under plain Morgan refinement (both 2-regular)"
        );

        let graph = CanonicalColoredGraph::new(&mol);
        let part = trivial_partition(&graph);

        // Within-component: automorphic.
        assert!(has_colored_automorphism_mapping(
            &graph,
            &part,
            AtomIdx(0),
            AtomIdx(1)
        ));
        assert!(has_colored_automorphism_mapping(
            &graph,
            &part,
            AtomIdx(3),
            AtomIdx(5)
        ));
        // Across components: NOT automorphic, despite the same WL cell --
        // this is exactly what a rank-hash-only pruning scheme would get
        // wrong (it would wrongly prune away the square's individualization
        // entirely, believing it redundant with the triangle's).
        for i in 0..3u32 {
            for j in 3..7u32 {
                assert!(
                    !has_colored_automorphism_mapping(&graph, &part, AtomIdx(i), AtomIdx(j)),
                    "atom {i} (triangle) and atom {j} (square) must NOT be automorphic"
                );
            }
        }
    }

    // --- Exhaustive/randomized small-graph checks against a brute-force ----
    // --- ground truth (section 13) -----------------------------------------

    /// Ground truth: is there ANY permutation of `0..n` that fixes color
    /// classes, maps `a -> b`, and preserves edge presence + edge color?
    /// O(n!) -- only used in tests, only for tiny `n`.
    fn brute_force_automorphic(
        n: usize,
        edges: &std::collections::HashMap<(usize, usize), u8>,
        colors: &[u32],
        a: usize,
        b: usize,
    ) -> bool {
        if colors[a] != colors[b] {
            return false;
        }
        let mut perm: Vec<usize> = (0..n).collect();

        fn edge_color(
            edges: &std::collections::HashMap<(usize, usize), u8>,
            x: usize,
            y: usize,
        ) -> Option<u8> {
            let k = if x <= y { (x, y) } else { (y, x) };
            edges.get(&k).copied()
        }

        fn permutations<F: FnMut(&[usize]) -> bool>(
            perm: &mut Vec<usize>,
            k: usize,
            f: &mut F,
        ) -> bool {
            if k == perm.len() {
                return f(perm);
            }
            for i in k..perm.len() {
                perm.swap(k, i);
                if permutations(perm, k + 1, f) {
                    perm.swap(k, i);
                    return true;
                }
                perm.swap(k, i);
            }
            false
        }

        permutations(&mut perm, 0, &mut |p: &[usize]| {
            if p[a] != b {
                return false;
            }
            for i in 0..n {
                if colors[i] != colors[p[i]] {
                    return false;
                }
            }
            for x in 0..n {
                for y in (x + 1)..n {
                    if edge_color(edges, x, y) != edge_color(edges, p[x], p[y]) {
                        return false;
                    }
                }
            }
            true
        })
    }

    /// Build a `Molecule` from an explicit edge set (keyed by (min,max) pair
    /// -> an edge-color tag 0/1, mapped to Single/Double) and a per-atom
    /// color tag (mapped to a small distinct-element palette), for exact
    /// cross-checking against `brute_force_automorphic`.
    fn build_colored_graph(
        n: usize,
        edges: &std::collections::HashMap<(usize, usize), u8>,
        colors: &[u32],
    ) -> Molecule {
        let palette = [
            chematic_core::Element::C,
            chematic_core::Element::N,
            chematic_core::Element::O,
            chematic_core::Element::F,
        ];
        let mut b = MoleculeBuilder::new();
        let atoms: Vec<_> = (0..n)
            .map(|i| {
                b.add_atom(chematic_core::Atom::organic(
                    palette[colors[i] as usize % palette.len()],
                ))
            })
            .collect();
        for x in 0..n {
            for y in (x + 1)..n {
                if let Some(&ec) = edges.get(&(x, y)) {
                    let order = if ec == 0 {
                        chematic_core::BondOrder::Single
                    } else {
                        chematic_core::BondOrder::Double
                    };
                    b.add_bond(atoms[x], atoms[y], order).unwrap();
                }
            }
        }
        b.build()
    }

    /// Exhaustive: every simple (uncolored, unweighted) graph on `n <= 5`
    /// vertices (all `2^C(n,2)` edge subsets), every vertex pair, cross-
    /// checked against brute-force ground truth. `n=6` would need
    /// `2^15 * 15` permutation-searches (each up to `6!`), too slow for a
    /// unit test at debug-build speed -- covered instead by the structured
    /// n<=8 cases above (cycles/complete/bipartite) plus the randomized
    /// n<=8 fuzz test below, per this task's "wherever feasible" guidance.
    #[test]
    fn exhaustive_simple_graphs_n_le_5_match_brute_force() {
        for n in 1..=5usize {
            let pairs: Vec<(usize, usize)> = (0..n)
                .flat_map(|x| ((x + 1)..n).map(move |y| (x, y)))
                .collect();
            let m = pairs.len();
            for mask in 0u32..(1u32 << m) {
                let mut edges = std::collections::HashMap::new();
                for (i, &(x, y)) in pairs.iter().enumerate() {
                    if mask & (1 << i) != 0 {
                        edges.insert((x, y), 0u8);
                    }
                }
                let colors = vec![0u32; n]; // uncolored: all same color class
                let mol = build_colored_graph(n, &edges, &colors);
                let graph = CanonicalColoredGraph::new(&mol);
                let part = trivial_partition(&graph);
                for a in 0..n {
                    for bb in 0..n {
                        let expected = brute_force_automorphic(n, &edges, &colors, a, bb);
                        let got = has_colored_automorphism_mapping(
                            &graph,
                            &part,
                            AtomIdx(a as u32),
                            AtomIdx(bb as u32),
                        );
                        assert_eq!(
                            got, expected,
                            "n={n} mask={mask:b} a={a} b={bb}: got {got}, brute force says {expected}"
                        );
                    }
                }
            }
        }
    }

    /// Tiny deterministic xorshift PRNG -- avoids adding a `rand`
    /// dependency (and the `Cargo.lock` churn that would bring) for what a
    /// few lines of arithmetic can do just as well for a seeded fuzz test.
    struct Xorshift64(u64);
    impl Xorshift64 {
        fn next_u64(&mut self) -> u64 {
            let mut x = self.0;
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            self.0 = x;
            x
        }
        fn next_range(&mut self, bound: usize) -> usize {
            (self.next_u64() % bound as u64) as usize
        }
    }

    /// Randomized: colored graphs AND edge-colored graphs, `n` in `6..=8`,
    /// disconnected graphs included (edge density low enough that some
    /// generated graphs are disconnected), cross-checked against brute
    /// force. Seeded PRNG for reproducibility.
    #[test]
    fn random_colored_edge_colored_graphs_n_6_to_8_match_brute_force() {
        let mut rng = Xorshift64(0x9E3779B97F4A7C15);
        for n in 6..=8usize {
            for _trial in 0..40 {
                let pairs: Vec<(usize, usize)> = (0..n)
                    .flat_map(|x| ((x + 1)..n).map(move |y| (x, y)))
                    .collect();
                let mut edges = std::collections::HashMap::new();
                for &(x, y) in &pairs {
                    if rng.next_range(10) < 4 {
                        // ~40% edge density -- some trials will be disconnected.
                        let ec = (rng.next_range(2)) as u8; // edge color 0 or 1 (Single/Double)
                        edges.insert((x, y), ec);
                    }
                }
                let num_colors = 1 + rng.next_range(3); // 1..=3 vertex color classes
                let colors: Vec<u32> = (0..n).map(|_| rng.next_range(num_colors) as u32).collect();

                let mol = build_colored_graph(n, &edges, &colors);
                let graph = CanonicalColoredGraph::new(&mol);
                let part = trivial_partition(&graph);
                for a in 0..n {
                    for bb in 0..n {
                        let expected = brute_force_automorphic(n, &edges, &colors, a, bb);
                        let got = has_colored_automorphism_mapping(
                            &graph,
                            &part,
                            AtomIdx(a as u32),
                            AtomIdx(bb as u32),
                        );
                        assert_eq!(
                            got, expected,
                            "n={n} trial={_trial} edges={edges:?} colors={colors:?} a={a} b={bb}: \
                             got {got}, brute force says {expected}"
                        );
                    }
                }
            }
        }
    }

    /// Explicitly-disconnected graphs (two separate components of unequal
    /// size, mirroring the triangle+square witness above but with random
    /// internal edges) -- brute-force cross-check.
    #[test]
    fn disconnected_graphs_match_brute_force() {
        // Component A: 3 vertices, a path 0-1-2. Component B: 4 vertices, a
        // path 3-4-5-6. No automorphism should ever cross components (of
        // different order), matching the earlier structural witness test.
        let mut edges = std::collections::HashMap::new();
        edges.insert((0, 1), 0u8);
        edges.insert((1, 2), 0u8);
        edges.insert((3, 4), 0u8);
        edges.insert((4, 5), 0u8);
        edges.insert((5, 6), 0u8);
        let colors = vec![0u32; 7];
        let mol = build_colored_graph(7, &edges, &colors);
        let graph = CanonicalColoredGraph::new(&mol);
        let part = trivial_partition(&graph);
        for a in 0..7 {
            for b in 0..7 {
                let expected = brute_force_automorphic(7, &edges, &colors, a, b);
                let got = has_colored_automorphism_mapping(
                    &graph,
                    &part,
                    AtomIdx(a as u32),
                    AtomIdx(b as u32),
                );
                assert_eq!(got, expected, "a={a} b={b}");
            }
        }
    }

    // --- Disconnected graphs: proofs stay inside the two components ---------

    /// The answer of `component_mapping_within` for two atoms of `smiles`
    /// with at most `max_steps` search steps.
    fn maps_within(smiles: &str, from: u32, to: u32, max_steps: usize) -> Option<bool> {
        let mol = parse(smiles).unwrap();
        let graph = CanonicalColoredGraph::new(&mol);
        let part = trivial_partition(&graph);
        component_mapping_within(&graph, &part, AtomIdx(from), AtomIdx(to), max_steps)
    }

    /// Proving two copies equivalent costs the atoms of one copy, not of the
    /// whole input.
    #[test]
    fn a_copy_is_proved_in_the_steps_of_one_component() {
        let atoms = 10; // naphthalene
        let smiles = vec!["c1ccc2ccccc2c1"; 40].join(".");
        for copy in [1, 17, 39] {
            assert_eq!(
                maps_within(&smiles, 0, copy * atoms, atoms as usize + 1),
                Some(true),
                "copy {copy}"
            );
        }
    }

    #[test]
    fn components_of_other_sizes_or_shapes_do_not_map() {
        // Different atom counts.
        assert_eq!(maps_within("CCO.CCCO", 0, 3, 100), Some(false));
        // Same atom count, not isomorphic (butane and isobutane).
        assert_eq!(maps_within("CCCC.CC(C)C", 0, 4, 100), Some(false));
    }

    #[test]
    fn atoms_of_one_component_map_within_it() {
        // The two ends of one propane, next to a second molecule.
        assert_eq!(maps_within("CCC.O", 0, 2, 100), Some(true));
        assert_eq!(maps_within("CCC.O", 0, 1, 100), Some(false));
    }

    #[test]
    fn too_few_steps_is_undecided() {
        assert_eq!(maps_within("c1ccccc1.c1ccccc1", 0, 6, 1), None);
    }
}

/// Search budget for one [`MoleculeSymmetry::maps_atoms`] query; running
/// out answers `false` (no symmetry claimed).
const MAPS_ATOMS_MAX_STEPS: usize = 20_000;

/// Exact automorphism queries on one molecule, for callers that must decide
/// whether two atom selections are related by a symmetry of the molecule
/// (for example two reaction-template matches that can only give the same
/// products).
///
/// The symmetry is the one canonical SMILES uses: an automorphism must
/// preserve element, isotope, charge, aromaticity, the written hydrogen
/// count, atom-map number and bond order, and it fixes every stereo-bearing
/// atom (tetrahedral or other parity, `/` `\` double-bond ends) together with
/// its direct neighbours, so two selections it relates also give the same
/// stereo. This is finer than [`crate::topological_equivalence_classes`],
/// whose cells may join atoms that no automorphism exchanges.
///
/// Answers are one-sided: `true` is always backed by a fully verified
/// automorphism; `false` means no automorphism was found within a bounded
/// search, which is the safe answer for de-duplication.
pub struct MoleculeSymmetry<'a> {
    graph: CanonicalColoredGraph<'a>,
    partition: Partition,
}

impl<'a> MoleculeSymmetry<'a> {
    /// Prepare automorphism queries on `mol`.
    pub fn new(mol: &'a chematic_core::Molecule) -> Self {
        let graph = CanonicalColoredGraph::new(mol);
        let ranks = vec![0u64; mol.atom_count()];
        let partition = crate::canonical_partition::exact_refine(
            &graph,
            crate::canonical_partition::initial_partition(&graph, &ranks),
        );
        Self { graph, partition }
    }

    /// Refined colour class of `atom`: atoms of different classes are never
    /// exchanged by an automorphism (equal classes do not imply one).
    pub fn class_of(&self, atom: AtomIdx) -> u32 {
        self.partition.cell_of[atom.0 as usize]
    }

    /// Whether one automorphism maps every `from` atom to its `to` atom.
    pub fn maps_atoms(&self, pairs: &[(AtomIdx, AtomIdx)]) -> bool {
        let n = self.graph.n();
        let mut image: SmallVec<[u32; 64]> = smallvec![UNMAPPED; n];
        let mut preimage: SmallVec<[u32; 64]> = smallvec![UNMAPPED; n];
        for &(from, to) in pairs {
            let (f, t) = (from.0 as usize, to.0 as usize);
            if f >= n || t >= n {
                return false;
            }
            if image[f] == to.0 {
                continue;
            }
            if image[f] != UNMAPPED
                || preimage[t] != UNMAPPED
                || self.partition.cell_of[f] != self.partition.cell_of[t]
                || self.graph.vertex_color(from) != self.graph.vertex_color(to)
                || !feasible(&self.graph, &image, &preimage, from.0, to.0)
            {
                return false;
            }
            image[f] = to.0;
            preimage[t] = from.0;
        }
        let mut steps = 0usize;
        extend_mapping(
            &self.graph,
            &self.partition,
            &mut image,
            &mut preimage,
            &mut steps,
            MAPS_ATOMS_MAX_STEPS,
            None,
        ) && verify_full_bijection(&self.graph, &image)
    }
}

#[cfg(test)]
mod molecule_symmetry_tests {
    use super::*;
    use crate::parser::parse;

    fn a(i: u32) -> AtomIdx {
        AtomIdx(i)
    }

    #[test]
    fn pyrrolidine_alpha_carbons_swap_with_their_neighbours() {
        // Amide N1 is atom 3; the ring alpha carbons are atoms 4 and 7.
        let mol = parse("CC(=O)N1CCCC1").unwrap();
        let sym = MoleculeSymmetry::new(&mol);
        assert!(sym.maps_atoms(&[(a(4), a(7)), (a(7), a(4)), (a(3), a(3))]));
        assert!(sym.maps_atoms(&[]));
        assert_eq!(sym.class_of(a(4)), sym.class_of(a(7)));
        // Not an automorphism: alpha carbon onto a beta carbon.
        assert!(!sym.maps_atoms(&[(a(4), a(5))]));
        // Inconsistent and out-of-range requests.
        assert!(!sym.maps_atoms(&[(a(4), a(7)), (a(4), a(4))]));
        assert!(!sym.maps_atoms(&[(a(4), a(7)), (a(5), a(7))]));
        assert!(!sym.maps_atoms(&[(a(40), a(7))]));
        // Repeating a pair is fine.
        assert!(sym.maps_atoms(&[(a(4), a(7)), (a(4), a(7))]));
        // Edge-inconsistent seeds: 4-3 bonded, 7-5 not.
        assert!(!sym.maps_atoms(&[(a(4), a(7)), (a(3), a(5))]));
    }

    #[test]
    fn same_wl_cell_different_orbits_is_not_a_symmetry() {
        // Triangle + square joined: WL cells join atoms in different rings.
        let mol = parse("C1CC1CCC2CCC2").unwrap();
        let sym = MoleculeSymmetry::new(&mol);
        assert!(!sym.maps_atoms(&[(a(0), a(7))]));
        assert!(sym.maps_atoms(&[(a(0), a(1))]));
    }

    #[test]
    fn stereo_centres_and_their_neighbours_stay_fixed() {
        // Meso-like: the two stereo centres are mirror images, but the
        // symmetry used here never moves a stereo atom.
        let mol = parse("C[C@H](O)[C@@H](C)O").unwrap();
        let sym = MoleculeSymmetry::new(&mol);
        assert!(!sym.maps_atoms(&[(a(1), a(3))]));
        assert!(!sym.maps_atoms(&[(a(0), a(4))]));
        let plain = parse("CC(O)C(C)O").unwrap();
        assert!(MoleculeSymmetry::new(&plain).maps_atoms(&[(a(1), a(3))]));
    }
}

#[cfg(test)]
mod auto_trait_tests {
    /// The public symmetry handle stays shareable between threads.
    #[test]
    fn molecule_symmetry_is_send_and_sync() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<super::MoleculeSymmetry<'static>>();
    }
}
