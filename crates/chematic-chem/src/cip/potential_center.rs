//! Potential tetrahedral stereocenter screening with CIP Rule 5.

use super::*;

/// True when the bond from `center` to `neighbor` has an alternate path,
/// i.e. participates in at least one cycle. The bond itself is excluded from
/// the BFS so the direct edge cannot make the test trivially succeed.
pub(super) fn bond_is_in_ring(mol: &Molecule, center: AtomIdx, neighbor: AtomIdx) -> bool {
    let Some((bond, _)) = mol.bond_between(center, neighbor) else {
        return false;
    };
    let mut visited = HashSet::from([center]);
    let mut queue = VecDeque::from([center]);
    while let Some(current) = queue.pop_front() {
        for (next, edge) in mol.neighbors(current) {
            if edge == bond {
                continue;
            }
            if next == neighbor {
                return true;
            }
            if visited.insert(next) {
                queue.push_back(next);
            }
        }
    }
    false
}

// ---------------------------------------------------------------------------
// CIP Rule 5: stereo-descriptor tie-breaking
// ---------------------------------------------------------------------------

/// Map a provisional CIP code to a u8 token for Rule 5 comparison.
/// Only R/S matter; E/Z and unresolved centres collapse to 0.
fn stereo_token(code: Option<CipCode>) -> u8 {
    match code {
        Some(CipCode::R) => 2,
        Some(CipCode::S) => 1,
        _ => 0,
    }
}

/// Like [`cip_branch_spheres`] but collects stereo-descriptor tokens instead of
/// atom keys.  Follows identical BFS structure, phantom rules, and max depth so
/// that per-layer multisets are comparable as tiebreakers to the graph spheres.
fn cip_branch_stereo_spheres(
    mol: &Molecule,
    center: AtomIdx,
    start: AtomIdx,
    provisional: &HashMap<AtomIdx, CipCode>,
) -> Vec<Vec<u8>> {
    let mut layers: HashMap<usize, Vec<u8>> = HashMap::new();
    let max_depth = 16usize;

    layers
        .entry(1)
        .or_default()
        .push(stereo_token(provisional.get(&start).copied()));

    let mut expand_queue: VecDeque<ExpandState> = VecDeque::new();
    {
        let mut v = HashSet::new();
        v.insert(center);
        v.insert(start);
        expand_queue.push_back(ExpandState {
            node: start,
            parent: center,
            depth: 1,
            visited: v,
        });
    }

    while let Some(state) = expand_queue.pop_front() {
        if state.depth >= max_depth {
            continue;
        }
        let child_depth = state.depth + 1;

        // Double-bond phantom: emit token 0 (phantoms are non-stereogenic duplicates).
        if let Some((_, bond_to_parent)) = mol.bond_between(state.node, state.parent)
            && bond_to_parent.order == BondOrder::Double
        {
            layers.entry(child_depth).or_default().push(0u8);
        }

        for (nb, _) in mol.neighbors(state.node) {
            if nb == state.parent || nb == center {
                continue;
            }
            let token = stereo_token(provisional.get(&nb).copied());
            let layer = layers.entry(child_depth).or_default();

            if state.visited.contains(&nb) {
                // Ring revisit phantom: emit token but don't expand.
                layer.push(token);
            } else {
                layer.push(token);
                let mut child_visited = state.visited.clone();
                child_visited.insert(nb);
                expand_queue.push_back(ExpandState {
                    node: nb,
                    parent: state.node,
                    depth: child_depth,
                    visited: child_visited,
                });
            }
        }
    }

    let max_layer = layers.keys().copied().max().unwrap_or(0);
    let mut result = Vec::new();
    for d in 1..=max_layer {
        let mut layer = layers.remove(&d).unwrap_or_default();
        layer.sort_unstable_by(|a, b| b.cmp(a)); // descending
        result.push(layer);
    }
    result
}

/// RDKit's ring-constrained neutral sp3-N rule is narrower than merely
/// saying "three distinct branches": each of the three neighbors must be a
/// ring degree-2 atom, so a fused bridgehead topology is required. This
/// excludes the common fused-ring tertiary amines whose one neighbor is a
/// degree-3 junction and whose inversion remains freely accessible.
fn is_ring_constrained_nitrogen(
    mol: &Molecule,
    idx: AtomIdx,
    h: usize,
    neighbors: &[AtomIdx],
) -> bool {
    let atom = mol.atom(idx);
    atom.element.atomic_number() == 7
        && !atom.aromatic
        && atom.charge == 0
        && h == 0
        && neighbors.len() == 3
        && neighbors.iter().all(|&neighbor| {
            mol.atom(neighbor).element.atomic_number() != 1
                && mol.neighbors(neighbor).count() == 2
                && bond_is_in_ring(mol, idx, neighbor)
        })
        && !neighbors.iter().any(|&neighbor| {
            mol.neighbors(neighbor).any(|(other, bond_idx)| {
                mol.bond(bond_idx).order == BondOrder::Double
                    && matches!(mol.atom(other).element.atomic_number(), 8 | 16)
            })
        })
        && accurate_graph_branches_are_distinct(mol, idx, neighbors)
}

/// True if `idx` is a potential tetrahedral stereocenter, using CIP Rule 5
/// to break graph ties via `provisional` R/S assignments from a first pass.
///
/// Falls back to the pure-graph result when `provisional` is empty or when
/// the tie persists even after adding stereo tokens.
pub(crate) fn is_potential_stereocenter_rule5(
    mol: &Molecule,
    idx: AtomIdx,
    provisional: &HashMap<AtomIdx, CipCode>,
) -> bool {
    let atom = mol.atom(idx);
    let Some(h) = rule5_candidate_hcount(mol, idx) else {
        return false;
    };
    let mut neighbors: Vec<AtomIdx> = mol.neighbors(idx).map(|(nb, _)| nb).collect();
    for _ in 0..h {
        neighbors.push(AtomIdx(u32::MAX));
    }
    if is_ring_constrained_nitrogen(mol, idx, h, &neighbors) {
        return true;
    }
    if neighbors.len() == 3 && h == 0 && matches!(atom.element.atomic_number(), 15 | 16 | 34) {
        neighbors.push(AtomIdx(u32::MAX));
    }
    if neighbors.len() != 4 {
        return false;
    }

    if has_identical_terminal_pair(mol, idx, &neighbors) {
        return false;
    }

    // Step 1: pure-graph ranking.
    if let Some(ranks) = rank_substituents(mol, idx, &neighbors) {
        let mut r = ranks;
        r.sort_unstable();
        return r.windows(2).all(|w| w[0] != w[1]);
    }

    // The legacy pooled-sphere comparator can tie distinct carbon branches in
    // fused/bridged systems because it discards branch provenance. Re-check
    // only that unresolved carbon case with the provenance-preserving Rules
    // 1a/1b/2 comparator. This is a classification fallback, not a change to
    // the public legacy CIP labeler and not a Rule 5 guess.
    if atom.element == Element::C && accurate_graph_branches_are_distinct(mol, idx, &neighbors) {
        return true;
    }

    // Step 2: graph tie — try Rule 5 with stereo tokens.
    if provisional.is_empty() {
        return false;
    }

    rule5_substituents_distinct(mol, idx, &neighbors, provisional)
}

/// Compare four substituents by atom key, graph spheres, then stereo spheres.
fn rule5_substituents_distinct(
    mol: &Molecule,
    idx: AtomIdx,
    neighbors: &[AtomIdx],
    provisional: &HashMap<AtomIdx, CipCode>,
) -> bool {
    // Build a signature per substituent: (atom_key, graph_spheres, stereo_spheres).
    // Two substituents are indistinct iff their signatures are equal.
    // PartialEq on (u8, Option<u16>, f64) is safe: f64 values come from
    // Element::atomic_mass(), a const table with no NaN.
    //
    // AtomIdx(u32::MAX) is the virtual H sentinel (bracket-H or lone pair).
    // It is always unique (h>1 is filtered above) so we skip sphere expansion
    // for it — atom_key alone distinguishes it from all heavy-atom substituents.
    //
    // Signatures are compared lazily — atom key, then graph spheres (layer by
    // layer, see `SphereGen`), then stereo spheres (computed only when
    // needed) — which is equivalent to comparing the eager
    // `(atom_key, cip_branch_spheres, cip_branch_stereo_spheres)` tuples.
    let keys: Vec<_> = neighbors.iter().map(|&nb| atom_key(mol, nb)).collect();
    let stereo: Vec<std::cell::OnceCell<_>> = (0..neighbors.len())
        .map(|_| std::cell::OnceCell::new())
        .collect();
    let stereo_of = |k: usize| {
        stereo[k].get_or_init(|| {
            let nb = neighbors[k];
            if nb.0 == u32::MAX {
                vec![]
            } else {
                cip_branch_stereo_spheres(mol, idx, nb, provisional)
            }
        })
    };
    let spheres_equal = |a: AtomIdx, b: AtomIdx| match (a.0 == u32::MAX, b.0 == u32::MAX) {
        (true, true) => true,
        // A sentinel has no spheres; a heavy branch always has layer 1.
        (true, false) | (false, true) => false,
        (false, false) => sphere_sequences_equal(mol, idx, a, idx, b),
    };

    // All 6 pairwise pairs must be unequal for 4 distinct substituents.
    for i in 0..4 {
        for j in (i + 1)..4 {
            if keys[i] == keys[j]
                && spheres_equal(neighbors[i], neighbors[j])
                && stereo_of(i) == stereo_of(j)
            {
                return false;
            }
        }
    }
    true
}

/// Element, aromaticity, degree and hydrogen screens shared by every
/// potential-center path. Returns the implicit hydrogen count of a candidate.
fn rule5_candidate_hcount(mol: &Molecule, idx: AtomIdx) -> Option<usize> {
    let atom = mol.atom(idx);
    // Aromatic atoms are normally planar and cannot be tetrahedral centers.
    // RDKit's potential-center model is an exception for aromatic sulfur with
    // an exocyclic substituent (for example `[s+]([O-])`): its aromatic ring
    // neighbors plus the exocyclic branch form the four-site center counted by
    // CalcNumAtomStereoCenters. Keep the exception narrow; aromatic C/N/P and
    // other heteroatoms remain excluded.
    if atom.aromatic && atom.element.atomic_number() != 16 {
        return None;
    }
    if !matches!(atom.element.atomic_number(), 6 | 7 | 15 | 16 | 34) {
        return None;
    }
    // A candidate has at most one implicit hydrogen and needs at least
    // three explicit neighbors for either a four-site center or the
    // three-neighbor nitrogen/phosphorus/chalcogen special cases.
    if !(3..=4).contains(&mol.degree(idx)) {
        return None;
    }
    let h = implicit_hcount(mol, idx);
    if h > 1 || (atom.element.atomic_number() == 6 && mol.degree(idx) == 3 && h == 0) {
        return None;
    }
    Some(h as usize)
}

/// Identical terminal substituents cannot be distinguished by graph
/// ranking or by Rule 5 when neither has a tetrahedral descriptor.
fn has_identical_terminal_pair(mol: &Molecule, idx: AtomIdx, neighbors: &[AtomIdx]) -> bool {
    for (i, &a) in neighbors.iter().enumerate() {
        if a.0 == u32::MAX || mol.degree(a) != 1 || mol.atom(a).chirality.is_tetrahedral() {
            continue;
        }
        for &b in &neighbors[i + 1..] {
            if b.0 == u32::MAX || mol.degree(b) != 1 || mol.atom(a) != mol.atom(b) {
                continue;
            }
            let bond_a = mol.bond_between(idx, a).map(|(_, bond)| bond.order);
            let bond_b = mol.bond_between(idx, b).map(|(_, bond)| bond.order);
            if bond_a.is_some() && bond_a == bond_b {
                return true;
            }
        }
    }
    false
}

fn accurate_graph_branches_are_distinct(
    mol: &Molecule,
    center: AtomIdx,
    neighbors: &[AtomIdx],
) -> bool {
    let mut graph =
        match chematic_cip::CipDigraph::new(mol, center, chematic_cip::CipBudget::default_budget())
        {
            Ok(graph) => graph,
            Err(_) => return false,
        };
    let root_children = match graph.expand_children(graph.root()) {
        Ok(children) => children,
        Err(_) => return false,
    };
    if root_children.len() != neighbors.len() {
        return false;
    }
    let mut context = chematic_cip::CompareContext::new();
    match chematic_cip::rank_children(&mut graph, &root_children, &mut context) {
        Ok(groups) => groups.iter().all(|group| group.len() == 1),
        Err(_) => false,
    }
}
