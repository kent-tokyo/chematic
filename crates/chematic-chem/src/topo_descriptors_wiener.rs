//! Wiener index summation on the heavy-atom graph.
//!
//! Trees are summed from subtree sizes. Otherwise pendant trees are pruned
//! into vertex weights on the 2-core, which is then summed either around a
//! single cycle or with a 64-source bit-parallel BFS.

use super::HeavyAdjacency;

/// Sum of pairwise shortest-path distances over all components.
pub(super) fn wiener_sum(adjacent: &HeavyAdjacency, n: usize) -> u64 {
    let mut parent = vec![usize::MAX; n];
    let mut sizes = vec![1u64; n];
    let mut queue = Vec::with_capacity(n);
    let mut sum = 0u64;
    for root in 0..n {
        if parent[root] != usize::MAX {
            continue;
        }
        let degrees = bfs_component(adjacent, root, &mut parent, &mut queue);
        if degrees / 2 != queue.len() - 1 {
            sum += cyclic_component_sum(adjacent, n, &queue, &mut sizes);
            continue;
        }
        let count = queue.len() as u64;
        for &u in queue.iter().skip(1).rev() {
            sum += sizes[u] * (count - sizes[u]);
            sizes[parent[u]] += sizes[u];
        }
    }
    sum
}

/// Collect `root`'s component in BFS order; returns the sum of degrees.
fn bfs_component(
    adjacent: &HeavyAdjacency,
    root: usize,
    parent: &mut [usize],
    queue: &mut Vec<usize>,
) -> usize {
    parent[root] = root;
    queue.clear();
    queue.push(root);
    let mut head = 0;
    let mut degrees = 0;
    while head < queue.len() {
        let u = queue[head];
        head += 1;
        degrees += adjacent[u].len();
        for &v in &adjacent[u] {
            if parent[v] == usize::MAX {
                parent[v] = u;
                queue.push(v);
            }
        }
    }
    degrees
}

/// Wiener sum of a component that contains at least one cycle.
fn cyclic_component_sum(
    adjacent: &HeavyAdjacency,
    n: usize,
    component: &[usize],
    sizes: &mut [u64],
) -> u64 {
    let mut degree: Vec<usize> = (0..n).map(|u| adjacent[u].len()).collect();
    let mut sum = prune_pendant_trees(adjacent, component, &mut degree, sizes);
    let core: Vec<usize> = component
        .iter()
        .copied()
        .filter(|&u| degree[u] > 0)
        .collect();
    // A single cycle has distances determined by positions around it.
    if core.len() >= 3 && core.iter().all(|&u| degree[u] == 2) {
        sum += single_cycle_sum(adjacent, &core, &degree, sizes);
    } else {
        sum += core_bfs_sum(adjacent, n, &core, &degree, sizes);
    }
    sum
}

/// Remove pendant trees and count the contribution of each bridge.
/// Their vertex counts become weights on the remaining 2-core.
fn prune_pendant_trees(
    adjacent: &HeavyAdjacency,
    component: &[usize],
    degree: &mut [usize],
    sizes: &mut [u64],
) -> u64 {
    let count = component.len() as u64;
    let mut sum = 0u64;
    let mut leaves: Vec<usize> = component
        .iter()
        .copied()
        .filter(|&u| degree[u] == 1)
        .collect();
    let mut next_leaf = 0;
    while next_leaf < leaves.len() {
        let u = leaves[next_leaf];
        next_leaf += 1;
        if degree[u] != 1 {
            continue;
        }
        let v = adjacent[u]
            .iter()
            .copied()
            .find(|&v| degree[v] > 0)
            .expect("leaf neighbor");
        sum += sizes[u] * (count - sizes[u]);
        sizes[v] += sizes[u];
        degree[u] = 0;
        degree[v] -= 1;
        if degree[v] == 1 {
            leaves.push(v);
        }
    }
    sum
}

/// Weighted Wiener sum around a 2-core that is a single cycle.
fn single_cycle_sum(
    adjacent: &HeavyAdjacency,
    core: &[usize],
    degree: &[usize],
    sizes: &[u64],
) -> u64 {
    let mut ring = Vec::with_capacity(core.len());
    let mut current = core[0];
    let mut previous = usize::MAX;
    loop {
        ring.push(current);
        let next = adjacent[current]
            .iter()
            .copied()
            .find(|&v| degree[v] > 0 && v != previous)
            .expect("cycle neighbor");
        if next == ring[0] {
            break;
        }
        previous = current;
        current = next;
    }
    let mut sum = 0u64;
    for i in 0..ring.len() {
        for j in (i + 1)..ring.len() {
            let d = (j - i).min(ring.len() - (j - i));
            sum += sizes[ring[i]] * sizes[ring[j]] * d as u64;
        }
    }
    sum
}

/// Weighted Wiener sum over a general 2-core, 64 BFS sources at a time.
fn core_bfs_sum(
    adjacent: &HeavyAdjacency,
    n: usize,
    core: &[usize],
    degree: &[usize],
    sizes: &[u64],
) -> u64 {
    let mut sum = 0u64;
    let mut seen = vec![0u64; n];
    let mut frontier = vec![0u64; n];
    let mut pending = vec![0u64; n];
    for sources in core.chunks(64) {
        seen.fill(0);
        frontier.fill(0);
        for (bit, &u) in sources.iter().enumerate() {
            frontier[u] = 1u64 << bit;
            seen[u] = frontier[u];
        }
        let mut distance = 0u64;
        loop {
            pending.fill(0);
            for &u in core {
                let mask = frontier[u];
                if mask != 0 {
                    for &v in &adjacent[u] {
                        if degree[v] > 0 {
                            pending[v] |= mask;
                        }
                    }
                }
            }
            distance += 1;
            let mut any = false;
            for &v in core {
                let mut fresh = pending[v] & !seen[v];
                frontier[v] = fresh;
                seen[v] |= fresh;
                any |= fresh != 0;
                while fresh != 0 {
                    let source = sources[fresh.trailing_zeros() as usize];
                    if source < v {
                        sum += sizes[source] * sizes[v] * distance;
                    }
                    fresh &= fresh - 1;
                }
            }
            if !any {
                break;
            }
        }
    }
    sum
}
