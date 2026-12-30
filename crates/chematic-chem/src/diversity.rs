//! Diversity picking and clustering algorithms.
//!
//! Functions accept a `sim_fn` closure so callers can supply any Tanimoto
//! variant (e.g. `chematic_fp::tanimoto_topo_path`).

use chematic_core::Molecule;

/// Cluster a lower-triangular distance array using RDKit's default Butina ordering.
/// Distances are ordered by row: (1, 0), (2, 0), (2, 1), and so on.
pub fn butina_cluster_distances(
    distances: &[f64],
    n: usize,
    cutoff: f64,
) -> Result<Vec<Vec<usize>>, &'static str> {
    let expected = n
        .checked_mul(n.saturating_sub(1))
        .and_then(|v| v.checked_div(2));
    if expected != Some(distances.len()) {
        return Err("distance array length must equal n * (n - 1) / 2");
    }
    if !cutoff.is_finite() || cutoff < 0.0 || distances.iter().any(|d| !d.is_finite() || *d < 0.0) {
        return Err("distances and cutoff must be finite and nonnegative");
    }
    let mut neighbors = vec![Vec::new(); n];
    let mut offset = 0;
    for i in 0..n {
        for j in 0..i {
            if distances[offset] <= cutoff {
                neighbors[i].push(j);
                neighbors[j].push(i);
            }
            offset += 1;
        }
    }
    for list in &mut neighbors {
        list.sort_unstable();
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_unstable_by_key(|&i| (std::cmp::Reverse(neighbors[i].len()), std::cmp::Reverse(i)));
    let mut seen = vec![false; n];
    let mut clusters = Vec::new();
    for &i in &order {
        if seen[i] || neighbors[i].is_empty() {
            continue;
        }
        let mut cluster = vec![i];
        seen[i] = true;
        for &j in &neighbors[i] {
            if !seen[j] {
                seen[j] = true;
                cluster.push(j);
            }
        }
        clusters.push(cluster);
    }
    for i in order {
        if !seen[i] {
            clusters.push(vec![i]);
        }
    }
    Ok(clusters)
}

/// MaxMin diversity picking.
///
/// Returns the indices of `n` maximally diverse molecules from `mols`.
/// The first picked molecule is the one with the highest internal diversity
/// (maximum minimum distance to all others); subsequent picks maximise the
/// minimum distance to already-selected molecules.
///
/// `sim_fn(a, b) -> f64` must return a value in [0, 1] (Tanimoto-like).
/// Distance is `1 - sim`.
///
/// If `n >= mols.len()`, all indices are returned in selection order.
pub fn maxmin_picks<F>(mols: &[Molecule], n: usize, sim_fn: F) -> Vec<usize>
where
    F: Fn(&Molecule, &Molecule) -> f64,
{
    maxmin_picks_by(mols, n, sim_fn)
}

/// Select diverse entries using the supplied similarity function.
pub fn maxmin_picks_by<T, F>(mols: &[T], n: usize, sim_fn: F) -> Vec<usize>
where
    F: Fn(&T, &T) -> f64,
{
    maxmin_picks_from_by(mols, n, None, sim_fn)
}

/// [`maxmin_picks_by`] with a chosen first pick.
///
/// Giving `first` skips the seed scan, which compares every pair, so that the
/// whole selection takes `n * mols.len()` comparisons. `None` keeps the
/// default seed. A `first` outside `mols` selects nothing.
pub fn maxmin_picks_from_by<T, F>(
    mols: &[T],
    n: usize,
    first: Option<usize>,
    sim_fn: F,
) -> Vec<usize>
where
    F: Fn(&T, &T) -> f64,
{
    if mols.is_empty() || n == 0 || first.is_some_and(|i| i >= mols.len()) {
        return Vec::new();
    }
    let n = n.min(mols.len());

    // min_dist[i] = minimum distance from mol i to any already-selected mol.
    let mut min_dist: Vec<f64> = vec![f64::MAX; mols.len()];

    // Seed: pick the molecule with highest average distance to all others
    // (most "isolated"). A cheap O(n²) seed scan; each sum is computed once.
    let totals: Vec<f64> = if first.is_none() && mols.len() > 1 {
        mols.iter()
            .map(|a| mols.iter().map(|m| 1.0 - sim_fn(a, m)).sum())
            .collect()
    } else {
        Vec::new()
    };
    let seed = first.unwrap_or_else(|| {
        (0..totals.len())
            .max_by(|&a, &b| totals[a].partial_cmp(&totals[b]).unwrap())
            .unwrap_or(0)
    });

    let mut picked = vec![seed];
    let mut is_picked = vec![false; mols.len()];
    is_picked[seed] = true;

    // Update min_dist for seed.
    for i in 0..mols.len() {
        let d = 1.0 - sim_fn(&mols[seed], &mols[i]);
        if d < min_dist[i] {
            min_dist[i] = d;
        }
    }

    while picked.len() < n {
        // Next pick: mol with maximum min_dist (most distant from all selected).
        let next = (0..mols.len())
            .filter(|&i| !is_picked[i])
            .max_by(|&a, &b| min_dist[a].partial_cmp(&min_dist[b]).unwrap())
            .unwrap();

        picked.push(next);
        is_picked[next] = true;

        // Update min_dist.
        for i in 0..mols.len() {
            let d = 1.0 - sim_fn(&mols[next], &mols[i]);
            if d < min_dist[i] {
                min_dist[i] = d;
            }
        }
    }

    picked
}

/// Butina clustering (Taylor-Butina).
///
/// Returns clusters as `Vec<Vec<usize>>` where each inner Vec contains the
/// indices of molecules in that cluster (centroid first). Clusters are ordered
/// by size (largest first).
///
/// `cutoff` is a similarity threshold in [0, 1]; molecules within `cutoff`
/// Tanimoto similarity of the centroid belong to the same cluster.
/// Common default: 0.65 (Tanimoto similarity ≥ 0.65 → same cluster).
pub fn butina_cluster<F>(mols: &[Molecule], cutoff: f64, sim_fn: F) -> Vec<Vec<usize>>
where
    F: Fn(&Molecule, &Molecule) -> f64,
{
    butina_cluster_by(mols, cutoff, sim_fn)
}

/// Cluster entries using the supplied similarity function.
pub fn butina_cluster_by<T, F>(mols: &[T], cutoff: f64, sim_fn: F) -> Vec<Vec<usize>>
where
    F: Fn(&T, &T) -> f64,
{
    if mols.is_empty() {
        return Vec::new();
    }

    // Build neighbour lists: for each mol, which others are ≥ cutoff similar.
    let n = mols.len();
    let mut neighbours: Vec<Vec<u32>> = vec![Vec::new(); n];
    for i in 0..n {
        for j in (i + 1)..n {
            if sim_fn(&mols[i], &mols[j]) >= cutoff {
                neighbours[i].push(j as u32);
                neighbours[j].push(i as u32);
            }
        }
    }
    butina_cluster_neighbors(&neighbours)
}

/// The clustering step of [`butina_cluster_by`], for neighbour lists computed
/// elsewhere (in parallel, say).
///
/// `neighbours[i]` lists, in ascending order, the entries within the cutoff of
/// `i`; the relation is symmetric and excludes `i` itself. Every index must be
/// below `neighbours.len()`, else this panics.
pub fn butina_cluster_neighbors(neighbours: &[Vec<u32>]) -> Vec<Vec<usize>> {
    let n = neighbours.len();
    // Butina: repeatedly pick the mol with most neighbours as centroid,
    // remove it and its neighbours from the pool.
    let mut assigned = vec![false; n];
    let mut clusters: Vec<Vec<usize>> = Vec::new();
    // Unassigned neighbours of each mol, updated as mols are assigned.
    let mut free: Vec<usize> = neighbours.iter().map(Vec::len).collect();

    // Find unassigned mol with most unassigned neighbours.
    while let Some(centroid) = (0..n).filter(|&i| !assigned[i]).max_by_key(|&i| free[i]) {
        let mut cluster = vec![centroid];
        assigned[centroid] = true;

        for &nb in &neighbours[centroid] {
            let nb = nb as usize;
            if !assigned[nb] {
                cluster.push(nb);
                assigned[nb] = true;
            }
        }
        for &member in &cluster {
            for &nb in &neighbours[member] {
                free[nb as usize] -= 1;
            }
        }

        clusters.push(cluster);
    }

    clusters.sort_by_key(|b| std::cmp::Reverse(b.len()));
    clusters
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    fn sim(a: &Molecule, b: &Molecule) -> f64 {
        chematic_fp::tanimoto_topo_path(a, b)
    }

    #[test]
    fn maxmin_picks_correct_count() {
        let smiles = ["c1ccccc1", "CC(=O)O", "CCN", "c1ccncc1", "CCCO"];
        let mols: Vec<Molecule> = smiles.iter().map(|s| parse(s).unwrap()).collect();
        let picked = maxmin_picks(&mols, 3, sim);
        assert_eq!(picked.len(), 3);
        // No duplicates.
        let mut sorted = picked.clone();
        sorted.sort();
        sorted.dedup();
        assert_eq!(sorted.len(), 3);
    }

    #[test]
    fn maxmin_clamps_to_mol_count() {
        let mols: Vec<Molecule> = ["C", "CC"].iter().map(|s| parse(s).unwrap()).collect();
        assert_eq!(maxmin_picks(&mols, 100, sim).len(), 2);
    }

    #[test]
    fn butina_identical_molecules_one_cluster() {
        let mols: Vec<Molecule> = (0..3).map(|_| parse("c1ccccc1").unwrap()).collect();
        let clusters = butina_cluster(&mols, 0.5, sim);
        // All identical → one cluster of size 3.
        assert_eq!(clusters.len(), 1);
        assert_eq!(clusters[0].len(), 3);
    }

    #[test]
    fn butina_dissimilar_molecules_separate_clusters() {
        let smiles = ["c1ccccc1", "CCCCCCC", "c1ccncc1", "NCCN"];
        let mols: Vec<Molecule> = smiles.iter().map(|s| parse(s).unwrap()).collect();
        let clusters = butina_cluster(&mols, 0.8, sim);
        // At high cutoff, each mol should be its own cluster.
        assert_eq!(clusters.len(), smiles.len());
    }

    #[test]
    fn butina_all_molecules_assigned() {
        let smiles = ["c1ccccc1", "CC(=O)O", "CCN", "c1ccncc1", "CCCO"];
        let mols: Vec<Molecule> = smiles.iter().map(|s| parse(s).unwrap()).collect();
        let clusters = butina_cluster(&mols, 0.5, sim);
        let total: usize = clusters.iter().map(|c| c.len()).sum();
        assert_eq!(total, mols.len());
    }

    #[test]
    fn butina_distances_matches_rdkit_cluster_data() {
        // RDKit 2026.09.2: Butina.ClusterData(d, 5, 0.25, isDistData=True)
        // -> ((1, 0, 2), (4, 3))
        let d = [0.1, 0.5, 0.2, 0.9, 0.9, 0.9, 0.3, 0.9, 0.9, 0.05];
        let clusters = butina_cluster_distances(&d, 5, 0.25).unwrap();
        assert_eq!(clusters, vec![vec![1, 0, 2], vec![4, 3]]);
    }

    #[test]
    fn butina_distances_singletons_in_reverse_index_order() {
        // RDKit: ClusterData([0.9]*3, 3, 0.25, isDistData=True) -> ((2,), (1,), (0,))
        let clusters = butina_cluster_distances(&[0.9, 0.9, 0.9], 3, 0.25).unwrap();
        assert_eq!(clusters, vec![vec![2], vec![1], vec![0]]);
        // RDKit: ClusterData([], 1, ...) -> ((0,),)
        assert_eq!(
            butina_cluster_distances(&[], 1, 0.25).unwrap(),
            vec![vec![0]]
        );
        assert!(butina_cluster_distances(&[], 0, 0.25).unwrap().is_empty());
    }

    #[test]
    fn butina_distances_rejects_bad_input() {
        assert!(butina_cluster_distances(&[0.1, 0.2], 3, 0.5).is_err());
        assert!(butina_cluster_distances(&[0.1], 2, f64::NAN).is_err());
        assert!(butina_cluster_distances(&[0.1], 2, -0.1).is_err());
        assert!(butina_cluster_distances(&[-0.1], 2, 0.5).is_err());
        assert!(butina_cluster_distances(&[f64::INFINITY], 2, 0.5).is_err());
        assert!(butina_cluster_distances(&[], usize::MAX, 0.5).is_err());
    }

    #[test]
    fn diversity_empty_inputs() {
        assert!(maxmin_picks(&[], 3, sim).is_empty());
        let mols = vec![parse("C").unwrap()];
        assert!(maxmin_picks(&mols, 0, sim).is_empty());
        assert!(butina_cluster(&[], 0.5, sim).is_empty());
    }

    /// The unoptimised definitions of both selections, over plain numbers.
    fn reference_maxmin(v: &[f64], n: usize, sim: impl Fn(&f64, &f64) -> f64) -> Vec<usize> {
        let total = |a: usize| v.iter().map(|m| 1.0 - sim(&v[a], m)).sum::<f64>();
        let seed = (0..v.len())
            .max_by(|&a, &b| total(a).partial_cmp(&total(b)).unwrap())
            .unwrap();
        let mut picked = vec![seed];
        while picked.len() < n.min(v.len()) {
            let nearest = |i: usize| {
                picked
                    .iter()
                    .map(|&p| 1.0 - sim(&v[p], &v[i]))
                    .fold(f64::MAX, f64::min)
            };
            let next = (0..v.len())
                .filter(|i| !picked.contains(i))
                .max_by(|&a, &b| nearest(a).partial_cmp(&nearest(b)).unwrap())
                .unwrap();
            picked.push(next);
        }
        picked
    }

    fn reference_butina(
        v: &[f64],
        cutoff: f64,
        sim: impl Fn(&f64, &f64) -> f64,
    ) -> Vec<Vec<usize>> {
        let near: Vec<Vec<usize>> = (0..v.len())
            .map(|i| {
                (0..v.len())
                    .filter(|&j| j != i && sim(&v[i], &v[j]) >= cutoff)
                    .collect()
            })
            .collect();
        let mut assigned = vec![false; v.len()];
        let mut clusters = Vec::new();
        while let Some(c) = (0..v.len())
            .filter(|&i| !assigned[i])
            .max_by_key(|&i| near[i].iter().filter(|&&j| !assigned[j]).count())
        {
            let mut cluster = vec![c];
            cluster.extend(near[c].iter().filter(|&&j| !assigned[j]));
            for &m in &cluster {
                assigned[m] = true;
            }
            clusters.push(cluster);
        }
        clusters.sort_by_key(|b| std::cmp::Reverse(b.len()));
        clusters
    }

    #[test]
    fn maxmin_from_a_given_first_pick() {
        let values = [0.0_f64, 0.1, 0.9, 0.5];
        let sim = |a: &f64, b: &f64| 1.0 - (a - b).abs();
        assert_eq!(maxmin_picks_from_by(&values, 3, Some(1), sim), [1, 2, 3]);
        assert!(maxmin_picks_from_by(&values, 3, Some(4), sim).is_empty());
    }

    #[test]
    fn selections_match_their_unoptimised_definitions() {
        // Few distinct values, so that ties are common.
        let values: Vec<f64> = (0..60_u32).map(|i| f64::from(i * 37 % 23) / 23.0).collect();
        let sim = |a: &f64, b: &f64| 1.0 - (a - b).abs();
        for size in [1, 2, 3, 17, 60] {
            let v = &values[..size];
            for n in [1, 2, 5, 60] {
                assert_eq!(maxmin_picks_by(v, n, sim), reference_maxmin(v, n, sim));
            }
            for cutoff in [0.0, 0.5, 0.9, 1.0, 1.1] {
                assert_eq!(
                    butina_cluster_by(v, cutoff, sim),
                    reference_butina(v, cutoff, sim)
                );
            }
        }
    }
}
