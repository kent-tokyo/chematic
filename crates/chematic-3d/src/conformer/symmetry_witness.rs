//! Bounded witness search for symmetry-aware ensemble pruning.
use super::*;
use chematic_smarts::for_each_embedding_until_pruned;

impl ConformerEnsemble {
    /// Find a symmetry-consistent witness below threshold without collecting
    /// all mappings. A missing witness is authoritative only if every search
    /// completed; exceeding a budget returns an error, never a false negative.
    pub(crate) fn find_duplicate_symmetry_witness(
        &self,
        coords: &Coords3D,
        threshold: f64,
        max_mappings: usize,
        max_visits: u64,
    ) -> Result<Option<(usize, f64)>, ()> {
        let n = self.mol.atom_count();
        if threshold <= 0.0 || coords.atom_count() != n {
            return Ok(None);
        }
        let query = molecule_self_query(&self.mol);
        let config = MatchConfig {
            uniquify: false,
            max_visit_budget: Some(max_visits),
            ..MatchConfig::default()
        };
        for (index, existing) in self.conformers.iter().enumerate() {
            if existing.atom_count() != n {
                continue;
            }
            if n == 0 {
                return Ok(Some((index, 0.0)));
            }
            let mut count = 0usize;
            let mut stopped_at_limit = false;
            let mut witness = None;
            let distance_bound = super::partial_distance_bound::PartialDistanceBound::new(
                coords, existing, threshold,
            );
            let exhausted = for_each_embedding_until_pruned(
                &query,
                &self.mol,
                &config,
                |mapping, depth| {
                    distance_bound
                        .as_ref()
                        .is_none_or(|bound| bound.may_extend(mapping, depth))
                },
                |mapping| {
                    if count == max_mappings {
                        stopped_at_limit = true;
                        return false;
                    }
                    count += 1;
                    let mut relabelled = Coords3D::new_zeroed(n);
                    for (i, &target) in mapping.iter().enumerate() {
                        relabelled.set(AtomIdx(i as u32), existing.get(AtomIdx(target)));
                    }
                    let rmsd = kabsch_rmsd(coords, &relabelled, n);
                    if rmsd < threshold {
                        witness = Some(rmsd);
                        false
                    } else {
                        true
                    }
                },
            );
            if let Some(rmsd) = witness {
                return Ok(Some((index, rmsd)));
            }
            if exhausted || stopped_at_limit {
                return Err(());
            }
        }
        Ok(None)
    }
}
