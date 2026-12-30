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
            ..MatchConfig::ignoring_stereo()
        };
        let mut incomplete = false;
        for (index, existing) in self.conformers.iter().enumerate() {
            if existing.atom_count() != n {
                continue;
            }
            if n == 0 {
                return Ok(Some((index, 0.0)));
            }
            // The identity is always a graph automorphism. This single
            // fixed-index check is separate from the bounded VF2 traversal.
            if max_mappings > 0 && max_visits > 0 {
                let identity_rmsd = kabsch_rmsd(coords, existing, n);
                if identity_rmsd < threshold {
                    return Ok(Some((index, identity_rmsd)));
                }
            }
            let mut count = 0usize;
            let mut stopped_at_limit = false;
            let mut witness = None;
            let distance_bound = super::partial_distance_bound::PartialDistanceBound::new(
                coords, existing, threshold,
            );
            let alignment_bound = super::partial_alignment_bound::PartialAlignmentBound::new(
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
                        && alignment_bound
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
                // Another conformer can still prove duplication. Remember the
                // incomplete comparison so absence is never treated as proof.
                incomplete = true;
            }
        }
        if incomplete { Err(()) } else { Ok(None) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coords::Point3;

    #[test]
    fn identity_witness_precedes_bounded_symmetry_search() {
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CC").unwrap());
        let n = mol.atom_count();
        let mut coords = Coords3D::new_zeroed(n);
        for i in 0..n {
            coords.set(
                AtomIdx(i as u32),
                Point3::new(i as f64, (i * i) as f64, 0.0),
            );
        }
        let ensemble = ConformerEnsemble::with_conformer(mol, coords.clone()).unwrap();
        assert!(matches!(
            ensemble.find_duplicate_symmetry_witness(&coords, 0.01, 1, 1),
            Ok(Some((0, _)))
        ));
        assert!(
            ensemble
                .find_duplicate_symmetry_witness(&coords, 0.01, 0, 1)
                .is_err()
        );
        let mut different = coords;
        different.set(AtomIdx(0), Point3::new(100.0, 100.0, 0.0));
        assert!(
            ensemble
                .find_duplicate_symmetry_witness(&different, 0.01, 1, 1)
                .is_err()
        );
    }

    #[test]
    fn later_witness_survives_an_incomplete_earlier_comparison() {
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CC").unwrap());
        let n = mol.atom_count();
        let mut candidate = Coords3D::new_zeroed(n);
        let mut distant = Coords3D::new_zeroed(n);
        for i in 0..n {
            let p = Point3::new(i as f64, (i * i) as f64, (i * i * i) as f64);
            candidate.set(AtomIdx(i as u32), p);
            distant.set(
                AtomIdx(i as u32),
                Point3::new(p.x * 5.0, p.y * 5.0, p.z * 5.0),
            );
        }
        let mut ensemble = ConformerEnsemble::with_conformer(mol, distant).unwrap();
        ensemble.add_conformer(candidate.clone()).unwrap();
        let result = ensemble.find_duplicate_symmetry_witness(&candidate, 1e-7, 1, 100);
        assert!(matches!(result, Ok(Some((1, _)))), "{result:?}");
        ensemble.conformers.pop();
        assert!(
            ensemble
                .find_duplicate_symmetry_witness(&candidate, 1e-7, 1, 100)
                .is_err()
        );
    }
}
