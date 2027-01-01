//! How well Morgan/ECFP fingerprints tell molecules apart.
//!
//! Two different molecules can share a fingerprint for two different reasons,
//! and the report keeps them apart:
//!
//! - the **representation** does not separate them: their unfolded
//!   environment ids are already equal, so no bit width would help;
//! - **folding** does: their unfolded ids differ but their folded bits do not.
//!
//! "Different molecules" means different canonical SMILES, stereo included.

use chematic_core::Molecule;
use chematic_smiles::canonical_smiles;
use rustc_hash::{FxHashMap, FxHashSet};

use crate::count_similarity::sorted_counts;
use crate::ecfp::{EcfpConfig, ecfp, morgan_fp_counts};

/// Collisions of one representation over a set of distinct molecules.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CollisionStats {
    /// Number of different fingerprints.
    pub distinct_fingerprints: usize,
    /// Number of molecules that share their fingerprint with another one.
    pub colliding_molecules: usize,
}

impl CollisionStats {
    fn of<K: std::hash::Hash + Eq>(keys: impl Iterator<Item = K>) -> Self {
        let mut sizes: FxHashMap<K, usize> = FxHashMap::default();
        for key in keys {
            *sizes.entry(key).or_insert(0) += 1;
        }
        Self {
            distinct_fingerprints: sizes.len(),
            colliding_molecules: sizes.values().filter(|&&size| size > 1).sum(),
        }
    }
}

/// The result of [`fingerprint_quality`].
#[derive(Debug, Clone)]
pub struct FingerprintQualityReport {
    /// Distinct molecules measured.
    pub molecules: usize,
    /// Inputs skipped because an earlier one had the same canonical SMILES.
    pub duplicates: usize,
    /// Unfolded environment ids with their counts.
    pub unfolded_counts: CollisionStats,
    /// Unfolded environment ids without counts: the limit of any bit width.
    pub unfolded_bits: CollisionStats,
    /// ECFP folded to each requested width, in the order requested.
    pub folded: Vec<(usize, CollisionStats)>,
    /// Molecules that have at least one stereoisomer in the set.
    pub stereoisomers: usize,
    /// Of those, how many a 2048-bit chiral ECFP tells apart from every one of
    /// their stereoisomers. Without chirality none of them are told apart.
    pub stereoisomers_separated_by_chirality: usize,
}

impl FingerprintQualityReport {
    /// Share of molecules that collide only because of folding to `stats`.
    pub fn folding_collision_rate(&self, stats: CollisionStats) -> f64 {
        if self.molecules == 0 {
            return 0.0;
        }
        let extra = stats
            .colliding_molecules
            .saturating_sub(self.unfolded_bits.colliding_molecules);
        extra as f64 / self.molecules as f64
    }

    /// The smallest measured width whose folding collision rate is at most
    /// `tolerance`, or `None` if no measured width is.
    pub fn recommended_nbits(&self, tolerance: f64) -> Option<usize> {
        self.folded
            .iter()
            .filter(|&&(_, stats)| self.folding_collision_rate(stats) <= tolerance)
            .map(|&(nbits, _)| nbits)
            .min()
    }
}

/// Canonical SMILES of the molecule with every stereo mark removed.
fn without_stereo(smiles: &str) -> String {
    let stripped = smiles.replace(['@', '/', '\\'], "");
    chematic_smiles::parse(&stripped)
        .map(|mol| canonical_smiles(&mol))
        .unwrap_or(stripped)
}

/// Measure collisions of Morgan fingerprints of the given `radius` over
/// `molecules`, folded to each width in `widths`. Zero widths are ignored.
///
/// The folded bits are those of [`ecfp`] with the same radius and width. The
/// chiral comparison uses [`ecfp`]'s fixed 2048 bits.
pub fn fingerprint_quality(
    molecules: &[Molecule],
    radius: u32,
    widths: &[usize],
) -> FingerprintQualityReport {
    let mut seen: FxHashSet<String> = FxHashSet::default();
    let mut distinct: Vec<&Molecule> = Vec::new();
    let mut stereo_parents: Vec<String> = Vec::new();
    for mol in molecules {
        let smiles = canonical_smiles(mol);
        let parent = without_stereo(&smiles);
        if seen.insert(smiles) {
            distinct.push(mol);
            stereo_parents.push(parent);
        }
    }

    let counts: Vec<Vec<(u64, u32)>> = distinct
        .iter()
        .map(|mol| sorted_counts(&morgan_fp_counts(mol, radius)))
        .collect();

    let folded = widths
        .iter()
        .filter(|&&nbits| nbits > 0)
        .map(|&nbits| {
            let stats = CollisionStats::of(counts.iter().map(|ids| {
                let mut bits: Vec<u64> = ids.iter().map(|&(id, _)| id % nbits as u64).collect();
                bits.sort_unstable();
                bits.dedup();
                bits
            }));
            (nbits, stats)
        })
        .collect();

    let mut families: FxHashMap<&str, Vec<usize>> = FxHashMap::default();
    for (i, parent) in stereo_parents.iter().enumerate() {
        families.entry(parent).or_default().push(i);
    }
    let chiral = EcfpConfig {
        radius,
        use_chirality: true,
        ..EcfpConfig::default()
    };
    let mut stereoisomers = 0;
    let mut separated = 0;
    for family in families.values().filter(|family| family.len() > 1) {
        let fps: Vec<_> = family.iter().map(|&i| ecfp(distinct[i], &chiral)).collect();
        stereoisomers += family.len();
        separated += fps
            .iter()
            .filter(|fp| fps.iter().filter(|other| other == fp).count() == 1)
            .count();
    }

    FingerprintQualityReport {
        molecules: distinct.len(),
        duplicates: molecules.len() - distinct.len(),
        unfolded_counts: CollisionStats::of(counts.iter()),
        unfolded_bits: CollisionStats::of(
            counts
                .iter()
                .map(|ids| ids.iter().map(|&(id, _)| id).collect::<Vec<_>>()),
        ),
        folded,
        stereoisomers,
        stereoisomers_separated_by_chirality: separated,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mols(smiles: &[&str]) -> Vec<Molecule> {
        smiles
            .iter()
            .map(|s| chematic_smiles::parse(s).unwrap())
            .collect()
    }

    #[test]
    fn counts_separate_what_bits_cannot() {
        // Long alkanes share every environment and differ only in how often.
        let report = fingerprint_quality(&mols(&["CCCCCCCCCC", "CCCCCCCCCCCC"]), 2, &[2048]);
        assert_eq!(report.unfolded_bits.colliding_molecules, 2);
        assert_eq!(report.unfolded_counts.colliding_molecules, 0);
        // The representation is at fault, not the folding.
        assert_eq!(report.folding_collision_rate(report.folded[0].1), 0.0);
    }

    #[test]
    fn folding_collisions_are_reported_separately() {
        let report = fingerprint_quality(&mols(&["CCO", "CCN", "c1ccccc1"]), 2, &[1, 2048, 0]);
        assert_eq!(report.unfolded_bits.colliding_molecules, 0);
        assert_eq!(report.folded.len(), 2);
        assert_eq!(report.folded[0].1.colliding_molecules, 3);
        assert_eq!(report.folding_collision_rate(report.folded[0].1), 1.0);
        assert_eq!(report.recommended_nbits(0.0), Some(2048));
    }

    #[test]
    fn duplicates_and_stereoisomers() {
        let report = fingerprint_quality(
            &mols(&["N[C@@H](C)C(=O)O", "N[C@H](C)C(=O)O", "OC(=O)[C@@H](N)C"]),
            2,
            &[2048],
        );
        assert_eq!(report.molecules, 2);
        assert_eq!(report.duplicates, 1);
        assert_eq!(report.stereoisomers, 2);
        assert_eq!(report.stereoisomers_separated_by_chirality, 2);
        assert_eq!(report.unfolded_counts.colliding_molecules, 2);
    }

    #[test]
    fn folded_bits_are_those_of_ecfp() {
        for mol in mols(&["CC(=O)Oc1ccccc1C(=O)O", "C1CC2CCC1CC2"]) {
            let mut expected = crate::BitVec2048::new();
            for &id in morgan_fp_counts(&mol, 2).keys() {
                expected.set((id % 2048) as usize);
            }
            assert_eq!(ecfp(&mol, &EcfpConfig::default()), expected);
        }
    }
}
