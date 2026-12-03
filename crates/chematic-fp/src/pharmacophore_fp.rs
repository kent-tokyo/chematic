//! Pharmacophore fingerprints for virtual screening and similarity search.
//!
//! Converts pharmacophore features (detected by `chematic_perception::detect_features`)
//! into 2D fingerprints suitable for molecular property prediction and lead discovery.
//! For 3D fingerprints, see `chematic-3d::pharmacophore_fp_3d`.
//!
//! **2D Pharmacophore FP**: Feature types + feature-feature distances (2D topological)

use crate::bitvec::BitVec2048;
use chematic_core::Molecule;
use chematic_perception::{FeatureType, detect_features};

/// Bit layout of the 2D/3D pharmacophore fingerprints.
///
/// Stored fingerprints should be saved together with this version so they are
/// only compared with fingerprints of the same layout.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum PharmacophoreFpVersion {
    /// Layout shipped up to chematic 1.2.12.
    ///
    /// Only the 6 feature pairs that contain a donor get distance bits (the
    /// other 15 pair offsets fall past bit 2047 and are dropped), so e.g.
    /// o-, m- and p-xylene give the same fingerprint. Kept so fingerprints
    /// stored with older releases can still be reproduced.
    V1,
    /// All 21 unordered feature-type pairs get their own distance bins.
    ///
    /// - Bits 0-5: feature type presence (Donor, Acceptor, Aromatic,
    ///   Hydrophobic, Positive, Negative)
    /// - Bits 6..6 + 21 * B: pair `(a, b)` with `a <= b` at offset
    ///   `6 + pair_index(a, b) * B`, where `pair_index` enumerates the upper
    ///   triangle row by row ((0,0)=0, (0,1)=1, ..., (5,5)=20).
    ///
    /// 2D: `B = 24` topological distance bins (0-19 bonds exact, then 20-24,
    /// 25-29, 30-39, 40+). 3D: `B = 36` Euclidean bins (0.5 Å steps below
    /// 15 Å, then 2.5 Å steps up to 27.5 Å, then one open bin).
    /// Remaining bits up to 2047 stay zero.
    #[default]
    V2,
}

impl PharmacophoreFpVersion {
    /// Latest layout (the default).
    pub const LATEST: Self = Self::V2;

    /// Numeric format version (1 or 2).
    pub fn number(self) -> u32 {
        match self {
            Self::V1 => 1,
            Self::V2 => 2,
        }
    }

    /// Parse a numeric format version.
    pub fn from_number(version: u32) -> Option<Self> {
        match version {
            1 => Some(Self::V1),
            2 => Some(Self::V2),
            _ => None,
        }
    }
}

/// Number of feature types used by the pharmacophore fingerprints.
pub const PHARMACOPHORE_FEATURE_TYPES: usize = 6;
/// Number of unordered feature-type pairs (6 * 7 / 2).
pub const PHARMACOPHORE_FEATURE_PAIRS: usize = 21;
/// Distance bins per pair in the 2D V2 layout.
pub const PHARMACOPHORE_2D_V2_BINS: usize = 24;

/// Index of the unordered feature-type pair `(a, b)` in `0..21`
/// (upper triangle, row by row). Arguments may be given in any order.
pub fn pharmacophore_pair_index(a: usize, b: usize) -> usize {
    let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
    debug_assert!(hi < PHARMACOPHORE_FEATURE_TYPES);
    // Rows 0..lo hold 6 + 5 + ... + (6 - lo + 1) entries.
    lo * PHARMACOPHORE_FEATURE_TYPES - lo * lo.saturating_sub(1) / 2 + (hi - lo)
}

/// Generate a 2D pharmacophore fingerprint (latest layout,
/// [`PharmacophoreFpVersion::V2`]).
///
/// See [`PharmacophoreFpVersion`] for the bit layout and
/// [`pharmacophore_fp_2d_with_version`] to reproduce older layouts.
pub fn pharmacophore_fp_2d(mol: &Molecule) -> BitVec2048 {
    pharmacophore_fp_2d_with_version(mol, PharmacophoreFpVersion::LATEST)
}

/// Generate a 2D pharmacophore fingerprint with an explicit bit layout.
pub fn pharmacophore_fp_2d_with_version(
    mol: &Molecule,
    version: PharmacophoreFpVersion,
) -> BitVec2048 {
    let mut fp = BitVec2048::new();
    let features = detect_features(mol);

    if features.is_empty() {
        return fp;
    }

    // Feature type presence bits (0-5)
    for feat in &features {
        fp.set(feature_type_to_index(feat.ftype));
    }

    // Feature-pair topological distances.
    let n = features.len();
    let mut distances = vec![None; mol.atom_count()];
    for i in 0..n {
        for j in (i + 1)..n {
            let ti = feature_type_to_index(features[i].ftype);
            let tj = feature_type_to_index(features[j].ftype);
            // Sort the pair so the bit depends on the pair of feature TYPES, not on
            // which atom happens to appear first in `features` (detection/parse order).
            let (t_lo, t_hi) = if ti <= tj { (ti, tj) } else { (tj, ti) };

            if version == PharmacophoreFpVersion::V1 && 6 + (t_lo * 6 + t_hi) * 341 >= 2048 {
                continue;
            }
            let source = features[i].atom;
            let row = distances[source.0 as usize]
                .get_or_insert_with(|| topological_distances(mol, source));
            let dist = row[features[j].atom.0 as usize];
            if dist == usize::MAX && version == PharmacophoreFpVersion::V2 {
                // Different fragments: no topological distance.
                continue;
            }

            let bit_pos = match version {
                PharmacophoreFpVersion::V1 => {
                    // Pair-specific bit: 6 + (t_lo * 6 + t_hi) * 341 + bin
                    6 + (t_lo * 6 + t_hi) * 341 + distance_to_bin_2d_v1(dist)
                }
                PharmacophoreFpVersion::V2 => {
                    6 + pharmacophore_pair_index(t_lo, t_hi) * PHARMACOPHORE_2D_V2_BINS
                        + distance_to_bin_2d_v2(dist)
                }
            };
            if bit_pos < 2048 {
                fp.set(bit_pos);
            }
        }
    }

    fp
}

/// Generate a simple pharmacophore feature count vector (6 elements, one per feature type).
/// Useful for lightweight screening or as a pre-filter before full FP matching.
pub fn pharmacophore_feature_counts(mol: &Molecule) -> [usize; 6] {
    let features = detect_features(mol);
    let mut counts = [0; 6];

    for feat in features {
        let idx = feature_type_to_index(feat.ftype);
        counts[idx] += 1;
    }

    counts
}

/// Tanimoto similarity between two 2D pharmacophore fingerprints.
pub fn tanimoto_pharmacophore_2d(a: &BitVec2048, b: &BitVec2048) -> f64 {
    a.tanimoto(b)
}

/// Map a pharmacophore feature type to its index (0-5) in the fingerprint layout.
pub fn feature_type_to_index(ftype: FeatureType) -> usize {
    match ftype {
        FeatureType::Donor => 0,
        FeatureType::Acceptor => 1,
        FeatureType::Aromatic => 2,
        FeatureType::Hydrophobic => 3,
        FeatureType::Positive => 4,
        FeatureType::Negative => 5,
    }
}

// Helper: V1 map of topological distance to bin (0-340)
fn distance_to_bin_2d_v1(dist: usize) -> usize {
    if dist == 0 {
        0
    } else if dist <= 11 {
        dist - 1
    } else {
        // Bin larger distances into wider buckets
        11 + ((dist - 12) / 5).min(65)
    }
}

// Helper: V2 map of topological distance to bin (0-23)
fn distance_to_bin_2d_v2(dist: usize) -> usize {
    match dist {
        0..=19 => dist,
        20..=24 => 20,
        25..=29 => 21,
        30..=39 => 22,
        _ => 23,
    }
}

// Compute all distances from one feature atom, reusing the row for each pair.
fn topological_distances(mol: &Molecule, source: chematic_core::AtomIdx) -> Vec<usize> {
    let mut dist = vec![usize::MAX; mol.atom_count()];
    let mut queue = std::collections::VecDeque::new();
    dist[source.0 as usize] = 0;
    queue.push_back(source);
    while let Some(atom) = queue.pop_front() {
        for (neighbor, _) in mol.neighbors(atom) {
            if dist[neighbor.0 as usize] == usize::MAX {
                dist[neighbor.0 as usize] = dist[atom.0 as usize] + 1;
                queue.push_back(neighbor);
            }
        }
    }
    dist
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    #[test]
    fn test_pharmacophore_fp_2d_pair_bit_order_independent() {
        // Ether O (acceptor, no H) and amine N (donor) are different feature
        // types at a fixed topological distance -- real tie material for the
        // pair_idx computation, since which one is "features[i]" vs
        // "features[j]" flips between these two (same-molecule) spellings.
        let a = pharmacophore_fp_2d(&parse("COCCCCN").unwrap());
        let b = pharmacophore_fp_2d(&parse("NCCCCOC").unwrap());
        assert_eq!(
            a, b,
            "pharmacophore_fp_2d must not depend on which atom is detected first"
        );
    }

    #[test]
    fn pair_index_covers_upper_triangle_once() {
        let mut seen = [false; PHARMACOPHORE_FEATURE_PAIRS];
        for a in 0..6 {
            for b in a..6 {
                let idx = pharmacophore_pair_index(a, b);
                assert_eq!(idx, pharmacophore_pair_index(b, a));
                assert!(!seen[idx], "pair ({a},{b}) reuses index {idx}");
                seen[idx] = true;
            }
        }
        assert!(seen.iter().all(|&s| s));
        assert_eq!(pharmacophore_pair_index(5, 5), 20);
    }

    #[test]
    fn v2_distinguishes_xylene_isomers() {
        let o = pharmacophore_fp_2d(&parse("Cc1ccccc1C").unwrap());
        let m = pharmacophore_fp_2d(&parse("Cc1cccc(C)c1").unwrap());
        let p = pharmacophore_fp_2d(&parse("Cc1ccc(C)cc1").unwrap());
        assert_ne!(o, m);
        assert_ne!(o, p);
        assert_ne!(m, p);
        // Hydrophobic-hydrophobic pair: methyls 3, 4, 5 bonds apart.
        let hh = 6 + pharmacophore_pair_index(3, 3) * PHARMACOPHORE_2D_V2_BINS;
        assert!(o.get(hh + 3) && !o.get(hh + 4) && !o.get(hh + 5));
        assert!(m.get(hh + 4) && !m.get(hh + 3) && !m.get(hh + 5));
        assert!(p.get(hh + 5) && !p.get(hh + 3) && !p.get(hh + 4));
    }

    #[test]
    fn v1_layout_is_kept_and_collides_on_xylenes() {
        let v1 = PharmacophoreFpVersion::V1;
        let o = pharmacophore_fp_2d_with_version(&parse("Cc1ccccc1C").unwrap(), v1);
        let m = pharmacophore_fp_2d_with_version(&parse("Cc1cccc(C)c1").unwrap(), v1);
        assert_eq!(o, m, "V1 only encodes donor pairs");
        // Ethanol under V1: presence bits + donor-donor/donor-acceptor/donor-hydrophobic bins.
        let fp = pharmacophore_fp_2d_with_version(&parse("CCO").unwrap(), v1);
        let bits: Vec<usize> = (0..2048).filter(|&b| fp.get(b)).collect();
        // O donor+acceptor on same atom (d=0, bin 0, pair (0,1));
        // donor O to C's: d=1 -> bin 0, d=2 -> bin 1 in pair (0,3);
        // acceptor-hydrophobic pairs (1,3) start at 6 + 9*341 = 3075 and are dropped.
        assert_eq!(bits, vec![0, 1, 3, 6 + 341, 6 + 3 * 341, 6 + 3 * 341 + 1]);
    }

    #[test]
    fn v2_uses_every_pair_block_within_layout() {
        let fp = pharmacophore_fp_2d(&parse("CCO").unwrap());
        let bits: Vec<usize> = (0..2048).filter(|&b| fp.get(b)).collect();
        let at = |a, b, d| 6 + pharmacophore_pair_index(a, b) * PHARMACOPHORE_2D_V2_BINS + d;
        let mut expected = vec![0, 1, 3, at(0, 1, 0), at(0, 3, 1), at(0, 3, 2)];
        expected.extend([at(1, 3, 1), at(1, 3, 2), at(3, 3, 1)]);
        expected.sort_unstable();
        assert_eq!(bits, expected);
        assert!(bits.iter().all(|&b| b < 6 + 21 * PHARMACOPHORE_2D_V2_BINS));
    }

    #[test]
    fn version_numbers_round_trip() {
        for v in [PharmacophoreFpVersion::V1, PharmacophoreFpVersion::V2] {
            assert_eq!(PharmacophoreFpVersion::from_number(v.number()), Some(v));
        }
        assert_eq!(PharmacophoreFpVersion::from_number(3), None);
        assert_eq!(
            PharmacophoreFpVersion::default(),
            PharmacophoreFpVersion::LATEST
        );
    }

    #[test]
    fn test_pharmacophore_fp_2d_benzene() {
        let mol = parse("c1ccccc1").unwrap();
        let fp = pharmacophore_fp_2d(&mol);
        assert!(fp.popcount() > 0, "benzene should have aromatic features");
        assert!(
            fp.get(feature_type_to_index(FeatureType::Aromatic)),
            "aromatic bit should be set"
        );
    }

    #[test]
    fn test_pharmacophore_fp_2d_ethanol() {
        let mol = parse("CCO").unwrap();
        let fp = pharmacophore_fp_2d(&mol);
        // Ethanol has O atom: should have Donor and Acceptor
        assert!(fp.get(0) || fp.get(1), "ethanol should have donor/acceptor");
    }

    #[test]
    fn test_pharmacophore_feature_counts_aspirin() {
        let mol = parse("CC(=O)Oc1ccccc1C(=O)O").unwrap();
        let counts = pharmacophore_feature_counts(&mol);
        // Aspirin: 2 O (acceptors), 1 aromatic ring, 1 C=O (aromatic region)
        assert!(counts[1] > 0, "aspirin should have acceptor features");
        assert!(counts[2] > 0, "aspirin should have aromatic features");
    }

    #[test]
    fn test_tanimoto_similarity_identical() {
        let mol = parse("c1ccccc1").unwrap();
        let fp = pharmacophore_fp_2d(&mol);
        let sim = tanimoto_pharmacophore_2d(&fp, &fp);
        assert!(
            (sim - 1.0).abs() < 1e-6,
            "identical fingerprints should have similarity 1.0"
        );
    }
}
