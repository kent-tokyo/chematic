//! 3D pharmacophore fingerprints using Euclidean distances.
//!
//! Complements `chematic_fp::pharmacophore_fp_2d` by using 3D Euclidean distances
//! instead of topological distances for feature-pair encoding.

use crate::coords::Coords3D;
use chematic_core::Molecule;
use chematic_fp::{BitVec2048, PharmacophoreFpVersion, pharmacophore_pair_index};
use chematic_perception::{FeatureType, detect_features};

/// Euclidean distance bins per feature pair in the 3D V2 layout.
pub const PHARMACOPHORE_3D_V2_BINS: usize = 36;

/// Generate a 3D pharmacophore fingerprint (latest layout,
/// [`PharmacophoreFpVersion::V2`]: all 21 feature-type pairs).
///
/// Uses Euclidean distances in 3D space instead of topological distances.
/// See [`PharmacophoreFpVersion`] for the bit layout and
/// [`pharmacophore_fp_3d_with_version`] to reproduce the 1.2.12 layout.
pub fn pharmacophore_fp_3d(mol: &Molecule, coords: &Coords3D) -> BitVec2048 {
    pharmacophore_fp_3d_with_version(mol, coords, PharmacophoreFpVersion::LATEST)
}

/// Generate a 3D pharmacophore fingerprint with an explicit bit layout.
///
/// `V1` reproduces the layout shipped up to 1.2.12: ordered pair index
/// `ti * 6 + tj` with 341 bins of 0.1 Å, so only pairs whose first feature is
/// a donor fit in 2048 bits and the result depends on feature order.
pub fn pharmacophore_fp_3d_with_version(
    mol: &Molecule,
    coords: &Coords3D,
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

    // Feature-pair 3D distances
    let n = features.len();
    for i in 0..n {
        for j in (i + 1)..n {
            let ti = feature_type_to_index(features[i].ftype);
            let tj = feature_type_to_index(features[j].ftype);

            // Euclidean distance in 3D space
            let pi = coords.get(features[i].atom);
            let pj = coords.get(features[j].atom);
            let dist = pi.distance(&pj);

            let bit_pos = match version {
                PharmacophoreFpVersion::V1 => 6 + (ti * 6 + tj) * 341 + distance_to_bin_3d_v1(dist),
                PharmacophoreFpVersion::V2 => {
                    if !dist.is_finite() {
                        continue;
                    }
                    6 + pharmacophore_pair_index(ti, tj) * PHARMACOPHORE_3D_V2_BINS
                        + distance_to_bin_3d_v2(dist)
                }
            };
            if bit_pos < 2048 {
                fp.set(bit_pos);
            }
        }
    }

    fp
}

/// Tanimoto similarity between two 3D pharmacophore fingerprints.
pub fn tanimoto_pharmacophore_3d(a: &BitVec2048, b: &BitVec2048) -> f64 {
    a.tanimoto(b)
}

// Helper: map FeatureType to index (0-5)
fn feature_type_to_index(ftype: FeatureType) -> usize {
    match ftype {
        FeatureType::Donor => 0,
        FeatureType::Acceptor => 1,
        FeatureType::Aromatic => 2,
        FeatureType::Hydrophobic => 3,
        FeatureType::Positive => 4,
        FeatureType::Negative => 5,
    }
}

// Helper: V2 map of Euclidean distance (Angstroms) to bin (0-35):
// 0.5 Å steps below 15 Å, 2.5 Å steps up to 27.5 Å, then one open bin.
fn distance_to_bin_3d_v2(dist: f64) -> usize {
    if dist < 15.0 {
        (dist.max(0.0) / 0.5) as usize
    } else {
        (30 + ((dist - 15.0) / 2.5) as usize).min(PHARMACOPHORE_3D_V2_BINS - 1)
    }
}

// Helper: V1 map of Euclidean distance (Angstroms) to bin (0-340)
fn distance_to_bin_3d_v1(dist: f64) -> usize {
    let dist_int = (dist * 10.0) as usize; // Convert to 0.1 Å steps
    if dist_int <= 100 {
        dist_int
    } else {
        // Bin larger distances (> 10 Å)
        100 + ((dist_int - 100) / 10).min(240)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dg::generate_coords;
    use chematic_fp::PHARMACOPHORE_FEATURE_PAIRS;

    const _: () = assert!(6 + PHARMACOPHORE_FEATURE_PAIRS * PHARMACOPHORE_3D_V2_BINS <= 2048);
    use chematic_smiles::parse;

    #[test]
    fn test_pharmacophore_fp_3d_benzene() {
        let mol = parse("c1ccccc1").unwrap();
        let coords = generate_coords(&mol);
        let fp = pharmacophore_fp_3d(&mol, &coords);
        assert!(
            fp.popcount() > 0,
            "benzene should have aromatic features in 3D"
        );
    }

    #[test]
    fn test_pharmacophore_fp_3d_ethanol() {
        let mol = parse("CCO").unwrap();
        let coords = generate_coords(&mol);
        let fp = pharmacophore_fp_3d(&mol, &coords);
        // Ethanol has O atom: should have Donor and Acceptor
        assert!(
            fp.get(0) || fp.get(1),
            "ethanol should have donor/acceptor in 3D"
        );
    }

    #[test]
    fn v2_layout_fits_and_bins_are_monotone() {
        let mut last = 0;
        for k in 0..400 {
            let bin = distance_to_bin_3d_v2(k as f64 * 0.1);
            assert!(bin >= last && bin < PHARMACOPHORE_3D_V2_BINS);
            last = bin;
        }
        assert_eq!(distance_to_bin_3d_v2(0.49), 0);
        assert_eq!(distance_to_bin_3d_v2(14.99), 29);
        assert_eq!(distance_to_bin_3d_v2(15.0), 30);
        assert_eq!(distance_to_bin_3d_v2(1e9), PHARMACOPHORE_3D_V2_BINS - 1);
    }

    #[test]
    fn v2_is_feature_order_independent_and_sees_non_donor_pairs() {
        // Same molecule, atoms listed in opposite order; coordinates follow atoms.
        let a = parse("CCCCC").unwrap();
        let line = |n: usize| Coords3D {
            points: (0..n)
                .map(|i| chematic_core::Point3::new(1.5 * i as f64, 0.0, 0.0))
                .collect(),
        };
        let fp = pharmacophore_fp_3d(&a, &line(5));
        // Hydrophobic-hydrophobic pair at 1.5, 3.0, 4.5, 6.0 Å -> bins 3, 6, 9, 12.
        let hh = 6 + pharmacophore_pair_index(3, 3) * PHARMACOPHORE_3D_V2_BINS;
        for bin in [3, 6, 9, 12] {
            assert!(fp.get(hh + bin), "missing HH bin {bin}");
        }
        let v1 = pharmacophore_fp_3d_with_version(&a, &line(5), PharmacophoreFpVersion::V1);
        assert_eq!(v1.popcount(), 1, "V1 drops every non-donor pair");

        let b = parse("OCCN").unwrap();
        let c = parse("NCCO").unwrap();
        assert_eq!(
            pharmacophore_fp_3d(&b, &line(4)),
            pharmacophore_fp_3d(&c, &line(4))
        );
    }

    #[test]
    fn test_tanimoto_similarity_3d_identical() {
        let mol = parse("c1ccccc1").unwrap();
        let coords = generate_coords(&mol);
        let fp = pharmacophore_fp_3d(&mol, &coords);
        let sim = tanimoto_pharmacophore_3d(&fp, &fp);
        assert!(
            (sim - 1.0).abs() < 1e-6,
            "identical fingerprints should have similarity 1.0"
        );
    }
}
