//! `getBestRMSInternal`: the atom map with the smallest deviation.
//!
//! Neighbouring maps share their first atoms, so the running sums over the
//! atoms are kept for every prefix and resumed at the first atom that
//! changed. The additions and their order are those of a fresh sum, so every
//! value is bit-identical to one.

use super::matches::AtomMaps;
use super::{
    AtomMap, Point, PointSums, RdkitAlignment, RdkitSmilesError, Transform3D,
    align_confs_on_atom_map, length_sq,
};

/// The best map of `matches`: with `align`, by the best fit per map
/// (`GetBestRMS`), otherwise by the deviation in place (`CalcRMS`).
pub(super) fn best_rms_internal(
    probe: &[Point],
    reference: &[Point],
    matches: &AtomMaps,
    weights: Option<&[f64]>,
    align: bool,
) -> Result<RdkitAlignment, RdkitSmilesError> {
    if weights.is_some_and(|w| w.len() != probe.len()) {
        return Err(RdkitSmilesError::Unsupported(
            "Mismatch in number of weights".into(),
        ));
    }
    let mut best = Best {
        msd: f64::MAX,
        map: Vec::new(),
        transform: Transform3D::identity(),
    };
    if align {
        best_fit(probe, reference, matches, weights, &mut best)?;
    } else {
        smallest_in_place(probe, reference, matches, weights, &mut best)?;
    }
    Ok(RdkitAlignment {
        rmsd: best.msd.sqrt(),
        transform: best.transform,
        atom_map: best.map,
    })
}

struct Best {
    msd: f64,
    map: AtomMap,
    transform: Transform3D,
}

impl Best {
    /// Keep the first of equal maps, and the first map when none compares
    /// smaller (NaN coordinates).
    fn offer(&mut self, msd: f64, map: &[usize], transform: Transform3D) {
        let better = msd < self.msd;
        if better || self.map.is_empty() {
            self.map = map.iter().copied().enumerate().collect();
        }
        if better {
            self.msd = msd;
            self.transform = transform;
        }
    }
}

/// `calcMSDInternal` for every map.
fn smallest_in_place(
    probe: &[Point],
    reference: &[Point],
    matches: &AtomMaps,
    weights: Option<&[f64]>,
    best: &mut Best,
) -> Result<(), RdkitSmilesError> {
    let n = probe.len();
    // `sums[i]`: over the atoms before `i`.
    let mut sums = vec![0.0; n + 1];
    matches.for_each(|first, map| {
        let mut ssr = sums[first];
        for i in first..n {
            let (pp, rr) = (probe[i], reference[map[i]]);
            let d = [pp[0] - rr[0], pp[1] - rr[1], pp[2] - rr[2]];
            ssr += weights.map_or(1.0, |w| w[i]) * length_sq(d);
            sums[i + 1] = ssr;
        }
        best.offer(ssr / n as f64, map, Transform3D::identity());
        Ok(())
    })
}

/// The sums of [`PointSums`] that depend on the map.
#[derive(Clone, Copy, Default)]
struct Prefix {
    reference: Point,
    reference_len_sq: f64,
    cov: [[f64; 3]; 3],
}

impl Prefix {
    fn add(&mut self, p: Point, r: Point, weight: Option<f64>) {
        let (mut weighted, mut len_sq) = (r, length_sq(r));
        if let Some(w) = weight {
            weighted = weighted.map(|v| v * w);
            len_sq *= w;
        }
        for (sum, v) in self.reference.iter_mut().zip(weighted) {
            *sum += v;
        }
        self.reference_len_sq += len_sq;
        let w = weight.unwrap_or(1.0);
        for (row, a) in self.cov.iter_mut().zip(p) {
            for (sum, b) in row.iter_mut().zip(r) {
                *sum += w * a * b;
            }
        }
    }
}

/// `alignConfsOnAtomMap` for every map.
fn best_fit(
    probe: &[Point],
    reference: &[Point],
    matches: &AtomMaps,
    weights: Option<&[f64]>,
    best: &mut Best,
) -> Result<(), RdkitSmilesError> {
    const MAX_ITERATIONS: u32 = 50;
    let n = probe.len();
    let probe_sum = super::weighted_sum_of_points(probe, weights);
    let probe_len_sq = super::weighted_sum_of_len_sq(probe, weights);
    let weight = weights.map_or(n as f64, |w| w.iter().fold(0.0, |sum, x| sum + x));
    // `prefixes[i]`: over the atoms before `i`.
    let mut prefixes = vec![Prefix::default(); n + 1];
    let mut checked = false;
    matches.for_each(|first, map| {
        if !checked {
            // The plain computation once, for its errors (weights <= 0).
            let pairs: AtomMap = map.iter().copied().enumerate().collect();
            align_confs_on_atom_map(probe, reference, &pairs, weights, false, MAX_ITERATIONS)?;
            checked = true;
        }
        let mut sums = prefixes[first];
        for i in first..n {
            sums.add(probe[i], reference[map[i]], weights.map(|w| w[i]));
            prefixes[i + 1] = sums;
        }
        let sums = PointSums {
            reference: sums.reference,
            probe: probe_sum,
            reference_len_sq: sums.reference_len_sq,
            probe_len_sq,
            cov: sums.cov,
            weight,
        };
        if !best.map.is_empty() && cannot_beat(&sums, best.msd * n as f64) {
            return Ok(());
        }
        let (ssr, transform) = sums.best_fit(false, MAX_ITERATIONS);
        best.offer(ssr / n as f64, map, transform);
        Ok(())
    })
}

/// Whether the best fit of `sums` certainly has a residual of `ssr` or more.
///
/// The residual is the smallest eigenvalue of the quaternion matrix plus a
/// constant. All eigenvalues exceed `x` exactly when the matrix minus `x` on
/// the diagonal is positive definite, which elimination decides at a fraction
/// of the cost of the eigenvectors. `x` includes a margin well above the
/// tolerance of `jacobi` (1e-6) and the rounding, so a map that is skipped
/// could not have been chosen; near ties are computed in full.
fn cannot_beat(sums: &PointSums, ssr: f64) -> bool {
    let mut m = sums.quad();
    let fixed = sums.fixed_residual(0.0);
    let scale = m.iter().flatten().map(|v| v.abs()).sum::<f64>()
        + sums.reference_len_sq.abs()
        + sums.probe_len_sq.abs()
        + ssr.abs();
    let x = ssr - fixed + 1e-5 * scale;
    for (i, row) in m.iter_mut().enumerate() {
        row[i] -= x;
    }
    for i in 0..4 {
        let pivot = m[i][i];
        if pivot <= 0.0 || pivot.is_nan() {
            return false;
        }
        for j in i + 1..4 {
            let factor = m[j][i] / pivot;
            for k in i + 1..4 {
                m[j][k] -= factor * m[i][k];
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::super::all_matches;
    use super::*;
    use crate::parse;

    /// The same choice with a fresh computation for every map.
    fn plain(
        probe: &[Point],
        reference: &[Point],
        matches: &AtomMaps,
        weights: Option<&[f64]>,
        align: bool,
    ) -> Result<RdkitAlignment, RdkitSmilesError> {
        let mut maps: Vec<AtomMap> = Vec::new();
        matches.for_each(|_, m| {
            maps.push(m.iter().copied().enumerate().collect());
            Ok::<(), RdkitSmilesError>(())
        })?;
        let (mut best_msd, mut best, mut best_trans) = (f64::MAX, 0, Transform3D::identity());
        for (k, m) in maps.iter().enumerate() {
            let (msd, trans) = if align {
                align_confs_on_atom_map(probe, reference, m, weights, false, 50)?
            } else {
                let mut ssr = 0.0;
                for (i, &(p, r)) in m.iter().enumerate() {
                    let d: Point = std::array::from_fn(|a| probe[p][a] - reference[r][a]);
                    ssr += weights.map_or(1.0, |w| w[i]) * length_sq(d);
                }
                (ssr / m.len() as f64, Transform3D::identity())
            };
            if msd < best_msd {
                (best_msd, best, best_trans) = (msd, k, trans);
            }
        }
        Ok(RdkitAlignment {
            rmsd: best_msd.sqrt(),
            transform: best_trans,
            atom_map: maps[best].clone(),
        })
    }

    fn coords(n: usize, seed: u64, grid: bool) -> Vec<Point> {
        let mut state = seed;
        (0..n)
            .map(|_| {
                std::array::from_fn(|_| {
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    // A coarse grid makes many maps tie.
                    if grid {
                        (state % 3) as f64
                    } else {
                        (state % 100_000) as f64 / 10_000.0 - 5.0
                    }
                })
            })
            .collect()
    }

    #[test]
    fn every_value_equals_a_fresh_computation() {
        for smiles in [
            "CC(C)(C)C",
            "[H]C([H])([H])C([H])([H])C([H])([H])[H]",
            "c1ccccc1",
            "O=[N+]([O-])c1ccccc1",
        ] {
            let mol = super::super::super::rdkit_mol_sanitized(&parse(smiles).unwrap()).unwrap();
            let n = mol.atoms.len();
            let matches = all_matches(&mol, 0, true).unwrap();
            let weights: Vec<f64> = (0..n).map(|i| 0.5 + (i % 4) as f64).collect();
            for seed in 1..12u64 {
                let grid = seed % 3 == 0;
                let reference = coords(n, seed, grid);
                let mut probe = if seed % 4 == 0 {
                    reference.clone()
                } else {
                    coords(n, seed * 977, grid)
                };
                if seed == 11 {
                    probe[0][0] = f64::NAN;
                }
                for w in [None, Some(&weights[..])] {
                    for align in [false, true] {
                        let got = best_rms_internal(&probe, &reference, &matches, w, align);
                        let want = plain(&probe, &reference, &matches, w, align);
                        // Debug text also tells NaN and -0.0 apart.
                        assert_eq!(format!("{got:?}"), format!("{want:?}"), "{smiles} {seed}");
                    }
                }
            }
        }
    }

    #[test]
    fn bad_weights_are_errors() {
        let mol = super::super::super::rdkit_mol_sanitized(&parse("CCO").unwrap()).unwrap();
        let matches = all_matches(&mol, 0, false).unwrap();
        let points = coords(3, 5, false);
        for align in [false, true] {
            assert!(best_rms_internal(&points, &points, &matches, Some(&[1.0]), align).is_err());
        }
        let negative = [1.0, -1.0, 1.0];
        assert!(best_rms_internal(&points, &points, &matches, Some(&negative), true).is_err());
    }
}
