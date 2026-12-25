//! Nonbonded energy and gradient, several pairs at a time.
//!
//! A minimization spends much of its time on the nonbonded pairs, whose terms
//! are independent of each other. The arithmetic of [`LANES`] pairs is written
//! as loops over arrays, which compile to 128-bit vector instructions; the
//! results are then added one pair after another. Every operation and every
//! addition is the one of [`RdkitMmffField::nonbonded_energy`] and
//! [`RdkitMmffField::nonbonded_grad`], in the same order, so energies and
//! gradients are bit-identical to theirs.

use super::{NonbondedTerm, RdkitMmffField, vdw_energy};
use crate::rdkit_fp::fmadd;

/// Pairs per block.
const LANES: usize = 4;

/// Up to [`LANES`] consecutive pairs of [`RdkitMmffField`]'s list. Unused
/// lanes of the last block repeat atom 0 with zero parameters.
struct Block {
    i: [usize; LANES],
    j: [usize; LANES],
    r_star: [f64; LANES],
    well: [f64; LANES],
    charge_term: [f64; LANES],
    /// 0.75 for a 1-4 pair, else 1.
    scale: [f64; LANES],
    /// Distances at the point last passed to `set_point`.
    dist: [f64; LANES],
    len: usize,
}

/// The nonbonded pairs of one field, in evaluation order.
pub(super) struct NonbondedLanes {
    blocks: Vec<Block>,
    distance_dielectric: bool,
}

impl NonbondedLanes {
    /// `None` when a pair has no van der Waals term: its zero parameters
    /// could give NaN (not zero) at astronomically large distances.
    pub(super) fn new(terms: &[NonbondedTerm], distance_dielectric: bool) -> Option<Self> {
        if terms.iter().any(|t| t.vdw.is_none()) {
            return None;
        }
        let blocks = terms.chunks(LANES).map(Block::new).collect();
        Some(Self {
            blocks,
            distance_dielectric,
        })
    }

    /// Compute every pair distance at `pos`.
    pub(super) fn set_point(&mut self, pos: &[f64]) {
        let points = pos.as_chunks::<3>().0;
        for block in &mut self.blocks {
            let mut squared = [0.0; LANES];
            for k in 0..LANES {
                let (a, b) = (&points[block.i[k]], &points[block.j[k]]);
                let t = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
                squared[k] = fmadd(t[2], t[2], fmadd(t[1], t[1], t[0] * t[0]));
            }
            block.dist = squared.map(f64::sqrt);
        }
    }

    pub(super) fn energy(&self) -> f64 {
        if self.distance_dielectric {
            self.energy_with_model::<true>()
        } else {
            self.energy_with_model::<false>()
        }
    }

    fn energy_with_model<const DISTANCE: bool>(&self) -> f64 {
        let mut sum = 0.0;
        for block in &self.blocks {
            let (mut vdw, mut ele) = ([0.0; LANES], [0.0; LANES]);
            for (k, out) in vdw.iter_mut().enumerate() {
                *out = vdw_energy(block.dist[k], block.r_star[k], block.well[k]);
            }
            for (k, out) in ele.iter_mut().enumerate() {
                *out = ele_energy::<DISTANCE>(block.dist[k], block.charge_term[k]) * block.scale[k];
            }
            for k in 0..block.len {
                sum += vdw[k];
                sum += ele[k];
            }
        }
        sum
    }

    /// Add the gradient to `grad`. `Err` when two atoms coincide: nothing was
    /// added for that block or any later one, and the value is the index of
    /// the first pair still to do.
    pub(super) fn add_gradient(&self, pos: &[f64], grad: &mut [f64]) -> Result<(), usize> {
        if self.distance_dielectric {
            self.add_gradient_with_model::<true>(pos, grad)
        } else {
            self.add_gradient_with_model::<false>(pos, grad)
        }
    }

    fn add_gradient_with_model<const DISTANCE: bool>(
        &self,
        pos: &[f64],
        grad: &mut [f64],
    ) -> Result<(), usize> {
        let points = pos.as_chunks::<3>().0;
        let grad = grad.as_chunks_mut::<3>().0;
        for (b, block) in self.blocks.iter().enumerate() {
            if block.dist[..block.len].iter().any(|&d| d <= 0.0) {
                return Err(b * LANES);
            }
            let mut de_dr = [0.0; LANES];
            for (k, out) in de_dr.iter_mut().enumerate() {
                let dist = block.dist[k];
                *out = vdw_de_dr(dist, block.r_star[k], block.well[k]) / dist
                    + ele_de_dr::<DISTANCE>(dist, block.charge_term[k]) * block.scale[k] / dist;
            }
            for (k, &factor) in de_dr.iter().enumerate().take(block.len) {
                let (i, j) = (block.i[k], block.j[k]);
                let (a, c) = (points[i], points[j]);
                let step: [f64; 3] = std::array::from_fn(|d| factor * (a[d] - c[d]));
                for d in 0..3 {
                    grad[i][d] += step[d];
                }
                for d in 0..3 {
                    grad[j][d] -= step[d];
                }
            }
        }
        Ok(())
    }
}

impl Block {
    fn new(terms: &[NonbondedTerm]) -> Self {
        let mut block = Block {
            i: [0; LANES],
            j: [0; LANES],
            r_star: [1.0; LANES],
            well: [0.0; LANES],
            charge_term: [0.0; LANES],
            scale: [1.0; LANES],
            dist: [0.0; LANES],
            len: terms.len(),
        };
        for (k, t) in terms.iter().enumerate() {
            (block.i[k], block.j[k]) = (t.i, t.j);
            if let Some((r_star, well)) = t.vdw {
                (block.r_star[k], block.well[k]) = (r_star, well);
            }
            if let Some((_, charge_term, is14)) = t.ele {
                block.charge_term[k] = charge_term;
                block.scale[k] = if is14 { 0.75 } else { 1.0 };
            }
        }
        block
    }
}

/// Buffered Coulomb energy before the 1-4 scaling (`DISTANCE`: over r², the
/// distance-dependent dielectric).
#[inline(always)]
pub(super) fn ele_energy<const DISTANCE: bool>(dist: f64, charge_term: f64) -> f64 {
    let mut corr_dist = dist + 0.05;
    if DISTANCE {
        corr_dist *= corr_dist;
    }
    332.0716 * charge_term / corr_dist
}

/// Derivative of [`ele_energy`].
#[inline(always)]
pub(super) fn ele_de_dr<const DISTANCE: bool>(dist: f64, charge_term: f64) -> f64 {
    let mut corr_dist = dist + 0.05;
    let model = if DISTANCE {
        corr_dist = corr_dist * (corr_dist * corr_dist);
        2.0
    } else {
        corr_dist *= corr_dist;
        1.0
    };
    -332.0716 * model * charge_term / corr_dist
}

/// Derivative of [`vdw_energy`], as `MMFF::VdWContrib::getGrad` computes it.
#[inline(always)]
pub(super) fn vdw_de_dr(dist: f64, r_star: f64, well: f64) -> f64 {
    let vdw1 = 1.07;
    let vdw1m1 = vdw1 - 1.0;
    let vdw2 = 1.12;
    let vdw2m1 = vdw2 - 1.0;
    let vdw2t7 = vdw2 * 7.0;
    let q = dist / r_star;
    let q2 = q * q;
    let q6 = q2 * q2 * q2;
    let q7 = q6 * q;
    let q7pvdw2m1 = q7 + vdw2m1;
    let tt = vdw1 / (q + vdw1 - 1.0);
    let t2 = tt * tt;
    let t7 = t2 * t2 * t2 * tt;
    well / r_star
        * t7
        * (-vdw2t7 * q6 / (q7pvdw2m1 * q7pvdw2m1) + ((-vdw2t7 / q7pvdw2m1 + 14.0) / (q + vdw1m1)))
}

impl RdkitMmffField {
    /// The lanes of this field's pairs, for one minimization.
    pub(super) fn nonbonded_lanes(&self) -> Option<NonbondedLanes> {
        (self.terms[5] || self.terms[6])
            .then(|| NonbondedLanes::new(&self.nonbonded, self.distance_dielectric))
            .flatten()
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{COORDS, paracetamol};
    use super::RdkitMmffField;

    fn bits(values: &[f64]) -> Vec<u64> {
        values.iter().map(|v| v.to_bits()).collect()
    }

    /// The minimizer's cached evaluation (lanes) against the public one (pair
    /// by pair) at `pos`.
    fn assert_same(field: &RdkitMmffField, pos: &[f64]) {
        let cache = field.distance_cache();
        assert_eq!(
            field.cached_energy(pos, &cache).to_bits(),
            field.energy(pos).to_bits()
        );
        for consistent in [false, true] {
            let mut lanes = vec![0.0; pos.len()];
            field.cached_scaled_gradient(pos, &mut lanes, &cache, consistent);
            let mut scalar = vec![0.0; pos.len()];
            if consistent {
                field.gradient_with_consistent_planes(pos, &mut scalar);
            } else {
                field.gradient(pos, &mut scalar);
            }
            crate::rdkit_bfgs::scale_gradient(&mut scalar);
            assert_eq!(bits(&lanes), bits(&scalar));
        }
    }

    fn geometries() -> Vec<Vec<f64>> {
        let start = COORDS.as_flattened().to_vec();
        let perturbed: Vec<f64> = start
            .iter()
            .enumerate()
            .map(|(k, x)| x + 0.3 * (k as f64 * 1.7).sin())
            .collect();
        let squeezed: Vec<f64> = start.iter().map(|x| 0.4 * x).collect();
        vec![start, perturbed, squeezed]
    }

    #[test]
    fn lanes_match_the_pairwise_loops_bit_for_bit() {
        let molecule = paracetamol();
        let mut field = RdkitMmffField::new(&molecule, &COORDS, 100.0, true).unwrap();
        assert!(field.nonbonded_lanes().is_some());
        for pos in geometries() {
            assert_same(&field, &pos);
        }
        field.set_distance_dependent_dielectric(true);
        for pos in geometries() {
            assert_same(&field, &pos);
        }
    }

    #[test]
    fn every_block_length_matches() {
        let molecule = paracetamol();
        let full = RdkitMmffField::new(&molecule, &COORDS, 100.0, true).unwrap();
        for count in 1..=9 {
            let mut field = full.clone();
            field.nonbonded.truncate(count);
            for pos in geometries() {
                assert_same(&field, &pos);
            }
        }
    }

    #[test]
    fn coincident_atoms_and_missing_terms_match() {
        let molecule = paracetamol();
        let full = RdkitMmffField::new(&molecule, &COORDS, 100.0, true).unwrap();
        // Put one pair from the middle of the list on the same point.
        let pair = full.nonbonded[full.nonbonded.len() / 2 + 1];
        let mut pos = COORDS.as_flattened().to_vec();
        for d in 0..3 {
            pos[3 * pair.j + d] = pos[3 * pair.i + d];
        }
        assert_same(&full, &pos);

        let mut without_electrostatics = full.clone();
        for term in &mut without_electrostatics.nonbonded {
            term.ele = None;
        }
        assert!(without_electrostatics.nonbonded_lanes().is_some());
        for pos in geometries() {
            assert_same(&without_electrostatics, &pos);
        }

        let mut without_vdw = full.clone();
        without_vdw.nonbonded[0].vdw = None;
        assert!(without_vdw.nonbonded_lanes().is_none());
        for pos in geometries() {
            assert_same(&without_vdw, &pos);
        }
    }
}
