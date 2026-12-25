//! Finding the distance terms that act at a point during a minimization.
//!
//! An ETKDG field limits nearly every atom pair to a distance range, and at
//! most points only a few pairs are outside theirs. The energy at a point
//! has to look at every pair; the gradient that BFGS then asks for at the
//! same point can take the pairs outside their range from that search. The
//! terms are visited in list order either way, so the sums are bit-identical
//! to those over the whole list.

use super::{Contrib, DistC, Etk3dField};
use chematic_ff::pair_table::PairTable;

/// Pairs per block, compared side by side.
const LANES: usize = 4;

/// Up to [`LANES`] consecutive terms. Unused lanes of the last block repeat
/// the first pair with a range that holds every distance.
struct Block {
    /// The pairs' places in a [`PairTable`].
    pair: [usize; LANES],
    min_squared: [f64; LANES],
    max_squared: [f64; LANES],
}

/// A term outside its range.
pub(super) struct Outside {
    /// Its index in the term list.
    pub(super) term: usize,
    pub(super) squared_distance: f64,
}

/// The terms of one [`Contrib::Distances`].
struct TermScan {
    blocks: Vec<Block>,
    outside: Vec<Outside>,
}

/// The distance terms of one field and those outside their range at the
/// latest point.
pub(super) struct DistanceScan {
    /// One entry for each contribution of the field; empty for other kinds.
    contributions: Vec<TermScan>,
    point: Vec<f64>,
    squared_distances: PairTable,
}

impl DistanceScan {
    pub(super) fn new(field: &Etk3dField) -> Self {
        let contributions = field
            .contribs
            .iter()
            .map(|contribution| TermScan {
                blocks: match contribution {
                    Contrib::Distances(terms) => terms.chunks(LANES).map(Block::new).collect(),
                    _ => Vec::new(),
                },
                outside: Vec::new(),
            })
            .collect();
        Self {
            contributions,
            point: Vec::new(),
            squared_distances: PairTable::default(),
        }
    }

    /// Search at `pos`, unless that was the latest point.
    pub(super) fn set_point(&mut self, pos: &[f64]) {
        let same_point = self.point.len() == pos.len()
            && self
                .point
                .iter()
                .zip(pos)
                .all(|(a, b)| a.to_bits() == b.to_bits());
        if same_point {
            return;
        }
        self.point.clear();
        self.point.extend_from_slice(pos);
        self.squared_distances.set_squared_distances(pos);
        for contribution in &mut self.contributions {
            contribution.search(&self.squared_distances);
        }
    }

    /// The terms of contribution `index` outside their range, in list order.
    pub(super) fn outside(&self, index: usize) -> &[Outside] {
        &self.contributions[index].outside
    }
}

impl TermScan {
    fn search(&mut self, squared_distances: &PairTable) {
        self.outside.clear();
        for (b, block) in self.blocks.iter().enumerate() {
            let squared = block.pair.map(|index| squared_distances.at(index));
            let mut any = false;
            for k in 0..LANES {
                any |= block.is_outside(k, squared[k]);
            }
            if !any {
                continue;
            }
            for (k, &squared_distance) in squared.iter().enumerate() {
                if block.is_outside(k, squared_distance) {
                    self.outside.push(Outside {
                        term: b * LANES + k,
                        squared_distance,
                    });
                }
            }
        }
    }
}

impl Block {
    fn new(terms: &[DistC]) -> Self {
        let mut block = Block {
            pair: [0; LANES],
            min_squared: [0.0; LANES],
            max_squared: [f64::INFINITY; LANES],
        };
        for (k, term) in terms.iter().enumerate() {
            block.pair[k] = PairTable::index(term.i, term.j);
            block.min_squared[k] = term.min_len * term.min_len;
            block.max_squared[k] = term.max_len * term.max_len;
        }
        block
    }

    #[inline(always)]
    fn is_outside(&self, k: usize, squared_distance: f64) -> bool {
        (squared_distance < self.min_squared[k]) | (squared_distance > self.max_squared[k])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Twelve atoms on a helix and every pair of them, with ranges that hold
    /// some distances and miss others on either side.
    fn field(terms: usize) -> (Etk3dField, Vec<f64>) {
        let pos: Vec<f64> = (0..12)
            .flat_map(|a| {
                let t = f64::from(a) * 0.9;
                [1.7 * t.cos(), 1.7 * t.sin(), 0.4 * t]
            })
            .collect();
        let mut list = Vec::new();
        for i in 1..12 {
            for j in 0..i {
                let n = list.len() as f64;
                let min_len = 1.0 + (n * 1.3).sin().abs() * 2.0;
                list.push(DistC {
                    i,
                    j,
                    min_len,
                    max_len: min_len + 0.8,
                    fc: 100.0 + n,
                });
            }
        }
        list.truncate(terms);
        let second = list.split_off(terms / 3);
        let contribs = vec![Contrib::Distances(list), Contrib::Distances(second)];
        (Etk3dField { contribs }, pos)
    }

    #[test]
    fn scanned_sums_match_the_full_loops_bit_for_bit() {
        for terms in [0, 1, 4, 5, 30, 66] {
            let (field, start) = field(terms);
            let mut scan = DistanceScan::new(&field);
            for step in 0..4 {
                let pos: Vec<f64> = start
                    .iter()
                    .map(|x| x * (1.0 + 0.2 * step as f64))
                    .collect();
                scan.set_point(&pos);
                assert_eq!(
                    field.energy_with_scan(&pos, Some(&scan)).to_bits(),
                    field.energy(&pos).to_bits()
                );
                let (mut scanned, mut full) = (vec![0.0; pos.len()], vec![0.0; pos.len()]);
                let mode = super::super::TorsionGradientMode::Rdkit2026_09;
                field.grad_with_scan(&pos, &mut scanned, mode, Some(&scan));
                field.grad_with_scan(&pos, &mut full, mode, None);
                assert_eq!(
                    scanned.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                    full.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
                );
                let found: usize = (0..2).map(|c| scan.outside(c).len()).sum();
                assert!(terms < 30 || (found > 0 && found < terms));
            }
        }
    }
}
