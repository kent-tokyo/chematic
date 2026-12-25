//! Every interatomic distance at one point.
//!
//! Force fields for molecules need the distance of almost every atom pair at
//! almost every point a minimization visits. Computing them row by row from
//! separate x, y and z arrays compiles to vector instructions, which is
//! faster than looking up two atoms for each pair.

use crate::rdkit_fp::fmadd;

/// The distances, or their squares, of all atom pairs at the latest point.
#[doc(hidden)]
#[derive(Clone, Debug, Default)]
pub struct PairTable {
    x: Vec<f64>,
    y: Vec<f64>,
    z: Vec<f64>,
    /// Pair `(i, j)`, `j < i`, at [`PairTable::index`].
    values: Vec<f64>,
}

impl PairTable {
    /// Where the pair of two different atoms is stored, in either order.
    #[inline]
    pub fn index(i: usize, j: usize) -> usize {
        let (i, j) = if j < i { (i, j) } else { (j, i) };
        i * i.saturating_sub(1) / 2 + j
    }

    /// The value at an [`PairTable::index`].
    #[inline]
    pub fn at(&self, index: usize) -> f64 {
        self.values[index]
    }

    /// Fill the table with squared distances, as `ForceField::distance2` sums
    /// them, for the flat `x, y, z` positions.
    pub fn set_squared_distances(&mut self, pos: &[f64]) {
        let points = pos.as_chunks::<3>().0;
        for (axis, out) in [&mut self.x, &mut self.y, &mut self.z]
            .into_iter()
            .enumerate()
        {
            out.clear();
            out.extend(points.iter().map(|p| p[axis]));
        }
        let n = points.len();
        self.values.resize(n * n.saturating_sub(1) / 2, 0.0);
        let mut rest = self.values.as_mut_slice();
        for i in 1..n {
            let (row, later) = rest.split_at_mut(i);
            rest = later;
            let (xi, yi, zi) = (self.x[i], self.y[i], self.z[i]);
            let (x, y, z) = (&self.x[..i], &self.y[..i], &self.z[..i]);
            for j in 0..i {
                let (dx, dy, dz) = (xi - x[j], yi - y[j], zi - z[j]);
                row[j] = fmadd(dz, dz, fmadd(dy, dy, dx * dx));
            }
        }
    }

    /// Fill the table with distances (`ForceField::distance`).
    pub fn set_distances(&mut self, pos: &[f64]) {
        self.set_squared_distances(pos);
        for value in &mut self.values {
            *value = value.sqrt();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::PairTable;
    use crate::rdkit_mmff::distance;

    #[test]
    fn table_matches_single_distances_bit_for_bit() {
        let mut table = PairTable::default();
        // Growing and shrinking reuses the same table.
        for n in [0, 1, 2, 7, 20, 3] {
            let pos: Vec<f64> = (0..3 * n).map(|k| 5.0 * (k as f64 * 1.7).sin()).collect();
            table.set_distances(&pos);
            for i in 0..n {
                for j in (0..n).filter(|&j| j != i) {
                    let value = table.at(PairTable::index(i, j));
                    assert_eq!(value.to_bits(), distance(&pos, i, j).to_bits());
                }
            }
        }
    }
}
