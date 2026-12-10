//! Uniform cell list for exact fixed-cutoff neighbor queries.

use std::collections::HashMap;

use crate::mmcif::structure::contacts::distance_between;

/// Points bucketed into cubes whose edge equals the cutoff. Any point within
/// the cutoff of a query lies in one of the 27 surrounding cubes.
pub(crate) struct Grid {
    cutoff: f64,
    points: Vec<[f64; 3]>,
    cells: HashMap<[i64; 3], Vec<usize>>,
    lower: [f64; 3],
    upper: [f64; 3],
}

impl Grid {
    pub(crate) fn new(points: Vec<[f64; 3]>, cutoff: f64) -> Self {
        let mut cells: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
        for (index, &point) in points.iter().enumerate() {
            cells.entry(cell(point, cutoff)).or_default().push(index);
        }
        let mut lower = [f64::INFINITY; 3];
        let mut upper = [f64::NEG_INFINITY; 3];
        for point in &points {
            for axis in 0..3 {
                lower[axis] = lower[axis].min(point[axis] - cutoff);
                upper[axis] = upper[axis].max(point[axis] + cutoff);
            }
        }
        Self {
            cutoff,
            points,
            cells,
            lower,
            upper,
        }
    }

    /// Visit each stored point within the inclusive cutoff of `query`, with
    /// its distance. Order is unspecified; callers break ties explicitly.
    pub(crate) fn for_each_within(&self, query: [f64; 3], mut visit: impl FnMut(usize, f64)) {
        if (0..3).any(|axis| query[axis] < self.lower[axis] || query[axis] > self.upper[axis]) {
            return;
        }
        let [cx, cy, cz] = cell(query, self.cutoff);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let key = [cx + dx, cy + dy, cz + dz];
                    for &index in self.cells.get(&key).map_or(&[][..], Vec::as_slice) {
                        let distance = distance_between(query, self.points[index]);
                        if distance <= self.cutoff {
                            visit(index, distance);
                        }
                    }
                }
            }
        }
    }
}

fn cell(point: [f64; 3], cutoff: f64) -> [i64; 3] {
    // Saturating float-to-int casts keep enormous (finite) coordinates in the
    // outermost cells; distances are still checked exactly.
    point.map(|value| (value / cutoff).floor() as i64)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_exactly_the_points_within_the_cutoff() {
        let points: Vec<[f64; 3]> = (0..200)
            .map(|i| {
                let t = f64::from(i);
                [
                    (t * 0.37).sin() * 9.0,
                    (t * 0.11).cos() * 7.0,
                    t * 0.05 - 4.0,
                ]
            })
            .collect();
        let grid = Grid::new(points.clone(), 2.5);
        for query in [[0.0, 0.0, 0.0], [5.0, -3.0, 1.0], [-8.9, 6.5, 4.0]] {
            let mut found = Vec::new();
            grid.for_each_within(query, |index, distance| {
                assert_eq!(distance, distance_between(query, points[index]));
                found.push(index);
            });
            found.sort_unstable();
            let expected: Vec<_> = (0..points.len())
                .filter(|&i| distance_between(query, points[i]) <= 2.5)
                .collect();
            assert_eq!(found, expected);
        }
    }
}
