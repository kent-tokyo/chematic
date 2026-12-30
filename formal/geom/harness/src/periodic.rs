//! Periodic neighbor lists and minimum images, on dyadic lattices and sites so
//! that the printed decimals are exact. Format: see `../../lean/Main.lean`.

use std::io::{self, Write};

use chematic_core::Element;
use chematic_crystal::{
    FractionalCoord, Lattice, PeriodicSite, PeriodicStructure, SiteSpecies, minimum_image,
};

use crate::Rng;

/// `k / 4`.
fn quarter(rng: &mut Rng, r: i64) -> f64 {
    rng.int(r) as f64 / 4.0
}

/// A random lattice: cubic-like, skewed, very skewed, or with rows permuted
/// (a zero diagonal entry sends `neighbors_within` to its search without a
/// cell list).
fn lattice(rng: &mut Rng) -> [[f64; 3]; 3] {
    let len = |rng: &mut Rng| (4 + rng.below(20)) as f64 / 4.0;
    let (a, b, c) = (len(rng), len(rng), len(rng));
    let skew = [0, 4, 24][rng.below(3) as usize];
    let mut m = [[a, 0.0, 0.0], [0.0, b, 0.0], [0.0, 0.0, c]];
    if skew > 0 {
        m[1][0] = quarter(rng, skew);
        m[2][0] = quarter(rng, skew);
        m[2][1] = quarter(rng, skew);
    }
    if rng.chance(1, 5) {
        m.rotate_left(1);
    }
    m
}

pub fn run(w: &mut impl Write, seed: u64, count: usize) -> io::Result<()> {
    let mut rng = Rng(seed);
    let mut case = 0;
    while case < count {
        let matrix = lattice(&mut rng);
        let Ok(cell) = Lattice::from_matrix(matrix) else {
            continue;
        };
        let cutoff = (1 + rng.below(20)) as f64 / 4.0;
        // Keep the exact enumeration on the Lean side small.
        let inv = cell.inverse_matrix();
        let box_size: f64 = (0..3)
            .map(|j| (0..3).map(|i| inv[i][j] * inv[i][j]).sum::<f64>().sqrt())
            .map(|norm| 2.0 * cutoff * norm + 4.0)
            .product();
        if box_size > 1_500.0 {
            continue;
        }
        let sites: Vec<[f64; 3]> = (0..1 + rng.below(4))
            .map(|_| std::array::from_fn(|_| rng.int(24) as f64 / 16.0))
            .collect();
        let structure = PeriodicStructure::new(
            cell.clone(),
            sites
                .iter()
                .map(|&f| {
                    PeriodicSite::new(
                        vec![SiteSpecies::full(Element::C)],
                        FractionalCoord::new(f),
                        None,
                    )
                    .expect("valid site")
                })
                .collect(),
        )
        .expect("valid structure");
        let Ok(neighbors) = chematic_crystal::neighbor::neighbors_within(&structure, cutoff) else {
            continue;
        };
        writeln!(w, "case periodic-{seed}-{case}")?;
        let m: Vec<String> = matrix.iter().flatten().map(f64::to_string).collect();
        writeln!(w, "M {}", m.join(" "))?;
        writeln!(w, "c {cutoff}")?;
        for f in &sites {
            writeln!(w, "s {} {} {}", f[0], f[1], f[2])?;
        }
        for n in neighbors {
            let [x, y, z] = n.image;
            let (i, j) = (n.center_index, n.neighbor_index);
            writeln!(w, "r {i} {j} {x} {y} {z} {}", n.distance)?;
        }
        for (i, &from) in sites.iter().enumerate() {
            for (j, &to) in sites.iter().enumerate() {
                let d = minimum_image(&cell, FractionalCoord::new(from), FractionalCoord::new(to));
                let [x, y, z] = d.image;
                writeln!(w, "m {i} {j} {x} {y} {z} {}", d.distance)?;
            }
        }
        writeln!(w, "end")?;
        case += 1;
    }
    Ok(())
}
