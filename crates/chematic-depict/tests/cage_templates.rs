//! Bridged ring systems drawn from a fixed template: every bond within a
//! third of the median bond, no atom closer than half a bond to a non-bonded
//! atom, none within a quarter bond of a bond it is not on, no crossing.

use chematic_depict::{compute_layout, detect_crossings};
use chematic_smiles::parse;

struct Measures {
    worst_bond: f64,
    collisions: usize,
    on_bond: usize,
    crossings: usize,
}

fn seg_dist(p: (f64, f64), a: (f64, f64), b: (f64, f64)) -> f64 {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let len2 = dx * dx + dy * dy;
    let t = (((p.0 - a.0) * dx + (p.1 - a.1) * dy) / len2).clamp(0.0, 1.0);
    (p.0 - a.0 - t * dx).hypot(p.1 - a.1 - t * dy)
}

fn measure(smiles: &str) -> Measures {
    let mol = parse(smiles).unwrap();
    let layout = compute_layout(&mol);
    let p: Vec<(f64, f64)> = layout.coords.iter().map(|q| (q.x, q.y)).collect();
    let bonds: Vec<(usize, usize)> = mol
        .bonds()
        .map(|(_, b)| (b.atom1.0 as usize, b.atom2.0 as usize))
        .collect();
    let d = |i: usize, j: usize| (p[i].0 - p[j].0).hypot(p[i].1 - p[j].1);
    let mut lens: Vec<f64> = bonds.iter().map(|&(a, b)| d(a, b)).collect();
    lens.sort_by(f64::total_cmp);
    let median = lens[lens.len() / 2];
    let worst_bond = lens
        .iter()
        .map(|l| (l / median - 1.0).abs())
        .fold(0.0, f64::max);
    let bonded = |i: usize, j: usize| bonds.contains(&(i, j)) || bonds.contains(&(j, i));
    let (mut collisions, mut on_bond) = (0, 0);
    for i in 0..p.len() {
        for j in i + 1..p.len() {
            if !bonded(i, j) && d(i, j) < 0.5 * median {
                collisions += 1;
            }
        }
        for &(a, b) in &bonds {
            if a != i && b != i && seg_dist(p[i], p[a], p[b]) < 0.25 * median {
                on_bond += 1;
            }
        }
    }
    Measures {
        worst_bond,
        collisions,
        on_bond,
        crossings: detect_crossings(&layout, &mol).len(),
    }
}

const CASES: &[(&str, &str)] = &[
    ("bicyclo[1.1.1]pentane", "C1C2CC1C2"),
    ("twistane", "C1CC2CC3C1CC2CC3"),
    ("diamantane", "C1C2CC3C4C1C5CC(C4)CC3C5C2"),
    (
        "artemisinin",
        "C[C@@H]1CC[C@H]2[C@H](C(=O)O[C@H]3[C@@]24[C@H]1CC[C@](O3)(OO4)C)C",
    ),
];

#[test]
fn templated_cages_are_clean_and_even() {
    for &(name, smiles) in CASES {
        let m = measure(smiles);
        assert_eq!(m.collisions, 0, "{name}: atoms closer than half a bond");
        assert_eq!(m.on_bond, 0, "{name}: atom on a bond");
        assert_eq!(m.crossings, 0, "{name}: crossing bonds");
        assert!(
            m.worst_bond < 0.35,
            "{name}: worst bond deviation {:.3}",
            m.worst_bond
        );
    }
}
