//! Issue #1393: bridged systems and polyhedral cages drawn without atoms on
//! bonds, crossing bonds or atoms closer than half a bond.

use chematic_depict::compute_layout;
use chematic_smiles::parse;

const C60: &str = "C12=C3C4=C5C6=C1C7=C8C9=C1C%10=C%11C(=C29)C3=C2C3=C4C4=C5C5=C9C6=C7C6=C7C8=C1C1=C8C%10=C%10C%11=C2C2=C3C3=C4C4=C5C5=C%11C%12=C(C6=C95)C7=C1C1=C%12C5=C%11C4=C3C3=C5C(=C81)C%10=C23";

struct Metrics {
    worst_bond: f64,
    collisions: usize,
    on_bond: usize,
    crossings: usize,
}

fn seg_dist(p: (f64, f64), a: (f64, f64), b: (f64, f64)) -> f64 {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let len2 = dx * dx + dy * dy;
    let t = (((p.0 - a.0) * dx + (p.1 - a.1) * dy) / len2).clamp(0.0, 1.0);
    ((p.0 - a.0 - t * dx).powi(2) + (p.1 - a.1 - t * dy).powi(2)).sqrt()
}

fn cross(o: (f64, f64), a: (f64, f64), b: (f64, f64)) -> f64 {
    (a.0 - o.0) * (b.1 - o.1) - (a.1 - o.1) * (b.0 - o.0)
}

fn metrics(smiles: &str) -> Metrics {
    let mol = parse(smiles).unwrap();
    let layout = compute_layout(&mol);
    let p: Vec<(f64, f64)> = layout.coords.iter().map(|q| (q.x, q.y)).collect();
    let bonds: Vec<(usize, usize)> = mol
        .bonds()
        .map(|(_, b)| (b.atom1.0 as usize, b.atom2.0 as usize))
        .collect();
    let d = |i: usize, j: usize| ((p[i].0 - p[j].0).powi(2) + (p[i].1 - p[j].1).powi(2)).sqrt();
    let mut lens: Vec<f64> = bonds.iter().map(|&(a, b)| d(a, b)).collect();
    lens.sort_by(f64::total_cmp);
    let median = lens[lens.len() / 2];
    let worst_bond = lens
        .iter()
        .map(|l| (l / median - 1.0).abs())
        .fold(0.0, f64::max);
    let bonded = |i: usize, j: usize| {
        bonds
            .iter()
            .any(|&(a, b)| (a, b) == (i, j) || (a, b) == (j, i))
    };
    let n = p.len();
    let mut collisions = 0;
    for i in 0..n {
        for j in i + 1..n {
            if !bonded(i, j) && d(i, j) < 0.5 * median {
                collisions += 1;
            }
        }
    }
    let mut on_bond = 0;
    for i in 0..n {
        if bonds
            .iter()
            .any(|&(a, b)| a != i && b != i && seg_dist(p[i], p[a], p[b]) < 0.2 * median)
        {
            on_bond += 1;
        }
    }
    let mut crossings = 0;
    for (k, &(a, b)) in bonds.iter().enumerate() {
        for &(c, e) in &bonds[k + 1..] {
            if a == c || a == e || b == c || b == e {
                continue;
            }
            let d1 = cross(p[a], p[b], p[c]);
            let d2 = cross(p[a], p[b], p[e]);
            let d3 = cross(p[c], p[e], p[a]);
            let d4 = cross(p[c], p[e], p[b]);
            if d1 * d2 < 0.0 && d3 * d4 < 0.0 {
                crossings += 1;
            }
        }
    }
    Metrics {
        worst_bond,
        collisions,
        on_bond,
        crossings,
    }
}

const CASES: [(&str, &str); 9] = [
    (
        "morphine",
        "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O",
    ),
    ("twistane", "C1CC2CC3C1CC2CC3"),
    ("diamantane", "C1C2CC3C4C1C5CC(C4)CC3C5C2"),
    (
        "artemisinin",
        "C[C@@H]1CC[C@H]2[C@H](C(=O)O[C@H]3[C@@]24[C@H]1CC[C@](O3)(OO4)C)C",
    ),
    ("cubane", "C12C3C4C1C5C2C3C45"),
    (
        "dodecahedrane",
        "C12C3C4C5C1C6C7C2C8C3C9C4C1C5C6C2C7C8C9C12",
    ),
    ("prismane", "C12C3C1C4C2C34"),
    ("c60", C60),
    ("basketane", "C1CC2C3C4C1C5C2C3C45"),
];

/// Cages and bridged systems from the issue: no atom closer than half a
/// bond to another, none on a bond it is not part of, no crossing bonds
/// (morphine keeps the one crossing of its ethanamine bridge), and bonds
/// within the stated factor of the median.
#[test]
fn bridged_systems_and_cages_have_no_overlap() {
    for (name, smiles) in CASES {
        let m = metrics(smiles);
        let (crossings, worst_bond) = match name {
            "morphine" => (1, 0.3),
            "dodecahedrane" => (0, 2.0),
            "c60" => (0, 5.0),
            _ => (0, 1.0),
        };
        assert_eq!(m.collisions, 0, "{name}: atoms closer than half a bond");
        assert_eq!(m.on_bond, 0, "{name}: atom on a bond");
        assert!(
            m.crossings <= crossings,
            "{name}: {} crossings",
            m.crossings
        );
        assert!(
            m.worst_bond <= worst_bond,
            "{name}: worst bond deviation {:.3}",
            m.worst_bond
        );
    }
}

/// A cage with one substituent, or two on one face, is drawn with that face
/// outside, so the substituents point away from the cage.
#[test]
fn substituted_cubane_stays_clean() {
    for smiles in [
        "CC12C3C4C1C5C2C3C45",
        "OC(=O)C12C3C4C1C5C2C3C45",
        "OC(=O)C12C3C4C1(C(=O)O)C5C2C3C45",
        "CC12C3C1C4C2C34",
    ] {
        let m = metrics(smiles);
        assert_eq!(
            (m.collisions, m.on_bond, m.crossings),
            (0, 0, 0),
            "{smiles}"
        );
    }
}
