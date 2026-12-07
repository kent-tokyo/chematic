//! Small bridged systems and ginkgolide B: redrawing a bridged ring system
//! must not bring atoms closer than half a bond or put an atom on a bond
//! that the polygon drawing kept clear (regressions seen after #1403).
//!
//! Distances are in units of the drawing's median bond, over the whole
//! molecule (substituents included).

use chematic_depict::{compute_layout, detect_crossings};
use chematic_smiles::parse;

const ALPHA_PINENE: &str = "CC1=CCC2CC1C2(C)C";
const BICYCLO_111_PENTANE: &str = "C1C2CC1C2";
const VANCOMYCIN: &str = "C[C@H]1[C@H]([C@@](C[C@@H](O1)O[C@@H]2[C@H]([C@@H]([C@H](O[C@H]2OC3=C4C=C5C=C3OC6=C(C=C(C=C6)[C@H]([C@H](C(=O)N[C@H](C(=O)N[C@H]5C(=O)N[C@@H]7C8=CC(=C(C=C8)O)C9=C(C=C(C=C9O)O)[C@H](NC(=O)[C@H]([C@@H](C1=CC(=C(O4)C=C1)Cl)O)NC7=O)C(=O)O)CC(=O)N)NC(=O)[C@@H](CC(C)C)NC)O)Cl)CO)O)O)(C)N)O";
const GINKGOLIDE_B: &str = "C[C@@H]1C(=O)O[C@@H]2[C@]1([C@@]34C(=O)O[C@H]5[C@]3([C@@H]2O)[C@@]6([C@@H](C5)C(C)(C)C)[C@H](C(=O)O[C@H]6O4)O)O";

#[derive(Debug)]
struct Overlaps {
    crossings: usize,
    /// Non-bonded atom pairs closer than half a bond.
    collisions: usize,
    /// Carbon atoms within a quarter bond of a bond they are not on.
    carbon_on_bond: usize,
    /// Heteroatoms within 0.35 bond of a bond they are not on, or two
    /// heteroatoms closer than 0.8 bond without a bond.
    label_clashes: usize,
}

fn seg_dist(p: (f64, f64), a: (f64, f64), b: (f64, f64)) -> f64 {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let len2 = dx * dx + dy * dy;
    if len2 == 0.0 {
        return (p.0 - a.0).hypot(p.1 - a.1);
    }
    let t = (((p.0 - a.0) * dx + (p.1 - a.1) * dy) / len2).clamp(0.0, 1.0);
    (p.0 - a.0 - t * dx).hypot(p.1 - a.1 - t * dy)
}

fn overlaps(smiles: &str) -> Overlaps {
    let mol = parse(smiles).unwrap();
    let layout = compute_layout(&mol);
    let p: Vec<(f64, f64)> = layout.coords.iter().map(|q| (q.x, q.y)).collect();
    let labelled: Vec<bool> = mol
        .atoms()
        .map(|(_, a)| a.element.atomic_number() != 6)
        .collect();
    let bonds: Vec<(usize, usize)> = mol
        .bonds()
        .map(|(_, b)| (b.atom1.0 as usize, b.atom2.0 as usize))
        .collect();
    let d = |i: usize, j: usize| (p[i].0 - p[j].0).hypot(p[i].1 - p[j].1);
    let mut lens: Vec<f64> = bonds.iter().map(|&(a, b)| d(a, b)).collect();
    lens.sort_by(f64::total_cmp);
    let median = lens[lens.len() / 2];
    let bonded = |i: usize, j: usize| bonds.contains(&(i, j)) || bonds.contains(&(j, i));
    let n = labelled.len();
    let mut out = Overlaps {
        crossings: detect_crossings(&layout, &mol).len(),
        collisions: 0,
        carbon_on_bond: 0,
        label_clashes: 0,
    };
    for i in 0..n {
        for j in i + 1..n {
            if bonded(i, j) {
                continue;
            }
            if d(i, j) < 0.5 * median {
                out.collisions += 1;
            }
            if labelled[i] && labelled[j] && d(i, j) < 0.8 * median {
                out.label_clashes += 1;
            }
        }
        for &(a, b) in &bonds {
            if a == i || b == i {
                continue;
            }
            let near = seg_dist(p[i], p[a], p[b]);
            if labelled[i] && near < 0.35 * median {
                out.label_clashes += 1;
            } else if !labelled[i] && near < 0.25 * median {
                out.carbon_on_bond += 1;
            }
        }
    }
    out
}

// Synthetic hydrocarbon reduced from the topology of PubChem CID 13342
// (2026-12-01), with bond orders and side branches removed. This generated
// test input is redistributed under this crate's MIT OR Apache-2.0 license.
// SHA-256 of the UTF-8 SMILES and LF: 7964bd205f05fb8456af9b761a6b65b0791c411521b86aeb900ace90d2bbe0c8.
// chematic 1.2.11 default layout puts the tip 3.386 px from a ring bond
// (median bond 42.263 px). The existing relative thresholds apply below.
#[test]
fn terminal_chain_atom_clears_an_existing_ring_bond() {
    let smiles = "C12C3C4(CCCCCCC4CCC3(CCC1)CC)CC2";
    let m = overlaps(smiles);
    assert_eq!(m.carbon_on_bond, 0, "{m:?}");
    assert_eq!(m.collisions, 0, "{m:?}");
    assert_eq!(m.crossings, 0, "{m:?}");
}

#[test]
fn alpha_pinene_has_no_overlaps() {
    let m = overlaps(ALPHA_PINENE);
    assert_eq!(m.collisions, 0, "{m:?}");
    assert_eq!(m.carbon_on_bond, 0, "{m:?}");
}

#[test]
fn bicyclo_111_pentane_has_no_collision() {
    let m = overlaps(BICYCLO_111_PENTANE);
    assert_eq!(m.collisions, 0, "{m:?}");
}

#[test]
fn ginkgolide_b_has_one_collision_and_no_carbon_on_bond() {
    let m = overlaps(GINKGOLIDE_B);
    assert!(m.collisions <= 1, "{m:?}");
    assert_eq!(m.carbon_on_bond, 0, "{m:?}");
}

// Synthetic hydrocarbon derived from PubChem CID 36314 (2026-12-01).
// Only the fused rings and two methyls are needed. Redistributable under
// this crate's MIT/Apache-2.0 terms. SHA-256 of the UTF-8 SMILES, no newline:
// ba5ba9db504682c720ddc4aefc25c55f028208d2892323c349131462b543001a
// chematic 1.2.11, default compute_layout: a methyl ended within 0.1
// median bond lengths of a ring bond. overlaps() uses 0.25 as the cutoff.
#[test]
fn gem_dimethyl_fused_rings_keep_terminals_off_other_bonds() {
    let m = overlaps("C1C2CCC3CCCC3CC(C2(C)C)CC1");
    assert_eq!(m.carbon_on_bond, 0, "{m:?}");
    assert_eq!(m.collisions, 0, "{m:?}");
    assert_eq!(m.crossings, 0, "{m:?}");
}

// Vancomycin: a methyl drawn about 0.47 bond lengths from a ring atom
// (between the old 0.45 clash limit and half a bond) is now a clash that the
// relief turns away.
#[test]
fn vancomycin_has_no_collision() {
    let m = overlaps(VANCOMYCIN);
    assert_eq!(m.collisions, 0, "{m:?}");
    assert_eq!(m.carbon_on_bond, 0, "{m:?}");
}

// Ginkgolide B: two atoms drawn 0.50 bond lengths apart are turned away
// from each other now that the clash limit sits just over half a bond.
#[test]
fn ginkgolide_b_has_no_collision() {
    let m = overlaps(GINKGOLIDE_B);
    assert_eq!(m.collisions, 0, "{m:?}");
    assert_eq!(m.carbon_on_bond, 0, "{m:?}");
}
