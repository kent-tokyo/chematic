//! The 213 descriptors that need 3D coordinates: charged partial surface
//! areas, geometric and gravitational indices, 3D-MoRSE, moments of inertia
//! and the plane of best fit.

use std::sync::LazyLock;

use chematic_core::{AtomIdx, Molecule};

use super::eigen::symmetric_eigen;
use super::information::mass;
use super::properties::{charges, property, table};
use super::{Values, tables};
use crate::rdkit_descriptor_list::estate::rdkit_atomic_number;

const SOLVENT_RADIUS: f64 = 1.4;
const MORSE_DISTANCES: usize = 32;

/// Points on the unit sphere: an icosahedron subdivided four times, edge
/// midpoints kept once per face that has them, as Mordred builds its mesh.
static SPHERE: LazyLock<Vec<[f64; 3]>> = LazyLock::new(|| {
    let t = f64::midpoint(1.0, 5.0f64.sqrt());
    let mut points: Vec<[f64; 3]> = [
        [-1.0, t, 0.0],
        [1.0, t, 0.0],
        [-1.0, -t, 0.0],
        [1.0, -t, 0.0],
        [0.0, -1.0, t],
        [0.0, 1.0, t],
        [0.0, -1.0, -t],
        [0.0, 1.0, -t],
        [t, 0.0, -1.0],
        [t, 0.0, 1.0],
        [-t, 0.0, -1.0],
        [-t, 0.0, 1.0],
    ]
    .map(unit)
    .to_vec();
    let mut faces: Vec<[usize; 3]> = vec![
        [0, 11, 5],
        [0, 5, 1],
        [0, 1, 7],
        [0, 7, 10],
        [0, 10, 11],
        [1, 5, 9],
        [5, 11, 4],
        [11, 10, 2],
        [10, 7, 6],
        [7, 1, 8],
        [3, 9, 4],
        [3, 4, 2],
        [3, 2, 6],
        [3, 6, 8],
        [3, 8, 9],
        [4, 9, 5],
        [2, 4, 11],
        [6, 2, 10],
        [8, 6, 7],
        [9, 8, 1],
    ];
    for _ in 1..5 {
        let (nv, nf) = (points.len(), faces.len());
        for (a, b) in [(0, 1), (1, 2), (0, 2)] {
            for face in &faces {
                let (p, q) = (points[face[a]], points[face[b]]);
                points.push(unit([p[0] + q[0], p[1] + q[1], p[2] + q[2]]));
            }
        }
        let column = |k: usize| faces.iter().map(move |f| f[k]);
        let mid = |block: usize| (0..nf).map(move |i| nv + block * nf + i);
        let (ab, bc, ac) = (0, 1, 2);
        let flat: Vec<usize> = column(0)
            .chain(column(1))
            .chain(column(2))
            .chain(mid(ab))
            .chain(mid(ab))
            .chain(mid(ab))
            .chain(mid(ac))
            .chain(mid(ac))
            .chain(mid(ac))
            .chain(mid(bc))
            .chain(mid(bc))
            .chain(mid(bc))
            .collect();
        let count = flat.len() / 3;
        faces = (0..count)
            .map(|i| [flat[i], flat[count + i], flat[2 * count + i]])
            .collect();
    }
    points
});

fn unit(v: [f64; 3]) -> [f64; 3] {
    let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    [v[0] / n, v[1] / n, v[2] / n]
}

fn squared(a: [f64; 3], b: [f64; 3]) -> f64 {
    (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)
}

/// Solvent accessible surface area of every atom.
fn surface_areas(radii: &[f64], xyz: &[[f64; 3]], distance: &[f64]) -> Vec<f64> {
    let n = xyz.len();
    (0..n)
        .map(|i| {
            let area = 4.0 * std::f64::consts::PI * radii[i] * radii[i];
            let mut near: Vec<usize> = (0..n)
                .filter(|&j| j != i && distance[i * n + j] <= radii[i] + radii[j])
                .collect();
            if near.is_empty() {
                return area;
            }
            // Closest first: they bury the most points.
            near.sort_by(|&a, &b| distance[i * n + a].total_cmp(&distance[i * n + b]));
            let mut exposed = 0usize;
            let mut last = near[0];
            for p in SPHERE.iter() {
                let point = [
                    p[0] * radii[i] + xyz[i][0],
                    p[1] * radii[i] + xyz[i][1],
                    p[2] * radii[i] + xyz[i][2],
                ];
                let inside = |j: usize| squared(point, xyz[j]) <= radii[j] * radii[j];
                if inside(last) {
                    continue;
                }
                match near.iter().copied().find(|&j| inside(j)) {
                    Some(j) => last = j,
                    None => exposed += 1,
                }
            }
            area * exposed as f64 / SPHERE.len() as f64
        })
        .collect()
}

fn ratio(n: f64, d: f64) -> f64 {
    if d == 0.0 { f64::NAN } else { n / d }
}

/// Mordred's charged partial surface area descriptors.
fn surface_charges(out: &mut Values, q: &[f64], area: &[f64]) {
    let n = q.len() as f64;
    let total: f64 = area.iter().sum();
    let finite = q.iter().all(|x| x.is_finite());
    let missing = |v: f64| if finite { v } else { f64::NAN };
    let mut sides = [[0.0; 5]; 2];
    for (side, (sign, name)) in [(-1.0, "N"), (1.0, "P")].into_iter().enumerate() {
        let mask: Vec<usize> = (0..q.len()).filter(|&i| q[i] * sign > 0.0).collect();
        let charge: f64 = mask.iter().map(|&i| q[i]).sum();
        let sum: f64 = mask.iter().map(|&i| area[i]).sum();
        let weighted: f64 = mask.iter().map(|&i| q[i] * area[i]).sum();
        let values = [
            sum,
            charge * sum,
            weighted,
            charge / n * sum,
            ratio(charge, mask.len() as f64) * sum,
        ];
        for (k, v) in values.into_iter().enumerate() {
            let v = missing(v);
            sides[side][k] = v;
            out.set(&format!("P{name}SA{}", k + 1), v);
            out.set(&format!("F{name}SA{}", k + 1), ratio(v, total));
            out.set(&format!("W{name}SA{}", k + 1), v * total / 1000.0);
        }
        // The largest charge of this sign, its share and its surface.
        let top = mask
            .iter()
            .copied()
            .max_by(|&a, &b| q[a].abs().total_cmp(&q[b].abs()).then(b.cmp(&a)));
        let value = top.map_or(0.0, |i| ratio(area[i], ratio(q[i], charge)));
        out.set(if sign < 0.0 { "RNCS" } else { "RPCS" }, missing(value));
    }
    for k in 0..5 {
        out.set(&format!("DPSA{}", k + 1), sides[1][k] - sides[0][k]);
    }
    let polar: f64 = (0..q.len())
        .filter(|&i| q[i].abs() >= 0.2)
        .map(|i| area[i])
        .sum();
    let apolar: f64 = (0..q.len())
        .filter(|&i| q[i].abs() < 0.2)
        .map(|i| area[i])
        .sum();
    out.set("TASA", missing(apolar));
    out.set("TPSA", missing(polar));
    out.set("RASA", missing(ratio(apolar, total)));
    out.set("RPSA", missing(ratio(polar, total)));
}

fn gravitational(out: &mut Values, mol: &Molecule, masses: &[f64], z: &[u32], distance: &[f64]) {
    let n = masses.len();
    for (suffix, heavy) in [("", true), ("H", false)] {
        let keep = |i: usize| !heavy || z[i] != 1;
        let term = |i: usize, j: usize| {
            let d = distance[i * n + j];
            masses[i] * masses[j] / (d * d)
        };
        let mut all = 0.0;
        for i in (0..n).filter(|&i| keep(i)) {
            for j in (i + 1..n).filter(|&j| keep(j)) {
                all += term(i, j);
            }
        }
        let bonded: f64 = mol
            .bonds()
            .map(|(_, b)| (b.atom1.0 as usize, b.atom2.0 as usize))
            .filter(|&(i, j)| keep(i) && keep(j))
            .map(|(i, j)| term(i, j))
            .sum();
        out.set(&format!("GRAV{suffix}"), all);
        out.set(&format!("GRAV{suffix}p"), bonded);
    }
}

fn geometry(out: &mut Values, n: usize, distance: &[f64]) {
    let eccentricity: Vec<f64> = (0..n)
        .map(|i| {
            distance[i * n..(i + 1) * n]
                .iter()
                .copied()
                .fold(0.0, f64::max)
        })
        .collect();
    let radius = eccentricity.iter().copied().fold(f64::INFINITY, f64::min);
    let diameter = eccentricity.iter().copied().fold(0.0, f64::max);
    out.set("GeomDiameter", diameter);
    out.set("GeomRadius", radius);
    out.set("GeomShapeIndex", ratio(diameter - radius, radius));
    out.set("GeomPetitjeanIndex", ratio(diameter - radius, diameter));
}

fn morse(out: &mut Values, full: &Molecule, distance: &[f64]) {
    let n = full.atom_count();
    let methane = chematic_smiles::parse("C").expect("methane");
    let weights: Vec<(&str, Vec<f64>)> = ["", "m", "v", "se", "p"]
        .into_iter()
        .map(|name| {
            if name.is_empty() {
                return (name, vec![1.0; n]);
            }
            let carbon = property(&methane, name).map_or(f64::NAN, |v| v[0]);
            let w = property(full, name).map_or_else(
                || vec![f64::NAN; n],
                |v| v.iter().map(|x| x / carbon).collect(),
            );
            (name, w)
        })
        .collect();
    for order in 1..=MORSE_DISTANCES {
        let scale = (order - 1) as f64;
        let mut sums = [0.0; 5];
        for i in 0..n {
            for j in i + 1..n {
                let sr = scale * distance[i * n + j];
                let term = if order == 1 { 1.0 } else { sr.sin() / sr };
                for (sum, (_, w)) in sums.iter_mut().zip(&weights) {
                    *sum += term * w[i] * w[j];
                }
            }
        }
        for (sum, (name, _)) in sums.into_iter().zip(&weights) {
            let value = if n <= 1 { f64::NAN } else { sum };
            out.set(&format!("Mor{order:02}{name}"), value);
        }
    }
}

/// Eigenvalues of a symmetric 3x3 matrix in ascending order and the matching
/// eigenvectors, row after row.
fn eigen3(m: [[f64; 3]; 3]) -> (Vec<f64>, Vec<f64>) {
    let flat: Vec<f64> = m.iter().flatten().copied().collect();
    symmetric_eigen(&flat, 3)
}

/// Second moments of `xyz` about its weighted centre.
fn moments(xyz: &[[f64; 3]], weights: &[f64]) -> ([f64; 3], [[f64; 3]; 3]) {
    let total: f64 = weights.iter().sum();
    let mut centre = [0.0; 3];
    for (p, &w) in xyz.iter().zip(weights) {
        for k in 0..3 {
            centre[k] += w * p[k] / total;
        }
    }
    let mut m = [[0.0; 3]; 3];
    for (p, &w) in xyz.iter().zip(weights) {
        for a in 0..3 {
            for b in 0..3 {
                m[a][b] += w * (p[a] - centre[a]) * (p[b] - centre[b]);
            }
        }
    }
    (centre, m)
}

fn inertia_and_plane(out: &mut Values, masses: &[f64], xyz: &[[f64; 3]]) {
    let (_, m) = moments(xyz, masses);
    let trace = m[0][0] + m[1][1] + m[2][2];
    let mut inertia = [[0.0; 3]; 3];
    for a in 0..3 {
        for b in 0..3 {
            inertia[a][b] = if a == b { trace - m[a][a] } else { -m[a][b] };
        }
    }
    let (values, _) = eigen3(inertia);
    for (axis, value) in ["X", "Y", "Z"]
        .into_iter()
        .zip([values[2], values[1], values[0]])
    {
        out.set(&format!("MOMI-{axis}"), value);
    }
    // Mean distance from the plane through the centroid along the two
    // directions of largest spread.
    let (centre, spread) = moments(xyz, &vec![1.0; xyz.len()]);
    let (_, vectors) = eigen3(spread);
    let normal = &vectors[..3];
    let plane: f64 = xyz
        .iter()
        .map(|p| {
            (0..3)
                .map(|k| (p[k] - centre[k]) * normal[k])
                .sum::<f64>()
                .abs()
        })
        .sum::<f64>()
        / xyz.len() as f64;
    out.set("PBF", if xyz.len() < 4 { 0.0 } else { plane });
}

/// `full` has every hydrogen as an atom and one coordinate row per atom.
pub(super) fn compute(full: &Molecule, xyz: &[[f64; 3]], out: &mut Values) {
    let n = full.atom_count();
    let z: Vec<u32> = (0..n)
        .map(|i| rdkit_atomic_number(full, AtomIdx(i as u32)))
        .collect();
    let masses: Vec<f64> = (0..n).map(|i| mass(full, AtomIdx(i as u32))).collect();
    let distance: Vec<f64> = xyz
        .iter()
        .flat_map(|&a| xyz.iter().map(move |&b| squared(a, b).sqrt()))
        .collect();
    let radii: Vec<f64> = z
        .iter()
        .map(|&z| table(&tables::VDW_RADIUS, z) + SOLVENT_RADIUS)
        .collect();
    let area = surface_areas(&radii, xyz, &distance);
    surface_charges(out, &charges(full), &area);
    geometry(out, n, &distance);
    gravitational(out, full, &masses, &z, &distance);
    morse(out, full, &distance);
    inertia_and_plane(out, &masses, xyz);
}
