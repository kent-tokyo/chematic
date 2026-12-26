//! MMFF94 angle, stretch-bend, out-of-plane and torsion terms.
//!
//! For each molecule: add hydrogens, embed, jitter the coordinates, build two
//! fields, one with the angle, stretch-bend and torsion classes (energy and
//! gradient) and one with the out-of-plane class (energy only, as its
//! Cartesian gradient is not proved), and print the prepared terms with the
//! geometry Rust evaluates them at. Molecules with a nearly straight or
//! degenerate angle are skipped.
//!
//! ```text
//! case <id> <atoms>
//! x <atom> <x> <y> <z>
//! a <i> <j> <k> <theta0> <ka> <linear 0|1> <theta> <cos> <sin> <|ij|> <|kj|>
//! s <i> <j> <k> <r1> <r2> <theta0> <k1> <k2> <theta> <cos> <sin> <|ij|> <|kj|>
//! t <i> <j> <k> <l> <v1> <v2> <v3> <cos> <|t0|> <|t1|>
//! o <i> <j> <k> <l> <koop> <chi> <|ji|> <|jk|> <|jl|> <|n|>
//! E <energy of a, s and t>
//! O <energy of o>
//! g <atom> <gx> <gy> <gz>   gradient of a, s and t
//! end
//! ```
use crate::Rng;
use chematic_ff::rdkit_mmff::{MmffVariant, RdkitMmffField};
use std::io::{self, Write};

type V = [f64; 3];

fn at(p: &[f64], i: usize) -> V {
    [p[3 * i], p[3 * i + 1], p[3 * i + 2]]
}
fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn len(a: V) -> f64 {
    dot(a, a).sqrt()
}

/// `(theta, cos, sin, |ij|, |kj|)` of the angle at `j`.
fn angle(p: &[f64], i: usize, j: usize, k: usize) -> (f64, f64, f64, f64, f64) {
    let (u, v) = (sub(at(p, i), at(p, j)), sub(at(p, k), at(p, j)));
    let (a, b) = (len(u), len(v));
    let c = (dot(u, v) / (a * b)).clamp(-1.0, 1.0);
    (c.acos(), c, (1.0 - c * c).sqrt(), a, b)
}

pub(crate) fn run_smiles(
    out: &mut impl Write,
    limit: usize,
    mols: &[(String, String)],
) -> io::Result<()> {
    let mut rng = Rng(43);
    for (id, smi) in mols {
        let Ok(heavy) = chematic_smiles::parse(smi) else {
            continue;
        };
        if heavy.atom_count() < 3 || heavy.atom_count() > limit {
            continue;
        }
        let mol = chematic_chem::add_hydrogens(&heavy);
        let coords = chematic_3d::generate_coords(&mol);
        if coords.points.len() != mol.atom_count() {
            continue;
        }
        let mut pos: Vec<f64> = Vec::with_capacity(3 * mol.atom_count());
        for p in &coords.points {
            for v in [p.x, p.y, p.z] {
                // Jitter by up to ±0.25 Å in 1/1024 Å steps.
                pos.push(v + rng.int(256) as f64 / 1024.0);
            }
        }
        if pos.iter().any(|v| !v.is_finite()) {
            continue;
        }
        let xyz: Vec<[f64; 3]> = pos.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
        let field = |terms| {
            RdkitMmffField::with_terms(&mol, &xyz, MmffVariant::Mmff94, 100.0, false, terms)
        };
        let (Ok(bends), Ok(oops)) = (
            field([false, true, true, false, true, false, false]),
            field([false, false, false, true, false, false, false]),
        ) else {
            continue;
        };

        let mut lines = Vec::new();
        let mut degenerate = false;
        for &(i, j, k, theta0, ka, linear) in bends.formal_angle_terms() {
            let (t, c, s, a, b) = angle(&pos, i, j, k);
            degenerate |= s.is_nan() || s < 1e-3;
            let linear = u8::from(linear);
            lines.push(format!(
                "a {i} {j} {k} {theta0:?} {ka:?} {linear} {t:?} {c:?} {s:?} {a:?} {b:?}"
            ));
        }
        for &(i, j, k, r1, r2, theta0, k1, k2) in bends.formal_stretch_bend_terms() {
            let (t, c, s, a, b) = angle(&pos, i, j, k);
            degenerate |= s.is_nan() || s < 1e-3;
            lines.push(format!(
                "s {i} {j} {k} {r1:?} {r2:?} {theta0:?} {k1:?} {k2:?} {t:?} {c:?} {s:?} {a:?} {b:?}"
            ));
        }
        for &(i, j, k, l, v1, v2, v3) in bends.formal_torsion_terms() {
            let t0 = cross(sub(at(&pos, i), at(&pos, j)), sub(at(&pos, k), at(&pos, j)));
            let t1 = cross(sub(at(&pos, j), at(&pos, k)), sub(at(&pos, l), at(&pos, k)));
            let (d0, d1) = (len(t0), len(t1));
            let c = (dot(t0, t1) / (d0 * d1)).clamp(-1.0, 1.0);
            degenerate |= d0.is_nan() || d1.is_nan() || d0 < 1e-2 || d1 < 1e-2;
            degenerate |= c.abs() > 1.0 - 1e-6;
            lines.push(format!(
                "t {i} {j} {k} {l} {v1:?} {v2:?} {v3:?} {c:?} {d0:?} {d1:?}"
            ));
        }
        for &(i, j, k, l, koop) in oops.formal_oop_terms() {
            let u = sub(at(&pos, i), at(&pos, j));
            let v = sub(at(&pos, k), at(&pos, j));
            let w = sub(at(&pos, l), at(&pos, j));
            let n = cross(u, v);
            let (a, b, d, m) = (len(u), len(v), len(w), len(n));
            let sin_chi = (dot(n, w) / (m * d)).clamp(-1.0, 1.0);
            degenerate |= m.is_nan() || m < 1e-2 || sin_chi.abs() > 1.0 - 1e-6;
            let chi = sin_chi.asin();
            lines.push(format!(
                "o {i} {j} {k} {l} {koop:?} {chi:?} {a:?} {b:?} {d:?} {m:?}"
            ));
        }
        if degenerate || lines.is_empty() {
            continue;
        }

        let energy = bends.energy(&pos);
        let oop_energy = oops.energy(&pos);
        let mut grad = vec![0.0; pos.len()];
        bends.gradient(&pos, &mut grad);
        writeln!(out, "case {id} {}", mol.atom_count())?;
        for (a, c) in xyz.iter().enumerate() {
            writeln!(out, "x {a} {:?} {:?} {:?}", c[0], c[1], c[2])?;
        }
        for line in lines {
            writeln!(out, "{line}")?;
        }
        writeln!(out, "E {energy:?}")?;
        writeln!(out, "O {oop_energy:?}")?;
        for (a, g) in grad.chunks(3).enumerate() {
            writeln!(out, "g {a} {:?} {:?} {:?}", g[0], g[1], g[2])?;
        }
        writeln!(out, "end")?;
    }
    Ok(())
}
