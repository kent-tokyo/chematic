//! Kabsch superposition (`align_coords`) on exact rational inputs and their
//! images under exact rational rotations.
//!
//! Coordinates are integers in thousandths of an ångström; rotations come
//! from integer quaternions, so they are exactly orthogonal with
//! determinant 1 over the rationals. Rust sees the nearest `f64`s.
use std::io::{self, Write};

use chematic_3d::align_coords;

use super::Rng;

/// A rational number `num / den`.
#[derive(Clone, Copy)]
pub(crate) struct Q(pub i64, pub i64);
impl Q {
    pub(crate) fn f(self) -> f64 {
        self.0 as f64 / self.1 as f64
    }
}

/// Rotation matrix of the integer quaternion `(a, b, c, d)` over `a²+b²+c²+d²`.
fn rotation(q: [i64; 4]) -> [Q; 9] {
    let [a, b, c, d] = q;
    let n = a * a + b * b + c * c + d * d;
    [
        Q(a * a + b * b - c * c - d * d, n),
        Q(2 * (b * c - a * d), n),
        Q(2 * (b * d + a * c), n),
        Q(2 * (b * c + a * d), n),
        Q(a * a - b * b + c * c - d * d, n),
        Q(2 * (c * d - a * b), n),
        Q(2 * (b * d - a * c), n),
        Q(2 * (c * d + a * b), n),
        Q(a * a - b * b - c * c + d * d, n),
    ]
}

pub(crate) fn random_rotation(rng: &mut Rng) -> [Q; 9] {
    loop {
        let q = [rng.int(9), rng.int(9), rng.int(9), rng.int(9)];
        if q.iter().any(|&x| x != 0) {
            return rotation(q);
        }
    }
}

pub(crate) type Pt = [Q; 3];

/// `R p + t` in exact rationals (all denominators divide `rden * 1000`).
pub(crate) fn moved(r: &[Q; 9], t: &Pt, p: &Pt) -> Pt {
    // p and t are thousandths; r has one shared denominator.
    let den = r[0].1 * 1000;
    std::array::from_fn(|i| {
        let mut num = 0i64;
        for k in 0..3 {
            num += r[3 * i + k].0 * p[k].0;
        }
        Q(num + t[i].0 * r[0].1, den)
    })
}

pub(crate) fn milli(v: i64) -> Q {
    Q(v, 1000)
}

fn floats(ps: &[Pt]) -> Vec<[f64; 3]> {
    ps.iter().map(|p| [p[0].f(), p[1].f(), p[2].f()]).collect()
}

pub(crate) fn emit_q(out: &mut impl Write, q: Q) -> io::Result<()> {
    write!(out, " {}/{}", q.0, q.1)
}

fn emit_pts(out: &mut impl Write, ps: &[Pt]) -> io::Result<()> {
    write!(out, " |")?;
    for p in ps {
        for &c in p {
            emit_q(out, c)?;
        }
    }
    Ok(())
}

fn emit_motion(out: &mut impl Write, r: &[Q; 9], t: &Pt) -> io::Result<()> {
    write!(out, " |")?;
    for &c in r.iter().chain(t) {
        emit_q(out, c)?;
    }
    Ok(())
}

fn emit_fit(out: &mut impl Write, reference: &[Pt], mobile: &[Pt]) -> io::Result<()> {
    let fit = align_coords(&floats(reference), &floats(mobile));
    write!(out, " | {}", fit.rmsd)?;
    for row in fit.rotation {
        for v in row {
            write!(out, " {v}")?;
        }
    }
    for v in fit.translation {
        write!(out, " {v}")?;
    }
    Ok(())
}

/// One case: fit `xs` onto `ys`, then both moved by random proper motions.
/// `planted` is a rotation known to fit well (or none).
fn emit_case(
    out: &mut impl Write,
    rng: &mut Rng,
    id: &str,
    xs: &[Pt],
    ys: &[Pt],
    planted: Option<&[Q; 9]>,
) -> io::Result<()> {
    let p = random_rotation(rng);
    let q = random_rotation(rng);
    let s: Pt = std::array::from_fn(|_| milli(rng.int(30_000)));
    let u: Pt = std::array::from_fn(|_| milli(rng.int(30_000)));
    let xs2: Vec<Pt> = xs.iter().map(|x| moved(&p, &s, x)).collect();
    let ys2: Vec<Pt> = ys.iter().map(|y| moved(&q, &u, y)).collect();
    write!(out, "{id} {}", xs.len())?;
    emit_pts(out, xs)?;
    emit_pts(out, ys)?;
    emit_motion(out, &p, &s)?;
    emit_motion(out, &q, &u)?;
    write!(out, " |")?;
    if let Some(g) = planted {
        for &c in g {
            emit_q(out, c)?;
        }
    }
    emit_fit(out, ys, xs)?;
    emit_fit(out, &ys2, &xs2)?;
    writeln!(out)
}

fn random_cloud(rng: &mut Rng, n: usize, shape: u64) -> Vec<Pt> {
    (0..n)
        .map(|_| {
            let t = rng.int(10_000);
            match shape {
                // Collinear and coplanar clouds: degenerate covariance.
                0 => [milli(t), milli(2 * t), milli(-t)],
                1 => [milli(t), milli(rng.int(10_000)), milli(0)],
                _ => [milli(t), milli(rng.int(10_000)), milli(rng.int(10_000))],
            }
        })
        .collect()
}

pub(crate) fn run(out: &mut impl Write, seed: u64, count: usize) -> io::Result<()> {
    let mut rng = Rng(seed);
    for i in 0..count {
        let n = 1 + rng.below(24) as usize;
        let shape = if rng.chance(1, 5) { rng.below(2) } else { 2 };
        let xs = random_cloud(&mut rng, n, shape);
        let id = format!("rmsd-{seed}-{i}");
        match rng.below(4) {
            // Unrelated clouds.
            0 => {
                let ys = random_cloud(&mut rng, n, shape);
                emit_case(out, &mut rng, &id, &xs, &ys, None)?;
            }
            // Mirror image: the best proper fit is not the reflection.
            1 => {
                let ys: Vec<Pt> = xs
                    .iter()
                    .map(|p| [p[0], p[1], Q(-p[2].0, p[2].1)])
                    .collect();
                emit_case(out, &mut rng, &id, &xs, &ys, None)?;
            }
            // Planted rotation plus small noise (in thousandths).
            _ => {
                let g = random_rotation(&mut rng);
                let t: Pt = std::array::from_fn(|_| milli(rng.int(5_000)));
                let noise = rng.below(200) as i64;
                let ys: Vec<Pt> = xs
                    .iter()
                    .map(|x| {
                        let m = moved(&g, &t, x);
                        // Round to thousandths, then add noise.
                        std::array::from_fn(|k| {
                            let v = (m[k].0 as f64 / m[k].1 as f64 * 1000.0).round() as i64;
                            milli(v + rng.int(noise))
                        })
                    })
                    .collect();
                emit_case(out, &mut rng, &id, &xs, &ys, Some(&g))?;
            }
        }
    }
    Ok(())
}

pub(crate) fn conformer(coords: &chematic_3d::Coords3D) -> Option<Vec<Pt>> {
    coords
        .points
        .iter()
        .map(|p| {
            let c = [p.x, p.y, p.z];
            c.iter()
                .all(|v| v.is_finite() && v.abs() < 1e6)
                .then(|| std::array::from_fn(|k| milli((c[k] * 1000.0).round() as i64)))
        })
        .collect()
}

/// Two conformers of each molecule (distance geometry and ETKDG).
pub(crate) fn run_smiles(
    out: &mut impl Write,
    limit: usize,
    mols: &[(String, String)],
) -> io::Result<()> {
    let mut rng = Rng(29);
    for (id, smi) in mols {
        let Ok(mol) = chematic_smiles::parse(smi) else {
            continue;
        };
        if mol.atom_count() < 2 || mol.atom_count() > limit {
            continue;
        }
        let (Some(a), Some(b)) = (
            conformer(&chematic_3d::generate_coords(&mol)),
            conformer(&chematic_3d::generate_coords_etkdg(&mol)),
        ) else {
            continue;
        };
        if a.len() == b.len() {
            emit_case(out, &mut rng, id, &a, &b, None)?;
        }
    }
    Ok(())
}
