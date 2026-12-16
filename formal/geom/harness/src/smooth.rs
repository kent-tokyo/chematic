//! Triangle smoothing (`rdkit_embed::triangle_smooth_bounds`) on dyadic
//! bounds, so every `f64` sum and difference Rust computes is exact and Lean
//! can replay the same loop on rationals. Witness distances come from integer
//! points under the L1 or L∞ metric (both satisfy the triangle inequality).
use std::io::{self, Write};

use chematic_3d::rdkit_embed::{BoundsMatrix, triangle_smooth_bounds};

use super::Rng;

fn emit_raw(out: &mut impl Write, data: &[f64]) -> io::Result<()> {
    write!(out, " |")?;
    for v in data {
        write!(out, " {v}")?;
    }
    Ok(())
}

fn emit_case(
    out: &mut impl Write,
    id: &str,
    n: usize,
    tol: f64,
    input: Vec<f64>,
    witness: Option<&[f64]>,
) -> io::Result<()> {
    let mut m = BoundsMatrix::from_raw(n, input.clone());
    let ok = triangle_smooth_bounds(&mut m, tol);
    write!(out, "{id} {n} {tol} {}", u8::from(ok))?;
    emit_raw(out, &input)?;
    emit_raw(out, m.raw())?;
    write!(out, " |")?;
    if let Some(w) = witness {
        for v in w {
            write!(out, " {v}")?;
        }
    }
    writeln!(out)
}

fn sixteenths(rng: &mut Rng, max: u64) -> f64 {
    rng.below(max * 16 + 1) as f64 / 16.0
}

pub(crate) fn run(out: &mut impl Write, seed: u64, count: usize) -> io::Result<()> {
    let mut rng = Rng(seed);
    for case in 0..count {
        let n = 2 + rng.below(11) as usize;
        let tol = match rng.below(6) {
            0 => 0.25,
            1 => 0.0625,
            _ => 0.0,
        };
        let mut input = vec![0.0; n * n];
        let id = format!("smooth-{seed}-{case}");
        if rng.chance(3, 4) {
            // Witness metric on integer points.
            let pts: Vec<[i64; 3]> = (0..n)
                .map(|_| [rng.int(20), rng.int(20), rng.int(20)])
                .collect();
            let chebyshev = rng.chance(1, 2);
            let dist = |a: [i64; 3], b: [i64; 3]| -> f64 {
                let diffs = [
                    (a[0] - b[0]).abs(),
                    (a[1] - b[1]).abs(),
                    (a[2] - b[2]).abs(),
                ];
                if chebyshev {
                    *diffs.iter().max().unwrap() as f64
                } else {
                    diffs.iter().sum::<i64>() as f64
                }
            };
            let mut w = vec![0.0; n * n];
            for i in 0..n {
                for j in 0..n {
                    w[i * n + j] = dist(pts[i], pts[j]);
                }
            }
            for i in 0..n {
                for j in i + 1..n {
                    let d = w[i * n + j];
                    let (lo, up) = match rng.below(4) {
                        // Unknown pair, as for distant atoms.
                        0 => (0.0, 1000.0),
                        1 => (d, d),
                        _ => (
                            (d - sixteenths(&mut rng, 6)).max(0.0),
                            d + sixteenths(&mut rng, 6),
                        ),
                    };
                    input[i * n + j] = up;
                    input[j * n + i] = lo;
                }
            }
            emit_case(out, &id, n, tol, input, Some(&w))?;
        } else {
            // Arbitrary bounds, often inconsistent.
            for i in 0..n {
                for j in i + 1..n {
                    let lo = sixteenths(&mut rng, 20);
                    let up = lo + sixteenths(&mut rng, 20);
                    input[i * n + j] = up;
                    input[j * n + i] = lo;
                }
            }
            emit_case(out, &id, n, tol, input, None)?;
        }
    }
    Ok(())
}
