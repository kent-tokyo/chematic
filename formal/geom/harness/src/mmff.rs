//! MMFF94 bond-stretch, van der Waals and electrostatic pair terms.
//!
//! For each molecule: add hydrogens, embed, jitter the coordinates (so the
//! gradient is far from zero), build `RdkitMmffField::with_terms` with only
//! the bond, vdW and electrostatic classes, and print the prepared pair terms,
//! the coordinates, Rust's total energy and Rust's analytic gradient. The
//! Lean checker recomputes both from the proved formulas.
//!
//! ```text
//! case <id> <atoms> <distance-dielectric 0|1>
//! x <atom> <x> <y> <z>
//! b <i> <j> <r0> <kb> <r>
//! v <i> <j> <R*> <eps> <r>
//! e <i> <j> <charge-term> <scale> <r>
//! E <energy>
//! g <atom> <gx> <gy> <gz>
//! end
//! ```
//!
//! Every float is printed with `{:?}` (shortest round-trip decimal), so the
//! checker reads the exact `f64` value back up to that decimal.
use crate::Rng;
use chematic_ff::rdkit_mmff::{MmffVariant, RdkitMmffField};
use std::io::{self, Write};

fn dist(p: &[f64], i: usize, j: usize) -> f64 {
    let d: Vec<f64> = (0..3).map(|k| p[3 * i + k] - p[3 * j + k]).collect();
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

pub(crate) fn run_smiles(
    out: &mut impl Write,
    limit: usize,
    mols: &[(String, String)],
) -> io::Result<()> {
    let mut rng = Rng(41);
    let mut cases = 0usize;
    for (id, smi) in mols {
        let Ok(heavy) = chematic_smiles::parse(smi) else {
            continue;
        };
        if heavy.atom_count() < 2 || heavy.atom_count() > limit {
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
        let terms = [true, false, false, false, false, true, true];
        let Ok(mut ff) =
            RdkitMmffField::with_terms(&mol, &xyz, MmffVariant::Mmff94, 100.0, false, terms)
        else {
            continue;
        };
        let distance = cases % 2 == 1;
        ff.set_distance_dependent_dielectric(distance);
        let bonds = ff.formal_bond_terms().to_vec();
        let pairs = ff.formal_nonbonded_terms();
        if bonds.iter().any(|&(i, j, ..)| dist(&pos, i, j) <= 0.0)
            || pairs.iter().any(|&(i, j, ..)| dist(&pos, i, j) <= 0.0)
        {
            continue;
        }
        let energy = ff.energy(&pos);
        let mut grad = vec![0.0; pos.len()];
        ff.gradient(&pos, &mut grad);
        cases += 1;
        writeln!(out, "case {id} {} {}", mol.atom_count(), u8::from(distance))?;
        for (a, c) in xyz.iter().enumerate() {
            writeln!(out, "x {a} {:?} {:?} {:?}", c[0], c[1], c[2])?;
        }
        for &(i, j, r0, kb) in &bonds {
            writeln!(out, "b {i} {j} {r0:?} {kb:?} {:?}", dist(&pos, i, j))?;
        }
        for &(i, j, vdw, ele) in &pairs {
            let r = dist(&pos, i, j);
            if let Some((rs, eps)) = vdw {
                writeln!(out, "v {i} {j} {rs:?} {eps:?} {r:?}")?;
            }
            if let Some((q, is14)) = ele {
                let s = if is14 { "0.75" } else { "1" };
                writeln!(out, "e {i} {j} {q:?} {s} {r:?}")?;
            }
        }
        writeln!(out, "E {energy:?}")?;
        for (a, g) in grad.chunks(3).enumerate() {
            writeln!(out, "g {a} {:?} {:?} {:?}", g[0], g[1], g[2])?;
        }
        writeln!(out, "end")?;
    }
    Ok(())
}
