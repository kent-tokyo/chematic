//! R/S and E/Z from 3D (`assign_stereo_from_3d`) before and after an exact
//! rigid motion or reflection.
//!
//! Each molecule (hydrogens added, embedded, coordinates rounded to
//! thousandths of an ångström) is moved by `p ↦ P p + t` with `P` an exact
//! rational rotation from an integer quaternion, or that rotation times the
//! mirror `diag(−1, 1, 1)`. Rust labels both conformers; the Lean checker
//! recomputes the moved points exactly.
//!
//! ```text
//! case <id> <atoms> <det: 1|-1>
//! P <9 rationals> <t: 3 rationals>
//! x <atom> <x> <y> <z>                 original coordinates (rationals)
//! c <atom> <n1> <n2> <n3> <n4>         four-neighbour atoms
//! d <a1> <a2> <subs of a1> ; <subs of a2>   double bonds
//! L <atom> <code>                      labels on the original coordinates
//! M <atom> <code>                      labels on the moved coordinates
//! end
//! ```
use crate::Rng;
use crate::rmsd::{Pt, Q, conformer, emit_q, milli, moved, random_rotation};
use chematic_core::{AtomIdx, BondOrder};
use std::io::{self, Write};

fn labels(mol: &chematic_core::Molecule, pts: &[Pt]) -> Vec<(u32, chematic_core::CipCode)> {
    let mut c = chematic_3d::Coords3D::new_zeroed(pts.len());
    for (i, p) in pts.iter().enumerate() {
        c.set(
            AtomIdx(i as u32),
            chematic_3d::Point3::new(p[0].f(), p[1].f(), p[2].f()),
        );
    }
    chematic_3d::assign_stereo_from_3d(mol, &c)
        .assignments
        .into_iter()
        .map(|(a, code)| (a.0, code))
        .collect()
}

pub(crate) fn run_smiles(
    out: &mut impl Write,
    limit: usize,
    mols: &[(String, String)],
) -> io::Result<()> {
    let mut rng = Rng(53);
    for (k, (id, smi)) in mols.iter().enumerate() {
        let Ok(heavy) = chematic_smiles::parse(smi) else {
            continue;
        };
        if heavy.atom_count() < 2 || heavy.atom_count() > limit {
            continue;
        }
        let mol = chematic_chem::add_hydrogens(&heavy);
        let Some(pts) = conformer(&chematic_3d::generate_coords(&mol)) else {
            continue;
        };
        if pts.len() != mol.atom_count() {
            continue;
        }
        let mut r = random_rotation(&mut rng);
        let mirror = k % 2 == 1;
        if mirror {
            for i in [0, 3, 6] {
                r[i] = Q(-r[i].0, r[i].1);
            }
        }
        let t: Pt = std::array::from_fn(|_| milli(rng.int(50_000)));
        let moved_pts: Vec<Pt> = pts.iter().map(|p| moved(&r, &t, p)).collect();
        writeln!(
            out,
            "case {id} {} {}",
            mol.atom_count(),
            if mirror { -1 } else { 1 }
        )?;
        write!(out, "P")?;
        for &q in r.iter().chain(&t) {
            emit_q(out, q)?;
        }
        writeln!(out)?;
        for (a, p) in pts.iter().enumerate() {
            write!(out, "x {a}")?;
            for &q in p {
                emit_q(out, q)?;
            }
            writeln!(out)?;
        }
        for a in 0..mol.atom_count() {
            let nbs: Vec<u32> = mol.neighbors(AtomIdx(a as u32)).map(|(n, _)| n.0).collect();
            if nbs.len() == 4 {
                writeln!(out, "c {a} {} {} {} {}", nbs[0], nbs[1], nbs[2], nbs[3])?;
            }
        }
        for b in 0..mol.bond_count() {
            let bond = mol.bond(chematic_core::BondIdx(b as u32));
            if bond.order != BondOrder::Double {
                continue;
            }
            let (a1, a2) = (bond.atom1, bond.atom2);
            let subs = |end: AtomIdx, other: AtomIdx| -> String {
                mol.neighbors(end)
                    .filter(|(n, _)| *n != other)
                    .map(|(n, _)| n.0.to_string())
                    .collect::<Vec<_>>()
                    .join(" ")
            };
            writeln!(
                out,
                "d {} {} {} ; {}",
                a1.0,
                a2.0,
                subs(a1, a2),
                subs(a2, a1)
            )?;
        }
        for (tag, pts) in [("L", &pts), ("M", &moved_pts)] {
            for (a, code) in labels(&mol, pts) {
                writeln!(out, "{tag} {a} {code:?}")?;
            }
        }
        writeln!(out, "end")?;
    }
    Ok(())
}
