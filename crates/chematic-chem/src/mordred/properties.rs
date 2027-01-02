//! Mordred's atomic properties, on either the hydrogen-suppressed or the
//! hydrogen-explicit molecule.

use chematic_core::{AtomIdx, Molecule};

use super::tables;
use crate::rdkit_descriptor_list::estate::{n_outer_elecs, rdkit_atomic_number, total_hs};

/// `(short name, needs Gasteiger charges)`.
pub(super) const PROPERTIES: [(&str, bool); 12] = [
    ("c", true),
    ("dv", false),
    ("d", false),
    ("s", false),
    ("Z", false),
    ("m", false),
    ("v", false),
    ("se", false),
    ("pe", false),
    ("are", false),
    ("p", false),
    ("i", false),
];

pub(super) fn table(t: &[f64], z: u32) -> f64 {
    if z == 0 {
        return f64::NAN;
    }
    t.get(z as usize - 1).copied().unwrap_or(f64::NAN)
}

fn period(z: u32) -> f64 {
    match z {
        1..=2 => 1.0,
        3..=10 => 2.0,
        11..=18 => 3.0,
        19..=36 => 4.0,
        37..=54 => 5.0,
        55..=86 => 6.0,
        87..=118 => 7.0,
        _ => f64::NAN,
    }
}

fn neighbors_by_kind(mol: &Molecule, idx: AtomIdx) -> (usize, usize) {
    let mut heavy = 0;
    let mut hydrogen = 0;
    for (next, _) in mol.neighbors(idx) {
        if rdkit_atomic_number(mol, next) == 1 {
            hydrogen += 1;
        } else {
            heavy += 1;
        }
    }
    (heavy, hydrogen)
}

/// Kier-Hall valence electrons (delta-v).
fn valence_delta(mol: &Molecule, idx: AtomIdx) -> f64 {
    let z = rdkit_atomic_number(mol, idx);
    if z == 1 {
        return 0.0;
    }
    let charge = i32::from(mol.atom(idx).charge);
    let zv = n_outer_elecs(z) - charge;
    let total_z = z as i32 - charge;
    let (_, h) = neighbors_by_kind(mol, idx);
    f64::from(zv - h as i32 - total_hs(mol, idx)) / f64::from(total_z - zv - 1)
}

/// One atomic property over every atom of `full`; `None` when any is missing.
pub(super) fn property(full: &Molecule, name: &str) -> Option<Vec<f64>> {
    let values: Vec<f64> = match name {
        "c" => charges(full),
        _ => (0..full.atom_count())
            .map(|i| {
                let idx = AtomIdx(i as u32);
                let z = rdkit_atomic_number(full, idx);
                match name {
                    "dv" => valence_delta(full, idx),
                    "d" => neighbors_by_kind(full, idx).0 as f64,
                    "s" => {
                        let d = neighbors_by_kind(full, idx).0;
                        if d == 0 {
                            f64::NAN
                        } else {
                            ((2.0 / period(z)).powi(2) * valence_delta(full, idx) + 1.0) / d as f64
                        }
                    }
                    "Z" => f64::from(z),
                    "m" => table(&tables::MASS, z),
                    "v" => 4.0 / 3.0 * std::f64::consts::PI * table(&tables::VDW_RADIUS, z).powi(3),
                    "se" => table(&tables::SANDERSON, z),
                    "pe" => table(&tables::PAULING, z),
                    "are" => table(&tables::ALLRED_ROCOW, z),
                    "p" => table(&tables::POLARIZABILITY, z),
                    "i" => table(&tables::IONIZATION, z),
                    _ => f64::NAN,
                }
            })
            .collect(),
    };
    values.iter().all(|v| v.is_finite()).then_some(values)
}

/// Gasteiger charge of each atom plus that of its implicit hydrogens.
pub(super) fn charges(mol: &Molecule) -> Vec<f64> {
    if (0..mol.atom_count()).all(|i| total_hs(mol, AtomIdx(i as u32)) == 0) {
        return crate::gasteiger::gasteiger_charges(mol);
    }
    // `add_hydrogens` keeps the indices of the atoms it copies.
    let full = crate::hydrogen::add_hydrogens(mol);
    let q = crate::gasteiger::gasteiger_charges(&full);
    let mut out = q[..mol.atom_count()].to_vec();
    for (i, charge) in out.iter_mut().enumerate() {
        for (next, _) in full.neighbors(AtomIdx(i as u32)) {
            if next.0 as usize >= mol.atom_count() {
                *charge += q[next.0 as usize];
            }
        }
    }
    out
}
