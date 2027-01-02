//! Mordred 2D descriptors (mordredcommunity 2.1.0 definitions).
//!
//! Descriptors are computed on RDKit's model of the molecule, as Mordred
//! computes them on an RDKit `Mol`. A value Mordred reports as missing is NaN.
//! All 1613 2D descriptors are returned, in Mordred's order (see
//! [`mordred_names`]); the 213 3D ones take coordinates
//! ([`mordred_3d_descriptors`]).
//!
//! Definitions follow mordredcommunity (BSD-3-Clause); see
//! `THIRD_PARTY_NOTICES.md`.

// The matrix and walk code indexes several parallel tables.
#![allow(clippy::needless_range_loop)]

mod autocorrelation;
mod chi;
mod eigen;
mod estate_types;
mod eta;
mod information;
mod kekule;
mod matrices;
mod paths;
mod properties;
mod ring_count;
mod simple;
mod tables;
mod threed;

use std::sync::LazyLock;

use chematic_core::Molecule;
use rustc_hash::FxHashMap;

/// All 2D descriptor names, in Mordred's order.
static ALL_NAMES: LazyLock<Vec<&'static str>> =
    LazyLock::new(|| include_str!("mordred/names.txt").lines().collect());

static INDEX: LazyLock<FxHashMap<&'static str, usize>> =
    LazyLock::new(|| ALL_NAMES.iter().enumerate().map(|(i, &n)| (n, i)).collect());

static NAMES_3D: LazyLock<Vec<&'static str>> =
    LazyLock::new(|| include_str!("mordred/names3d.txt").lines().collect());

static INDEX_3D: LazyLock<FxHashMap<&'static str, usize>> =
    LazyLock::new(|| NAMES_3D.iter().enumerate().map(|(i, &n)| (n, i)).collect());

/// Values by position in a name list; `None` until set.
struct Values {
    values: Vec<Option<f64>>,
    index: &'static FxHashMap<&'static str, usize>,
}

impl Values {
    fn new(index: &'static FxHashMap<&'static str, usize>) -> Self {
        Values {
            values: vec![None; index.len()],
            index,
        }
    }

    fn set(&mut self, name: &str, value: f64) {
        let index = self
            .index
            .get(name)
            .unwrap_or_else(|| panic!("unknown descriptor {name}"));
        self.values[*index] = Some(value);
    }
}

/// RDKit's `GetSymmSSSR`.
fn rings(mol: &Molecule) -> Vec<Vec<chematic_core::AtomIdx>> {
    chematic_perception::rdkit_sssr_ring_order(mol).unwrap_or_else(|| {
        chematic_perception::find_symmetrized_sssr(mol)
            .rings()
            .to_vec()
    })
}

/// The molecule as Mordred sees it.
struct Context<'a> {
    /// Hydrogen-suppressed, RDKit aromaticity.
    heavy: &'a Molecule,
    /// The same with every hydrogen an atom.
    full: Molecule,
    /// One fragment.
    connected: bool,
    /// Kekulé bond orders of `heavy` and of `full`.
    kekule: Option<Vec<chematic_core::BondOrder>>,
    kekule_full: Option<Vec<chematic_core::BondOrder>>,
    /// RDKit's descriptor list for the molecule.
    rdkit: Vec<(&'static str, f64)>,
}

fn compute(mol: &Molecule) -> Values {
    let mut values = Values::new(&INDEX);
    chematic_smiles::with_rdkit_model_molecule(mol, |model| {
        let view = crate::descriptors::descriptor_aromaticity(model);
        let heavy: &Molecule = &view;
        let full = crate::hydrogen::add_hydrogens(heavy);
        let kekule = kekule::orders(heavy);
        // Mordred kekulizes each form on its own: the atom ranks RDKit
        // kekulizes by differ once the hydrogens are atoms.
        let kekule_full = kekule::orders(&full);
        let ctx = Context {
            connected: is_connected(heavy),
            heavy,
            full,
            kekule,
            kekule_full,
            rdkit: crate::rdkit_descriptor_list::rdkit_descriptor_map(mol),
        };
        autocorrelation::compute(&ctx, &mut values);
        estate_types::compute(&ctx, &mut values);
        ring_count::compute(&ctx, &mut values);
        matrices::compute(&ctx, &mut values);
        paths::compute(&ctx, &mut values);
        chi::compute(&ctx, &mut values);
        information::compute(&ctx, &mut values);
        eta::compute(&ctx, &mut values);
        simple::compute(&ctx, &mut values);
    });
    values
}

fn is_connected(mol: &Molecule) -> bool {
    let n = mol.atom_count();
    let mut seen = vec![false; n];
    let mut stack = Vec::new();
    if n > 0 {
        seen[0] = true;
        stack.push(0usize);
    }
    let mut count = stack.len();
    while let Some(a) = stack.pop() {
        for (next, _) in mol.neighbors(chematic_core::AtomIdx(a as u32)) {
            let b = next.0 as usize;
            if !seen[b] {
                seen[b] = true;
                count += 1;
                stack.push(b);
            }
        }
    }
    count == n
}

/// `(name, value)` of every implemented descriptor, in Mordred's order.
pub fn mordred_descriptors(mol: &Molecule) -> Vec<(&'static str, f64)> {
    compute(mol)
        .values
        .into_iter()
        .zip(ALL_NAMES.iter())
        .filter_map(|(v, &name)| v.map(|v| (name, v)))
        .collect()
}

/// The 213 Mordred 3D descriptors, in Mordred's order.
///
/// `coords` has one row per atom of `add_hydrogens(mol)`, which is `mol`
/// itself when its hydrogens are already atoms. Returns `None` when the
/// number of rows differs. A value Mordred reports as missing is NaN.
pub fn mordred_3d_descriptors(
    mol: &Molecule,
    coords: &[[f64; 3]],
) -> Option<Vec<(&'static str, f64)>> {
    let full = crate::hydrogen::add_hydrogens(mol);
    if coords.len() != full.atom_count() || coords.is_empty() {
        return None;
    }
    let view = crate::descriptors::descriptor_aromaticity(&full);
    let mut values = Values::new(&INDEX_3D);
    threed::compute(&view, coords, &mut values);
    Some(
        values
            .values
            .iter()
            .zip(NAMES_3D.iter())
            .filter_map(|(v, &name)| v.map(|v| (name, v)))
            .collect(),
    )
}

/// The names [`mordred_descriptors`] returns.
pub fn mordred_names() -> &'static [&'static str] {
    static NAMES: LazyLock<Vec<&'static str>> = LazyLock::new(|| {
        let mol = chematic_smiles::parse("CC").expect("ethane");
        mordred_descriptors(&mol).iter().map(|&(n, _)| n).collect()
    });
    &NAMES
}

#[cfg(test)]
mod tests {
    use super::*;

    fn values(smiles: &str) -> std::collections::HashMap<&'static str, f64> {
        let mol = chematic_smiles::parse(smiles).unwrap();
        mordred_descriptors(&mol).into_iter().collect()
    }

    #[test]
    fn returns_every_2d_name_once_in_order() {
        let mol = chematic_smiles::parse("CCO").unwrap();
        let out = mordred_descriptors(&mol);
        assert_eq!(out.len(), 1613);
        assert!(
            out.iter()
                .map(|(n, _)| *n)
                .eq(mordred_names().iter().copied())
        );
    }

    #[test]
    fn matches_mordred_on_small_molecules() {
        let v = values("c1ccccc1O");
        assert_eq!(v["nAtom"], 13.0);
        assert_eq!(v["nHeavyAtom"], 7.0);
        assert_eq!(v["nBondsA"], 6.0);
        assert_eq!(v["nBondsKD"], 3.0);
        assert_eq!(v["nHBDon"], 1.0);
        assert_eq!(v["Diameter"], 4.0);
        // Stereo bond markers count as single bonds.
        assert_eq!(values("F/C=C/F")["nBondsKS"], 4.0);
    }

    #[test]
    fn missing_values_are_nan() {
        let v = values("CC.O");
        assert!(v["ETA_alpha"].is_nan());
        assert!(v["MID"].is_nan());
        assert!(!v["nAtom"].is_nan());
    }

    #[test]
    fn three_d_names_and_row_count() {
        let mol = chematic_smiles::parse("CO").unwrap();
        // Methanol: C, O, then four hydrogens.
        let xyz = [
            [0.0, 0.0, 0.0],
            [1.43, 0.0, 0.0],
            [-0.36, 1.03, 0.0],
            [-0.36, -0.51, 0.89],
            [-0.36, -0.51, -0.89],
            [1.75, -0.91, 0.0],
        ];
        let v = mordred_3d_descriptors(&mol, &xyz).unwrap();
        assert_eq!(v.len(), 213);
        let v: std::collections::HashMap<_, _> = v.into_iter().collect();
        assert!((v["GeomDiameter"] - 2.8664).abs() < 1e-3);
        assert!(v["PBF"] > 0.0 && v["MOMI-X"] >= v["MOMI-Z"]);
        assert!(mordred_3d_descriptors(&mol, &xyz[..2]).is_none());
    }
}
