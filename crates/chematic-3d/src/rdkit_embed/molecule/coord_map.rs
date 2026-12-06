//! RDKit's `coordMap` embedding and `AllChem.ConstrainedEmbed`.
//!
//! A coordinate map fixes the positions of some atoms (a "core") during
//! embedding. This port follows RDKit 2026.09.2
//! (`Code/GraphMol/DistGeomHelpers/Embedder.cpp`) for the default
//! `useRandomCoords=False` path:
//!
//! * every pair of mapped atoms gets lower = upper bound = their distance in
//!   the map, before triangle smoothing, which then runs with a 0.05 Å
//!   tolerance (`adjustBoundsMatFromCoordMap`, `setupInitialBoundsMatrix`);
//! * mapped atoms get no tetrahedral-centre check, and a double bond whose
//!   two stereo-controlling atoms are both mapped gets no E/Z check
//!   (`findChiralSets`, `findDoubleBonds`);
//! * an experimental or forced torsion whose four atoms are all mapped gets
//!   no ETKDG term (`CrystalFFDetails::constrainedAtoms`).
//!
//! The embedded coordinates are not moved onto the map: as in RDKit, only
//! the internal distances of the mapped atoms are fixed.
//! [`rdkit_constrained_embed`] adds the alignment and the tethered UFF
//! clean-up of `AllChem.ConstrainedEmbed`.

use chematic_core::Molecule;
use chematic_ff::rdkit_uff::{RdkitUffField, rdkit_uff_has_all_params};

use super::super::dg::BoundsMatrix;
use super::{
    PreparedFragment, RdkitEmbedError, RdkitEmbedOptions, embed_prepared_fragments,
    embed_prepared_multiple_confs, prepare_fragments_with_constraints, validate_options,
};
use crate::align::{align_coords, apply_alignment};

/// A validated coordinate map, sorted by atom index like RDKit's `std::map`.
pub(super) struct CoordMap {
    entries: Vec<(usize, [f64; 3])>,
    mapped: Vec<bool>,
}

impl CoordMap {
    fn new(mh: &Molecule, coord_map: &[(usize, [f64; 3])]) -> Result<Self, RdkitEmbedError> {
        let n = mh.atom_count();
        let mut mapped = vec![false; n];
        let mut entries = Vec::with_capacity(coord_map.len());
        for &(atom, point) in coord_map {
            if atom >= n {
                return Err(RdkitEmbedError::RdkitException(
                    "coordMap atom index is out of range".into(),
                ));
            }
            if !point.iter().all(|v| v.is_finite()) {
                return Err(RdkitEmbedError::RdkitException(
                    "coordMap contains non-finite coordinates".into(),
                ));
            }
            if mapped[atom] {
                return Err(RdkitEmbedError::Unsupported(format!(
                    "coordMap lists atom {atom} more than once"
                )));
            }
            mapped[atom] = true;
            entries.push((atom, point));
        }
        entries.sort_by_key(|&(atom, _)| atom);
        Ok(Self { entries, mapped })
    }

    pub(super) fn contains(&self, atom: usize) -> bool {
        self.mapped[atom]
    }

    pub(super) fn mapped(&self) -> &[bool] {
        &self.mapped
    }

    /// `adjustBoundsMatFromCoordMap`: fix every mapped pair at its distance.
    pub(super) fn adjust_bounds(&self, m: &mut BoundsMatrix) {
        for (k, &(i, p)) in self.entries.iter().enumerate() {
            for &(j, q) in &self.entries[k + 1..] {
                let d = distance(p, q);
                m.set_upper(i, j, d);
                m.set_lower(i, j, d);
            }
        }
    }
}

pub(super) fn multi_fragment_error() -> RdkitEmbedError {
    // RDKit ignores the map here with only a log warning; refusing is safer.
    RdkitEmbedError::Unsupported(
        "a coordinate map needs a single connected molecule (RDKit ignores it for \
         several fragments)"
            .into(),
    )
}

fn distance(p: [f64; 3], q: [f64; 3]) -> f64 {
    let (dx, dy, dz) = (p[0] - q[0], p[1] - q[1], p[2] - q[2]);
    (dx * dx + dy * dy + dz * dz).sqrt()
}

fn prepare(
    mh: &Molecule,
    o: &RdkitEmbedOptions,
    coord_map: &[(usize, [f64; 3])],
) -> Result<Vec<PreparedFragment>, RdkitEmbedError> {
    validate_options(mh, o)?;
    let map = CoordMap::new(mh, coord_map)?;
    // An empty map embeds exactly like no map, as RDKit's Python wrapper does.
    let map = (!coord_map.is_empty()).then_some(&map);
    prepare_fragments_with_constraints(mh, o, None, map)
}

/// `AllChem.EmbedMolecule(mh, coordMap=..., randomSeed=...)`: ETKDG
/// coordinates in which the mapped atoms keep their pairwise distances from
/// `coord_map` (atom index, position).
///
/// The result is not superimposed on the map; use [`rdkit_constrained_embed`]
/// for that. Errors: an atom index out of range or a non-finite position
/// (RDKit's `ValueError`), an atom listed twice, or a molecule with several
/// fragments (RDKit ignores the map there; this refuses).
pub fn rdkit_embed_molecule_with_coord_map(
    mh: &Molecule,
    o: &RdkitEmbedOptions,
    coord_map: &[(usize, [f64; 3])],
) -> Result<Vec<[f64; 3]>, RdkitEmbedError> {
    embed_prepared_fragments(&prepare(mh, o, coord_map)?, o, o.random_seed)
}

/// `AllChem.EmbedMultipleConfs(mh, numConfs, coordMap=..., randomSeed=...)`:
/// like [`super::rdkit_embed_multiple_confs`] with the coordinate map of
/// [`rdkit_embed_molecule_with_coord_map`]. Bounds that cannot be smoothed
/// give an empty ensemble, as in RDKit.
pub fn rdkit_embed_multiple_confs_with_coord_map(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    coord_map: &[(usize, [f64; 3])],
) -> Result<Vec<Vec<[f64; 3]>>, RdkitEmbedError> {
    if num_confs == 0 {
        CoordMap::new(mh, coord_map)?;
        validate_options(mh, o)?;
        return Ok(Vec::new());
    }
    let prepared = match prepare(mh, o, coord_map) {
        Ok(prepared) => prepared,
        Err(RdkitEmbedError::Failed) => return Ok(Vec::new()),
        Err(error) => return Err(error),
    };
    embed_prepared_multiple_confs(&prepared, num_confs, 0, o, false)
}

/// Result of [`rdkit_constrained_embed`].
#[derive(Debug, Clone, PartialEq)]
pub struct ConstrainedEmbedding {
    /// All-atom coordinates, superimposed on the mapped positions.
    pub coords: Vec<[f64; 3]>,
    /// RMS deviation of the mapped atoms from their target positions after
    /// the final alignment (RDKit's `EmbedRMS` property).
    pub rms: f64,
}

/// `AllChem.ConstrainedEmbed(mh, core, useTethers, randomseed=o.random_seed)`
/// with the core given as `coord_map` (atom index in `mh`, target position).
///
/// As in RDKit: embed with the coordinate map, superimpose the mapped atoms
/// on their targets, then clean up with UFF (`vdwThresh` 10, inter-fragment
/// terms ignored) and superimpose again. With `use_tethers`, each mapped atom
/// is pulled to its target by a 100 kcal/(mol Å²) harmonic tether (RDKit's
/// fixed extra point plus zero-length distance constraint) and minimized
/// with `forceTol` 1e-3; without, mapped pairs are held at their target
/// distances (k = 100) and minimized with `forceTol` 1e-4. Each clean-up is
/// at most five 200-iteration minimizations.
///
/// RDKit's Python default seed is 2342. Errors are those of
/// [`rdkit_embed_molecule_with_coord_map`], plus an empty map (RDKit: "molecule
/// doesn't match the core"). Returns [`RdkitEmbedError::Unsupported`] if any
/// atom lacks UFF parameters: unlike RDKit's permissive UFF construction,
/// this function does not silently optimize a partial force field.
pub fn rdkit_constrained_embed(
    mh: &Molecule,
    o: &RdkitEmbedOptions,
    coord_map: &[(usize, [f64; 3])],
    use_tethers: bool,
) -> Result<ConstrainedEmbedding, RdkitEmbedError> {
    if coord_map.is_empty() {
        return Err(RdkitEmbedError::RdkitException(
            "molecule doesn't match the core (empty coordinate map)".into(),
        ));
    }
    let prepared = prepare(mh, o, coord_map)?;
    if !rdkit_uff_has_all_params(mh) {
        return Err(RdkitEmbedError::Unsupported(
            "constrained embedding requires UFF parameters for every atom".into(),
        ));
    }
    let mut coords = embed_prepared_fragments(&prepared, o, o.random_seed)?;
    let targets: Vec<[f64; 3]> = coord_map.iter().map(|&(_, p)| p).collect();
    let align = |coords: &mut Vec<[f64; 3]>| -> f64 {
        let mobile: Vec<[f64; 3]> = coord_map.iter().map(|&(i, _)| coords[i]).collect();
        let fit = align_coords(&targets, &mobile);
        *coords = apply_alignment(coords, &fit);
        fit.rmsd
    };
    let force_tol = if use_tethers {
        align(&mut coords);
        1e-3
    } else {
        1e-4
    };
    let mut field = RdkitUffField::new(mh, &coords, 10.0, true);
    let restraint = |e: chematic_ff::rdkit_restraints::RestraintError| {
        RdkitEmbedError::Unsupported(format!("constrained embedding restraint: {e}"))
    };
    if use_tethers {
        let mut reference: Vec<f64> = coords.iter().flatten().copied().collect();
        for &(i, p) in coord_map {
            reference[3 * i..3 * i + 3].copy_from_slice(&p);
        }
        for &(i, _) in coord_map {
            field
                .restraints_mut()
                .add_position(&reference, i, 0.0, 100.0)
                .map_err(restraint)?;
        }
    } else {
        for (k, &(i, p)) in coord_map.iter().enumerate() {
            for &(j, q) in &coord_map[k + 1..] {
                let d = distance(p, q);
                field
                    .restraints_mut()
                    .add_distance(&[], i, j, false, d, d, 100.0)
                    .map_err(restraint)?;
            }
        }
    }
    let mut flat: Vec<f64> = coords.iter().flatten().copied().collect();
    // Python's `while more and n`: any non-zero status (also -1) retries.
    let mut more = field.minimize(&mut flat, 200, force_tol);
    let mut left = 4;
    while more != 0 && left > 0 {
        more = field.minimize(&mut flat, 200, force_tol);
        left -= 1;
    }
    coords = flat.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
    let rms = align(&mut coords);
    Ok(ConstrainedEmbedding { coords, rms })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mol(smiles: &str) -> Molecule {
        chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap())
    }

    fn core_of(coords: &[[f64; 3]], atoms: &[usize]) -> Vec<(usize, [f64; 3])> {
        atoms.iter().map(|&i| (i, coords[i])).collect()
    }

    fn pair_error(coords: &[[f64; 3]], map: &[(usize, [f64; 3])]) -> f64 {
        let mut worst: f64 = 0.0;
        for (k, &(i, p)) in map.iter().enumerate() {
            for &(j, q) in &map[k + 1..] {
                worst = worst.max((distance(coords[i], coords[j]) - distance(p, q)).abs());
            }
        }
        worst
    }

    #[test]
    fn mapped_distances_are_kept_and_empty_map_is_plain_embedding() {
        let m = mol("c1ccccc1CCOC");
        let o = RdkitEmbedOptions::default();
        let plain = super::super::rdkit_embed_molecule(&m, &o).unwrap();
        assert_eq!(
            rdkit_embed_molecule_with_coord_map(&m, &o, &[]).unwrap(),
            plain
        );
        let other = RdkitEmbedOptions {
            random_seed: 7,
            ..o.clone()
        };
        let template = super::super::rdkit_embed_molecule(&m, &other).unwrap();
        let map = core_of(&template, &[0, 1, 2, 3, 4, 5, 6]);
        let fixed = rdkit_embed_molecule_with_coord_map(&m, &o, &map).unwrap();
        assert!(
            pair_error(&fixed, &map) < 0.05,
            "{}",
            pair_error(&fixed, &map)
        );
        let many = rdkit_embed_multiple_confs_with_coord_map(&m, 3, &o, &map).unwrap();
        assert_eq!(many.len(), 3);
        assert_eq!(many[0], fixed);
        assert!(
            rdkit_embed_multiple_confs_with_coord_map(&m, 0, &o, &map)
                .unwrap()
                .is_empty()
        );
    }

    #[test]
    fn constrained_embed_puts_core_on_targets() {
        let m = mol("c1ccccc1C(=O)NCC");
        let o = RdkitEmbedOptions {
            random_seed: 3,
            ..RdkitEmbedOptions::default()
        };
        let template = super::super::rdkit_embed_molecule(&m, &o).unwrap();
        let map = core_of(&template, &[0, 1, 2, 3, 4, 5, 6]);
        let seeded = RdkitEmbedOptions {
            random_seed: 2342,
            ..o
        };
        for tethers in [true, false] {
            let out = rdkit_constrained_embed(&m, &seeded, &map, tethers).unwrap();
            assert!(out.rms < 0.1, "tethers={tethers} rms={}", out.rms);
            for &(i, p) in &map {
                assert!(distance(out.coords[i], p) < 0.2);
            }
        }
    }

    #[test]
    fn constrained_embed_rejects_incomplete_uff_parameters() {
        let options = RdkitEmbedOptions::default();
        let map = [(0, [0.0, 0.0, 0.0])];
        for smiles in ["C[Xe]", "c1cc[se]c1"] {
            let mol = mol(smiles);
            assert!(!rdkit_uff_has_all_params(&mol), "{smiles}");
            for tethers in [true, false] {
                let error = rdkit_constrained_embed(&mol, &options, &map, tethers).unwrap_err();
                assert!(
                    matches!(error, RdkitEmbedError::Unsupported(ref message)
                    if message.contains("UFF parameters for every atom")),
                    "{smiles}: {error:?}"
                );
            }
        }
        // A molecule without MMFF parameters may still have complete UFF.
        let boron = mol("CB(O)O");
        assert!(rdkit_uff_has_all_params(&boron));
        for tethers in [true, false] {
            let result = rdkit_constrained_embed(&boron, &options, &map, tethers).unwrap();
            assert_eq!(result.coords.len(), boron.atom_count());
            assert!(result.rms.is_finite());
        }
    }

    #[test]
    fn bad_maps_are_rejected() {
        let m = mol("CCO");
        let o = RdkitEmbedOptions::default();
        let err = |map: &[(usize, [f64; 3])]| {
            rdkit_embed_molecule_with_coord_map(&m, &o, map).unwrap_err()
        };
        assert!(matches!(
            err(&[(99, [0.0; 3])]),
            RdkitEmbedError::RdkitException(_)
        ));
        assert!(matches!(
            err(&[(0, [f64::NAN, 0.0, 0.0])]),
            RdkitEmbedError::RdkitException(_)
        ));
        assert!(matches!(
            err(&[(0, [0.0; 3]), (0, [1.0, 0.0, 0.0])]),
            RdkitEmbedError::Unsupported(_)
        ));
        assert!(matches!(
            rdkit_constrained_embed(&m, &o, &[], true).unwrap_err(),
            RdkitEmbedError::RdkitException(_)
        ));
        let salt = mol("CC(=O)[O-].[Na+]");
        assert!(matches!(
            rdkit_embed_molecule_with_coord_map(&salt, &o, &[(0, [0.0; 3])]).unwrap_err(),
            RdkitEmbedError::Unsupported(_)
        ));
        assert!(rdkit_embed_multiple_confs_with_coord_map(&m, 0, &o, &[(99, [0.0; 3])]).is_err());
    }

    #[test]
    fn mapped_atoms_skip_tetrahedral_and_double_bond_checks() {
        use chematic_smiles::rdkit_mol_view;
        let m = mol("C1CC2CCC1C2");
        let view = rdkit_mol_view(&m).unwrap();
        let (_, tet) = super::super::find_chiral_sets(&view, None);
        assert!(!tet.is_empty());
        let all: Vec<(usize, [f64; 3])> = (0..m.atom_count()).map(|i| (i, [0.0; 3])).collect();
        let map = CoordMap::new(&m, &all).unwrap();
        assert!(
            super::super::find_chiral_sets(&view, Some(&map))
                .1
                .is_empty()
        );
        let alkene = mol("C/C=C/C");
        let view = rdkit_mol_view(&alkene).unwrap();
        assert_eq!(super::super::find_double_bonds(&view, None).1.len(), 1);
        let all: Vec<(usize, [f64; 3])> = (0..alkene.atom_count()).map(|i| (i, [0.0; 3])).collect();
        let map = CoordMap::new(&alkene, &all).unwrap();
        assert!(
            super::super::find_double_bonds(&view, Some(&map))
                .1
                .is_empty()
        );
    }
}
