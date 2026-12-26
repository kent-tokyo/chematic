//! `MHFPEncoder::CreateShingling` (RDKit 2026.09 `MHFP.cpp`): the SMILES
//! shingles behind RDKit's MHFP and SECFP fingerprints, written by the
//! RDKit SMILES port so that the strings are RDKit's own.
//!
//! The shingling renumbers the molecule by `Canon::rankMolAtoms`, adds one
//! SMILES per relevant cycle (RDKit 2026.09's ring information; `pathToSubmol` on the ring's
//! bonds, `MolToSmiles` with default parameters) and, for every atom and
//! radius `min_radius..=radius`, the SMILES of its circular environment
//! (`findAtomEnvironmentOfRadiusN`, `pathToSubmol`, `MolToSmiles` rooted at
//! the atom). With `min_radius == 0` each atom's own SMILES
//! (`SmilesWrite::GetAtomSmiles`) is added first.

use chematic_core::Molecule;

use super::super::RdkitSmilesParams;
use super::super::mol::{BondStereo, Mol, StereoGroup};
use super::super::rank::{rank_mol_atoms, rank_mol_atoms_fast_rings};
use super::super::stereo::legacy_stereo_perception;
use super::super::write::{atom_smiles, fragment_smiles_construct};
use super::super::{RdkitSmilesError, kekulize, rdkit_mol_for_writing};

/// The arguments of `MHFPEncoder::CreateShingling` (and of `EncodeMol` /
/// `EncodeSECFPMol`). The default is RDKit's Python default.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RdkitMhfpShinglingParams {
    /// `radius`: the largest environment radius (default 3).
    pub radius: u32,
    /// `rings`: add one shingle per SSSR ring (default true).
    pub rings: bool,
    /// `isomeric`: isomeric SMILES for the environments (default false).
    pub isomeric: bool,
    /// `kekulize`: kekulize the molecule first (default false).
    pub kekulize: bool,
    /// `min_radius`: the smallest environment radius; 0 also adds each
    /// atom's own SMILES (default 1).
    pub min_radius: u32,
}

impl Default for RdkitMhfpShinglingParams {
    fn default() -> Self {
        Self {
            radius: 3,
            rings: true,
            isomeric: false,
            kekulize: false,
            min_radius: 1,
        }
    }
}

/// `MHFPEncoder.CreateShinglingFromMol(Chem.MolFromSmiles(s), radius,
/// rings, isomeric, kekulize, min_radius)` (RDKit 2026.09) for the SMILES
/// `s` chematic parsed `mol` from, in RDKit's order (duplicates kept).
///
/// ```
/// use chematic_smiles::rdkit::{RdkitMhfpShinglingParams, rdkit_mhfp_shingling};
/// let mol = chematic_smiles::parse("CC(=O)O").unwrap();
/// let shingles = rdkit_mhfp_shingling(&mol, &RdkitMhfpShinglingParams::default()).unwrap();
/// assert!(shingles.contains(&"CC(=O)O".to_string()));
/// ```
pub fn rdkit_mhfp_shingling(
    mol: &Molecule,
    params: &RdkitMhfpShinglingParams,
) -> Result<Vec<String>, RdkitSmilesError> {
    if mol.atom_count() == 0 {
        return Ok(Vec::new());
    }
    let m = rdkit_mol_for_writing(mol)?;
    shingling(&m, params)
}

fn shingling(m: &Mol, params: &RdkitMhfpShinglingParams) -> Result<Vec<String>, RdkitSmilesError> {
    let ranks = rank_mol_atoms(m);
    let mut tmol = renumber_atoms(m, &ranks);
    if params.kekulize {
        kekulize::kekulize(&mut tmol)?;
    }
    let mut out = Vec::new();
    if params.rings {
        // RDKit 2026.09's ring information holds the relevant cycles
        // (RingDecomposerLib), not the legacy symmetrized SSSR.
        let (_, bond_rings) = super::embedding_ring_info(&tmol)?;
        let p = RdkitSmilesParams::default();
        for ring in &bond_rings {
            let (sub, _) = path_to_submol(&tmol, ring);
            out.push(submol_smiles(sub, None, &p)?);
        }
    }
    let mut min_radius = params.min_radius;
    if min_radius == 0 {
        let p = RdkitSmilesParams::default();
        for a in 0..tmol.atoms.len() {
            let mut s = String::new();
            atom_smiles(&mut s, &tmol, a, &p);
            out.push(s);
        }
        min_radius = 1;
    }
    let p = RdkitSmilesParams {
        isomeric: params.isomeric,
        kekule: params.kekulize,
        ..RdkitSmilesParams::default()
    };
    for index in 0..tmol.atoms.len() {
        for r in min_radius..=params.radius {
            let path = atom_environment(&tmol, r, index);
            if path.is_empty() {
                continue;
            }
            let (sub, map) = path_to_submol(&tmol, &path);
            let Some(root) = map[index] else {
                continue;
            };
            let smiles = submol_smiles(sub, Some(root), &p)?;
            if !smiles.is_empty() {
                out.push(smiles);
            }
        }
    }
    Ok(out)
}

/// `MolOps::renumberAtoms(mol, newOrder)` with `newOrder[rank[i]] = i`:
/// atom `i` moves to position `rank[i]`; bonds keep their order.
fn renumber_atoms(mol: &Mol, ranks: &[u32]) -> Mol {
    let n = mol.atoms.len();
    let new_idx: Vec<usize> = ranks.iter().map(|&r| r as usize).collect();
    let mut order = vec![0usize; n];
    for (old, &new) in new_idx.iter().enumerate() {
        order[new] = old;
    }
    let mut out = Mol::default();
    for &old in &order {
        let mut atom = mol.atoms[old].clone();
        if let Some(rsa) = &atom.ring_stereo_atoms {
            atom.ring_stereo_atoms = Some(
                rsa.iter()
                    .map(|&v| {
                        let idx = new_idx[(v.unsigned_abs() - 1) as usize] as i32 + 1;
                        if v < 0 { -idx } else { idx }
                    })
                    .collect(),
            );
        }
        atom.stereo_group_ref = atom.stereo_group_ref.map(|a| new_idx[a]);
        out.add_atom(atom);
    }
    for bond in &mol.bonds {
        let mut b = bond.clone();
        b.begin = new_idx[bond.begin];
        b.end = new_idx[bond.end];
        b.stereo_atoms = b.stereo_atoms.iter().map(|&x| new_idx[x]).collect();
        b.requested = b
            .requested
            .map(|(sa, sb, trans)| (new_idx[sa], new_idx[sb], trans));
        out.add_bond(b);
    }
    out.stereo_groups = mol
        .stereo_groups
        .iter()
        .map(|g| StereoGroup {
            kind: g.kind,
            atoms: g.atoms.iter().map(|&a| new_idx[a]).collect(),
        })
        .collect();
    out.atropisomers = mol.atropisomers.clone();
    out.atropisomer_begins = mol
        .atropisomer_begins
        .iter()
        .map(|&(b, a)| (b, new_idx[a]))
        .collect();
    if let Some(ri) = &mol.rings {
        let rings: Vec<Vec<usize>> = ri
            .atom_rings
            .iter()
            .map(|r| r.iter().map(|&a| new_idx[a]).collect())
            .collect();
        out.set_rings(rings);
    }
    out
}

/// `findAtomEnvironmentOfRadiusN(mol, radius, rootedAtAtom, useHs=false,
/// enforceSize=true)`: the bonds within `radius` of the atom, or nothing
/// when the environment does not reach that far.
fn atom_environment(mol: &Mol, radius: u32, root: usize) -> Vec<usize> {
    let mut seen = vec![false; mol.bonds.len()];
    let mut out = Vec::new();
    let neighbors = |atom: usize, seen: &[bool], into: &mut Vec<(usize, usize)>| {
        for &b in &mol.atom_bonds[atom] {
            if !seen[b] && mol.atoms[mol.bonds[b].other(atom)].anum != 1 {
                into.push((atom, b));
            }
        }
    };
    let mut frontier = Vec::new();
    neighbors(root, &seen, &mut frontier);
    let mut next = Vec::new();
    let mut processed = 0;
    for layer in 0..radius {
        if frontier.is_empty() {
            break;
        }
        next.clear();
        for &(start, b) in &frontier {
            if seen[b] {
                continue;
            }
            seen[b] = true;
            out.push(b);
            if layer + 1 < radius {
                neighbors(mol.bonds[b].other(start), &seen, &mut next);
            }
        }
        processed += 1;
        std::mem::swap(&mut frontier, &mut next);
    }
    if processed != radius {
        out.clear();
    }
    out
}

/// `Subgraphs::pathToSubmol(mol, path, useQuery=false, atomIdxMap)`
/// (`copyMolSubset` on the bonds, computed properties cleared): the atoms
/// and bonds in the parent's order, valences kept, no ring information.
/// Returns the copy and, per parent atom, its index in the copy.
fn path_to_submol(mol: &Mol, path: &[usize]) -> (Mol, Vec<Option<usize>>) {
    let mut sel_atoms = vec![false; mol.atoms.len()];
    let mut sel_bonds = vec![false; mol.bonds.len()];
    for &b in path {
        sel_bonds[b] = true;
        sel_atoms[mol.bonds[b].begin] = true;
        sel_atoms[mol.bonds[b].end] = true;
    }
    let mut map = vec![None; mol.atoms.len()];
    let mut out = Mol::default();
    for (a, atom) in mol.atoms.iter().enumerate() {
        if !sel_atoms[a] {
            continue;
        }
        let mut copy = atom.clone();
        // `Atom::clearComputedProps`.
        copy.cip_code = None;
        copy.chirality_possible = false;
        copy.ring_stereo_atoms = None;
        copy.ring_stereochem_cand = None;
        copy.stereo_group_ref = None;
        map[a] = Some(out.add_atom(copy));
    }
    for (bi, bond) in mol.bonds.iter().enumerate() {
        if !sel_bonds[bi] {
            continue;
        }
        let mut b = bond.clone();
        b.begin = map[bond.begin].expect("selected");
        b.end = map[bond.end].expect("selected");
        b.requested = None;
        // `handleBondStereo`: stereo atoms outside the copy drop the
        // double bond's stereo.
        if b.stereo_atoms.len() == 2 {
            match (map[b.stereo_atoms[0]], map[b.stereo_atoms[1]]) {
                (Some(x), Some(y)) => b.stereo_atoms = vec![x, y],
                _ => {
                    b.stereo_atoms.clear();
                    b.stereo = BondStereo::None;
                }
            }
        }
        out.add_bond(b);
    }
    out.stereo_groups = mol
        .stereo_groups
        .iter()
        .filter_map(|g| {
            let atoms: Vec<usize> = g.atoms.iter().filter_map(|&a| map[a]).collect();
            (!atoms.is_empty()).then_some(StereoGroup {
                kind: g.kind,
                atoms,
            })
        })
        .collect();
    (out, map)
}

/// `MolToSmiles(submol, params)` on a single-fragment copy whose ring
/// information was reset: `rankMolAtoms` runs `fastFindRings`, and
/// `canonicalizeFragment` then `findSSSR`.
fn submol_smiles(
    mut tmol: Mol,
    rooted: Option<usize>,
    p: &RdkitSmilesParams,
) -> Result<String, RdkitSmilesError> {
    if tmol.atoms.is_empty() {
        return Ok(String::new());
    }
    tmol.update_property_cache(false)?;
    if p.isomeric {
        tmol.find_sssr()?;
        legacy_stereo_perception(&mut tmol, true, false);
        tmol.rings = None;
    }
    tmol.stereo_groups.clear();
    for b in &mut tmol.bonds {
        if b.stereo == BondStereo::Any {
            b.stereo = BondStereo::None;
        }
    }
    let ranks = rank_mol_atoms_fast_rings(&tmol, p.isomeric);
    if tmol.bonds.len() < tmol.atoms.len() {
        // A connected copy with fewer bonds than atoms is a tree.
        tmol.set_rings(Vec::new());
    } else {
        tmol.find_sssr()?;
    }
    let start = match rooted {
        Some(r) => r,
        None => (0..tmol.atoms.len())
            .min_by_key(|&i| ranks[i])
            .expect("non-empty fragment"),
    };
    Ok(fragment_smiles_construct(&mut tmol, start, &ranks, p, None)?.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn shingles(smiles: &str, p: RdkitMhfpShinglingParams) -> Vec<String> {
        rdkit_mhfp_shingling(&crate::parse(smiles).unwrap(), &p).unwrap()
    }

    fn params(
        radius: u32,
        rings: bool,
        isomeric: bool,
        kekulize: bool,
        min_radius: u32,
    ) -> RdkitMhfpShinglingParams {
        RdkitMhfpShinglingParams {
            radius,
            rings,
            isomeric,
            kekulize,
            min_radius,
        }
    }

    // Expected lists: RDKit 2026.09.3 `MHFPEncoder.CreateShinglingFromMol`.
    #[test]
    fn default_parameters_match_rdkit() {
        assert_eq!(
            shingles("C1CC1C", RdkitMhfpShinglingParams::default()),
            [
                "C1CC1", "CC", "CC(C)C", "CC1CC1", "C(C)C", "C1CC1C", "C1CC1C", "C(C)C", "C1CC1C",
                "C1CC1C", "C(C)(C)C", "C1(C)CC1"
            ]
        );
    }

    #[test]
    fn atoms_isomeric_and_kekule_match_rdkit() {
        assert_eq!(
            shingles("c1ccccc1[C@H](F)Cl", params(2, true, true, true, 0)),
            [
                "C1=CC=CC=C1",
                "F",
                "Cl",
                "C",
                "C",
                "C",
                "C",
                "C",
                "C",
                "[C@H]",
                "FC",
                "F[C@@H](C)Cl",
                "ClC",
                "Cl[C@H](C)F",
                "C(=C)C",
                "C(C=C)=CC",
                "C(=C)C",
                "C(C=C)=CC",
                "C(=C)C",
                "C(C=C)=CC",
                "C(=C)C",
                "C(C=C)=C(C)C",
                "C(=C)C",
                "C(=CC)C(=C)C",
                "C(=C)(C)C",
                "C(C=C)(=CC)[C@H](F)Cl",
                "[C@@H](C)(F)Cl",
                "[C@@H](F)(Cl)C(=C)C"
            ]
        );
        assert_eq!(
            shingles("C/C=C/C", params(1, false, true, false, 1)),
            ["CC", "CC", "C(=C)C", "C(=C)C"]
        );
    }

    #[test]
    fn bondless_molecules_only_give_atom_shingles() {
        assert!(shingles("[Na+].[Cl-]", RdkitMhfpShinglingParams::default()).is_empty());
        assert_eq!(
            shingles("[Na+].[Cl-]", params(3, true, false, false, 0)),
            ["[Na+]", "[Cl-]"]
        );
        let empty = chematic_core::MoleculeBuilder::new().build();
        assert!(
            rdkit_mhfp_shingling(&empty, &RdkitMhfpShinglingParams::default())
                .unwrap()
                .is_empty()
        );
    }

    #[test]
    fn submolecule_preserves_only_stereo_with_surviving_references() {
        use crate::rdkit::mol::{Atom, Bond, BondType, StereoGroupType};

        let mut mol = Mol::default();
        for element in [9, 6, 6, 17, 6, 8] {
            mol.add_atom(Atom::new(element));
        }
        for (a, b, order) in [
            (0, 1, BondType::Single),
            (1, 2, BondType::Double),
            (2, 3, BondType::Single),
            (2, 4, BondType::Single),
            (4, 5, BondType::Single),
        ] {
            mol.add_bond(Bond::new(a, b, order));
        }
        mol.bonds[1].stereo = BondStereo::E;
        mol.bonds[1].stereo_atoms = vec![0, 3];
        mol.stereo_groups.push(StereoGroup {
            kind: StereoGroupType::And,
            atoms: vec![2, 4],
        });

        let (complete, _) = path_to_submol(&mol, &[0, 1, 2]);
        assert_eq!(complete.bonds[1].stereo, BondStereo::E);
        assert_eq!(complete.bonds[1].stereo_atoms, [0, 3]);
        assert_eq!(complete.stereo_groups[0].atoms, [2]);

        let (partial, _) = path_to_submol(&mol, &[1, 2]);
        assert_eq!(partial.bonds[0].stereo, BondStereo::None);
        assert!(partial.bonds[0].stereo_atoms.is_empty());
        assert_eq!(partial.stereo_groups[0].atoms, [1]);
    }

    #[test]
    fn renumbering_preserves_signed_ring_stereo_references() {
        use crate::rdkit::mol::{Atom, Bond, BondType};

        let mut mol = Mol::default();
        for _ in 0..3 {
            mol.add_atom(Atom::new(6));
        }
        for (a, b) in [(0, 1), (1, 2), (2, 0)] {
            mol.add_bond(Bond::new(a, b, BondType::Single));
        }
        mol.set_rings(vec![vec![0, 1, 2]]);
        mol.atoms[0].ring_stereo_atoms = Some(vec![2, -3]);

        let reordered = renumber_atoms(&mol, &[2, 0, 1]);
        assert_eq!(reordered.atoms[2].ring_stereo_atoms, Some(vec![1, -2]));
        assert_eq!(
            reordered.rings.as_ref().unwrap().atom_rings,
            [vec![2, 0, 1]]
        );
    }
}
