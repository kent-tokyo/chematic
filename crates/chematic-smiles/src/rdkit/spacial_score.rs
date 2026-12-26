//! RDKit descriptors that need RDKit's own molecule model: the spacial
//! score `Descriptors.SPS` (`SpacialScore.cpp`) and the valence/radical
//! electron counts.

use chematic_core::Molecule;

use crate::rdkit::RdkitSmilesError;
use crate::rdkit::findstereo::{StereoType, find_potential_stereo};
use crate::rdkit::mol::{BondStereo, BondType, Hybridization, Mol};
use crate::rdkit::periodic;
use crate::rdkit::stereo::assign_atom_cip_ranks;

/// `Chirality::findAtomNeighborsHelper(checkDir=false, includeAromatic=true)`.
fn double_bond_neighbors(mol: &Mol, atom: usize, bond: usize) -> Vec<usize> {
    mol.atom_bonds[atom]
        .iter()
        .filter(|&&b| b != bond && matches!(mol.bonds[b].bt, BondType::Single | BondType::Aromatic))
        .map(|&b| mol.bonds[b].other(atom))
        .collect()
}

/// `MolOps::findPotentialStereoBonds(mol, cleanIt=false)`: flags acyclic
/// double bonds that could carry E/Z stereo as `STEREOANY`.
fn find_potential_stereo_bonds(mol: &mut Mol, ranks: &[u32]) {
    for b in 0..mol.bonds.len() {
        let bond = &mol.bonds[b];
        if bond.bt != BondType::Double || mol.num_bond_rings(b) != 0 {
            continue;
        }
        if !(bond.stereo == BondStereo::None
            || (bond.stereo == BondStereo::Any && bond.stereo_atoms.len() != 2))
        {
            continue;
        }
        let (begin, end) = (bond.begin, bond.end);
        mol.bonds[b].stereo = BondStereo::None;
        let ok_degree = |a: usize| matches!(mol.degree(a), 2 | 3);
        if !ok_degree(begin) || !ok_degree(end) {
            continue;
        }
        let bn = double_bond_neighbors(mol, begin, b);
        let en = double_bond_neighbors(mol, end, b);
        if bn.is_empty() || en.is_empty() {
            continue;
        }
        let distinct = |n: &[usize]| n.len() != 2 || ranks[n[0]] != ranks[n[1]];
        let flagged = match (bn.len(), en.len()) {
            (2, 2) => distinct(&bn) && distinct(&en),
            (2, _) => distinct(&bn),
            (_, 2) => distinct(&en),
            _ => true,
        };
        if flagged {
            mol.bonds[b].stereo = BondStereo::Any;
        }
    }
}

/// `Descriptors::calcSPS(mol, normalize=true)` for a sanitized molecule
/// whose legacy `_CIPRank`s are `ranks` (empty: not yet assigned).
fn spacial_score(mut mol: Mol, mut ranks: Vec<u32>) -> f64 {
    let n = mol.atoms.len();
    if ranks.len() != n {
        assign_atom_cip_ranks(&mol, &mut ranks);
    }
    find_potential_stereo_bonds(&mut mol, &ranks);
    let mut stereo = vec![false; n];
    for info in find_potential_stereo(&mol) {
        if info.kind == StereoType::AtomTetrahedral {
            stereo[info.centered_on] = true;
        }
    }
    for bond in &mol.bonds {
        if bond.bt == BondType::Double && bond.stereo != BondStereo::None {
            stereo[bond.begin] = true;
            stereo[bond.end] = true;
        }
    }
    let mut score: i64 = 0;
    for (a, atom) in mol.atoms.iter().enumerate() {
        let hyb = match atom.hybrid {
            Hybridization::Sp => 1,
            Hybridization::Sp2 => 2,
            Hybridization::Sp3 => 3,
            _ => 4,
        };
        let st = if stereo[a] { 2 } else { 1 };
        let ring = if !atom.aromatic && mol.num_atom_rings(a) > 0 {
            2
        } else {
            1
        };
        let deg = mol.degree(a) as i64;
        score += hyb * st * ring * deg * deg;
    }
    let heavy = mol.atoms.iter().filter(|a| a.anum > 1).count();
    if heavy == 0 {
        return 0.0;
    }
    score as f64 / heavy as f64
}

/// RDKit's spacial score `Descriptors.SPS(m)` (Krzyzanowski et al. 2023,
/// normalized per heavy atom) for `m = Chem.MolFromSmiles(s)`. `Err` where
/// the port cannot model `mol`.
pub fn rdkit_spacial_score(mol: &Molecule) -> Result<f64, RdkitSmilesError> {
    if mol.atom_count() == 0 {
        return Ok(0.0);
    }
    let (m, cip) = crate::rdkit::rdkit_mol_from_smiles(mol)?;
    Ok(spacial_score(m, cip))
}

/// [`rdkit_spacial_score`] and the radical electrons of
/// [`rdkit_valence_and_radical_electrons`] from one read of `mol`.
#[doc(hidden)]
pub fn rdkit_spacial_score_and_radicals(mol: &Molecule) -> Result<(f64, u32), RdkitSmilesError> {
    if mol.atom_count() == 0 {
        return Ok((0.0, 0));
    }
    let (m, cip) = crate::rdkit::rdkit_mol_from_smiles(mol)?;
    let radicals = m.atoms.iter().map(|atom| atom.radicals).sum();
    Ok((spacial_score(m, cip), radicals))
}

/// The number of potential tetrahedral stereocentres of
/// `m = Chem.MolFromSmiles(s)` under RDKit's new stereo perception:
/// `Chirality::findPotentialStereo(m, cleanIt=false, flagPossible=true)`
/// entries of type `Atom_Tetrahedral`, as RDKit's C++ SA score counts them
/// (`Chem.FindMolChiralCenters(m, includeUnassigned=True,
/// useLegacyImplementation=False)`).
pub fn rdkit_potential_tetrahedral_count(mol: &Molecule) -> Result<usize, RdkitSmilesError> {
    if mol.atom_count() == 0 {
        return Ok(0);
    }
    let (m, _) = crate::rdkit::rdkit_mol_from_smiles(mol)?;
    Ok(find_potential_stereo(&m)
        .iter()
        .filter(|info| info.kind == StereoType::AtomTetrahedral)
        .count())
}

/// RDKit's `(Descriptors.NumValenceElectrons(m), Descriptors.NumRadicalElectrons(m))`
/// for `m = Chem.MolFromSmiles(s)`: outer-shell electrons plus hydrogens
/// minus formal charge, and unpaired electrons, summed over the atoms.
pub fn rdkit_valence_and_radical_electrons(mol: &Molecule) -> Result<(u32, u32), RdkitSmilesError> {
    if mol.atom_count() == 0 {
        return Ok((0, 0));
    }
    let (m, _) = crate::rdkit::rdkit_mol_from_smiles(mol)?;
    let (mut valence, mut radicals) = (0i64, 0u32);
    for (a, atom) in m.atoms.iter().enumerate() {
        valence += i64::from(m.total_num_hs(a)) + i64::from(periodic::n_outer_elecs(atom.anum))
            - i64::from(atom.charge);
        radicals += atom.radicals;
    }
    Ok((u32::try_from(valence).unwrap_or(0), radicals))
}

/// Potential tetrahedral atom indices in the original molecule under RDKit's
/// iterative stereo-symmetry refinement, before legacy stereo cleanup.
/// A potential centre is not a claim that its configuration is specified.
pub fn rdkit_potential_tetrahedral_indices(mol: &Molecule) -> Result<Vec<usize>, RdkitSmilesError> {
    if mol.atom_count() == 0 {
        return Ok(Vec::new());
    }
    let mut model = crate::rdkit::parse::from_chematic(mol)?;
    let kept = if crate::rdkit::has_added_hydrogens(mol) {
        crate::rdkit::sanitize::sanitize_keeping_hs(&mut model)?;
        (0..model.atoms.len()).collect()
    } else {
        crate::rdkit::sanitize::remove_hs(&mut model, true)?
    };
    find_potential_stereo(&model)
        .into_iter()
        .filter(|info| info.kind == StereoType::AtomTetrahedral)
        .map(|info| {
            kept.get(info.centered_on).copied().ok_or_else(|| {
                RdkitSmilesError::Unsupported("potential stereo atom mapping".into())
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_molecule_without_atoms_scores_zero() {
        let mol = chematic_core::MoleculeBuilder::new().build();
        assert_eq!(super::rdkit_spacial_score(&mol).unwrap(), 0.0);
        assert_eq!(
            super::rdkit_spacial_score_and_radicals(&mol).unwrap(),
            (0.0, 0)
        );
        assert_eq!(super::rdkit_potential_tetrahedral_count(&mol).unwrap(), 0);
        assert_eq!(
            super::rdkit_valence_and_radical_electrons(&mol).unwrap(),
            (0, 0)
        );
    }
}
