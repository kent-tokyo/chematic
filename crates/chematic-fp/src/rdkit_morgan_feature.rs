//! RDKit-bit-exact feature Morgan fingerprints (FCFP): RDKit's
//! `MorganFeatureAtomInvGen` radius-0 invariants with the same Morgan
//! expansion as [`crate::rdkit_morgan_fingerprint`].
//!
//! The invariant of an atom is a bit mask over RDKit's six default feature
//! SMARTS (`MorganFingerprints::smartsPatterns`, adapted from Gobbi and
//! Poppinger 1998): bit 0 donor, 1 acceptor, 2 aromatic, 3 halogen, 4 basic,
//! 5 acidic. The native [`crate::fcfp4`] uses different feature definitions
//! and hashing and is unchanged.

use std::sync::OnceLock;

use chematic_core::Molecule;
use chematic_smarts::{MatchConfig, QueryMolecule};
use rustc_hash::FxHashMap;

use crate::bitvec::BitVecN;
use crate::rdkit_morgan_config::{RdkitMorganConfig, with_rdkit_morgan_input};
use crate::rdkit_morgan_ecfp4::RdkitMorganError;
use crate::rdkit_morgan_hash::expand_one_pass_seeded_into;

/// RDKit 2026.09 `MorganFingerprints::smartsPatterns`, in bit order.
pub const RDKIT_FEATURE_SMARTS: [&str; 6] = [
    "[$([N;!H0;v3,v4&+1]),$([O,S;H1;+0]),n&H1&+0]",
    "[$([O,S;H1;v2;!$(*-*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),$([N;v3;!$(N-*=[O,N,P,S])]),n&H0&+0,$([o,s;+0;!$([o,s]:n);!$([o,s]:c:n)])]",
    "[a]",
    "[F,Cl,Br,I]",
    "[#7;+,$([N;H2&+0][$([C,a]);!$([C,a](=O))]),$([N;H1&+0]([$([C,a]);!$([C,a](=O))])[$([C,a]);!$([C,a](=O))]),$([N;H0&+0]([C;!$(C(=O))])([C;!$(C(=O))])[C;!$(C(=O))])]",
    "[$([C,S](=[O,S,P])-[O;H1,-1])]",
];

fn feature_queries() -> &'static [QueryMolecule] {
    static QUERIES: OnceLock<Vec<QueryMolecule>> = OnceLock::new();
    QUERIES.get_or_init(|| {
        RDKIT_FEATURE_SMARTS
            .iter()
            .map(|s| chematic_smarts::parse_smarts(s).expect("RDKit feature SMARTS parse"))
            .collect()
    })
}

/// RDKit's feature invariants (`getFeatureInvariants`) of an RDKit-parity
/// aromatized molecule.
pub(crate) fn rdkit_feature_invariants(mol: &Molecule) -> Result<Vec<u32>, RdkitMorganError> {
    let mut masks = vec![0u32; mol.atom_count()];
    if masks.is_empty() {
        return Ok(masks);
    }
    let rings = chematic_perception::find_sssr(mol);
    let config = MatchConfig {
        max_visit_budget: Some(10_000_000),
        ..Default::default()
    };
    for (index, query) in feature_queries().iter().enumerate() {
        let (matches, exhausted) = chematic_smarts::find_matches_with_rings_and_config_checked(
            query, mol, &rings, &config,
        );
        if exhausted {
            return Err(RdkitMorganError::InternalInvariantViolation {
                reason: format!("feature pattern {index} exhausted its match budget"),
            });
        }
        for mapping in matches {
            for atom in mapping.values() {
                masks[atom.0 as usize] |= 1 << index;
            }
        }
    }
    Ok(masks)
}

/// RDKit's `GetMorganGenerator(radius, fpSize,
/// atomInvariantsGenerator=GetMorganFeatureAtomInvGen())` folded bits.
pub fn rdkit_morgan_feature_bitvec(
    mol: &Molecule,
    config: &RdkitMorganConfig,
) -> Result<BitVecN, RdkitMorganError> {
    let fp_size = config.fp_size.bits();
    let mut fingerprint = BitVecN::new(fp_size);
    feature_emissions(mol, config, |_, _, raw_id| {
        fingerprint.set((raw_id as usize) % fp_size);
    })?;
    Ok(fingerprint)
}

/// Unfolded feature Morgan identifiers and counts (RDKit's
/// `GetSparseCountFingerprint` with the feature invariant generator).
pub fn rdkit_morgan_feature_sparse_counts(
    mol: &Molecule,
    config: &RdkitMorganConfig,
) -> Result<FxHashMap<u32, u32>, RdkitMorganError> {
    let mut counts = FxHashMap::default();
    feature_emissions(mol, config, |_, _, raw_id| {
        *counts.entry(raw_id).or_insert(0) += 1;
    })?;
    Ok(counts)
}

fn feature_emissions(
    mol: &Molecule,
    config: &RdkitMorganConfig,
    emit: impl FnMut(u32, u32, u32),
) -> Result<(), RdkitMorganError> {
    with_rdkit_morgan_input(
        mol,
        config,
        |molecule, ring_atoms, bond_invariants, chirality| {
            let initial = rdkit_feature_invariants(molecule)?;
            expand_one_pass_seeded_into(
                molecule,
                ring_atoms,
                bond_invariants,
                config.radius.as_u32(),
                true,
                chirality,
                Some(&initial),
                emit,
            );
            Ok(())
        },
    )?
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Phenylacetic acid, RDKit 2026.09.3:
    /// `GetMorganGenerator(radius=2, fpSize=2048,
    /// atomInvariantsGenerator=GetMorganFeatureAtomInvGen())`.
    #[test]
    fn phenylacetic_acid_matches_rdkit() {
        let mol = chematic_smiles::parse("c1ccccc1CC(=O)O").unwrap();
        let fp = rdkit_morgan_feature_bitvec(&mol, &RdkitMorganConfig::default()).unwrap();
        let bits: Vec<usize> = (0..2048).filter(|&i| fp.get(i)).collect();
        assert_eq!(
            bits,
            [
                0, 1, 2, 4, 32, 349, 428, 598, 782, 1048, 1127, 1218, 1556, 1894, 1950, 2017
            ]
        );
    }

    /// Same molecule, RDKit 2026.09.3 `GetSparseCountFingerprint` with the
    /// feature invariant generator (radius 2).
    #[test]
    fn phenylacetic_acid_sparse_counts_match_rdkit() {
        let mol = chematic_smiles::parse("c1ccccc1CC(=O)O").unwrap();
        let counts =
            rdkit_morgan_feature_sparse_counts(&mol, &RdkitMorganConfig::default()).unwrap();
        let mut got: Vec<(u32, u32)> = counts.into_iter().collect();
        got.sort_unstable();
        assert_eq!(
            got,
            [
                (0, 1),
                (1, 1),
                (2, 1),
                (4, 6),
                (32, 1),
                (594405804, 1),
                (605976925, 1),
                (1230563926, 3),
                (1725174542, 1),
                (1911274690, 1),
                (2864267110, 1),
                (3205495832, 1),
                (3205496734, 1),
                (3532240404, 2),
                (3764344801, 5),
                (3766522983, 1),
            ]
        );
    }

    #[test]
    fn empty_molecule_has_no_feature_invariants() {
        let mol = chematic_core::MoleculeBuilder::new().build();
        assert!(rdkit_feature_invariants(&mol).unwrap().is_empty());
    }
}
