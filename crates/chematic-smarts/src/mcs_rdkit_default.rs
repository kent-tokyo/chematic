//! MCS with RDKit `rdFMCS.FindMCS` defaults for Rust callers.
//!
//! The Python `find_mcs*` functions, the WASM `mcs_*_json*` functions, the
//! MCP `find_mcs*` tools and, since 1.4.1, the Rust [`find_mcs`],
//! [`find_mcs_with_config`] and [`find_mcs_with_config_checked`] use these
//! defaults.
//!
//! [`find_mcs`]: crate::find_mcs
//! [`find_mcs_with_config`]: crate::find_mcs_with_config
//! [`find_mcs_with_config_checked`]: crate::find_mcs_with_config_checked

use chematic_core::Molecule;

use super::{
    McsAtomComparison, McsBondComparison, McsConfig, McsObjective, McsOutcome,
    find_mcs_with_comparison_checked,
};

/// MCS with RDKit `FindMCS` defaults: element comparison, `CompareOrder`
/// bonds (single and aromatic bonds may match), bond-first objective
/// (`maximizeBonds=True`) and the default search-node limit.
pub fn find_mcs_rdkit_default_checked(mols: &[&Molecule]) -> McsOutcome {
    find_mcs_rdkit_checked(mols, &McsConfig::default())
}

/// Like [`find_mcs_rdkit_default_checked`], but with every other setting
/// (timeout, node limit, ring, charge, isotope and chirality options, atom
/// comparison) taken from `config`. `config.bond_compare` is replaced by RDKit
/// `CompareOrder` and the objective is bond-first.
pub fn find_mcs_rdkit_checked(mols: &[&Molecule], config: &McsConfig) -> McsOutcome {
    find_mcs_with_comparison_checked(
        mols,
        config,
        McsObjective::BondCount,
        McsAtomComparison::from(&config.atom_compare),
        McsBondComparison::Order,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn counts(outcome: McsOutcome) -> (usize, usize, bool) {
        let exhaustive = matches!(outcome, McsOutcome::Exhaustive(_));
        let query = outcome.into_query();
        (query.atoms.len(), query.bonds.len(), exhaustive)
    }

    #[test]
    fn single_and_aromatic_bonds_match_like_rdkit() {
        let benzene = chematic_smiles::parse("c1ccccc1CC").unwrap();
        let cyclohexane = chematic_smiles::parse("C1CCCCC1CC").unwrap();
        assert_eq!(
            counts(find_mcs_rdkit_default_checked(&[&benzene, &cyclohexane])),
            (8, 8, true)
        );
        let config = McsConfig::default();
        assert_eq!(
            counts(crate::find_mcs_with_config_checked(
                &[&benzene, &cyclohexane],
                &config
            )),
            (8, 8, true)
        );
        assert_eq!(
            counts(crate::find_mcs_order_exact_checked(
                &[&benzene, &cyclohexane],
                &config
            )),
            (3, 2, true)
        );
    }

    #[test]
    fn chembl_pair_finishes_within_default_node_limit() {
        // ChEMBL 36 pair 176 of scripts/benchmarks/fixtures/mcs_chembl36_early_stops.json;
        // RDKit 2026.09.3 FindMCS: 29 atoms, 28 bonds.
        let a = chematic_smiles::parse("CCCc1ccc(C(=O)N[C@@H](c2ccccc2)[C@@H](O)C(=O)O[C@H]2C[C@@]3(O)[C@@H](OC(=O)c4ccccc4)[C@@H]4[C@]5(OC(C)=O)CO[C@@H]5C[C@H](O)[C@@]4(C)C(=O)[C@H](OC(C)=O)C(=C2C)C3(C)C)cc1").unwrap();
        let b = chematic_smiles::parse("COC1=C[C@@H](C)[C@@H]2C[C@H]3OC(OC(=O)c4cccc(Cl)c4)[C@H](O)[C@H]4C(C)=C(OC)C(=O)[C@H]([C@@]2(C)C1=O)[C@]43C").unwrap();
        assert_eq!(
            counts(find_mcs_rdkit_default_checked(&[&a, &b])),
            (29, 28, true)
        );
    }
}
