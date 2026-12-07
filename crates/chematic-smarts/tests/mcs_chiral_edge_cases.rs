//! Chiral-tag MCS edge cases. Atom/bond counts are RDKit 2026.09.3
//! `rdFMCS.FindMCS(matchChiralTag=True, maximizeBonds=True)` results.

use chematic_core::Molecule;
use chematic_smarts::{McsConfig, McsObjective, McsOutcome, find_mcs_with_objective_checked};

fn mol(smiles: &str) -> Molecule {
    chematic_smiles::parse_cxsmiles(smiles).unwrap().mol
}

fn chiral(left: &str, right: &str, config: McsConfig) -> McsOutcome {
    let (a, b) = (mol(left), mol(right));
    let config = McsConfig {
        match_chiral_tag: true,
        ..config
    };
    find_mcs_with_objective_checked(&[&a, &b], &config, McsObjective::BondCount)
}

fn counts(outcome: McsOutcome) -> (usize, usize) {
    assert!(matches!(outcome, McsOutcome::Exhaustive(_)));
    let query = outcome.into_query();
    (query.atom_count(), query.bonds.len())
}

#[test]
fn inverted_centres_drop_one_ligand_like_rdkit() {
    for (left, right, expected) in [
        ("C[C@H](O)CCN", "C[C@@H](O)CCN", (5, 4)),
        ("N[C@@H](C)C(=O)O", "N[C@H](C)C(=O)O", (5, 4)),
    ] {
        assert_eq!(
            counts(chiral(left, right, McsConfig::default())),
            expected,
            "{left} {right}"
        );
    }
}

#[test]
fn enhanced_stereo_centre_is_not_projected() {
    let result = chiral("C[C@H](O)CC |&1:1|", "C[C@@H](O)CC", McsConfig::default());
    assert_eq!(counts(result), (4, 3));
}

#[test]
fn inverted_centre_search_honours_limits() {
    let limited = chiral(
        "C[C@H](O)CCN",
        "C[C@@H](O)CCN",
        McsConfig {
            max_search_nodes: Some(40),
            ..McsConfig::default()
        },
    );
    assert!(limited.was_resource_limited());
    let timed = chiral(
        "C[C@H](O)CCN",
        "C[C@@H](O)CCN",
        McsConfig {
            timeout_ms: Some(0),
            ..McsConfig::default()
        },
    );
    assert!(timed.was_timed_out());
}
