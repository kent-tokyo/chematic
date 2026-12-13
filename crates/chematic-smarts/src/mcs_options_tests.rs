//! Tests for the RDKit FMCS options (`mcs_options.rs`, `mcs_threshold.rs`).
//! Expected values are RDKit 2026.09.3 `rdFMCS.FindMCS` results with
//! `maximizeBonds=True` on the same (RDKit-canonical) SMILES.

use super::*;
use chematic_smiles::parse;

const RDKIT_RING_THRESHOLD: (usize, usize) = (3, 2);

fn run(smiles: &[&str], options: &McsRdkitOptions) -> Result<McsOutcome, McsOptionsError> {
    run_with(
        smiles,
        &McsConfig::default(),
        McsBondComparison::Order,
        options,
    )
}

fn run_with(
    smiles: &[&str],
    config: &McsConfig,
    bond: McsBondComparison,
    options: &McsRdkitOptions,
) -> Result<McsOutcome, McsOptionsError> {
    let mols: Vec<Molecule> = smiles.iter().map(|s| parse(s).unwrap()).collect();
    let refs: Vec<&Molecule> = mols.iter().collect();
    find_mcs_with_options_checked(
        &refs,
        config,
        McsObjective::BondCount,
        McsAtomComparison::Elements,
        bond,
        options,
    )
}

fn counts(outcome: Result<McsOutcome, McsOptionsError>) -> (usize, usize) {
    let outcome = outcome.unwrap();
    assert!(!outcome.was_timed_out() && !outcome.was_resource_limited());
    let query = outcome.into_query();
    (query.atoms.len(), query.bonds.len())
}

#[test]
fn defaults_match_the_comparison_entry_point() {
    let smiles = ["c1ccccc1CCN", "NCCC1CCCCC1", "c1ccccc1CO"];
    let mols: Vec<Molecule> = smiles.iter().map(|s| parse(s).unwrap()).collect();
    let refs: Vec<&Molecule> = mols.iter().collect();
    let plain = find_mcs_with_comparison_checked(
        &refs,
        &McsConfig::default(),
        McsObjective::BondCount,
        McsAtomComparison::Elements,
        McsBondComparison::Order,
    )
    .into_query();
    let with_options = run(&smiles, &McsRdkitOptions::new()).unwrap().into_query();
    assert_eq!(
        crate::mcs_query_to_smarts(&plain).unwrap(),
        crate::mcs_query_to_smarts(&with_options).unwrap()
    );
}

#[test]
fn threshold_counts_follow_rdkit() {
    assert_eq!(threshold::threshold_targets(4, 0.5), 1);
    assert_eq!(threshold::threshold_targets(4, 1.0), 3);
    assert_eq!(threshold::threshold_targets(4, 0.0), 1);
    assert_eq!(threshold::threshold_targets(5, 0.8), 3);
    assert_eq!(threshold::threshold_targets(1, 0.5), 0);
}

#[test]
fn threshold_seed_scan_reports_expired_deadline() {
    let config = McsConfig {
        timeout_ms: Some(0),
        ..Default::default()
    };
    let options = McsRdkitOptions::new().with_threshold(0.5);
    let outcome = run_with(
        &["CC", "NN", "OO"],
        &config,
        McsBondComparison::Order,
        &options,
    )
    .unwrap();
    assert!(outcome.was_timed_out());
    assert_eq!(outcome.into_query().atom_count(), 0);
}

#[test]
fn threshold_seed_scan_respects_zero_node_budget() {
    let config = McsConfig {
        max_search_nodes: Some(0),
        ..Default::default()
    };
    let options = McsRdkitOptions::new().with_threshold(0.5);
    let outcome = run_with(
        &["CC", "NN", "OO"],
        &config,
        McsBondComparison::Order,
        &options,
    )
    .unwrap();
    assert!(outcome.was_resource_limited());
    assert_eq!(outcome.into_query().atom_count(), 0);
}

#[test]
fn threshold_search_accepts_timeout_beyond_clock_range() {
    let config = McsConfig {
        timeout_ms: Some(u64::MAX),
        ..Default::default()
    };
    let options = McsRdkitOptions::new().with_threshold(0.5);
    let outcome = run_with(
        &["CC", "CC", "NN"],
        &config,
        McsBondComparison::Order,
        &options,
    )
    .unwrap();
    assert!(matches!(outcome, McsOutcome::Exhaustive(_)));
}

#[test]
fn threshold_allows_inputs_without_the_mcs() {
    let options = McsRdkitOptions::new().with_threshold(0.5);
    // RDKit: 3 atoms, 2 bonds ([#6]-,:[#6]-[#8]).
    assert_eq!(
        counts(run(&["CCO", "CCN", "CCC", "Oc1ccccc1"], &options)),
        (3, 2)
    );
    let all = McsRdkitOptions::new();
    assert_eq!(
        counts(run(&["CCO", "CCN", "CCC", "Oc1ccccc1"], &all)),
        (2, 1)
    );
}

#[test]
fn threshold_finds_ring_shared_by_most_inputs() {
    let options = McsRdkitOptions::new().with_threshold(0.6);
    let smiles = ["c1ccccc1CC", "c1ccccc1CO", "c1ccccc1CN", "CCCC"];
    assert_eq!(counts(run(&smiles, &options)), (7, 7));
}

#[test]
fn threshold_single_atom_and_empty_results() {
    let options = McsRdkitOptions::new().with_threshold(0.5);
    assert_eq!(counts(run(&["O", "N", "S", "O"], &options)), (1, 0));
    assert_eq!(counts(run(&["O", "N", "S", "C"], &options)), (0, 0));
}

#[test]
fn threshold_respects_valences_and_ring_matching() {
    let options = McsRdkitOptions::new()
        .with_threshold(0.5)
        .with_match_valences(true);
    assert_eq!(
        counts(run(&["CC=O", "CCO", "CC=O", "CO"], &options)),
        (3, 2)
    );
    // RDKit stops at the bondless smallest input: no result.
    assert_eq!(counts(run(&["CC=O", "CCO", "CC=O", "N"], &options)), (0, 0));
    let config = McsConfig {
        ring_matches_ring_only: true,
        ..McsConfig::default()
    };
    let options = McsRdkitOptions::new().with_threshold(0.5);
    let result = run_with(
        &["CCC1CC1", "CCCCC", "C1CCC1", "CC"],
        &config,
        McsBondComparison::Order,
        &options,
    );
    assert_eq!(counts(result), RDKIT_RING_THRESHOLD);
}

#[test]
fn threshold_rejects_unsupported_options_and_bad_values() {
    let options = McsRdkitOptions::new()
        .with_threshold(0.5)
        .with_seed_smarts("CC");
    assert!(matches!(
        run(&["CC", "CC", "CC"], &options),
        Err(McsOptionsError::UnsupportedWithThreshold("seed_smarts"))
    ));
    for bad in [1.5, -0.1, f64::NAN] {
        let options = McsRdkitOptions::new().with_threshold(bad);
        let error = run(&["CC", "CC"], &options).unwrap_err();
        assert!(matches!(error, McsOptionsError::InvalidThreshold(_)));
        assert!(error.to_string().contains("threshold"));
    }
}

#[test]
fn threshold_honours_search_limits() {
    let config = McsConfig {
        max_search_nodes: Some(1),
        ..McsConfig::default()
    };
    let options = McsRdkitOptions::new().with_threshold(0.5);
    let outcome = run_with(
        &["CCCCCC", "CCCCCC", "CCCCCC", "CC"],
        &config,
        McsBondComparison::Order,
        &options,
    )
    .unwrap();
    assert!(outcome.was_resource_limited());
}

#[test]
fn match_valences_compares_total_valence() {
    let options = McsRdkitOptions::new().with_match_valences(true);
    assert_eq!(counts(run(&["CCO", "CC=O"], &options)), (2, 1));
    let result = run_with(
        &["CCO", "CC=O"],
        &McsConfig::default(),
        McsBondComparison::Any,
        &options,
    );
    assert_eq!(counts(result), (3, 2));
}

#[test]
fn total_valence_uses_kekule_orders() {
    let mol = parse("O=c1cc[nH]cc1").unwrap();
    assert_eq!(options::total_valences(&mol), vec![2, 4, 4, 4, 3, 4, 4]);
    let mol = parse("CS(=O)(=O)C").unwrap();
    assert_eq!(options::total_valences(&mol), vec![4, 6, 2, 2, 4]);
}

#[test]
fn ring_fusion_modes_follow_rdkit() {
    let smiles = ["CC1CCC2CCCC2C1", "CC1CC2CC2C1"];
    let ignore = McsRdkitOptions::new();
    assert_eq!(counts(run(&smiles, &ignore)), (7, 7));
    let permissive = McsRdkitOptions::new().with_ring_compare(McsRingCompare::PermissiveRingFusion);
    assert_eq!(counts(run(&smiles, &permissive)), (7, 7));
    let strict = McsRdkitOptions::new().with_ring_compare(McsRingCompare::StrictRingFusion);
    let query = run(&smiles, &strict).unwrap().into_query();
    assert_eq!((query.atoms.len(), query.bonds.len()), (7, 6));
    let smarts = crate::mcs_query_to_smarts(&query).unwrap();
    assert!(smarts.contains('@'), "{smarts}");
}

#[test]
fn strict_ring_fusion_marks_complete_rings() {
    let config = McsConfig {
        complete_rings_only: true,
        ..McsConfig::default()
    };
    let strict = McsRdkitOptions::new().with_ring_compare(McsRingCompare::StrictRingFusion);
    let query = run_with(
        &["CC1CCC2CCCC2C1", "CC1CC2CC2C1"],
        &config,
        McsBondComparison::Order,
        &strict,
    )
    .unwrap()
    .into_query();
    // RDKit: [#6;r5,!R1]1-&@[#6;r5,!R1]-&@[#6]-&@[#6]-&@[#6;r5,!R1]-&@1
    assert_eq!((query.atoms.len(), query.bonds.len()), (5, 5));
    let smarts = crate::mcs_query_to_smarts(&query).unwrap();
    assert_eq!(smarts.matches("r5").count(), 3, "{smarts}");
}

#[test]
fn seed_smarts_constrains_the_result() {
    let seed = McsRdkitOptions::new().with_seed_smarts("CCN");
    assert_eq!(counts(run(&["NCCc1ccccc1", "NCCC1CCCCC1"], &seed)), (9, 9));
    // A seed that is not common is ignored, as in RDKit.
    let absent = McsRdkitOptions::new().with_seed_smarts("CCO");
    assert_eq!(
        counts(run(&["NCCc1ccccc1", "NCCC1CCCCC1"], &absent)),
        (9, 9)
    );
    let bad = McsRdkitOptions::new().with_seed_smarts("C(");
    assert!(matches!(
        run(&["CC", "CC"], &bad),
        Err(McsOptionsError::InvalidSeedSmarts(_))
    ));
}

#[test]
fn options_work_on_rdkit_views_and_limits() {
    let options = McsRdkitOptions::new()
        .with_rdkit_view(true)
        .with_match_valences(true);
    assert_eq!(
        counts(run(&["C1=CC=CC=C1O", "c1ccccc1N"], &options)),
        (6, 6)
    );
    let config = McsConfig {
        max_atoms_per_molecule: 2,
        ..McsConfig::default()
    };
    let outcome = run_with(
        &["CCCC", "CCCC"],
        &config,
        McsBondComparison::Order,
        &McsRdkitOptions::new(),
    )
    .unwrap();
    assert!(outcome.was_resource_limited());
    let single = run(&["CCO"], &McsRdkitOptions::new().with_match_valences(true));
    assert_eq!(counts(single), (3, 2));
}

#[test]
fn ring_fusion_falls_back_to_the_first_common_bond_like_rdkit() {
    // No bond-containing MCS passes the strict check against ferrocene's
    // three-membered Fe rings; RDKit then returns its first bond seed.
    let smiles = [
        "Nc1ccc(N=Nc2ccccc2)cc1",
        "[C]12=[C]3[CH]4[C]5=[C]1[Fe]23541678[C]2=[C]1[CH]6[C]7=[C]28",
    ];
    let strict = McsRdkitOptions::new().with_ring_compare(McsRingCompare::StrictRingFusion);
    assert_eq!(counts(run(&smiles, &strict)), (2, 1));
    // Under complete rings only a ring bond is not a fallback.
    let config = McsConfig {
        complete_rings_only: true,
        ..McsConfig::default()
    };
    let result = run_with(
        &["c1ccccc1", "C1CC1"],
        &config,
        McsBondComparison::Order,
        &strict,
    );
    assert_eq!(counts(result), (0, 0));
}

#[test]
fn rdkit_rings_recover_the_third_bicyclooctane_ring() {
    // RDKit's RingInfo lists all three six-membered rings.
    let mol = parse("O=C1OC(=O)C2C3C=CC(CC3)C12").unwrap();
    let rings = options::rdkit_rings(&mol);
    assert_eq!(rings.iter().filter(|ring| ring.len() == 6).count(), 3);
    // With them the strict fusion check rejects a benzene-to-cage ring match.
    let strict = McsRdkitOptions::new().with_ring_compare(McsRingCompare::StrictRingFusion);
    let smiles = ["CC(I)(C#N)CS(=O)(=O)c1ccccc1", "O=C1OC(=O)C2C3C=CC(CC3)C12"];
    assert_eq!(counts(run(&smiles, &strict)), (2, 1));
}

fn run_full(
    smiles: &[&str],
    config: &McsConfig,
    objective: McsObjective,
    atom: McsAtomComparison,
    options: &McsRdkitOptions,
) -> Result<McsOutcome, McsOptionsError> {
    let mols: Vec<Molecule> = smiles.iter().map(|s| parse(s).unwrap()).collect();
    let refs: Vec<&Molecule> = mols.iter().collect();
    find_mcs_with_options_checked(
        &refs,
        config,
        objective,
        atom,
        McsBondComparison::Order,
        options,
    )
}

#[test]
fn option_errors_name_the_problem() {
    let seed = McsOptionsError::InvalidSeedSmarts("bad".into());
    assert_eq!(seed.to_string(), "invalid MCS seed SMARTS: bad");
    let unsupported = McsOptionsError::UnsupportedWithThreshold("ring_compare");
    assert!(unsupported.to_string().contains("ring_compare"));
    let error: &dyn std::error::Error = &unsupported;
    assert!(error.source().is_none());
}

#[test]
fn rdkit_heavy_atom_comparison_with_options() {
    // RDKit CompareAnyHeavyAtom: CCO / CCN share all three heavy atoms.
    let options = McsRdkitOptions::new().with_match_valences(false);
    let result = run_full(
        &["CCO", "CCN"],
        &McsConfig::default(),
        McsObjective::BondCount,
        McsAtomComparison::RdkitAnyHeavyAtom,
        &options,
    );
    assert_eq!(counts(result), (3, 2));
}

#[test]
fn ring_fusion_fallback_respects_min_atoms_and_ring_only() {
    let smiles = [
        "Nc1ccc(N=Nc2ccccc2)cc1",
        "[C]12=[C]3[CH]4[C]5=[C]1[Fe]23541678[C]2=[C]1[CH]6[C]7=[C]28",
    ];
    let strict = McsRdkitOptions::new().with_ring_compare(McsRingCompare::StrictRingFusion);
    // A single-bond fallback has two atoms, below min_atoms = 3.
    let config = McsConfig {
        min_atoms: 3,
        ..McsConfig::default()
    };
    let result = run_with(&smiles, &config, McsBondComparison::Order, &strict);
    assert_eq!(counts(result), (0, 0));
    // Ring-only matching still finds a ring-to-ring bond for the fallback.
    let config = McsConfig {
        ring_matches_ring_only: true,
        ..McsConfig::default()
    };
    let result = run_with(&smiles, &config, McsBondComparison::Order, &strict);
    assert_eq!(counts(result), (2, 1));
    // A stopped search is returned as is, without the fallback.
    let config = McsConfig {
        max_search_nodes: Some(1),
        ..McsConfig::default()
    };
    let outcome = run_with(&smiles, &config, McsBondComparison::Order, &strict).unwrap();
    assert!(outcome.was_resource_limited());
}

#[test]
fn ring_fusion_with_ring_only_atoms() {
    let config = McsConfig {
        ring_matches_ring_only: true,
        ..McsConfig::default()
    };
    let strict = McsRdkitOptions::new().with_ring_compare(McsRingCompare::StrictRingFusion);
    let result = run_with(
        &["c1ccccc1CCO", "c1ccccc1CCN"],
        &config,
        McsBondComparison::Order,
        &strict,
    );
    // RDKit RingMatchesRingOnly + StrictRingFusion: benzene + CH2-CH2.
    assert_eq!(counts(result), (8, 8));
}

#[test]
fn total_valence_counts_aromatic_and_dative_bonds() {
    // An odd aromatic ring does not kekulize: aromatic bonds count 1.5.
    let mol = parse("c1cccc1").unwrap();
    assert_eq!(options::total_valences(&mol).len(), 5);
    let mol = parse("[NH3]->[Cu]").unwrap();
    let valences = options::total_valences(&mol);
    assert_eq!(valences[0], 3);
}

#[test]
fn threshold_search_skips_empty_inputs_and_times_out() {
    let options = McsRdkitOptions::new().with_threshold(0.5);
    let mut mols: Vec<Molecule> = vec![chematic_core::MoleculeBuilder::new().build()];
    mols.extend(["CCO", "CCN", "CCC"].iter().map(|s| parse(s).unwrap()));
    let refs: Vec<&Molecule> = mols.iter().collect();
    let outcome = find_mcs_with_options_checked(
        &refs,
        &McsConfig::default(),
        McsObjective::BondCount,
        McsAtomComparison::Elements,
        McsBondComparison::Order,
        &options,
    )
    .unwrap();
    // The empty input is skipped as a query. Known difference: RDKit
    // 2026.09.3 returns [#6]-[#6]-[#8] (3, 2) here, chematic [#6]-[#6].
    assert!(!outcome.was_timed_out() && !outcome.was_resource_limited());
    assert_eq!(outcome.into_query().bonds.len(), 1);
    let config = McsConfig {
        timeout_ms: Some(0),
        ..McsConfig::default()
    };
    let outcome = run_with(
        &["CCCCCC", "CCCCCC", "CCCCCC", "CC"],
        &config,
        McsBondComparison::Order,
        &options,
    )
    .unwrap();
    assert!(outcome.was_timed_out());
}

#[test]
fn threshold_atom_count_objective() {
    let options = McsRdkitOptions::new().with_threshold(0.5);
    let smiles = ["C1CC1CO", "C1CC1CN", "CCCC", "CC"];
    for maximize_bonds in [true, false] {
        let config = McsConfig {
            maximize_bonds,
            ..McsConfig::default()
        };
        let result = run_full(
            &smiles,
            &config,
            McsObjective::AtomCount,
            McsAtomComparison::Elements,
            &options,
        );
        let (atoms, _) = counts(result);
        assert_eq!(atoms, 4);
    }
}

#[test]
fn threshold_single_atom_fallback_ties_and_limits() {
    let options = McsRdkitOptions::new().with_threshold(0.5);
    // RDKit: the bondless first input "O.S" picks its highest atom, [#16].
    let smiles = ["O.S", "O", "S", "NN"];
    let query = run(&smiles, &options).unwrap().into_query();
    assert_eq!(crate::mcs_query_to_smarts(&query).unwrap(), "[#16]");
    let config = McsConfig {
        ring_matches_ring_only: true,
        ..McsConfig::default()
    };
    let result = run_with(&smiles, &config, McsBondComparison::Order, &options);
    assert_eq!(counts(result), (1, 0));
    let config = McsConfig {
        min_atoms: 2,
        ..McsConfig::default()
    };
    let result = run_with(&smiles, &config, McsBondComparison::Order, &options);
    assert_eq!(counts(result), (0, 0));
}

#[test]
fn seeded_search_keeps_a_stopped_outcome() {
    let config = McsConfig {
        max_search_nodes: Some(1),
        ..McsConfig::default()
    };
    let options = McsRdkitOptions::new().with_seed_smarts("CC");
    let outcome = run_with(
        &["CCCCCC", "CCCCCC"],
        &config,
        McsBondComparison::Order,
        &options,
    )
    .unwrap();
    assert!(outcome.was_resource_limited());
}

// Held-out rows of the 2026-12-07 comparison that reached the default
// 1M-node limit before the seeded search and the complete-ring pruning.
const ROW_3660: [&str; 2] = [
    "CC(C)C[C@H](O)[C@H](O)[C@H](CC1CCCCC1)NC(=O)C(NC(=O)[C@H](Cc1ccccc1)NS(=O)(=O)N1CCOCC1)Sc1cccs1",
    "O=C(C[C@H](O)[C@H](CC1CCCCC1)NC(=O)C(Cc1c[nH]cn1)NC(=O)[C@H](Cc1ccccc1)NS(=O)(=O)N1CCOCC1)NCCN1CCOCC1",
];
const ROW_4150: [&str; 2] = [
    "CC1(C)C(=O)N(c2ccc(C#N)c(C(F)(F)F)c2)C(=O)N1C/C=C/I",
    "CC1(C)C(=O)N(c2ccc(C#N)c(C(F)(F)F)c2)C(=O)N1Cc1ccc(I)cc1",
];
const ROW_3970: [&str; 2] = [
    "CC[C@H]1OC(=O)CC(O)[C@H](C)[C@@H](O[C@@H]2O[C@H](C)C[C@H](N(C)C)[C@H]2O)[C@@H](CCN(CC)CC)C[C@@H](C)C(=O)/C=C/[C@]2(C)O[C@H]2[C@@H]1C",
    "CC[C@H]1OC(=O)CC(O)[C@H](C)[C@@H](O[C@@H]2O[C@H](C)C[C@H](N(C)C)[C@H]2O)[C@@H](CCN(C)CC)C[C@@H](C)C(=O)/C=C/C(C)=C/[C@@H]1C",
];
const ROW_4340: [&str; 2] = [
    "CCOC(=O)C1=NO[C@]2(C(=O)CO)[C@H]1CC1C3CCC4=CC(=O)C=C[C@]4(C)[C@@]3(F)[C@@H](O)C[C@@]12C",
    "C[C@]12C=CC(=O)C=C1CCC1C2[C@@H](O)C[C@@]2(C)C1CC[C@]2(O)C(=O)CO",
];

#[test]
fn seeded_search_grows_from_the_seed_within_the_node_limit() {
    let seeded = |smiles: &[&str], seed: &str, valences: bool| {
        let options = McsRdkitOptions::new()
            .with_seed_smarts(seed)
            .with_match_valences(valences);
        counts(run(smiles, &options))
    };
    for valences in [false, true] {
        assert_eq!(
            seeded(&ROW_3660, "[#6](:[#6]:[#6]):[#16]", valences),
            (37, 39)
        );
        assert_eq!(
            seeded(&ROW_4150, "[#6]/[#6]=[#6]/[#53]", valences),
            (23, 24)
        );
    }
    // A seed that is not common to the inputs is ignored, as in RDKit.
    assert_eq!(seeded(&["CCO", "CCN"], "[#6]-[#8]", false), (2, 1));
}

#[test]
fn complete_rings_only_prunes_rings_that_cannot_close() {
    let config = McsConfig {
        complete_rings_only: true,
        ..McsConfig::default()
    };
    for ring_compare in [
        McsRingCompare::PermissiveRingFusion,
        McsRingCompare::StrictRingFusion,
    ] {
        let options = McsRdkitOptions::new().with_ring_compare(ring_compare);
        let rows = [(&ROW_3970, (13, 13)), (&ROW_4340, (25, 28))];
        for (smiles, expected) in rows {
            let found = counts(run_with(
                smiles,
                &config,
                McsBondComparison::Order,
                &options,
            ));
            assert_eq!(found, expected);
            // The optimum does not depend on the input order.
            let reversed = [smiles[1], smiles[0]];
            let found = counts(run_with(
                &reversed,
                &config,
                McsBondComparison::Order,
                &options,
            ));
            assert_eq!(found, expected);
        }
    }
}

#[test]
fn ring_fusion_prunes_rings_that_stay_dishonoured() {
    // Development row 30: RDKit's ring set gives the macrocycle sixteen
    // 31-membered rings with no single-ring bond, so any partial cover of
    // them fails the fusion check. Exhaustive search used to run for minutes.
    let smiles = [
        "c1ccc2c(c1)c1cc[n+]2Cc2ccc(cc2)Cc2ccc(cc2)C[n+]2ccc(c3ccccc32)NCCCCCCCCCCN1",
        "Nc1cc[n+](Cc2ccc3c(c2)Cc2cc(C[n+]4ccc(N)c5ccccc54)ccc2-3)c2ccccc12",
    ];
    let strict = McsRdkitOptions::new().with_ring_compare(McsRingCompare::StrictRingFusion);
    assert_eq!(counts(run(&smiles, &strict)), (5, 4));
    let permissive = McsRdkitOptions::new().with_ring_compare(McsRingCompare::PermissiveRingFusion);
    assert_eq!(counts(run(&smiles, &permissive)), (36, 39));
}

#[test]
fn seeded_search_keeps_ring_only_and_complete_ring_constraints() {
    // RDKit 2026.09.3: (7, 7) for both, with and without seedSmarts "CC".
    let inputs = ["CCCc1ccccc1", "CC1CCCCC1C"];
    let seed = McsRdkitOptions::new().with_seed_smarts("CC");
    let ring_only = McsConfig {
        ring_matches_ring_only: true,
        ..McsConfig::default()
    };
    let complete = McsConfig {
        complete_rings_only: true,
        ..McsConfig::default()
    };
    for config in [&ring_only, &complete] {
        let unseeded = McsRdkitOptions::new();
        assert_eq!(
            counts(run_with(
                &inputs,
                config,
                McsBondComparison::Order,
                &unseeded
            )),
            (7, 7)
        );
        assert_eq!(
            counts(run_with(&inputs, config, McsBondComparison::Order, &seed)),
            (7, 7)
        );
    }
}

/// rdkit-js-browser-10k-v1 rows 6000-6003: RDKit finishes in about 10 ms
/// (20 atoms, 20 bonds); mapping all four inputs at once hit the default
/// node limit.
#[test]
fn four_inputs_finish_within_the_default_node_limit() {
    let smiles = [
        "O=[N+]([O-])c1ccc(C(Nc2ccccc2)c2ccc3cccnc3c2O)cc1",
        "Cc1ccnc(NC(c2ccccc2)c2ccc3cccnc3c2O)c1",
        "CCOC(=O)c1ccccc1NC(c1ccccc1)c1ccc2cccnc2c1O",
        "COc1ccccc1NC(c1ccccc1)c1oc(CO)cc(=O)c1O",
    ];
    assert_eq!(counts(run(&smiles, &McsRdkitOptions::new())), (20, 20));
    let valences = McsRdkitOptions::new().with_match_valences(true);
    assert_eq!(counts(run(&smiles, &valences)), (20, 20));
}

/// Three or more inputs: the query-subgraph search finds MCS of the same
/// size as the simultaneous mapping of every input, for both objectives.
#[test]
fn query_subgraph_search_matches_simultaneous_mapping_sizes() {
    let sets: [&[&str]; 4] = [
        &["c1ccccc1CCN", "NCCC1CCCCC1", "c1ccccc1CO"],
        &[
            "CC(=O)Oc1ccccc1C(=O)O",
            "OC(=O)c1ccccc1O",
            "COC(=O)c1ccccc1O",
        ],
        &["CCN(CC)CC", "CCCN", "OCCN(C)C", "CCOCC"],
        &["c1ccncc1", "C1CCNCC1", "O"],
    ];
    for smiles in sets {
        let mols: Vec<Molecule> = smiles.iter().map(|s| parse(s).unwrap()).collect();
        let refs: Vec<&Molecule> = mols.iter().collect();
        for objective in [McsObjective::BondCount, McsObjective::AtomCount] {
            let simultaneous = find_mcs_with_comparison_checked(
                &refs,
                &McsConfig::default(),
                objective,
                McsAtomComparison::Elements,
                McsBondComparison::Order,
            );
            assert!(!simultaneous.was_resource_limited());
            let simultaneous = simultaneous.into_query();
            let subgraphs = find_mcs_with_options_checked(
                &refs,
                &McsConfig::default(),
                objective,
                McsAtomComparison::Elements,
                McsBondComparison::Order,
                &McsRdkitOptions::new(),
            )
            .unwrap()
            .into_query();
            assert_eq!(
                (subgraphs.atoms.len(), subgraphs.bonds.len()),
                (simultaneous.atoms.len(), simultaneous.bonds.len()),
                "{smiles:?} {objective:?}"
            );
        }
    }
}
