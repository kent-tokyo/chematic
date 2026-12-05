//! Expected values are RDKit 2026.09.2 `SubstructLibrary` /
//! `TautomerQuery` results for the same inputs.
use super::*;
use chematic_smiles::parse;

fn lib(smiles: &[&str]) -> SubstructLibrary {
    smiles.iter().map(|s| parse(s).unwrap()).collect()
}

#[test]
fn library_matches_molecule_and_smarts_queries() {
    let l = lib(&["c1ccccc1O", "CCO", "c1ccncc1", "CC(=O)O", "OCCc1ccccc1"]);
    assert_eq!(l.len(), 5);
    assert!(!l.is_empty());
    let benzene = parse("c1ccccc1").unwrap();
    assert_eq!(
        l.get_matches(SubstructQuery::Molecule(&benzene), None),
        vec![0, 4]
    );
    assert_eq!(
        l.get_matches(SubstructQuery::Molecule(&benzene), Some(1)),
        vec![0]
    );
    assert_eq!(l.count_matches(SubstructQuery::Molecule(&benzene)), 2);
    let oh = chematic_smarts::parse_smarts("[OX2H]").unwrap();
    assert_eq!(
        l.get_matches(SubstructQuery::Smarts(&oh), None),
        vec![0, 1, 3, 4]
    );
    let n = parse("N").unwrap();
    assert!(!l.has_match(SubstructQuery::Molecule(&parse("Cl").unwrap())));
    assert!(l.has_match(SubstructQuery::Molecule(&n)));
    assert!(
        l.get_matches(SubstructQuery::Molecule(&n), Some(0))
            .is_empty()
    );
    assert!(l.screen(&benzene).contains(&0));
    assert!(l.molecule(1).is_some());
    assert!(l.molecule(9).is_none());
}

#[test]
fn library_screen_never_drops_a_match() {
    let targets = [
        "c1ccc2ccccc2c1",
        "C1=CC=CC=C1C(=O)N",
        "O=C1CCCN1",
        "CC[N+](=O)[O-]",
        "c1ccc(cc1)-c1ccncc1",
        "C1CC1C#N",
        "[13CH3]CO",
        "OC(=O)c1ccccc1Cl",
    ];
    let queries = [
        "c1ccccc1",
        "C(=O)N",
        "C1CCCN1",
        "[N+](=O)[O-]",
        "c1ccncc1",
        "C#N",
        "[13CH3]C",
        "Cl",
        "CC",
        "C=O",
        "c1ccc2ccccc2c1",
    ];
    let l = lib(&targets);
    for q in queries {
        let q = parse(q).unwrap();
        let expected: Vec<usize> = (0..targets.len())
            .filter(|&i| chematic_smarts::has_substruct_mol(l.molecule(i).unwrap(), &q))
            .collect();
        assert_eq!(l.get_matches(SubstructQuery::Molecule(&q), None), expected);
    }
}

#[test]
fn tautomer_query_matches_any_query_tautomer() {
    let tq = TautomerQuery::new(&parse("Oc1ccccn1").unwrap());
    assert!(tq.tautomers().len() >= 2);
    let pyridone = parse("O=c1cccc[nH]1").unwrap();
    assert_eq!(
        tq.substruct_matches(&pyridone, 1000),
        vec![vec![0, 1, 2, 3, 4, 5, 6]]
    );
    assert!(tq.is_substruct_of(&parse("Oc1ccccn1").unwrap()));
    assert!(!tq.is_substruct_of(&parse("c1ccccc1").unwrap()));
    // A plain molecule query does not see the other tautomer.
    assert!(!chematic_smarts::has_substruct_mol(
        &pyridone,
        &parse("Oc1ccccn1").unwrap()
    ));
    assert!(tq.substruct_matches(&pyridone, 0).is_empty());
}

#[test]
fn aromatic_amidine_query_reaches_its_imino_tautomer() {
    // RDKit 2026.09.3 TautomerQuery("Nc1ncccn1") has the tautomers
    // Nc1ncccn1 and N=c1nccc[nH]1, so it matches a fused 2-iminopyrimidine
    // whose ring N carries a substituent instead of H (rdkit-js 10k corpus).
    let tq = TautomerQuery::new(&parse("Nc1ncccn1").unwrap());
    let target = chematic_perception::apply_aromaticity_ex(
        &parse("CCOC(=O)c1cc2ccccn2/c(=N/c2ccccc2)n1").unwrap(),
        chematic_perception::AromaticityAlgorithm::RdkitLike,
    );
    assert_eq!(
        tq.substruct_matches(&target, 10),
        vec![vec![14, 13, 12, 7, 6, 5, 21]]
    );
    assert!(tq.is_substruct_of(&parse("Nc1ncccn1").unwrap()));
}

#[test]
fn tautomer_query_reaches_nitroso_from_oxime() {
    // RDKit 2026.09.2: TautomerQuery("CC=NO") tautomers are CC=NO and CCN=O.
    let tq = TautomerQuery::new(&parse("CC=NO").unwrap());
    assert!(tq.is_substruct_of(&parse("CCCN=O").unwrap()));
    assert!(tq.is_substruct_of(&parse("CC=NO").unwrap()));
}

#[test]
fn oxime_tautomer_query_skips_nitroalkenes() {
    // RDKit 2026.09.2 has no N-hydroxy enamine tautomer of CC=NO, so the
    // C=C-N-O part of a nitroalkene is not a match (NCI first 5k rows).
    let tq = TautomerQuery::new(&parse("CC=NO").unwrap());
    assert!(!tq.is_substruct_of(&parse("[O-][N+](=O)C=CC(F)(F)F").unwrap()));
    // Only the nitroso tautomer's C-C-N=O match remains, as in RDKit.
    let target = parse("CC(=Cc1ccccc1)[N+]([O-])=O").unwrap();
    assert_eq!(tq.substruct_matches(&target, 10), vec![vec![0, 1, 9, 11]]);
    // An N-alkyl imine has no enamine tautomer either; an N-H imine keeps it.
    let imine = TautomerQuery::new(&parse("CC=NC").unwrap());
    assert!(!imine.is_substruct_of(&parse("C=CNC").unwrap()));
    assert!(TautomerQuery::new(&parse("CC=N").unwrap()).is_substruct_of(&parse("C=CN").unwrap()));
}

#[test]
fn n_alkyl_enamine_tautomer_query_stays_off_the_imine() {
    // RDKit 2026.09.3 tautomers of the threonine fragment: the amide, its
    // iminol and the enol (CNC(=C(N)O)...). The N-methyl enamine of the enol
    // has no imine tautomer (CN=C(C(N)O)...), so its centres stay checked
    // under useChirality as in RDKit (8 ChEMBL actinomycin comparisons).
    let tq = TautomerQuery::new(&parse("CN[C@H](C(=O)N)[C@@H](C)O").unwrap());
    assert_eq!(tq.tautomers().len(), 3);
    // An NH2 or NH-aryl enamine still reaches its imine, as in RDKit.
    assert!(TautomerQuery::new(&parse("C=CN").unwrap()).is_substruct_of(&parse("CC=N").unwrap()));
    assert!(
        TautomerQuery::new(&parse("C=CNc1ccccc1").unwrap())
            .is_substruct_of(&parse("CC=Nc1ccccc1").unwrap())
    );
    // Other N-H enamines reach the imine only onto an acyclic CH2/CHR with no
    // heteroatom neighbour ("special imine f"), as RDKit 2026.09.3 does.
    let imine = |q: &str, t: &str| {
        TautomerQuery::new(&parse(q).unwrap()).is_substruct_of(&parse(t).unwrap())
    };
    assert!(imine("C=C(C)NC", "CC(C)=NC"));
    assert!(!imine("OC=CNC", "OCC=NC"));
    assert!(!imine("C1CC=C(NC)C1", "C1CCC(=NC)C1"));
}

#[test]
fn hydrazone_tautomer_query_has_no_azo_form() {
    // RDKit 2026.09.3 enumerates only CC=NN, so azo compounds such as AIBN
    // are not matches (NCI first 5k rows).
    let tq = TautomerQuery::new(&parse("CC=NN").unwrap());
    assert_eq!(tq.tautomers().len(), 1);
    assert!(!tq.is_substruct_of(&parse("CC(C)(C#N)N=NC(C)(C)C#N").unwrap()));
    assert!(tq.is_substruct_of(&parse("C/C=N/N").unwrap()));
}

#[test]
fn library_use_chirality_filters_enantiomers() {
    let l: SubstructLibrary = ["C[C@H](O)N", "C[C@@H](O)N", "CC(O)N", "C[C@H](C)O"]
        .iter()
        .map(|s| parse(s).unwrap())
        .collect();
    let q = parse("C[C@H](O)N").unwrap();
    assert_eq!(
        l.get_matches(SubstructQuery::Molecule(&q), None),
        vec![0, 1, 2]
    );
    assert_eq!(
        l.get_matches_with_chirality(SubstructQuery::Molecule(&q), None, true),
        vec![0]
    );
    let smarts = chematic_smarts::parse_smarts("C[C@H](O)N").unwrap();
    assert_eq!(
        l.get_matches_with_chirality(SubstructQuery::Smarts(&smarts), None, true),
        vec![0]
    );
    // RDKit drops the tag on a non-stereocentre query atom, so it constrains nothing.
    let q = parse("C[C@H](C)O").unwrap();
    assert_eq!(
        l.get_matches_with_chirality(SubstructQuery::Molecule(&q), None, true),
        vec![3]
    );
}

#[test]
fn tautomer_query_use_chirality_checks_only_stable_stereo() {
    // RDKit 2026.09.2 rdTautomerQuery with useChirality=True.
    let p = |s: &str| parse(s).unwrap();
    // Stereocentre away from the keto/enol site: enforced.
    let tq = TautomerQuery::new(&p("C[C@H](F)CCC(=O)C"));
    assert!(tq.is_substruct_of_with_chirality(&p("C[C@H](F)CCC(=O)C"), true));
    assert!(!tq.is_substruct_of_with_chirality(&p("C[C@@H](F)CCC(=O)C"), true));
    assert!(!tq.is_substruct_of_with_chirality(&p("CC(F)CCC(=O)C"), true));
    assert!(tq.is_substruct_of_with_chirality(&p("C[C@@H](F)CCC(=O)C"), false));
    // The alpha carbon loses its H in the enol: its tag is ignored.
    let tq = TautomerQuery::new(&p("C[C@H](N)C(=O)C"));
    for t in ["C[C@H](N)C(=O)C", "C[C@@H](N)C(=O)C", "CC(N)C(=O)C"] {
        assert!(tq.is_substruct_of_with_chirality(&p(t), true), "{t}");
    }
    // E/Z outside the tautomeric region is enforced.
    let tq = TautomerQuery::new(&p("F/C=C/CCC(=O)C"));
    assert!(tq.is_substruct_of_with_chirality(&p("F/C=C/CCC(=O)C"), true));
    assert!(!tq.is_substruct_of_with_chirality(&p("F/C=C\\CCC(=O)C"), true));
    // Swapping P=O/P-OH relabels the same constitution: no enantiomer match.
    let tq = TautomerQuery::new(&p("CC[P@@](C)(=O)O"));
    assert!(!tq.is_substruct_of_with_chirality(&p("CC[P@](C)(=O)O"), true));
    assert!(tq.is_substruct_of_with_chirality(&p("CC[P@@](C)(=O)O"), true));
    // No tautomers: plain chiral molecule query.
    let tq = TautomerQuery::new(&p("C[C@H](F)Cl"));
    assert!(!tq.is_substruct_of_with_chirality(&p("C[C@@H](F)Cl"), true));
}

#[test]
fn kekule_run_yields_rdkit_tautomer_count() {
    // RDKit 2026.09.3 TautomerQuery tautomer counts (4-pyridone: RDKit also
    // lists O=C1C=CN=CC1, which the rule table does not reach). The
    // Kekulé run once kept stale aromatic atom flags and produced 20+ broken
    // tautomers per query; allenes are dropped as RDKit never lists them.
    for (smiles, expected) in [
        ("Oc1ccccn1", 3),
        ("Oc1ccccc1", 2),
        ("CC(=O)CC(C)=O", 5),
        ("O=c1cc[nH]cc1", 2),
        ("c1nc[nH]n1", 2),
        ("c1ccc2[nH]ncc2c1", 2),
        ("Nc1ncccn1", 2),
    ] {
        let tq = TautomerQuery::new(&parse(smiles).unwrap());
        let got: Vec<String> = tq
            .tautomers()
            .iter()
            .map(chematic_smiles::canonical_smiles)
            .collect();
        assert_eq!(got.len(), expected, "{smiles}: {got:?}");
        // No double bond between two aromatic atoms (a stale Kekulé flag).
        assert!(
            tq.tautomers().iter().all(|t| t.bonds().all(|(_, b)| {
                !(b.order == BondOrder::Double
                    && t.atom(b.atom1).aromatic
                    && t.atom(b.atom2).aromatic)
            })),
            "{smiles}: stale aromatic flags {got:?}"
        );
    }
}

#[test]
fn tautomer_query_element_screen() {
    let tq = TautomerQuery::new(&parse("O=c1cc[nH]cc1").unwrap());
    assert!(tq.is_substruct_of(&parse("Oc1ccncc1").unwrap()));
    assert!(!tq.is_substruct_of(&parse("Oc1ccccc1").unwrap()));
    assert!(!tq.is_substruct_of(&parse("c1ccncc1").unwrap()));
    assert!(
        tq.substruct_matches(&parse("Oc1ccncc1").unwrap(), 0)
            .is_empty()
    );
}
