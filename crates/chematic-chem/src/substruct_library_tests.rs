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
