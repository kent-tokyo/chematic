//! Cases checked against RDKit 2026.09.2 `DeleteSubstructs`,
//! `ReplaceSubstructs` and `ReplaceSidechains` (results compared after RDKit
//! canonicalization). The three stereocentre replacements instead expect the
//! configuration-preserving result (see [`replace_substructs`]).
use super::*;
use chematic_smiles::{parse, write};

#[test]
fn deletion_change_reports_only_actual_removals() {
    let source = parse("CCO").unwrap();
    let nitrogen = parse("N").unwrap();
    let carbon_pair = parse("CC").unwrap();
    let missing = SubstructQuery::Molecule(&nitrogen);
    let partial = SubstructQuery::Molecule(&carbon_pair);
    assert!(delete_substructs_changed(&source, missing, false, false).is_none());
    assert!(delete_substructs_changed(&source, partial, true, false).is_none());
    let changed = delete_substructs_changed(&source, partial, false, false).unwrap();
    assert_eq!(write(&changed), "O");
    assert_eq!(write(&source), "CCO");
}

/// (operation, molecule, query, query is SMARTS, replacement, flag, expected)
type Case = (
    &'static str,
    &'static str,
    &'static str,
    bool,
    &'static str,
    bool,
    &'static [&'static str],
);

const CASES: &[Case] = &[
    (
        "del",
        "c1ccccc1C(=O)O",
        "C(=O)[OH]",
        true,
        "",
        false,
        &["c1ccccc1"],
    ),
    (
        "del",
        "CC(=O)O.[Na+].[Cl-]",
        "[Cl-]",
        false,
        "",
        false,
        &["CC(=O)O.[Na+]"],
    ),
    (
        "del",
        "CC(=O)O.[Na+].[Cl-]",
        "[Na+]",
        false,
        "",
        true,
        &["CC(=O)O.[Cl-]"],
    ),
    ("del", "CCO.CC", "CC", false, "", true, &["CCO"]),
    ("del", "CCO.CC", "CC", false, "", false, &["O"]),
    ("del", "OCCOCCO", "O", false, "", false, &["CC.CC"]),
    ("del", "c1ccccc1Cl", "Cl", false, "", false, &["c1ccccc1"]),
    ("del", "C[C@H](Cl)CC", "Cl", false, "", false, &["CCCC"]),
    ("del", "CCN(C)C", "[NX3]", true, "", false, &["CC.C.C"]),
    ("del", "CCOC", "C=O", false, "", false, &["CCOC"]),
    ("rep", "CCOC", "O", false, "NC", false, &["CCN(C)C"]),
    (
        "rep",
        "OCCOCCO",
        "O",
        false,
        "N",
        false,
        &["C(COCCO)N", "OCCNCCO", "OCCOCCN"],
    ),
    ("rep", "OCCOCCO", "O", false, "N", true, &["C(CNCCN)N"]),
    (
        "rep",
        "c1ccccc1C(=O)O",
        "C(=O)[OH]",
        true,
        "C#N",
        false,
        &["c1ccccc1C#N"],
    ),
    (
        "rep",
        "c1ccccc1C(=O)O",
        "[OH]",
        true,
        "OC",
        false,
        &["c1ccccc1C(=O)OC"],
    ),
    (
        "rep",
        "CC(=O)O",
        "C(=O)O",
        false,
        "S(=O)(=O)N",
        false,
        &["CS(=O)(=O)N"],
    ),
    (
        "rep",
        "CC(C)(C)C",
        "C",
        false,
        "N",
        false,
        &[
            "C(C)(C)(C)N",
            "CN(C)(C)C",
            "CC(C)(C)N",
            "CC(C)(C)N",
            "CC(C)(C)N",
        ],
    ),
    (
        "rep",
        "C1CCCCC1C",
        "C",
        false,
        "Cl",
        false,
        &[
            "C1CCCC(C)Cl1",
            "C1C(CCCCl1)C",
            "C1CClCCC1C",
            "C1CCClCC1C",
            "C1CCCClC1C",
            "C1CCCCCl1C",
            "C1CCCCC1Cl",
        ],
    ),
    (
        "rep",
        "OCC(O)CO",
        "[OH]",
        true,
        "[NH2]",
        true,
        &["C(C(C[NH2])[NH2])[NH2]"],
    ),
    (
        "rep",
        "NCCN",
        "N",
        false,
        "OC",
        false,
        &["C(CN)OC", "NCCOC"],
    ),
    (
        "side",
        "BrCCc1cncnc1C(=O)O",
        "c1cncnc1",
        false,
        "",
        false,
        &["[1*]c1cncnc1[2*]"],
    ),
    (
        "side",
        "c1ccc2ccccc2c1",
        "c1ccccc1",
        false,
        "",
        false,
        &["c1ccc([1*])c([2*])c1"],
    ),
    (
        "side",
        "CC1CC1C",
        "C1CC1",
        false,
        "",
        false,
        &["[1*]C1CC1[2*]"],
    ),
    ("side", "C1CC1", "CC", false, "", false, &["C1C[2*]1"]),
    (
        "side",
        "C1CN1c1ccccc1",
        "N",
        false,
        "",
        false,
        &["[2*]N([1*])[3*]"],
    ),
    (
        "side",
        "c1ccccc1[N+](=O)[O-]",
        "c1ccccc1",
        false,
        "",
        false,
        &["c1ccccc1[1*+]"],
    ),
    (
        "side",
        "OC(=O)c1ccc(N)cc1",
        "c1ccccc1",
        false,
        "",
        false,
        &["[1*]c1ccc([2*])cc1"],
    ),
    ("side", "CCO", "CCO", false, "", false, &["CCO"]),
    ("side", "CCO", "N", false, "", false, &["None"]),
    (
        "side",
        "Oc1ccc(Cl)cc1C",
        "c1ccccc1",
        true,
        "",
        false,
        &["[1*]c1ccc([2*])cc1[3*]"],
    ),
    (
        "side",
        "CCC(=O)NCC",
        "C(=O)N",
        false,
        "",
        false,
        &["[1*]C(=O)N[2*]"],
    ),
    (
        "rep",
        "C[C@H](Cl)CC",
        "Cl",
        false,
        "Br",
        false,
        &["C[C@@H](CC)Br"],
    ),
    (
        "rep",
        "Cl[C@H](C)CC",
        "Cl",
        false,
        "Br",
        false,
        &["[C@@H](C)(CC)Br"],
    ),
    (
        "rep",
        "C[C@@H](N)C(=O)O",
        "N",
        false,
        "O",
        false,
        &["C[C@H](C(=O)O)O"],
    ),
    ("del", "C[CH](Cl)CC", "Cl", false, "", false, &["C[CH]CC"]),
    ("del", "C[NH2+]C", "C", false, "", false, &["[NH2+]"]),
    (
        "rep",
        "CCOC(=O)C",
        "[OX2]",
        true,
        "[NH]",
        false,
        &["CC[NH]C(=O)C"],
    ),
];

fn run(case: &Case) -> Vec<String> {
    let (op, s, q, smarts, r, flag, _) = *case;
    let mol = parse(s).unwrap();
    let compiled;
    let qmol;
    let query = if smarts {
        compiled = chematic_smarts::parse_smarts(q).unwrap();
        SubstructQuery::Smarts(&compiled)
    } else {
        qmol = parse(q).unwrap();
        SubstructQuery::Molecule(&qmol)
    };
    match op {
        "del" => vec![write(&delete_substructs(&mol, query, flag))],
        "rep" => replace_substructs(&mol, query, &parse(r).unwrap(), flag, 0)
            .unwrap()
            .iter()
            .map(write)
            .collect(),
        _ => vec![replace_sidechains(&mol, query).map_or("None".into(), |m| write(&m))],
    }
}

#[test]
fn edits_match_rdkit_reference_cases() {
    for case in CASES {
        assert_eq!(run(case), case.6, "{case:?}");
    }
}

#[test]
fn replacement_connection_point_is_validated() {
    let mol = parse("CCO").unwrap();
    let q = parse("O").unwrap();
    let err = replace_substructs(&mol, SubstructQuery::Molecule(&q), &q, false, 1);
    assert!(err.is_err());
    let ok = replace_substructs(
        &mol,
        SubstructQuery::Molecule(&q),
        &parse("NC").unwrap(),
        false,
        1,
    )
    .unwrap();
    assert_eq!(write(&ok[0]), "CCCN");
}

#[test]
fn no_match_returns_copies() {
    let mol = parse("CCO").unwrap();
    let q = parse("N").unwrap();
    let query = SubstructQuery::Molecule(&q);
    assert_eq!(write(&delete_substructs(&mol, query, false)), "CCO");
    let out = replace_substructs(&mol, query, &q, true, 0).unwrap();
    assert_eq!(out.len(), 1);
    assert_eq!(write(&out[0]), "CCO");
    assert!(replace_sidechains(&mol, query).is_none());
    assert_eq!(query.atom_count(), 1);
}

/// Replacing a neighbour of a double bond or stereocentre keeps the
/// configuration, however the input is written (RDKit issue 4781).
#[test]
fn replacement_keeps_double_bond_and_replacement_stereo() {
    let canon = |m: &Molecule| chematic_smiles::canonical_smiles(m);
    let text = |s: &str| canon(&parse(s).unwrap());
    let replace = |source: &str, query: &str, replacement: &str, point: usize| {
        let query = parse(query).unwrap();
        let out = replace_substructs(
            &parse(source).unwrap(),
            SubstructQuery::Molecule(&query),
            &parse(replacement).unwrap(),
            false,
            point,
        )
        .unwrap();
        canon(&out[0])
    };
    for source in ["F/C=C/Cl", "Cl/C=C/F", "C(\\F)=C/Cl", "C(\\Cl)=C/F"] {
        assert_eq!(replace(source, "Cl", "Br", 0), text("F/C=C/Br"), "{source}");
    }
    assert_eq!(replace("CCCl", "Cl", "O/C=C/F", 0), text("CCO/C=C/F"));
    assert_eq!(
        replace("CCCl", "Cl", "F[C@@H](O)N", 2),
        text("CCO[C@H](F)N")
    );
}

#[test]
fn replaced_sidechains_keep_double_bond_stereo() {
    let core = parse("C=C").unwrap();
    let out = replace_sidechains(
        &parse("F/C=C/c1ccccc1").unwrap(),
        SubstructQuery::Molecule(&core),
    )
    .unwrap();
    assert_eq!(
        chematic_smiles::canonical_smiles(&out),
        chematic_smiles::canonical_smiles(&parse("[1*]/C=C/[2*]").unwrap())
    );
}

#[test]
fn an_atom_that_loses_a_neighbour_takes_a_hydrogen_instead() {
    let delete = |smiles: &str, smarts: &str| {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let query = chematic_smarts::parse_smarts(smarts).unwrap();
        let out = delete_substructs(&mol, SubstructQuery::Smarts(&query), false);
        chematic_smiles::canonical_smiles(&out)
    };
    let canonical =
        |s: &str| chematic_smiles::canonical_smiles(&chematic_smiles::parse(s).unwrap());
    assert_eq!(delete("OC[C@H](N)C", "CO"), canonical("NCC"));
    assert_eq!(delete("OC[C@@](F)(Cl)C", "CO"), canonical("CC(F)Cl"));
    // A centre that keeps all its neighbours keeps its tag.
    assert_eq!(delete("C[C@H](N)O.OO", "OO"), canonical("C[C@H](N)O"));
    // Bracket atoms that must stay bracketed keep their hydrogens.
    assert_eq!(delete("OC[13CH2]C", "CO"), canonical("C[13CH2]"));
}

/// Results of RDKit 2026.09.3 `Chem.DeleteSubstructs`.
#[test]
fn deletion_next_to_multiple_bonds_and_other_elements() {
    for (smiles, query, expected) in [
        ("[C](=C)(Cl)Br", "Cl", "C=CBr"),
        ("C[C]#CBr", "Br", "C#CC"),
        ("C[Si](C)(C)Cl", "Cl", "C[Si](C)C"),
    ] {
        let mol = parse(smiles).unwrap();
        let query = parse(query).unwrap();
        let out = delete_substructs(&mol, SubstructQuery::Molecule(&query), false);
        let found = chematic_smiles::rdkit_canonical_smiles(&out).unwrap();
        assert_eq!(found, expected, "{smiles}");
    }
}
