use chemilva_hs::{Direction, Estimator, Product, State, Status, Substances, Table};

fn estimator() -> Estimator {
    Estimator::new(Table::japan(Direction::Import).unwrap()).unwrap()
}

fn product(json: &str) -> Product {
    let body = json
        .trim()
        .strip_prefix('{')
        .and_then(|s| s.strip_suffix('}'))
        .unwrap();
    serde_json::from_str(&format!(
        r#"{{{body},"direction":"import","as_of":"2026-12-28"}}"#
    ))
    .unwrap()
}

fn suggest(json: &str) -> (Status, Vec<String>) {
    let s = estimator().suggest(&product(json)).unwrap();
    assert!(s.requires_review);
    assert!(s.candidates.iter().all(|c| !c.evidence.is_empty()));
    (
        s.status,
        s.candidates.iter().map(|c| c.code.to_string()).collect(),
    )
}

const SUBSTANCE: &str = r#""composition":{"kind":"substance"}"#;

/// Every listed code is a subheading that names the substance, and every CAS
/// number has a valid check digit.
#[test]
fn substance_list_agrees_with_the_tariff() {
    let table = Table::japan(Direction::Import).unwrap();
    let day = "2026-12-28".parse().unwrap();
    let list = Substances::bundled().unwrap().0;
    let mut seen = std::collections::BTreeSet::new();
    for s in &list {
        assert!(seen.insert(s.cas.clone()), "duplicate {}", s.cas);
        assert_eq!(s.code.is_some(), s.excluded.is_none(), "{}", s.cas);
        let Some(code) = &s.code else { continue };
        let found = table.lookup(&code.parse().unwrap(), &day);
        assert_eq!(found.state, State::Found, "{} {code}", s.cas);
        let node = found.entry.unwrap().node;
        // The substance may be named by this line or by a caption above it.
        let line = found
            .ancestors
            .iter()
            .skip(1)
            .map(|e| &e.node)
            .chain([&node])
            .flat_map(|n| {
                n.groups
                    .iter()
                    .chain(&n.groups_en)
                    .chain([&n.name])
                    .chain(&n.name_en)
            })
            .map(String::as_str)
            .collect::<Vec<_>>()
            .join(" ")
            .to_lowercase();
        assert!(
            s.names
                .iter()
                .chain(&s.covered_by)
                .any(|n| line.contains(&n.to_lowercase())),
            "{} {code}: {line}",
            s.cas
        );
        let result = suggest(&format!(r#"{{"cas":"{}",{SUBSTANCE}}}"#, s.cas));
        assert_eq!(
            result,
            (Status::SingleCandidate, vec![code.clone()]),
            "{}",
            s.cas
        );
    }
}

/// The structural rules and the substance list are written separately.
#[cfg(feature = "structure")]
#[test]
fn structures_agree_with_the_substance_list() {
    let mut wrong = Vec::new();
    for s in Substances::bundled().unwrap().0 {
        let (Some(code), Some(smiles)) = (s.code, s.smiles) else {
            continue;
        };
        if !code.starts_with("29") {
            continue;
        }
        let (status, codes) = suggest(&format!(
            r#"{{"smiles":{},{SUBSTANCE}}}"#,
            serde_json::to_string(&smiles).unwrap()
        ));
        if status != Status::SingleCandidate || codes != [&code[..4]] {
            wrong.push(format!(
                "{} {smiles}: expected {} got {status:?} {codes:?}",
                s.cas,
                &code[..4]
            ));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

#[test]
fn missing_information_gives_no_candidate() {
    let s = estimator()
        .suggest(&product(r#"{"cas":"67-64-1"}"#))
        .unwrap();
    assert_eq!(s.status, Status::NeedsInformation);
    assert!(s.candidates.is_empty());
    assert_eq!(s.missing_information, ["composition"]);
    assert_eq!(
        suggest(r#"{"cas":"67-64-1","composition":{"kind":"solution_in_solvent"}}"#).0,
        Status::NeedsInformation
    );
}

/// Methyl acetate in which methanol is deliberately kept to make a better
/// solvent is not to be called a chapter 29 product.
#[test]
fn a_solvent_that_suits_a_use_leaves_the_chapter() {
    let result = suggest(
        r#"{"name":"酢酸メチル","smiles":"COC(C)=O","composition":{"kind":"solution_in_solvent","for_safety_or_transport_only":false,"suited_to_specific_use":true}}"#,
    );
    assert_eq!(result, (Status::NeedsInformation, vec![]));
    let thinner = suggest(
        r#"{"name":"酢酸メチル","preparation_function":"solvent","composition":{"kind":"solution_in_solvent","for_safety_or_transport_only":false}}"#,
    );
    assert_eq!(thinner, (Status::SingleCandidate, vec!["3814".to_owned()]));
}

#[test]
fn preparations_go_by_function() {
    for (function, expected) in [
        (
            "antifreeze",
            (Status::SingleCandidate, vec!["3820".to_owned()]),
        ),
        ("other", (Status::Unknown, vec![])),
    ] {
        let input = format!(
            r#"{{"cas":"64-17-5","preparation_function":"{function}","composition":{{"kind":"preparation"}}}}"#
        );
        assert_eq!(suggest(&input), expected, "{function}");
    }
}

#[test]
fn candidates_carry_their_national_lines() {
    let s = estimator()
        .suggest(&product(
            r#"{"cas":"106-99-0","composition":{"kind":"substance"}}"#,
        ))
        .unwrap();
    let lines: Vec<_> = s.candidates[0]
        .national
        .iter()
        .map(|n| n.code.to_string())
        .collect();
    assert_eq!(lines, ["290124010", "290124020"]);
}

#[test]
fn excluded_goods_and_other_chapters_are_not_forced_in() {
    for input in [
        format!(r#"{{"cas":"64-17-5",{SUBSTANCE}}}"#),
        format!(r#"{{"name":"尿素",{SUBSTANCE}}}"#),
        format!(r#"{{"cas":"67-64-1","intended_use":"cosmetic",{SUBSTANCE}}}"#),
    ] {
        assert_eq!(suggest(&input), (Status::OutOfScope, vec![]), "{input}");
    }
}

#[test]
fn contradicting_identifiers_are_reported() {
    let (status, codes) = suggest(&format!(
        r#"{{"cas":"67-64-1","name":"ベンゼン",{SUBSTANCE}}}"#
    ));
    assert_eq!(status, Status::ConflictingEvidence);
    assert_eq!(codes, ["291411", "290220"]);
}

#[cfg(feature = "structure")]
#[test]
fn structure_contradicts_or_proposes_a_heading() {
    assert_eq!(
        suggest(&format!(
            r#"{{"cas":"67-64-1","smiles":"CCO",{SUBSTANCE}}}"#
        ))
        .0,
        Status::ConflictingEvidence
    );
    // Not in the list: a heading only.
    let s = estimator()
        .suggest(&product(&format!(r#"{{"smiles":"CCCCCCO",{SUBSTANCE}}}"#)))
        .unwrap();
    assert_eq!(s.candidates[0].code.as_str(), "2905");
    assert_eq!(
        s.candidates[0].evidence[0].kind,
        chemilva_hs::EvidenceKind::Structure
    );
    // Groups or elements outside the rules are not guessed.
    for smiles in ["CC(=O)OC(C)=O", "[Na+].[Cl-]", "C[Si](C)(C)C", "CN=C=O"] {
        let result = suggest(&format!(r#"{{"smiles":"{smiles}",{SUBSTANCE}}}"#));
        assert_eq!(result, (Status::Unknown, vec![]), "{smiles}");
    }
}

#[test]
fn bad_input_is_an_error() {
    let e = estimator();
    assert!(e.suggest(&product(r#"{"cas":"67-64-2"}"#)).is_err());
    let mut other = product(r#"{"cas":"67-64-1"}"#);
    other.direction = Direction::Export;
    assert!(e.suggest(&other).is_err());
}

#[test]
fn an_aqueous_solution_takes_its_own_line() {
    for (cas, dry, wet) in [
        ("1310-73-2", "281511", "281512"),
        ("7664-41-7", "281410", "281420"),
    ] {
        for (kind, code) in [("substance", dry), ("aqueous_solution", wet)] {
            let input = format!(r#"{{"cas":"{cas}","composition":{{"kind":"{kind}"}}}}"#);
            assert_eq!(suggest(&input).1, [code], "{input}");
        }
    }
}

/// Only the acid side of an ester decides between headings.
#[cfg(feature = "structure")]
#[test]
fn esters_follow_their_acid() {
    for (smiles, heading) in [
        ("CC(=O)OC=C", "2915"),
        ("CC(=O)Oc1ccccc1", "2915"),
        ("CC(=O)OCCOC(C)=O", "2915"),
        ("C=CC(=O)OCC", "2916"),
        ("CCOC(=O)c1ccccc1O", "2918"),
        ("CCOC(=O)CCCCC(=O)OCC", "2917"),
    ] {
        let input = format!(r#"{{"smiles":"{smiles}",{SUBSTANCE}}}"#);
        assert_eq!(suggest(&input).1, [heading], "{smiles}");
    }
}
