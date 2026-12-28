use chemilva_hs::{Code, Date, Direction, Level, MatchKind, State, Table};
use std::collections::BTreeSet;

fn day(s: &str) -> Date {
    s.parse().unwrap()
}

fn code(s: &str) -> Code {
    s.parse().unwrap()
}

fn table(direction: Direction) -> Table {
    Table::japan(direction).unwrap()
}

fn subheadings(t: &Table) -> BTreeSet<&str> {
    t.dataset()
        .nodes
        .iter()
        .filter(|n| n.code.level() == Level::Subheading)
        .map(|n| n.code.as_str())
        .collect()
}

#[test]
fn import_and_export_share_the_international_codes() {
    let (import, export) = (table(Direction::Import), table(Direction::Export));
    let codes = subheadings(&import);
    // HS 2022 chapters 28, 29 and 38.
    assert_eq!(codes.len(), 698);
    assert_eq!(codes, subheadings(&export));
}

#[test]
fn english_is_present_for_every_import_line() {
    let import = table(Direction::Import);
    assert!(
        import
            .dataset()
            .nodes
            .iter()
            .all(|n| n.name_en.is_some() || n.code.level() == Level::Chapter)
    );
}

#[test]
fn codes_parse_with_and_without_punctuation() {
    for s in ["2914.11-000", "291411000", "2914.11 000"] {
        assert_eq!(code(s).as_str(), "291411000");
    }
    assert_eq!(code("29.14").level(), Level::Heading);
    for bad in ["", "2", "29141", "2914.1", "29-14", "a9", "２９"] {
        assert!(bad.parse::<Code>().is_err(), "{bad}");
    }
}

#[test]
fn lookup_returns_ancestors_children_and_basis() {
    let result = table(Direction::Import).lookup(&code("2901.24"), &day("2026-12-28"));
    assert_eq!(result.state, State::Found);
    let ancestors: Vec<_> = result
        .ancestors
        .iter()
        .map(|e| e.node.code.as_str())
        .collect();
    assert_eq!(ancestors, ["29", "2901"]);
    assert_eq!(result.children.len(), 2);
    assert_eq!(result.entry.unwrap().node.groups, ["不飽和のもの"]);
    assert!(!result.basis.newer_than_verification);
    assert!(!result.basis.sources.is_empty());
}

#[test]
fn states_are_kept_apart() {
    let t = table(Direction::Import);
    let today = day("2026-12-28");
    assert_eq!(t.lookup(&code("2999"), &today).state, State::NotFound);
    assert_eq!(t.lookup(&code("3004"), &today).state, State::OutOfScope);
    for outside in ["2026-12-02", "2028-01-01"] {
        let r = t.lookup(&code("2914"), &day(outside));
        assert_eq!(r.state, State::OutsideSourcePeriod, "{outside}");
        assert!(r.entry.is_none());
        assert!(
            t.search("acetone", &day(outside), 5)
                .unwrap()
                .matches
                .is_empty()
        );
    }
    let later = t.lookup(&code("2914"), &day("2027-06-01"));
    assert_eq!(later.state, State::Found);
    assert!(later.basis.newer_than_verification);
}

#[test]
fn search_in_both_languages_ignores_width_case_and_synonym_position() {
    let t = table(Direction::Import);
    let today = day("2026-12-28");
    let first = |q: &str| {
        let r = t.search(q, &today, 3).unwrap();
        (r.matches[0].kind, r.matches[0].entry.node.code.to_string())
    };
    assert_eq!(first("アセトン"), (MatchKind::Exact, "291411".into()));
    assert_eq!(first("ACETONE"), (MatchKind::Exact, "291411".into()));
    assert_eq!(first("塩酸"), (MatchKind::Exact, "280610".into()));
    assert_eq!(
        first("メチルアルコール"),
        (MatchKind::Exact, "290511".into())
    );
    assert_eq!(first("イソプレン"), (MatchKind::Exact, "290124020".into()));
    assert_eq!(
        t.search("存在しない物質", &today, 3).unwrap().state,
        State::NotFound
    );
    assert!(t.search(" - ", &today, 3).is_err());
    let many = t.search("その他", &today, 2).unwrap();
    assert!(many.total > many.matches.len());
    assert_eq!(many.matches.len(), 2);
}

#[test]
fn invalid_datasets_are_rejected() {
    let bad = |edit: fn(&mut chemilva_hs::Dataset)| {
        let mut d = table(Direction::Export).dataset().clone();
        edit(&mut d);
        assert!(Table::new(d).is_err());
    };
    bad(|d| d.schema_version = 2);
    bad(|d| d.sources.clear());
    bad(|d| d.sources[0].sha256 = "00".into());
    bad(|d| d.nodes.push(d.nodes[1].clone()));
    bad(|d| {
        d.nodes.remove(0);
    });
}
