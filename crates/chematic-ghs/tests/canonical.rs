use chematic_ghs::{ClassificationState, Comparison, canonical, compare, endpoint_key};

#[test]
fn endpoint_names_share_a_key_across_languages_and_notation() {
    for name in [
        "引火性液体",
        "Flammable liquids",
        "flammable  liquid",
        "易燃液体",
        "인화성 액체",
    ] {
        assert_eq!(endpoint_key(name), Some("flammable_liquid"), "{name}");
    }
    assert_eq!(
        endpoint_key("特定標的臓器毒性(単回暴露)"),
        endpoint_key("STOT SE")
    );
    assert_eq!(
        endpoint_key("水生環境有害性　短期（急性）"),
        Some("aquatic_acute")
    );
    assert_eq!(endpoint_key("Synthetic QA endpoint"), None);
}

#[test]
fn equivalent_notation_is_not_a_difference() {
    for (a, b) in [
        ("区分2", "Category 2"),
        ("区分２", "区分2"),
        ("类别1A", "Cat. 1A"),
        ("구분 3", "Category 3"),
        ("区分1、区分3", "区分3, 区分1"),
        ("区分に該当しない", "Not classified"),
        ("区分外", "区分に該当しない"),
        ("分類できない", "Classification not possible"),
        ("タイプB", "Type B"),
        ("等級1.1", "Division 1.1"),
    ] {
        assert_eq!(compare(a, b), Comparison::Equivalent, "{a} / {b}");
    }
}

#[test]
fn differences_qualifiers_and_unreadable_wording_stay_apart() {
    assert_eq!(compare("区分2", "区分1"), Comparison::Different);
    assert_eq!(compare("区分1A", "区分1B"), Comparison::Different);
    assert_eq!(
        compare("区分に該当しない", "分類できない"),
        Comparison::Different
    );
    assert_eq!(
        compare("区分1（中枢神経系、肝臓）", "区分1（呼吸器）"),
        Comparison::QualifierDiffers
    );
    assert_eq!(
        compare("区分1（肝臓）", "区分1"),
        Comparison::QualifierDiffers
    );
    assert_eq!(
        compare("区分1（肝臓）", "Category 1 (liver)"),
        Comparison::Undetermined
    );
    assert_eq!(
        compare("区分2 かもしれない", "区分2"),
        Comparison::Undetermined
    );
    assert_eq!(compare("区分12", "区分1"), Comparison::Undetermined);
    assert_eq!(compare("区分1（肝臓", "区分1"), Comparison::Undetermined);
    assert_eq!(compare("独自の表記", "独自の表記"), Comparison::Equivalent);
    let read = canonical("区分1（肝臓(一部)）");
    assert_eq!(read.state, ClassificationState::Classified);
    assert_eq!(
        read.categories.iter().next().unwrap().qualifier,
        "肝臓(一部)"
    );
    assert_eq!(canonical("-").state, ClassificationState::NotProvided);
}
