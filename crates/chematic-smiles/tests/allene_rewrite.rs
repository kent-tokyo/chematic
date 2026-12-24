//! Rewriting an allene or cumulene must keep its configuration, and a mark
//! that distinguishes nothing must not give one molecule two canonical forms.

use chematic_smiles::{canonical_smiles, parse, random_smiles};

fn assert_stable(input: &str) -> String {
    let molecule = parse(input).unwrap();
    let expected = canonical_smiles(&molecule);
    for seed in 0..40 {
        let writing = random_smiles(&molecule, seed);
        let reread = canonical_smiles(&parse(&writing).unwrap());
        assert_eq!(reread, expected, "{input} written as {writing}");
    }
    expected
}

/// Both configurations survive rewriting and stay distinct.
fn assert_both_configurations(template: &str) {
    let first = assert_stable(&template.replace('?', "@"));
    let second = assert_stable(&template.replace('?', "@@"));
    assert_ne!(first, second, "{template}");
}

#[test]
fn simple_allenes_keep_their_configuration() {
    for template in [
        "CC=[C?]=CC",
        "FC=[C?]=CF",
        "CC=[C?]=CCl",
        "OC=[C?]=CC(=O)O",
        "[2H]C=[C?]=CF",
        "c1ccccc1C=[C?]=CC#N",
    ] {
        assert_both_configurations(template);
    }
}

#[test]
fn substituted_allenes_keep_their_configuration() {
    for template in [
        "FC(C)=[C?]=C(Br)CC",
        "FC(Cl)=[C?]=C(Br)I",
        "FC(C(=O)O)=[C?]=C(Br)c1ccccc1",
        "CC(CC)=[C?]=C(O)C1CC1",
        "FC([C@H](F)Cl)=[C?]=C(Br)C",
        "FC(/C=C/F)=[C?]=C(Br)/C=C\\F",
        "CC=[C?]=C1CC[C@H](F)CC1",
        "C1C=[C?]=CCCCC1",
    ] {
        assert_both_configurations(template);
    }
}

#[test]
fn long_cumulenes_keep_their_configuration() {
    for template in [
        "CC=C=[C?]=C=CC",
        "FC=C=[C?]=C=CF",
        "CC=C=[C?]=C=CCl",
        "OC=C=[C?]=C=CC(=O)O",
        "[2H]C=C=[C?]=C=CF",
        "c1ccccc1C=C=[C?]=C=CC#N",
        "FC(C)=C=[C?]=C=C(Br)CC",
        "FC(Cl)=C=[C?]=C=C(Br)I",
    ] {
        assert_both_configurations(template);
    }
}

#[test]
fn a_mark_between_identical_ligands_is_dropped() {
    for template in [
        "FC(F)=[C?]=C(Br)C",
        "CC=[C?]=C(C)C",
        "CC=[C?]=C1CC(C)C1",
        "CC=C=[C?]=C=C(F)F",
    ] {
        let first = assert_stable(&template.replace('?', "@"));
        let second = assert_stable(&template.replace('?', "@@"));
        assert_eq!(first, second, "{template}");
        assert!(!first.contains("@AL"), "{template} wrote {first}");
    }
}

/// Known limitation: two axes joined through one ring have the same relative
/// configuration when both marks are inverted, which canonicalization does not
/// see yet, so this molecule of the CIP Validation Suite has two spellings.
#[test]
#[ignore = "two coupled allene axes are not canonicalized together"]
fn two_coupled_axes_have_one_spelling() {
    assert_stable("CC=[C@]=C1CCC(CC1)=[C@]=CC");
}
