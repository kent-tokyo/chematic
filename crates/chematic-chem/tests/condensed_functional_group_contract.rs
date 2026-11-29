//! Condensed formulas expand the amide, nitro, amine and phosphine group
//! abbreviations into their bonded structures.

use chematic_chem::parse_condensed;

fn heavy_atoms(input: &str) -> usize {
    let mol = parse_condensed(input).unwrap_or_else(|e| panic!("{input}: {e}"));
    mol.atoms()
        .filter(|(_, a)| a.element.atomic_number() != 1)
        .count()
}

#[test]
fn group_abbreviations_expand_to_their_heavy_atoms() {
    for (input, expected) in [
        ("CH3NHCOCH3", 5),
        ("CH3COHNCH3", 5),
        ("CH3NO2", 4),
        ("CH3NH2", 2),
        ("CH3PH2", 2),
    ] {
        assert_eq!(heavy_atoms(input), expected, "{input}");
    }
}
