use chematic_chem::scaffold_split::{ScaffoldSplitError, scaffold_split};
use chematic_smiles::parse;

#[test]
fn groups_scaffolds_and_preserves_every_input() {
    let molecules: Vec<_> = ["c1ccccc1", "Cc1ccccc1", "C1CCCCC1", "CC", "CCO"]
        .iter()
        .map(|s| parse(s).unwrap())
        .collect();
    let split = scaffold_split(&molecules, [0.6, 0.2, 0.2], 42).unwrap();
    assert_eq!(
        split,
        scaffold_split(&molecules, [0.6, 0.2, 0.2], 42).unwrap()
    );
    let partition_of = |index| {
        split
            .partitions
            .iter()
            .position(|p| p.contains(&index))
            .unwrap()
    };
    assert_eq!(partition_of(0), partition_of(1));
    assert_eq!(partition_of(3), partition_of(4));
    assert_eq!(split.scaffold_count, 3);
    let mut all: Vec<_> = split.partitions.iter().flatten().copied().collect();
    all.sort_unstable();
    assert_eq!(all, vec![0, 1, 2, 3, 4]);
}

#[test]
fn zero_fraction_and_invalid_options() {
    let mol = parse("c1ccccc1").unwrap();
    let split = scaffold_split(&[mol], [1.0, 0.0, 0.0], 0).unwrap();
    assert_eq!(split.partitions, [vec![0], vec![], vec![]]);
    assert_eq!(
        scaffold_split(&[], [f64::NAN, 0.0, 1.0], 0),
        Err(ScaffoldSplitError::InvalidFractions)
    );
    assert_eq!(
        scaffold_split(&[], [0.5, 0.5, 0.5], 0),
        Err(ScaffoldSplitError::InvalidFractions)
    );
}
