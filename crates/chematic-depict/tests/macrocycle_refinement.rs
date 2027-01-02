use chematic_depict::compute_layout;

/// Drawing defects: non-bonded atoms under half a bond apart, crossing bonds,
/// and bonds more than 25 % off the median length.
fn defects(smiles: &str) -> usize {
    let mol = chematic_smiles::parse(smiles).unwrap();
    let at = compute_layout(&mol).coords;
    let bonds: Vec<(usize, usize)> = mol
        .bonds()
        .map(|(_, b)| (b.atom1.0 as usize, b.atom2.0 as usize))
        .collect();
    let mut lengths: Vec<f64> = bonds.iter().map(|&(a, b)| at[a].dist(&at[b])).collect();
    lengths.sort_by(f64::total_cmp);
    let unit = lengths[lengths.len() / 2];
    let side = |a: usize, b: usize, p: usize| {
        (at[b].x - at[a].x) * (at[p].y - at[a].y) - (at[b].y - at[a].y) * (at[p].x - at[a].x)
    };
    let mut count = lengths
        .iter()
        .filter(|&&l| !(0.75 * unit..=1.25 * unit).contains(&l))
        .count();
    for i in 0..at.len() {
        count += (i + 1..at.len())
            .filter(|&j| at[i].dist(&at[j]) < 0.5 * unit)
            .filter(|&j| !bonds.contains(&(i, j)) && !bonds.contains(&(j, i)))
            .count();
    }
    for (k, &(a, b)) in bonds.iter().enumerate() {
        count += bonds[k + 1..]
            .iter()
            .filter(|&&(c, d)| a != c && a != d && b != c && b != d)
            .filter(|&&(c, d)| side(a, b, c) * side(a, b, d) < 0.0)
            .filter(|&&(c, d)| side(c, d, a) * side(c, d, b) < 0.0)
            .count();
    }
    count
}

#[test]
fn a_bridged_macrocycle_is_drawn_with_fewer_defects() {
    // A macrocyclic trichothecene; the ring polygons alone leave 4 defects.
    let smiles = "CC1CCOC(=O)/C=C/C=C\\C(=O)O[C@@H]2C[C@H]3O[C@@H]4C[C@@H](C)C(=O)C\
                  [C@]4(COC(=O)C1O)[C@]2(C)C31CO1";
    assert!(defects(smiles) <= 2, "{}", defects(smiles));
}
