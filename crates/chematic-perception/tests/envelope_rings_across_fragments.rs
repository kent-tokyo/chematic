//! Envelope stripping only compares rings of one bond-connected system, so
//! joining disconnected molecules neither changes their ring lists nor makes
//! the cost grow with the other molecules (#2455).
use chematic_perception::all_ring_list;
use chematic_smiles::parse;

/// Rings as atom sets: the walk order around a ring is not part of the check.
fn sorted(atoms: impl Iterator<Item = u32>) -> Vec<u32> {
    let mut atoms: Vec<u32> = atoms.collect();
    atoms.sort_unstable();
    atoms
}

#[test]
fn joined_input_lists_each_fragment_rings() {
    // Fused, bridged and caged systems have envelope rings to strip.
    let fragments = [
        "c1ccc2ccccc2c1",
        "C1CC2CCC1CC2",
        "C12C3C4C1C1C2C3C41",
        "C1CCCC1",
    ];
    let mut expected = Vec::new();
    let mut offset = 0;
    for smiles in fragments {
        let mol = parse(smiles).unwrap();
        for ring in all_ring_list(&mol) {
            expected.push(sorted(ring.iter().map(|a| a.0 + offset)));
        }
        offset += mol.atom_count() as u32;
    }
    let joined = parse(&fragments.join(".")).unwrap();
    let mut actual: Vec<Vec<u32>> = all_ring_list(&joined)
        .iter()
        .map(|ring| sorted(ring.iter().map(|a| a.0)))
        .collect();
    expected.sort();
    actual.sort();
    assert_eq!(actual, expected);
}

#[test]
fn many_fragments_finish() {
    // Comparing across fragments took minutes at this size.
    let smiles = [vec!["C1CCCC1"; 150], vec!["c1ccccc1"; 150]]
        .concat()
        .join(".");
    let mol = parse(&smiles).unwrap();
    assert_eq!(all_ring_list(&mol).len(), 300);
}
