//! Permutation regression motivated by RDKit issue 9797.
use chematic_core::{AtomIdx, annotated::AnnotatedMolecule};
use chematic_smiles::{canonical_smiles, parse};

#[test]
fn conjugated_stereo_is_invariant_under_atom_renumbering() {
    let text = "COc1ccc(C(=O)/C=C/C2=C/C(=C/NC(C)C)C(=O)c3ccc4c(C)cc(=O)oc4c32)cc1";
    let original = parse(text).unwrap();
    let expected = canonical_smiles(&original);
    let doc = AnnotatedMolecule::new(original, 0);
    for seed in 0..100u64 {
        let mut state = seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1;
        let mut order: Vec<_> = (0..doc.molecule().atom_count() as u32)
            .map(AtomIdx)
            .collect();
        for i in (1..order.len()).rev() {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            order.swap(i, (state % (i as u64 + 1)) as usize);
        }
        let (permuted, _) = doc.renumber_atoms(&order).unwrap();
        assert_eq!(
            canonical_smiles(permuted.molecule()),
            expected,
            "seed={seed}"
        );
    }
    assert_eq!(canonical_smiles(&parse(&expected).unwrap()), expected);
}
