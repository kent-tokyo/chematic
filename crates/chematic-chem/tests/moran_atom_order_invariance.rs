//! Deterministic autocorrelation over equivalent atom orderings.
use chematic_chem::{autocorr_2d, distance_descriptor_bundle, geary_autocorr, moran_autocorr};
use chematic_core::{AtomIdx, annotated::AnnotatedMolecule};

#[test]
fn reordered_atoms_preserve_autocorrelation_and_bundle_results() {
    for smiles in ["CC(O)C(=O)OCCCCCO", "c1ccccc1CC(O)N", "CC(O)C(=O)O.CN"] {
        let molecule = chematic_smiles::parse(smiles).unwrap();
        let expected_moran = moran_autocorr(&molecule);
        let expected_geary = geary_autocorr(&molecule);
        let expected_auto = autocorr_2d(&molecule);
        let doc = AnnotatedMolecule::new(molecule, 0);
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
            let m = permuted.molecule();
            assert_eq!(moran_autocorr(m), expected_moran, "{smiles} seed={seed}");
            assert_eq!(geary_autocorr(m), expected_geary, "{smiles} seed={seed}");
            assert_eq!(autocorr_2d(m), expected_auto, "{smiles} seed={seed}");
            let bundle = distance_descriptor_bundle(m);
            assert_eq!(bundle.moran, expected_moran, "bundle {smiles} seed={seed}");
            assert_eq!(bundle.geary, expected_geary, "bundle {smiles} seed={seed}");
            assert_eq!(
                bundle.autocorr_2d, expected_auto,
                "bundle {smiles} seed={seed}"
            );
        }
    }
}
