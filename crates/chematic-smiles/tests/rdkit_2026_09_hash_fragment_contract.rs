//! RDKit 2026.09 changes to `MolHash(HetAtomTautomerv2)` and
//! `MolFragmentToSmiles`. Expected strings: RDKit 2026.09.3.

use chematic_smiles::{
    RdkitHashFunction, RdkitSmilesParams, parse, rdkit_fragment_smiles, rdkit_mol_hash,
};

fn hash(smiles: &str) -> String {
    let m = parse(smiles).unwrap_or_else(|e| panic!("{smiles}: {e:?}"));
    rdkit_mol_hash(&m, RdkitHashFunction::HetAtomTautomerv2, false).unwrap()
}

#[test]
fn tautomer_v2_does_not_reach_chain_stereocentres() {
    // `shouldSkipChiralNeighbor` and the start-bond pass keep the chain
    // stereocentre next to the amide.
    assert_eq!(
        hash("CC[C@H](NC(=O)[C@H](C)N)C(=O)C(=O)O"),
        "[CH3]-[CH2]-[C](-[N]:[C](:[O])-[C@H](-[CH3])-[NH2]):[C](:[O])-[C](:[O]):[O]_3_0"
    );
    // A ring SP3 atom with annotated chirality is kept as well.
    assert_eq!(
        hash("O=C1CC[C@@H](N2C(=O)c3ccccc3C2=O)C(=O)N1"),
        "[O]:[C]1:[N]:[C](:[O])-[C@H](-[N]2:[C](:[O]):[C]3:[C]:[C]:[C]:[C]:[C]:3:[C]:2:[O])-[CH2]-[CH2]-1_5_0"
    );
}

#[test]
fn tautomer_v2_keeps_aryl_vinyl_double_bond_stereo() {
    assert_eq!(
        hash("c1ccccc1/C=C/c1ncccc1"),
        "[C]1:[C]:[C]:[C](/[CH]=[CH]/[c]2:[cH]:[cH]:[cH]:[cH]:[cH]:2):[N]:[C]:1_4_0"
    );
    assert_eq!(
        hash("COc1cc2nc(N3CCN(C(=O)/C=C/c4ccc(NC(=O)CBr)cc4)CC3)nc(N)c2cc1OC"),
        "[CH3]-[O]:[C]1:[C]:[C]2:[N]:[C](:[N]3-[CH2]-[CH2]-[N](-[C](=[O])/[CH]=[CH]/[C]4:[C]:[C]:[C](:[N]:[C](:[O])-[CH2]-[Br]):[C]:[C]:4)-[CH2]-[CH2]-3):[N]:[C](:[N]):[C]:2:[C]:[C]:1:[O]-[CH3]_9_0"
    );
}

#[test]
fn fragment_double_bond_stereo_follows_in_play_neighbours() {
    let p = RdkitSmilesParams::default();
    let frag = |smiles: &str, atoms: &[usize]| {
        rdkit_fragment_smiles(&parse(smiles).unwrap(), atoms, None, &p).unwrap()
    };
    // Stereo atom outside, another in-play neighbour: kept, flipped.
    assert_eq!(frag("F/C=C(/Cl)Br", &[0, 1, 2, 4]), "F/C=C\\Br");
    assert_eq!(frag("C/C=C(/C)CC", &[0, 1, 2, 4, 5]), "C/C=C\\CC");
    // No in-play replacement: the stereo is dropped.
    assert_eq!(frag("F/C=C(/Cl)Br", &[1, 2, 3, 4]), "C=C(Cl)Br");
    assert_eq!(frag("C/C=C/C", &[0, 1, 2]), "C=CC");
    assert_eq!(frag("C1=C\\CCCCCCCC/1", &[0, 1, 2, 3, 4]), "C=CCCC");
    // A neighbouring stereo bond whose far end is outside the fragment no
    // longer stops the writer (RDKit 2026.09 canonicalizes only traversed
    // stereo bonds).
    assert_eq!(
        frag(
            "CC(=C\\c1ccccc1)/C=C1/SC(=S)N(CC(=O)O)C1=O",
            &[0, 1, 2, 3, 4, 5, 6, 7, 8, 9]
        ),
        "C/C(C)=C/c1ccccc1"
    );
    // Both stereo atoms in play: unchanged.
    assert_eq!(frag("F/C=C(/Cl)Br", &[0, 1, 2, 3]), "F/C=C/Cl");
    assert_eq!(frag("C/C=C/C", &[0, 1, 2, 3]), "C/C=C/C");
}
