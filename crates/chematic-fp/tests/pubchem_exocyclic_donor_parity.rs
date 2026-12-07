//! RDKit 2026.09.3 Morgan bits for exocyclic heteroatom donor cases.
use chematic_fp::rdkit_morgan_ecfp4_bitvec;
use chematic_smiles::parse;

#[test]
fn exocyclic_heteroatoms_match_rdkit_morgan_bits() {
    let cases: &[(&str, &[usize])] = &[
        (
            "CN1C=CC=CC1=[Se]",
            &[
                136, 236, 384, 546, 823, 935, 1057, 1088, 1101, 1145, 1199, 1232, 1255, 1380, 1409,
                1750, 1873, 2013,
            ],
        ),
        (
            "CN1C2=CC=CC=C2SC1=[Se]",
            &[
                45, 162, 236, 315, 461, 564, 675, 725, 823, 885, 915, 935, 1057, 1088, 1145, 1199,
                1285, 1380, 1441, 1735, 1750, 1873, 2032,
            ],
        ),
        (
            "CN1C=CC=CC1=[Te]",
            &[
                117, 136, 384, 765, 935, 1057, 1079, 1088, 1101, 1145, 1199, 1380, 1409, 1721,
                1750, 1819, 1837, 1873,
            ],
        ),
        (
            "CN1C=CC=CC1=S",
            &[
                97, 136, 172, 384, 935, 1057, 1088, 1101, 1145, 1199, 1380, 1409, 1418, 1614, 1717,
                1750, 1873, 2042,
            ],
        ),
        (
            "CN1C=CC=CC1=O",
            &[
                136, 314, 384, 650, 717, 935, 1057, 1088, 1101, 1141, 1145, 1199, 1380, 1409, 1427,
                1677, 1750, 1873,
            ],
        ),
    ];
    for &(smiles, expected) in cases {
        let molecule = parse(smiles).unwrap();
        let fp = rdkit_morgan_ecfp4_bitvec(&molecule).unwrap();
        let actual: Vec<_> = (0..2048).filter(|&bit| fp.get(bit)).collect();
        assert_eq!(actual, expected, "{smiles}");
    }
}
