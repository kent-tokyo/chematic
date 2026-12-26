//! Fingerprints must not depend on the order the atoms are written in.
use chematic_smiles::parse;

use crate::{EcfpConfig, ecfp, erg_vec, layered_fp};

/// The same molecule written from two different atoms.
const PAIRS: [(&str, &str); 4] = [
    (
        "COC(=O)c1ccc(/C=N/[C@@H](CP(c2ccccc2)c2ccccc2)C(C)C)cc1",
        "c1(C(=O)OC)ccc(/C=N/[C@H](C(C)C)CP(c2ccccc2)c2ccccc2)cc1",
    ),
    (
        "C[C@@H](c1ccco1)N1NC(=O)[C@@H]2[C@H]3CC[C@@H](C3)[C@@H]21",
        "c1ccoc1[C@@H](N1NC(=O)[C@H]2[C@@H]1[C@@H]1C[C@@H]2CC1)C",
    ),
    (
        "O=C(O)c1ccc2c(=O)c3c(Cl)cccc3oc2c1",
        "c1(Cl)c2c(oc3cc(C(O)=O)ccc3c2=O)ccc1",
    ),
    (
        "CN1CCC(c2ccc(Nc3ncc(C(F)(F)F)c(Nc4ccc(Cl)c(NS(=O)(=O)C(C)(C)C)c4)n3)cc2F)CC1",
        "c1(Nc2nc(Nc3ccc(Cl)c(NS(=O)(C(C)(C)C)=O)c3)c(C(F)(F)F)cn2)cc(F)c(C2CCN(C)CC2)cc1",
    ),
];

#[test]
fn layered_chiral_ecfp_and_erg_ignore_the_atom_order() {
    let chiral = EcfpConfig {
        use_chirality: true,
        ..EcfpConfig::default()
    };
    for (a, b) in PAIRS {
        let x = parse(a).unwrap();
        let y = parse(b).unwrap();
        assert_eq!(layered_fp(&x), layered_fp(&y), "layered {a}");
        assert_eq!(ecfp(&x, &chiral), ecfp(&y, &chiral), "chiral ecfp {a}");
        for (p, q) in erg_vec(&x).iter().zip(erg_vec(&y).iter()) {
            assert!((p - q).abs() < 1e-9, "erg {a}");
        }
    }
}

#[test]
fn chiral_ecfp_tells_diastereomers_apart() {
    let chiral = EcfpConfig {
        use_chirality: true,
        ..EcfpConfig::default()
    };
    let bits = |s: &str| ecfp(&parse(s).unwrap(), &chiral);
    let threonines = [
        "C[C@@H](O)[C@H](N)C(=O)O",
        "C[C@H](O)[C@@H](N)C(=O)O",
        "C[C@@H](O)[C@@H](N)C(=O)O",
        "C[C@H](O)[C@H](N)C(=O)O",
    ];
    for (i, a) in threonines.iter().enumerate() {
        for b in &threonines[i + 1..] {
            assert_ne!(bits(a), bits(b), "{a} vs {b}");
        }
    }
}
