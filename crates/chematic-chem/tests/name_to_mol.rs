//! `name_to_mol`: stereodescriptors in names (#2458).

use chematic_chem::name_to_mol;
use chematic_iupac::NameErrorKind;
use chematic_smiles::{canonical_smiles, parse};

#[test]
fn descriptors_give_the_expected_isomer() {
    let cases = [
        ("(2R)-butan-2-ol", "C[C@@H](O)CC"),
        ("(2S)-butan-2-ol", "C[C@H](O)CC"),
        ("(R)-butan-2-ol", "C[C@@H](O)CC"),
        ("(2S)-2-aminopropanoic acid", "C[C@H](N)C(=O)O"),
        ("(2R)-2-aminopropanoic acid", "C[C@@H](N)C(=O)O"),
        ("(E)-but-2-ene", "C/C=C/C"),
        ("(Z)-but-2-ene", "C/C=C\\C"),
        ("(2E)-but-2-ene", "C/C=C/C"),
        ("(2E,4E)-hexa-2,4-diene", "C/C=C/C=C/C"),
        ("(2E,4Z)-hexa-2,4-diene", "C/C=C/C=C\\C"),
        ("(2Z,4Z)-hexa-2,4-diene", "C/C=C\\C=C/C"),
        ("butan-2-ol", "CC(O)CC"),
        ("methyl acetate", "COC(C)=O"),
    ];
    for (name, smiles) in cases {
        let mol = name_to_mol(name).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(
            canonical_smiles(&mol),
            canonical_smiles(&parse(smiles).unwrap()),
            "{name}"
        );
    }
}

#[test]
fn every_pair_of_centres_is_read() {
    for first in ['R', 'S'] {
        for second in ['R', 'S'] {
            let name = format!("(2{first},3{second})-3-chlorobutan-2-ol");
            let mol = name_to_mol(&name).unwrap_or_else(|e| panic!("{name}: {e}"));
            let written = chematic_chem::iupac_name_stereo(&mol);
            if let Ok(written) = written {
                let back = name_to_mol(&written).unwrap_or_else(|e| panic!("{written}: {e}"));
                assert_eq!(canonical_smiles(&back), canonical_smiles(&mol), "{name}");
            }
        }
    }
}

#[test]
fn impossible_descriptors_are_refused() {
    use NameErrorKind::{Locant, TooLarge};
    let many = format!("({}1R)-butane", "1R,".repeat(20));
    let cases = [
        ("(R)-butane", Locant),
        ("(1R)-butan-2-ol", Locant),
        ("(9R)-butan-2-ol", Locant),
        ("(2E)-butane", Locant),
        ("(E)-hexa-2,4-diene", Locant),
        ("(2R)-naphthalene", Locant),
        ("(0R)-butan-2-ol", Locant),
        ("(2X)-butan-2-ol", Locant),
        (many.as_str(), TooLarge),
    ];
    for (name, kind) in cases {
        let error = match name_to_mol(name) {
            Ok(mol) => panic!("{name} read as {}", canonical_smiles(&mol)),
            Err(error) => error,
        };
        assert_eq!(error.kind, kind, "{name}: {error}");
        assert!(error.span.end <= name.len(), "{name}");
    }
}

#[test]
fn descriptors_outside_the_leading_block_are_read() {
    let read = |name| canonical_smiles(&name_to_mol(name).unwrap());
    // A racemate is a structure with the centre left open.
    assert_eq!(read("rac-butan-2-ol"), read("butan-2-ol"));
    assert_eq!(read("cis-but-2-ene"), read("(Z)-but-2-ene"));
    // (R), checked against the SMILES of that enantiomer.
    let r = chematic_smiles::parse("CC[C@@H](C)c1ccc(C(=O)O)cc1").unwrap();
    assert_eq!(
        read("4-[(2R)-butan-2-yl]benzoic acid"),
        canonical_smiles(&r)
    );
}

/// A fixed excerpt of patent names (CC0); see the file for the source.
#[test]
fn patent_names_read_to_their_structures() {
    let key = |mol: &chematic_core::Molecule| {
        canonical_smiles(&chematic_perception::apply_aromaticity(mol))
    };
    let mut count = 0;
    for line in include_str!("data/surechembl_names.tsv").lines() {
        if line.starts_with('#') {
            continue;
        }
        let (name, smiles) = line.split_once('\t').unwrap();
        let mol = name_to_mol(name).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(key(&mol), key(&parse(smiles).unwrap()), "{name}");
        count += 1;
    }
    assert!(count >= 100, "{count}");
}

#[test]
fn a_report_reads_with_warnings_what_name_to_mol_refuses() {
    let plain = chematic_chem::name_to_mol_report("ethanol").unwrap();
    assert!(plain.warnings.is_empty());
    for name in ["propanol", "sodium;sulfate"] {
        assert!(chematic_chem::name_to_mol(name).is_err(), "{name}");
        let reading = chematic_chem::name_to_mol_report(name).unwrap();
        assert!(!reading.warnings.is_empty(), "{name}");
    }
    assert!(chematic_chem::name_to_mol_report("").is_err());
    assert!(chematic_chem::name_to_mol_report("xyzzyane").is_err());
}
