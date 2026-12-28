//! A MOL file records a sulfur lone pair as the last entry of the neighbour
//! order. Writing that centre as the first atom must not mirror it.

use chematic_core::{Chirality, Molecule, MoleculeBuilder, STEREO_H_SENTINEL};
use chematic_smiles::{canonical_smiles, parse, write};

/// The same molecule with the lone pair recorded as the MOL readers do.
fn with_lone_pair_recorded(mol: &Molecule) -> Molecule {
    let mut out = MoleculeBuilder::from_molecule(mol);
    let mut centres = 0;
    for (idx, atom) in mol.atoms() {
        if atom.chirality == Chirality::None || mol.degree(idx) != 3 || atom.charge != 0 {
            continue;
        }
        let mut order = mol.stereo_neighbor_order(idx).unwrap().to_vec();
        order.push(STEREO_H_SENTINEL);
        out.set_stereo_neighbor_order(idx, order);
        centres += 1;
    }
    assert_eq!(centres, 1);
    out.build()
}

#[test]
fn recorded_lone_pair_does_not_change_the_written_configuration() {
    let mut written_first = 0;
    for smiles in [
        "CCCC#CCO[S@@](=O)c1ccccc1",
        "CCCC#CCO[S@](=O)c1ccccc1",
        "CC(C)[Se@@](=O)c1ccccc1",
        "CC(C)[Se@](=O)c1ccccc1",
        "C[S@](=O)c1ccccc1",
        "[S@](=O)(C)OC",
        "O=[S@@]1CCC(C)O1",
    ] {
        let plain = parse(smiles).unwrap();
        let recorded = with_lone_pair_recorded(&plain);
        let out = canonical_smiles(&recorded);
        assert_eq!(out, canonical_smiles(&plain), "{smiles}");
        let as_given = write(&recorded);
        written_first += usize::from(as_given.starts_with("[S@"));
        assert_eq!(
            canonical_smiles(&parse(&as_given).unwrap()),
            canonical_smiles(&plain),
            "{smiles}"
        );
    }
    assert!(written_first > 0, "no case writes the centre first");
}

/// Open Babel, CDK and Indigo read a leading `[S@](=O)(C)CC` as the mirror
/// image of what RDKit and chematic read, so canonical SMILES avoids it.
#[test]
fn canonical_smiles_does_not_start_at_a_lone_pair_centre() {
    let leads = |out: &str| {
        out.split('.')
            .any(|part| part.starts_with('[') && part.split(']').next().unwrap().contains('@'))
    };
    for (spellings, mirror) in [
        (
            [
                "C[S@](=O)c1ccccc1",
                "[S@@](C)(c1ccccc1)=O",
                "O=[S@@](C)c1ccccc1",
            ],
            "C[S@@](=O)c1ccccc1",
        ),
        (
            ["N#C[S@](=O)C", "[S@@](C#N)(C)=O", "C[S@@](=O)C#N"],
            "N#C[S@@](=O)C",
        ),
        (
            ["C[P@](CC)CCC", "[P@@](C)(CCC)CC", "CC[P@@](C)CCC"],
            "C[P@@](CC)CCC",
        ),
        (
            // Two fragments, each with its own start.
            [
                "C[S@](=O)c1ccccc1.N#C[S@](=O)C",
                "[S@@](C#N)(C)=O.C[S@](=O)c1ccccc1",
                "N#C[S@](=O)C.[S@@](C)(c1ccccc1)=O",
            ],
            "C[S@@](=O)c1ccccc1.N#C[S@](=O)C",
        ),
    ] {
        let expected = canonical_smiles(&parse(spellings[0]).unwrap());
        assert!(!leads(&expected), "{expected}");
        for spelling in spellings {
            let out = canonical_smiles(&parse(spelling).unwrap());
            assert_eq!(out, expected, "{spelling}");
        }
        assert_eq!(canonical_smiles(&parse(&expected).unwrap()), expected);
        assert_ne!(canonical_smiles(&parse(mirror).unwrap()), expected);
    }
}

#[test]
fn recorded_lone_pair_in_a_ring_keeps_its_configuration() {
    // RDKit reads the tag of a lone-pair centre with one ring closure
    // inverted; the writers must do the same for every such centre, not only
    // for a charged sulfoxide.
    for smiles in [
        "C[C@H]1CCO[S@+]1[O-]",
        "C[C@H]1CN[S@+]1[O-]",
        "C[C@H]1CC[S@+](C)O1",
        "C[C@H]1CC[Se@+]1[O-]",
        "C[C@H]1CO[S@+]([O-])O1",
        "C[C@H]1CC[S@+]([O-])S1",
        "C[C@H]1CC[S@+](C)C1",
        "C[C@H]1CCO[S@@+]1[O-]",
        "C[C@H]1CC[Se@@+]1[O-]",
    ] {
        let plain = parse(smiles).unwrap();
        let mut out = MoleculeBuilder::from_molecule(&plain);
        let mut mirrored = Vec::new();
        for (idx, atom) in plain.atoms() {
            if atom.charge != 1 || atom.chirality == Chirality::None {
                continue;
            }
            let mut order = plain.stereo_neighbor_order(idx).unwrap().to_vec();
            if !order.contains(&STEREO_H_SENTINEL) {
                order.push(STEREO_H_SENTINEL);
                out.set_stereo_neighbor_order(idx, order);
                // A MOL reader records the geometry, not the SMILES tag.
                if plain.smiles_ring_closure_count(idx) == 1 {
                    let chirality = match atom.chirality {
                        Chirality::Clockwise => Chirality::CounterClockwise,
                        _ => Chirality::Clockwise,
                    };
                    mirrored.push((idx, chirality));
                }
            }
        }
        let mut recorded = out.build();
        for (idx, chirality) in mirrored {
            recorded.set_chirality(idx, chirality);
        }
        let expected = canonical_smiles(&plain);
        assert_eq!(canonical_smiles(&recorded), expected, "{smiles}");
        assert_eq!(
            canonical_smiles(&parse(&write(&recorded)).unwrap()),
            expected,
            "{smiles}"
        );
    }
}
