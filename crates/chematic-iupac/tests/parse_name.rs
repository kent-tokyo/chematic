//! `parse_name`: names read to the expected structure, everything else is
//! refused (#2458).

use chematic_iupac::{NameErrorKind, name, parse_name};
use chematic_smiles::{canonical_smiles, parse};

fn canonical(smiles: &str) -> String {
    canonical_smiles(&parse(smiles).unwrap())
}

#[test]
fn names_read_to_the_expected_structure() {
    let cases = [
        ("methane", "C"),
        ("Icosane", "CCCCCCCCCCCCCCCCCCCC"),
        ("tetradecane", "CCCCCCCCCCCCCC"),
        ("2-methylpropane", "CC(C)C"),
        ("2,2,4-trimethylpentane", "CC(C)CC(C)(C)C"),
        ("3-ethyl-2-methylhexane", "CC(C)C(CC)CCC"),
        ("4-(propan-2-yl)heptane", "CCCC(C(C)C)CCC"),
        ("4-propan-2-ylheptane", "CCCC(C(C)C)CCC"),
        ("4-isopropylheptane", "CCCC(C(C)C)CCC"),
        ("5-tert-butylnonane", "CCCCC(C(C)(C)C)CCCC"),
        ("5-sec-butylnonane", "CCCCC(C(C)CC)CCCC"),
        ("5-isobutylnonane", "CCCCC(CC(C)C)CCCC"),
        ("5-neopentylnonane", "CCCCC(CC(C)(C)C)CCCC"),
        ("5,5-bis(2-methylpropyl)nonane", "CCCCC(CC(C)C)(CC(C)C)CCCC"),
        ("5-[2-(chloromethyl)butyl]nonane", "CCCCC(CC(CCl)CC)CCCC"),
        ("cyclohexane", "C1CCCCC1"),
        ("methylcyclohexane", "CC1CCCCC1"),
        ("1,3-dimethylcyclopentane", "CC1CCC(C)C1"),
        ("cyclopropylcyclohexane", "C1CC1C1CCCCC1"),
        ("ethene", "C=C"),
        ("propyne", "CC#C"),
        ("but-2-ene", "CC=CC"),
        ("2-butene", "CC=CC"),
        ("buta-1,3-diene", "C=CC=C"),
        ("1,3-butadiene", "C=CC=C"),
        ("propa-1,2-diene", "C=C=C"),
        ("hex-1-en-4-yne", "C=CCC#CC"),
        ("cyclohexene", "C1=CCCCC1"),
        ("3-methylcyclohexene", "CC1C=CCCC1"),
        ("2-methylbut-2-ene", "CC(C)=CC"),
        ("prop-2-en-1-ylcyclohexane", "C=CCC1CCCCC1"),
        ("chloromethane", "CCl"),
        ("trichloromethane", "ClC(Cl)Cl"),
        ("chloroethane", "CCCl"),
        ("1,1,1,2,2,2-hexachloroethane", "ClC(Cl)(Cl)C(Cl)(Cl)Cl"),
        ("bromocyclohexane", "BrC1CCCCC1"),
        ("1-fluoro-2-iodoethane", "FCCI"),
        ("2-nitropropane", "CC([N+](=O)[O-])C"),
        ("2-(trifluoromethyl)butane", "CCC(C)C(F)(F)F"),
        ("methanol", "CO"),
        ("ethanol", "CCO"),
        ("2-aminoethanol", "NCCO"),
        ("propan-2-ol", "CC(O)C"),
        ("2-propanol", "CC(O)C"),
        ("2-methylpropan-2-ol", "CC(C)(C)O"),
        ("ethane-1,2-diol", "OCCO"),
        ("1,2-ethanediol", "OCCO"),
        ("cyclohexanol", "OC1CCCCC1"),
        ("2-methylcyclohexanol", "CC1CCCCC1O"),
        ("but-3-en-1-ol", "C=CCCO"),
        ("but-2-yne-1,4-diol", "OCC#CCO"),
        ("ethanethiol", "CCS"),
        ("propane-1,3-dithiol", "SCCCS"),
        ("methanamine", "CN"),
        ("propan-2-amine", "CC(N)C"),
        ("hexane-1,6-diamine", "NCCCCCCN"),
        ("cyclopentanamine", "NC1CCCC1"),
        ("ethanal", "CC=O"),
        ("propanedial", "O=CCC=O"),
        ("propanone", "CC(=O)C"),
        ("butanone", "CCC(C)=O"),
        ("pentane-2,4-dione", "CC(=O)CC(C)=O"),
        ("cyclohexanone", "O=C1CCCCC1"),
        ("4-oxopentanal", "CC(=O)CCC=O"),
        ("ethanoic acid", "CC(=O)O"),
        ("chloroethanoic acid", "OC(=O)CCl"),
        ("butanedioic acid", "OC(=O)CCC(=O)O"),
        ("2-hydroxypropanoic acid", "CC(O)C(=O)O"),
        ("cyclohexanecarboxylic acid", "OC(=O)C1CCCCC1"),
        ("ethane-1,2-dicarboxylic acid", "OC(=O)CCC(=O)O"),
        ("cyclopentanecarbaldehyde", "O=CC1CCCC1"),
        ("cyclohexanecarbonitrile", "N#CC1CCCCC1"),
        ("ethanenitrile", "CC#N"),
        ("butanedinitrile", "N#CCCC#N"),
        ("3-cyanopropanoic acid", "N#CCCC(=O)O"),
        ("  pentane  ", "CCCCC"),
    ];
    for (input, smiles) in cases {
        let mol = parse_name(input).unwrap_or_else(|e| panic!("{input}: {e}"));
        assert_eq!(canonical_smiles(&mol), canonical(smiles), "{input}");
    }
}

#[test]
fn unreadable_names_are_refused_with_a_reason() {
    use NameErrorKind::{Ambiguous, Empty, Locant, TooLarge, Unsupported, Valence};
    let cases = [
        ("", Empty),
        ("   ", Empty),
        ("benzene", Unsupported),
        ("glucose", Unsupported),
        ("methanol and water", Unsupported),
        ("(2R)-butan-2-ol", Locant),
        ("propaneol", Unsupported),
        ("ethandiol", Unsupported),
        ("cyclomethane", Unsupported),
        ("cyclohexanoic acid", Unsupported),
        ("bis(chloro", Unsupported),
        ("dimethyl", Unsupported),
        ("é", Unsupported),
        ("propanol", Ambiguous),
        ("chloropropane", Ambiguous),
        ("chloroethanol", Ambiguous),
        ("hexene", Ambiguous),
        ("pentanone", Ambiguous),
        ("dimethylcyclohexane", Ambiguous),
        ("methylcyclohexene", Ambiguous),
        ("butanediol", Locant),
        ("5-methylbutane", Locant),
        ("0-methylbutane", Locant),
        ("2,3-methylbutane", Locant),
        ("2-dimethylbutane", Locant),
        ("2,butane", Locant),
        ("but-4-ene", Locant),
        ("but-1,1-diene", Locant),
        ("2-ethanoic acid", Locant),
        ("2-pentane", Locant),
        ("butan-2-al", Locant),
        ("propan-4-yl-cyclohexane", Locant),
        ("1000-methylbutane", Locant),
        ("2,2,2-trimethylbutane", Valence),
        ("1,1,1,1,1-pentachloroethane", Valence),
    ];
    for (input, kind) in cases {
        let error = match parse_name(input) {
            Ok(mol) => panic!("{input} read as {}", canonical_smiles(&mol)),
            Err(error) => error,
        };
        assert!(error.span.end <= input.len(), "{input}: {error}");
        assert!(!error.to_string().is_empty());
        assert_eq!(error.kind, kind, "{input}: {error}");
    }
    let long = "methyl".repeat(400);
    assert_eq!(parse_name(&long).err().map(|e| e.kind), Some(TooLarge));
    let deep = format!("{}methyl{}butane", "(".repeat(40), ")".repeat(40));
    assert_eq!(parse_name(&deep).err().map(|e| e.kind), Some(TooLarge));
    let many = format!("{}icosane", "decaicosyl".repeat(20));
    assert!(parse_name(&many).is_err());
}

/// Every name the generator gives an acyclic or cycloalkane sweep is either
/// read back to the same structure or refused.
#[test]
fn generated_names_round_trip() {
    let parents = [
        "C{}",
        "CC{}",
        "CCC{}",
        "CC({})C",
        "CCCC{}",
        "CCC({})CC",
        "{}CC{}",
        "{}CCCC{}",
        "C1CCCCC1{}",
        "C1CC({})CCC1{}",
    ];
    let substituents = [
        "", "C", "CC", "C(C)C", "C(C)(C)C", "F", "Cl", "Br", "O", "N", "=O", "C(=O)O", "C#N", "S",
        "C=C", "C=O",
    ];
    let (mut read, mut names) = (0, 0);
    for parent in parents {
        for substituent in substituents {
            let smiles = parent.replace("{}", substituent);
            let smiles = smiles.replace("()", "");
            let Ok(mol) = parse(&smiles) else { continue };
            let Ok(generated) = name(&mol) else { continue };
            names += 1;
            let Ok(back) = parse_name(&generated) else {
                continue;
            };
            read += 1;
            assert_eq!(
                canonical_smiles(&back),
                canonical_smiles(&mol),
                "{smiles}: {generated}"
            );
        }
    }
    println!("read {read} of {names} names");
    assert!(read * 10 >= names * 8, "read {read} of {names} names");
}

/// Random strings of name pieces never panic, and what they read is a molecule.
#[test]
fn shuffled_name_pieces_never_panic() {
    const PIECES: &[&str] = &[
        "1",
        "2",
        "3",
        "7",
        ",",
        "-",
        "(",
        ")",
        "[",
        "]",
        "di",
        "tri",
        "bis",
        "cyclo",
        "meth",
        "eth",
        "prop",
        "but",
        "hex",
        "icos",
        "yl",
        "an",
        "ane",
        "en",
        "ene",
        "yn",
        "a",
        "ol",
        "al",
        "one",
        "amine",
        "oic acid",
        "nitrile",
        "thiol",
        "carboxylic acid",
        "chloro",
        "nitro",
        "oxo",
        "cyano",
        "iso",
        "tert-butyl",
        "neopentyl",
        " ",
    ];
    let mut state = 0x2458_u64;
    let mut next = |n: usize| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) as usize % n
    };
    for _ in 0..60_000 {
        let name: String = (0..1 + next(10))
            .map(|_| PIECES[next(PIECES.len())])
            .collect();
        match parse_name(&name) {
            Ok(mol) => assert!(mol.atom_count() > 0, "{name}"),
            Err(error) => assert!(error.span.end <= name.len(), "{name}: {error}"),
        }
    }
}
