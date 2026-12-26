//! `parse_name`: names read to the expected structure, everything else is
//! refused (#2458).

use chematic_iupac::{NameErrorKind, name, parse_name, parse_name_systematic};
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
        ("benzene", "c1ccccc1"),
        ("chlorobenzene", "Clc1ccccc1"),
        ("1,2-dichlorobenzene", "Clc1ccccc1Cl"),
        ("o-dichlorobenzene", "Clc1ccccc1Cl"),
        ("p-chlorotoluene", "Cc1ccc(Cl)cc1"),
        ("m-nitrophenol", "Oc1cccc([N+](=O)[O-])c1"),
        ("4-chlorophenol", "Oc1ccc(Cl)cc1"),
        ("benzene-1,2-diol", "Oc1ccccc1O"),
        ("aniline", "Nc1ccccc1"),
        ("N,N-dimethylaniline", "CN(C)c1ccccc1"),
        ("anisole", "COc1ccccc1"),
        ("methoxybenzene", "COc1ccccc1"),
        ("benzaldehyde", "O=Cc1ccccc1"),
        ("benzonitrile", "N#Cc1ccccc1"),
        ("benzoic acid", "OC(=O)c1ccccc1"),
        ("benzene-1,4-dicarboxylic acid", "OC(=O)c1ccc(C(O)=O)cc1"),
        ("2-(acetyloxy)benzoic acid", "CC(=O)Oc1ccccc1C(O)=O"),
        ("2-acetoxybenzoic acid", "CC(=O)Oc1ccccc1C(O)=O"),
        (
            "2-[4-(2-methylpropyl)phenyl]propanoic acid",
            "CC(C)Cc1ccc(C(C)C(O)=O)cc1",
        ),
        ("N-(4-hydroxyphenyl)acetamide", "CC(=O)Nc1ccc(O)cc1"),
        ("N,N-dimethylformamide", "CN(C)C=O"),
        ("N-methylbenzamide", "CNC(=O)c1ccccc1"),
        ("N,4-dimethylbenzamide", "CNC(=O)c1ccc(C)cc1"),
        ("N-ethylethanamine", "CCNCC"),
        ("N-ethyl-N-methylpropan-1-amine", "CCCN(C)CC"),
        ("4-(dimethylamino)benzoic acid", "CN(C)c1ccc(C(O)=O)cc1"),
        ("4-dimethylaminophenol", "CN(C)c1ccc(O)cc1"),
        ("2-(methylamino)ethanol", "CNCCO"),
        ("2-[ethyl(methyl)amino]ethanol", "CCN(C)CCO"),
        (
            "2-(4-chlorophenoxy)-2-methylpropanoic acid",
            "CC(C)(Oc1ccc(Cl)cc1)C(O)=O",
        ),
        ("4-[(propan-2-yl)oxy]benzoic acid", "CC(C)Oc1ccc(C(O)=O)cc1"),
        ("3,4-dimethoxybenzaldehyde", "COc1ccc(C=O)cc1OC"),
        ("3-benzoylpropanoic acid", "OC(=O)CCC(=O)c1ccccc1"),
        ("4-formylbenzoic acid", "OC(=O)c1ccc(C=O)cc1"),
        ("4-carbamoylbenzoic acid", "NC(=O)c1ccc(C(O)=O)cc1"),
        ("4-(methylcarbamoyl)benzoic acid", "CNC(=O)c1ccc(C(O)=O)cc1"),
        ("4-(methoxycarbonyl)benzoic acid", "COC(=O)c1ccc(C(O)=O)cc1"),
        ("4-(2-carboxyethyl)benzoic acid", "OC(=O)CCc1ccc(C(O)=O)cc1"),
        ("1-phenylpropan-1-one", "CCC(=O)c1ccccc1"),
        ("diphenylmethane", "c1ccccc1Cc1ccccc1"),
        ("benzylbenzene", "c1ccccc1Cc1ccccc1"),
        ("2-phenylethan-1-amine", "NCCc1ccccc1"),
        ("2-hydroxy-2-phenylacetic acid", "OC(C(O)=O)c1ccccc1"),
        ("chloroacetic acid", "OC(=O)CCl"),
        ("trifluoroacetic acid", "OC(=O)C(F)(F)F"),
        ("formic acid", "O=CO"),
        ("acetone", "CC(C)=O"),
        ("acetonitrile", "CC#N"),
        ("butanamide", "CCCC(N)=O"),
        ("benzenesulfonic acid", "OS(=O)(=O)c1ccccc1"),
        ("4-methylbenzenesulfonamide", "Cc1ccc(S(N)(=O)=O)cc1"),
        ("(methylsulfonyl)benzene", "CS(=O)(=O)c1ccccc1"),
        ("methylsulfanylbenzene", "CSc1ccccc1"),
        (
            "4-methanesulfonylbenzoic acid",
            "CS(=O)(=O)c1ccc(C(O)=O)cc1",
        ),
        ("urea", "NC(N)=O"),
        ("propenal", "C=CC=O"),
        ("2-cyclohexenol", "OC1C=CCCC1"),
        ("2-cyclohexen-1-ol", "OC1C=CCCC1"),
        ("bromochlorofluoromethane", "FC(Cl)Br"),
        ("butane-1,2,3,4-tetrol", "OCC(O)C(O)CO"),
        ("benzene-1,2,4,5-tetraol", "Oc1cc(O)c(O)cc1O"),
        ("methylurea", "CNC(N)=O"),
        ("methylsulfinylbenzene", "CS(=O)c1ccccc1"),
        ("4-propanoylbenzoic acid", "CCC(=O)c1ccc(C(O)=O)cc1"),
        ("(2-propyl)benzene", "CC(C)c1ccccc1"),
        ("1,3-dimethylurea", "CNC(=O)NC"),
        ("methyl acetate", "COC(C)=O"),
        ("ethyl 4-aminobenzoate", "CCOC(=O)c1ccc(N)cc1"),
        ("2-fluorophenyl acetate", "CC(=O)Oc1ccccc1F"),
        ("3-methylbutyl acetate", "CC(C)CCOC(C)=O"),
        ("propan-2-yl propanoate", "CCC(=O)OC(C)C"),
        ("dimethyl butanedioate", "COC(=O)CCC(=O)OC"),
        ("diethyl ether", "CCOCC"),
        ("diethyl sulfide", "CCSCC"),
        ("ethyl methyl sulfide", "CCSC"),
        ("formonitrile", "C#N"),
        ("pyridine", "c1ccncc1"),
        ("pyrrole", "c1cc[nH]c1"),
        ("imidazole", "c1cnc[nH]1"),
        ("furan", "c1ccoc1"),
        ("morpholine", "C1COCCN1"),
        ("naphthalene", "c1ccc2ccccc2c1"),
        ("spiro[2.3]hexane", "C1CC2(C1)CC2"),
        ("bicyclo[2.2.1]heptane", "C1CC2CCC1C2"),
        ("bicyclo[4.4.0]decane", "C1CCC2CCCCC2C1"),
        ("ethyl methyl ether", "CCOC"),
        ("sodium acetate", "CC(=O)[O-].[Na+]"),
        ("potassium benzoate", "[O-]C(=O)c1ccccc1.[K+]"),
        ("ammonium bromide", "[NH4+].[Br-]"),
        ("sodium chloride", "[Na+].[Cl-]"),
        ("methanamine hydrochloride", "CN.Cl"),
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
        ("anthracene", Unsupported),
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
        ("chlorotoluene", Ambiguous),
        ("chlorophenol", Ambiguous),
        ("(chlorophenyl)methane", Ambiguous),
        ("o-chlorobutane", Locant),
        ("o-chlorobenzene", Locant),
        ("N-methylbutane", Locant),
        ("N-methylethane-1,2-diamine", Locant),
        ("acetate", Unsupported),
        ("sodium acetic acid", Unsupported),
        ("sodium butanedioate", Unsupported),
        ("methyl acetic acid", Unsupported),
        ("methyl ethyl butanedioate", Ambiguous),
        ("methyl butanedioate", Unsupported),
        ("methyl ether", Unsupported),
        ("methylpyridine", Ambiguous),
        ("pyridin-2-one", Ambiguous),
        ("purine", Ambiguous),
        ("pyridin", Unsupported),
        ("spiro[2.3]octane", Unsupported),
        ("1,1,1,1,1-pentachloroethane", Valence),
    ];
    for (input, kind) in cases {
        let error = match parse_name_systematic(input) {
            Ok(mol) => panic!("{input} read as {}", canonical_smiles(&mol)),
            Err(error) => error,
        };
        assert!(error.span.end <= input.len(), "{input}: {error}");
        assert!(!error.to_string().is_empty());
        assert_eq!(error.kind, kind, "{input}: {error}");
    }
    let long = "methyl".repeat(400);
    assert_eq!(
        parse_name_systematic(&long).err().map(|e| e.kind),
        Some(TooLarge)
    );
    let deep = format!("{}methyl{}butane", "(".repeat(40), ")".repeat(40));
    assert_eq!(
        parse_name_systematic(&deep).err().map(|e| e.kind),
        Some(TooLarge)
    );
    let many = format!("{}icosane", "decaicosyl".repeat(20));
    assert!(parse_name_systematic(&many).is_err());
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

/// Refusals deeper in the grammar, and the size limits.
#[test]
fn rarer_refusals_and_limits() {
    use NameErrorKind::{Locant, TooLarge, Unsupported, Valence};
    let cases = [
        ("but-1,2-ene".to_string(), Locant),
        ("(trichloromethyl)methane-1,1,1,1-tetrol".into(), Valence),
        ("(1,1,1,1-tetrachloromethyl)cyclohexane".into(), Valence),
        ("propane-1,2,3-trial".into(), Locant),
        ("butanetrial".into(), Locant),
        ("4-(methyl-2-amino)phenol".into(), Unsupported),
        ("(1,2-propyl)benzene".into(), Locant),
        ("2-phenol".into(), Locant),
        ("propan-1,2-ylbenzene".into(), Locant),
        ("(ethanol)methane".into(), Unsupported),
        ("spiro[1]propane".into(), Unsupported),
        ("glucose hydrochloride".into(), Unsupported),
        ("sodium methyl acetate".into(), Unsupported),
        (format!("{}butane", "methyl".repeat(120)), TooLarge),
        (format!("{}methane", "1,".repeat(120)), TooLarge),
        (format!("meth{}benzene", "oxy".repeat(40)), TooLarge),
        (
            "1,2,3,4,5,6,7,8,9,10-decaicosyl-11,12,13,14,15,16,17,18,19,20-decaicosyl-\
             2,3,4,5,6,7,8,9,10,11-decaicosylicosane"
                .into(),
            TooLarge,
        ),
    ];
    for (name, kind) in cases {
        let error = parse_name_systematic(&name)
            .err()
            .unwrap_or_else(|| panic!("{name}"));
        assert_eq!(error.kind, kind, "{name}: {error}");
        assert!(!error.to_string().is_empty());
    }
}

/// Spellings that are used for more than one compound.
#[test]
fn names_with_two_readings_are_refused() {
    for name in [
        "2,2-dimethylaminopropanoic acid",
        "3-amino-2-aminomethyl-2-methylpropanoic acid",
        "aminomethylmethanol",
        "O-phenylphenol",
        "dimethylacetamide",
        "(2-chloroethyl)formamide",
        "ethyl-2,6-dibromoaniline",
        "cyclohexenol",
        "1-(fluoromethyl)cyclopropylmethanol",
        "N-(1-cyanoisopropyl)benzamide",
        "(hydroxymethyl)aminomethane",
        "4-(phenylmethoxymethyl)benzoic acid",
        "butenal",
        "n-hexylcyclopropanecarboxamide",
        "sodium ethylacetate",
        "2-benzoyl-phenylacetic acid",
        "1-hydroxy-cyclohexyl-phenylmethane",
        "3-phenyl propionate",
    ] {
        if let Ok(mol) = parse_name_systematic(name) {
            panic!("{name} read as {}", canonical_smiles(&mol));
        }
    }
}

#[test]
fn named_ring_systems_read_with_locants_and_indicated_hydrogen() {
    for (name, smiles) in [
        ("pyridin-2-amine", "Nc1ccccn1"),
        ("3-bromopyridine", "Brc1cccnc1"),
        ("N,N-dimethylpyridin-4-amine", "CN(C)c1ccncc1"),
        ("1H-indole", "c1ccc2[nH]ccc2c1"),
        ("indole", "c1ccc2[nH]ccc2c1"),
        ("quinoline", "c1ccc2ncccc2c1"),
        ("naphthalen-2-ol", "Oc1ccc2ccccc2c1"),
        ("2-methylfuran", "Cc1ccco1"),
        ("thiophene-2-carboxylic acid", "OC(=O)c1cccs1"),
        (
            "1,3,7-trimethylpurine-2,6-dione",
            "Cn1c(=O)c2c(ncn2C)n(C)c1=O",
        ),
        ("tetrahydrofuran", "C1CCOC1"),
        ("1-methylpiperidin-4-one", "CN1CCC(=O)CC1"),
        (
            "tert-butyl piperazine-1-carboxylate",
            "CC(C)(C)OC(=O)N1CCNCC1",
        ),
        ("1H-1,2,4-triazole", "c1nc[nH]n1"),
        ("pyridin-2(1H)-one", "O=c1cccc[nH]1"),
        ("pyrimidine-2,4(1H,3H)-dione", "O=c1cc[nH]c(=O)[nH]1"),
        ("2-pyridylmethanol", "OCc1ccccn1"),
        ("2-(2-furyl)ethanol", "OCCc1ccco1"),
        ("2-thienylacetic acid", "OC(=O)Cc1cccs1"),
        ("4-morpholinobenzaldehyde", "O=Cc1ccc(N2CCOCC2)cc1"),
        ("1,2,3,4-tetrahydroquinoline", "c1ccc2c(c1)CCCN2"),
        ("2,3-dihydro-1H-indole", "c1ccc2c(c1)CCN2"),
        ("decahydronaphthalene", "C1CCC2CCCCC2C1"),
        (
            "3-(1H-indol-3-yl)propanoic acid",
            "OC(=O)CCc1c[nH]c2ccccc12",
        ),
        ("9H-purin-6-amine", "Nc1ncnc2[nH]cnc12"),
        ("isoquinolin-1(2H)-one", "O=c1[nH]ccc2ccccc12"),
    ] {
        let mol = parse_name(name).unwrap_or_else(|e| panic!("{name}: {e}"));
        let expected = chematic_smiles::parse(smiles).unwrap();
        let normalized = |m: &chematic_core::Molecule| {
            let mut m = m.clone();
            chematic_perception::aromatize(&mut m);
            chematic_smiles::canonical_smiles(&m)
        };
        assert_eq!(normalized(&mol), normalized(&expected), "{name}");
    }
}

#[test]
fn functional_class_names() {
    for (name, smiles) in [
        ("benzyl bromide", "BrCc1ccccc1"),
        ("4-methylbenzenesulfonyl chloride", "Cc1ccc(S(=O)(=O)Cl)cc1"),
        ("acetic anhydride", "CC(=O)OC(C)=O"),
        ("dimethyl sulfoxide", "CS(C)=O"),
        ("diphenyl sulfone", "O=S(=O)(c1ccccc1)c1ccccc1"),
        ("methyl ethyl ketone", "CCC(C)=O"),
        ("triethylamine", "CCN(CC)CC"),
        ("N,N-diisopropylethylamine", "CCN(C(C)C)C(C)C"),
        ("triphenylphosphine", "c1ccc(P(c2ccccc2)c2ccccc2)cc1"),
        ("trimethylsilyl chloride", "C[Si](C)(C)Cl"),
        ("phenylboronic acid", "OB(O)c1ccccc1"),
        ("di-tert-butyl dicarbonate", "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"),
        ("tert-butyl carbamate", "CC(C)(C)OC(N)=O"),
        ("diethyl malonate", "CCOC(=O)CC(=O)OCC"),
        ("methyl methacrylate", "C=C(C)C(=O)OC"),
        ("ethyl chloroformate", "CCOC(=O)Cl"),
        ("sodium hydroxide", "[Na+].[OH-]"),
        ("benzyl alcohol", "OCc1ccccc1"),
    ] {
        let mol = parse_name_systematic(name).unwrap_or_else(|e| panic!("{name}: {e}"));
        let expected = chematic_smiles::parse(smiles).unwrap();
        assert_eq!(
            canonical_smiles(&mol),
            canonical_smiles(&expected),
            "{name}"
        );
    }
    for name in [
        "dimethylethylamine",
        "ethylmethylamine",
        "acetic propionic anhydride",
    ] {
        assert!(parse_name_systematic(name).is_err(), "{name}");
    }
}

/// Hydro prefixes, ring locants and named rings where they cannot stand.
#[test]
fn ring_names_with_misplaced_parts_are_refused() {
    use NameErrorKind::{Ambiguous, Locant, Unsupported};
    for (name, kind) in [
        ("1,2-dihydrobenzene", Unsupported),
        ("dihydrocyclohexane", Unsupported),
        ("9,12-dihydropyridine", Locant),
        ("12H-indole", Locant),
        ("1,4-dihydro-1H-pyridine", Locant),
        ("1,2,3-dihydropyridine", Locant),
        ("N,2-dihydropyridine", Locant),
        ("1H-ethanol", Locant),
        ("1H-methylbenzene", Locant),
        ("pyridin-2,3-ylmethanol", Locant),
        ("1,2,5-triazole", Unsupported),
        ("(pyridine)methane", Unsupported),
        ("(cyclohexane)methane", Unsupported),
        // The position decides the compound, so it has to be given.
        ("pyridinol", Ambiguous),
        ("dihydropyridine", Ambiguous),
        ("pyridin-3-one", Ambiguous),
        ("2-oxopyridine", Ambiguous),
        ("1-methylpyridine", Ambiguous),
        ("4a-methylnaphthalene", Locant),
    ] {
        let error = parse_name_systematic(name)
            .err()
            .unwrap_or_else(|| panic!("{name}"));
        assert_eq!(error.kind, kind, "{name}: {error}");
    }
    // The last ring position is bonded back to the first.
    let mol = parse_name_systematic("cyclohex-6-en-1-ol").unwrap();
    assert_eq!(canonical_smiles(&mol), canonical("OC1=CCCCC1"));
}

#[test]
fn functional_class_refusals_and_remaining_classes() {
    for (name, smiles) in [
        ("benzyl cyanide", "N#CCc1ccccc1"),
        ("ethyl methyl malonate", "CCOC(=O)CC(=O)OC"),
        ("dimethyl succinate", "COC(=O)CCC(=O)OC"),
        ("methyl acrylate", "C=CC(=O)OC"),
    ] {
        let mol = parse_name(name).unwrap_or_else(|e| panic!("{name}: {e}"));
        let expected = chematic_smiles::parse(smiles).unwrap();
        assert_eq!(
            canonical_smiles(&mol),
            canonical_smiles(&expected),
            "{name}"
        );
    }
    for name in [
        "xyzzyl chloride",
        "ethyl methyl chloride",
        "ethyl oxalate",
        "methyl ethyl propyl carbonate",
        "methyl ketone",
        "ethyl methyl propyl sulfone",
        "methyl ethyl anhydride",
    ] {
        assert!(parse_name_systematic(name).is_err(), "{name}");
    }
}

/// What the systematic grammar refuses is read by OPSIN's rules when they give
/// one reading without a warning. A name the grammar finds ambiguous stays
/// refused.
#[test]
fn names_outside_the_grammar_fall_back_to_opsin_rules() {
    for (name, smiles) in [
        ("anthracene", "c1ccc2cc3ccccc3cc2c1"),
        ("methyl ether", "COC"),
        ("O-phenylphenol", "c1ccc(cc1)Oc1ccccc1"),
        ("acetic propionic anhydride", "CC(=O)OC(=O)CC"),
    ] {
        assert!(parse_name_systematic(name).is_err(), "{name}");
        let mol = parse_name(name).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(canonical_smiles(&mol), canonical(smiles), "{name}");
    }
    for name in ["propanol", "chloropropane", "methylpyridine"] {
        let kind = parse_name(name).err().map(|e| e.kind);
        assert_eq!(kind, Some(NameErrorKind::Ambiguous), "{name}");
    }
}

/// `dibenzofuran` is one fused ring, not two `benzofuran` substituents.
#[test]
fn a_multiplier_inside_a_fused_ring_name_is_not_counted() {
    let mol = parse_name("2-(dibenzofuran-3-ylsulfonylamino)benzoic acid").unwrap();
    let expected = "O=C(O)c1ccccc1NS(=O)(=O)c1ccc2c(c1)oc1ccccc12";
    assert_eq!(canonical_smiles(&mol), canonical(expected));
}
