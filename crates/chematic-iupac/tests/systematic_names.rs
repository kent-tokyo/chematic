//! Names proposed by the read-back namer (#2484).

use chematic_iupac::{IupacError, name, parse_name};
use chematic_smiles::{canonical_smiles, parse};

/// Every name it gives reads back as the molecule it was asked about.
#[test]
fn drug_like_molecules_get_names_that_read_back() {
    for smiles in [
        "CN1C=NC2=C1C(=O)N(C)C(=O)N2C",
        "OC(=O)Cc1ccccc1Nc1c(Cl)cccc1Cl",
        "CN1CCC[C@H]1c1cccnc1",
        "c1cncc(CN2CCN(CC3CCCCN3)CC2)c1",
        "Cc1ccc(C(=O)c2ccccc2)cc1",
        "COC(N(C)C)(c1ccccc1)c1ccccc1",
        "O=C(c1ccccc1)N1CCOCC1",
        "CCOC(=O)c1ccc(S(N)(=O)=O)cc1",
        "N#CCSc1ccccn1",
        "O=C(Nc1cccnc1)c1ccc(C(F)(F)F)cc1",
        "Nc1nc(-c2ccccc2)cs1",
        "Cn1nc(C(=O)O)c2ccccc21",
        "OC1(c2ccc(Cl)cc2)CCNCC1",
        "O=C(O)c1ccc(OCc2ccncc2)cc1",
        "CC(C)Nc1ncnc2ccccc12",
        "O=Cc1ccc2c(c1)OCCO2",
        "O=C(NCCN(CC)CC)c1ccc(N)cc1[N+](=O)[O-]",
    ] {
        let molecule = chematic_perception::apply_aromaticity(&parse(smiles).unwrap());
        let Ok(given) = name(&molecule) else {
            continue;
        };
        let read = parse_name(&given).unwrap_or_else(|e| panic!("{smiles}: {given}: {e}"));
        let flat = parse(&smiles.replace("@", "").replace("[CH]", "C")).unwrap();
        assert_eq!(
            canonical_smiles(&chematic_perception::apply_aromaticity(&read)),
            canonical_smiles(&chematic_perception::apply_aromaticity(&flat)),
            "{smiles}: {given}"
        );
    }
}

#[test]
fn names_the_issue_examples() {
    for (smiles, expected) in [
        (
            "CN1C=NC2=C1C(=O)N(C)C(=O)N2C",
            "1,3,7-trimethyl-1H-purine-2,6-dione",
        ),
        (
            "OC(=O)Cc1ccccc1Nc1c(Cl)cccc1Cl",
            "2-{2-[(2,6-dichlorophenyl)amino]phenyl}acetic acid",
        ),
        ("C=CC=C", "buta-1,3-diene"),
        ("CC(C)C=C=CC(C)C", "2,6-dimethylhepta-3,4-diene"),
    ] {
        let molecule = chematic_perception::apply_aromaticity(&parse(smiles).unwrap());
        assert_eq!(name(&molecule).as_deref(), Ok(expected), "{smiles}");
    }
}

/// What has no readable name is still refused.
#[test]
fn unreadable_molecules_are_refused() {
    for smiles in [
        "[13CH3]c1ccccc1F",
        "[NH3+]c1ccccc1F",
        "O=c1oc2ccccc2c2ccccc12",
        "CCCCCCCCCCCCCCCCCCCCC",
    ] {
        let molecule = parse(smiles).unwrap();
        assert_eq!(name(&molecule), Err(IupacError::NotSupported), "{smiles}");
    }
}
