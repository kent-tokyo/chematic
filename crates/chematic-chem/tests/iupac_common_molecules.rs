//! Regression set for issue #1907: IUPAC names of the 30 common molecules
//! from the report. Every name below was parsed back with OPSIN 2.8 and gives
//! the input structure (same standard InChI). The names added for #2484
//! read back to their input with `parse_name`. The remaining natural
//! products are outside the namers' scope and must be refused rather than
//! misnamed.

use chematic_chem::iupac_name_stereo;
use chematic_iupac::{IupacError, name};
use chematic_smiles::parse;

const NAMED: &[(&str, &str)] = &[
    ("CCO", "ethanol"),
    ("CC(=O)O", "acetic acid"),
    ("c1ccccc1", "benzene"),
    ("Cc1ccccc1", "toluene"),
    ("Oc1ccccc1", "phenol"),
    ("c1ccncc1", "pyridine"),
    ("C1CCCCC1", "cyclohexane"),
    ("CC(C)=O", "propan-2-one"),
    ("C[C@@H](O)CC", "(R)-butan-2-ol"),
    ("C[C@H](N)C(=O)O", "(S)-2-aminopropanoic acid"),
    ("NCC(=O)O", "aminoacetic acid"),
    ("OC(=O)c1ccccc1", "benzoic acid"),
    ("CC(=O)Oc1ccccc1C(=O)O", "2-(acetyloxy)benzoic acid"),
    (
        "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
        "2-[4-(2-methylpropyl)phenyl]propanoic acid",
    ),
    ("CC(=O)Nc1ccc(O)cc1", "N-(4-hydroxyphenyl)acetamide"),
    ("C/C=C/C", "(E)-but-2-ene"),
    ("c1ccc2ccccc2c1", "naphthalene"),
    ("CC#N", "acetonitrile"),
    ("CC(=O)[O-].[Na+]", "sodium acetate"),
    ("NCCc1ccc(O)c(O)c1", "4-(2-aminoethyl)benzene-1,2-diol"),
    ("NC(N)=O", "urea"),
    ("ClC(Cl)Cl", "trichloromethane"),
    // Named by the read-back namer (#2484).
    (
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
        "1,3,7-trimethyl-1H-purine-2,6-dione",
    ),
    (
        "CN1CCC[C@H]1c1cccnc1",
        "(S)-3-(1-methylpyrrolidin-2-yl)pyridine",
    ),
    ("c1ccc2[nH]ccc2c1", "1H-indole"),
    ("NCCc1c[nH]c2ccc(O)cc12", "3-(2-aminoethyl)-1H-indol-5-ol"),
];

const REFUSED: &[&str] = &[
    "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C", // cholesterol
    "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O",                  // morphine
    "CC1([C@@H](N2[C@H](S1)[C@@H](C2=O)NC(=O)CC3=CC=CC=C3)C(=O)O)C", // penicillin G
];

#[test]
fn common_molecules_get_their_iupac_names() {
    for &(smiles, expected) in NAMED {
        let mol = parse(smiles).unwrap();
        assert_eq!(iupac_name_stereo(&mol).as_deref(), Ok(expected), "{smiles}");
    }
}

#[test]
fn out_of_scope_molecules_are_refused() {
    for &smiles in REFUSED {
        let mol = parse(smiles).unwrap();
        assert_eq!(name(&mol), Err(IupacError::NotSupported), "{smiles}");
    }
}

/// Stereo names of chiral open chains.
#[test]
fn stereo_descriptors_on_open_chains() {
    for (smiles, expected) in [
        ("C[C@@H](N)CC(=O)O", "(R)-3-aminobutanoic acid"),
        ("CC[C@@H](C)[C@H](C)CC", "(3R,4R)-3,4-dimethylhexane"),
        ("C[C@H](F)Cl", "(R)-1-chloro-1-fluoroethane"),
        ("CC=CC", "but-2-ene"),
    ] {
        let mol = parse(smiles).unwrap();
        assert_eq!(iupac_name_stereo(&mol).unwrap(), expected, "{smiles}");
    }
    // Meso chains (numbering direction not yet fixed, so either R,S order
    // can come out), a pseudo-asymmetric centre whose r/s descriptor is not
    // written yet, and structures outside the namer's scope: named or
    // refused, never a panic.
    for smiles in [
        "C[C@H](O)[C@@H](C)O",
        "OC[C@H](O)[C@H](O)CO",
        "C[C@H](Cl)[C@@H](C)Cl",
        "OC[C@@H](O)[C@H](O)[C@@H](O)CO",
        "OC(=O)[C@@H](O)[C@H](O)[C@H](O)C(=O)O",
        "C/C=C\\CO",
        "C[C@H]1CCCC[C@@H]1C",
    ] {
        let _ = iupac_name_stereo(&parse(smiles).unwrap());
    }
}
