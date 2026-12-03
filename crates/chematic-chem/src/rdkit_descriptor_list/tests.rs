use super::*;

fn values(smiles: &str) -> FxHashMap<&'static str, f64> {
    let mol = chematic_smiles::parse(smiles).unwrap();
    rdkit_descriptor_map(&mol).into_iter().collect()
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * a.abs().max(b.abs()).max(1.0)
}

#[test]
fn names_are_rdkit_desc_list_and_unique() {
    let mut seen = rustc_hash::FxHashSet::default();
    assert!(RDKIT_DESCRIPTOR_NAMES.iter().all(|n| seen.insert(*n)));
    assert_eq!(RDKIT_DESCRIPTOR_NAMES[0], "MaxAbsEStateIndex");
    assert_eq!(RDKIT_DESCRIPTOR_NAMES[216], "fr_urea");
}

#[test]
fn every_descriptor_is_computed_for_aspirin() {
    let v = values("CC(=O)Oc1ccccc1C(=O)O");
    for name in RDKIT_DESCRIPTOR_NAMES {
        assert!(v[name].is_finite(), "{name} = {}", v[name]);
    }
}

/// Reference values: RDKit 2026.09.3 `Descriptors.CalcMolDescriptors`.
#[test]
fn aspirin_matches_rdkit() {
    let v = values("CC(=O)OC1=CC=CC=C1C(=O)O");
    let expected = [
        ("MaxAbsEStateIndex", 10.611948223733938),
        ("MinEStateIndex", -1.1140277777777776),
        ("SPS", 9.307692307692308),
        ("HeavyAtomMolWt", 172.09499999999997),
        ("NumValenceElectrons", 68.0),
        ("FpDensityMorgan2", 1.9230769230769231),
        ("BCUT2D_MWHI", 16.53611122125433),
        ("BCUT2D_CHGLO", -2.0311320919470135),
        ("AvgIpc", 2.03253691609959),
        ("Ipc", 729.6807528797531),
        ("Chi2n", 2.3949556783206725),
        ("Phi", 2.639162439298765),
        ("VSA_EState4", -0.01601851851851821),
        ("EState_VSA5", 19.056471336613843),
        ("NHOHCount", 1.0),
        ("NumAromaticCarbocycles", 1.0),
        ("fr_ester", 1.0),
        ("fr_benzene", 1.0),
    ];
    for (name, want) in expected {
        assert!(close(v[name], want), "{name}: {} != {want}", v[name]);
    }
}

#[test]
fn kekule_and_aromatic_spellings_agree() {
    let a = rdkit_descriptors(&chematic_smiles::parse("O=C1OC2=CC=CC=C2C=C1").unwrap());
    let b = rdkit_descriptors(&chematic_smiles::parse("O=c1ccc2ccccc2o1").unwrap());
    for ((name, x), y) in RDKIT_DESCRIPTOR_NAMES.iter().zip(a).zip(b) {
        assert!(close(x, y), "{name}: {x} != {y}");
    }
}

#[test]
fn ring_count_patterns_use_relevant_cycles() {
    // Bicyclo[2.2.2]octane: RDKit 2026.09 counts each bridgehead in three
    // rings, so only the three bridge bonds are `[R2][R2]`.
    let v = values("C1CC2CCC1CC2");
    assert_eq!(v["fr_bicyclic"], 3.0);
    assert_eq!(values("c1ccc2ccccc2c1")["fr_bicyclic"], 1.0);
}

#[test]
fn empty_molecule_gives_zero_counts() {
    let mol = chematic_core::MoleculeBuilder::new().build();
    let v: FxHashMap<_, _> = rdkit_descriptor_map(&mol).into_iter().collect();
    assert_eq!(v["HeavyAtomCount"], 0.0);
    assert_eq!(v["Ipc"], 0.0);
}
