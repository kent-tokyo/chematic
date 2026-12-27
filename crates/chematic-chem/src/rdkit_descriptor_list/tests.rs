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

#[test]
fn aromatic_triple_bond_descriptors_match_rdkit() {
    // RDKit 2026.09.3 retains triple bond order even on aromatic atoms.
    for smiles in ["c1c#cccc1", "C1=CC#CC=C1"] {
        let got = values(smiles);
        for (name, expected) in [
            ("BCUT2D_MWHI", 13.579171457891931),
            ("BCUT2D_MWLOW", 10.446753680955041),
            ("BCUT2D_CHGHI", 1.525652575016462),
            ("BCUT2D_CHGLO", -1.6072422986291957),
            ("BCUT2D_LOGPHI", 1.708938147627866),
            ("BCUT2D_LOGPLOW", -1.4254533668717217),
            ("BCUT2D_MRHI", 4.894529710108551),
            ("BCUT2D_MRLOW", 1.75825675738744),
            ("fr_benzene", 0.0),
        ] {
            assert!(
                close(got[name], expected),
                "{smiles} {name}: {} != {expected}",
                got[name]
            );
        }
    }
    for smiles in ["c1cc#ccn1", "C1=NC=CC#C1"] {
        let got = values(smiles);
        for (name, expected) in [
            ("BCUT2D_MWHI", 14.593142620865708),
            ("BCUT2D_MWLOW", 10.62442725829001),
            ("BCUT2D_CHGHI", 1.5291704703813565),
            ("BCUT2D_CHGLO", -1.6156718227687668),
            ("BCUT2D_LOGPHI", 1.626718931540105),
            ("BCUT2D_LOGPLOW", -1.5497435130437258),
            ("BCUT2D_MRHI", 4.744851714121645),
            ("BCUT2D_MRLOW", 1.3413505341970284),
            ("fr_pyridine", 0.0),
        ] {
            assert!(
                close(got[name], expected),
                "{smiles} {name}: {} != {expected}",
                got[name]
            );
        }
    }
}

#[test]
fn chi_connectivity_wraps_negative_unsigned_valence_delta() {
    // RDKit 2026.09.3's unsigned subtraction behavior. This is a numerical
    // compatibility convention, not a claim about physical interpretation.
    for (smiles, chi0n, chi0v, chi1n, chi1v) in [
        (
            "[BH4-]",
            1.5258789064276357e-5,
            1.5258789064276357e-5,
            0.0,
            0.0,
        ),
        ("[*H2]", 1.5258789066052714e-5, 0.0, 0.0, 0.0),
        (
            "[AlH4-]",
            1.5258789064276357e-5,
            4.577636719282907e-5,
            0.0,
            0.0,
        ),
        (
            "[BH4-][Na+]",
            1.0000152587890643,
            3.0000152587890643,
            1.5258789064276357e-5,
            4.577636719282907e-5,
        ),
    ] {
        let result = values(smiles);
        for (name, expected) in [
            ("Chi0n", chi0n),
            ("Chi0v", chi0v),
            ("Chi1n", chi1n),
            ("Chi1v", chi1v),
        ] {
            assert!(
                (result[name] - expected).abs() < 1e-12,
                "{smiles} {name}: {}",
                result[name]
            );
        }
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

/// RDKit 2026.09.3 values covering stereo double bonds (SPS), radicals,
/// dummy atoms, atoms without Gasteiger parameters (BCUT NaN),
/// disconnected fragments, fused/bridged rings, isotopes, heavy elements
/// and a ferrocene (dative bonds: BCUT NaN).
const REFERENCE: &[(&str, &[(&str, f64)])] = &[
    (
        "CC=CC",
        &[
            ("SPS", 9.5),
            ("NumRadicalElectrons", 0.0),
            ("NumValenceElectrons", 24.0),
            ("BCUT2D_CHGHI", 1.3387570298654332),
            ("BCUT2D_MWLOW", 10.59739590433905),
            ("MaxEStateIndex", 2.0),
            ("MinAbsEStateIndex", 2.0),
            ("Chi1n", 1.488033871712585),
            ("Chi3n", 0.3333333333333334),
            ("AvgIpc", 1.3709505944546794),
            ("Ipc", 6.854752972273403),
            ("VSA_EState9", 0.0),
            ("EState_VSA1", 0.0),
        ],
    ),
    (
        "CC(F)=C(Cl)C",
        &[
            ("SPS", 14.0),
            ("NumRadicalElectrons", 0.0),
            ("NumValenceElectrons", 36.0),
            ("BCUT2D_CHGHI", 1.83411993989458),
            ("BCUT2D_MWLOW", 10.543312912080555),
            ("MaxEStateIndex", 11.57175925925926),
            ("MinAbsEStateIndex", 0.23148148148148184),
            ("Chi1n", 1.6279644730092273),
            ("Chi3n", 0.47469652221889935),
            ("AvgIpc", 1.3609640474436975),
            ("Ipc", 13.609640474436976),
            ("VSA_EState9", 0.0),
            ("EState_VSA1", 0.0),
        ],
    ),
    (
        "CC(F)=CC",
        &[
            ("SPS", 12.2),
            ("NumRadicalElectrons", 0.0),
            ("NumValenceElectrons", 30.0),
            ("BCUT2D_CHGHI", 1.6649125981570085),
            ("BCUT2D_MWLOW", 10.555951497372833),
            ("MaxEStateIndex", 11.291666666666666),
            ("MinAbsEStateIndex", 0.12037037037037002),
            ("Chi1n", 1.5550076402890523),
            ("Chi3n", 0.3977840797128091),
            ("AvgIpc", 1.3787834934861842),
            ("Ipc", 9.651484454403295),
            ("VSA_EState9", 0.0),
            ("EState_VSA1", 0.0),
        ],
    ),
    (
        "CC=C(F)C",
        &[
            ("SPS", 12.2),
            ("NumRadicalElectrons", 0.0),
            ("NumValenceElectrons", 30.0),
            ("BCUT2D_CHGHI", 1.6649125981570085),
            ("BCUT2D_MWLOW", 10.55595149737282),
            ("MaxEStateIndex", 11.291666666666666),
            ("MinAbsEStateIndex", 0.12037037037037024),
            ("Chi1n", 1.5550076402890525),
            ("Chi3n", 0.3977840797128091),
            ("AvgIpc", 1.3787834934862069),
            ("Ipc", 9.65148445440346),
            ("VSA_EState9", 0.0),
            ("EState_VSA1", 0.0),
        ],
    ),
    (
        "CC(C)=CC",
        &[
            ("SPS", 7.0),
            ("NumRadicalElectrons", 0.0),
            ("NumValenceElectrons", 30.0),
            ("BCUT2D_CHGHI", 1.6008537173195792),
            ("BCUT2D_MWLOW", 10.344362081429663),
            ("MaxEStateIndex", 2.0833333333333335),
            ("MinAbsEStateIndex", 1.3796296296296298),
            ("Chi1n", 1.8660254037844388),
            ("Chi3n", 0.5773502691896258),
            ("AvgIpc", 1.3787834934861842),
            ("Ipc", 9.651484454403295),
            ("VSA_EState9", 0.0),
            ("EState_VSA1", 0.0),
        ],
    ),
    (
        "C1CC=CCC1",
        &[
            ("SPS", 21.333333333333332),
            ("NumRadicalElectrons", 0.0),
            ("NumValenceElectrons", 34.0),
            ("BCUT2D_CHGHI", 1.8664053496446493),
            ("BCUT2D_MWLOW", 10.09497560017113),
            ("MaxEStateIndex", 2.267361111111111),
            ("MinAbsEStateIndex", 1.3194444444444444),
            ("Chi1n", 2.6498299142610593),
            ("Chi3n", 1.158248290463863),
            ("AvgIpc", 1.719973094021986),
            ("Ipc", 34.39946188043973),
            ("VSA_EState9", 0.0),
            ("EState_VSA1", 0.0),
        ],
    ),
    (
        "C[C@H](N)O",
        &[
            ("SPS", 15.75),
            ("NumRadicalElectrons", 0.0),
            ("NumValenceElectrons", 26.0),
            ("BCUT2D_CHGHI", 1.677865288331728),
            ("BCUT2D_MWLOW", 10.733622390536244),
            ("MaxEStateIndex", 7.833333333333334),
            ("MinAbsEStateIndex", 0.6666666666666667),
            ("Chi1n", 1.1688824922701204),
            ("Chi3n", 0.0),
            ("AvgIpc", 0.8112781244591543),
            ("Ipc", 3.2451124978366193),
            ("VSA_EState9", 0.0),
            ("EState_VSA1", 6.22790117073487),
        ],
    ),
    (
        "C[Se]C",
        &[
            ("SPS", 6.0),
            ("NumRadicalElectrons", 0.0),
            ("NumValenceElectrons", 20.0),
            ("BCUT2D_CHGHI", f64::NAN),
            ("BCUT2D_MWLOW", f64::NAN),
            ("MaxEStateIndex", 2.1875),
            ("MinAbsEStateIndex", 0.875),
            ("Chi1n", 0.8164965809277261),
            ("Chi3n", 0.0),
            ("AvgIpc", 0.9182958340544906),
            ("Ipc", 2.754887502163471),
            ("VSA_EState9", 0.0),
            ("EState_VSA1", 0.0),
        ],
    ),
    (
        "*CC",
        &[
            ("SPS", 9.5),
            ("NumRadicalElectrons", 0.0),
            ("NumValenceElectrons", 13.0),
            ("BCUT2D_CHGHI", f64::NAN),
            ("BCUT2D_MWLOW", f64::NAN),
            ("MaxEStateIndex", 2.236111111111111),
            ("MinAbsEStateIndex", 0.7638888888888888),
            ("Chi1n", 0.7071067811865475),
            ("Chi3n", 0.0),
            ("AvgIpc", 0.9182958340544906),
            ("Ipc", 2.754887502163471),
            ("VSA_EState9", 0.0),
            ("EState_VSA1", 0.0),
        ],
    ),
    (
        "C.O",
        &[
            ("SPS", 0.0),
            ("NumRadicalElectrons", 0.0),
            ("NumValenceElectrons", 16.0),
            ("BCUT2D_CHGHI", -0.07755489677429929),
            ("BCUT2D_MWLOW", 12.01099974924776),
            ("MaxEStateIndex", 0.0),
            ("MinAbsEStateIndex", 0.0),
            ("Chi1n", 0.0),
            ("Chi3n", 0.0),
            ("AvgIpc", 0.0),
            ("Ipc", 0.0),
            ("VSA_EState9", 0.0),
            ("EState_VSA1", 0.0),
        ],
    ),
    (
        "[CH2]C",
        &[
            ("SPS", 3.0),
            ("NumRadicalElectrons", 1.0),
            ("NumValenceElectrons", 13.0),
            ("BCUT2D_CHGHI", 0.9390966241832543),
            ("BCUT2D_MWLOW", 11.011000000000001),
            ("MaxEStateIndex", 3.25),
            ("MinAbsEStateIndex", 1.75),
            ("Chi1n", 0.7071067811865475),
            ("Chi3n", 0.0),
            ("AvgIpc", 1.0),
            ("Ipc", 1.9999999999999996),
            ("VSA_EState9", 0.0),
            ("EState_VSA1", 0.0),
        ],
    ),
    (
        "CC#N",
        &[
            ("SPS", 2.6666666666666665),
            ("NumRadicalElectrons", 0.0),
            ("NumValenceElectrons", 16.0),
            ("BCUT2D_CHGHI", 1.1727325265919901),
            ("BCUT2D_MWLOW", 10.95508811650909),
            ("MaxEStateIndex", 7.319444444444445),
            ("MinAbsEStateIndex", 1.4305555555555556),
            ("Chi1n", 0.7236067977499789),
            ("Chi3n", 0.0),
            ("AvgIpc", 0.9182958340544906),
            ("Ipc", 2.754887502163471),
            ("VSA_EState9", 0.0),
            ("EState_VSA1", 0.0),
        ],
    ),
    (
        "C1CC2CCC1CC2",
        &[
            ("SPS", 45.0),
            ("NumRadicalElectrons", 0.0),
            ("NumValenceElectrons", 46.0),
            ("BCUT2D_CHGHI", 2.2603495175289607),
            ("BCUT2D_MWLOW", 9.709527137905738),
            ("MaxEStateIndex", 1.5601851851851851),
            ("MinAbsEStateIndex", 1.1527777777777777),
            ("Chi1n", 3.9494897427831783),
            ("Chi3n", 2.9494897427831783),
            ("AvgIpc", 1.9228429179027393),
            ("Ipc", 130.75331841738628),
            ("VSA_EState9", 0.0),
            ("EState_VSA1", 0.0),
        ],
    ),
    (
        "c1ccc2c(c1)CCCC2",
        &[
            ("SPS", 16.4),
            ("NumRadicalElectrons", 0.0),
            ("NumValenceElectrons", 52.0),
            ("BCUT2D_CHGHI", 2.054300106320932),
            ("BCUT2D_MWLOW", 9.92045771528401),
            ("MaxEStateIndex", 2.258425925925926),
            ("MinAbsEStateIndex", 1.3017592592592593),
            ("Chi1n", 4.034457050376173),
            ("Chi3n", 2.2606161316565205),
            ("AvgIpc", 2.0504144813943683),
            ("Ipc", 348.57046183704193),
            ("VSA_EState9", 0.0),
            ("EState_VSA1", 0.0),
        ],
    ),
    (
        "OC(=O)C(N)Cc1c[nH]c2ccccc12",
        &[
            ("SPS", 12.866666666666667),
            ("NumRadicalElectrons", 0.0),
            ("NumValenceElectrons", 78.0),
            ("BCUT2D_CHGHI", 2.1371615523619245),
            ("BCUT2D_MWLOW", 10.061025939568749),
            ("MaxEStateIndex", 10.626393927941546),
            ("MinAbsEStateIndex", 0.3465740740740739),
            ("Chi1n", 4.716241630346446),
            ("Chi3n", 2.4319435418190682),
            ("AvgIpc", 2.617486404067028),
            ("Ipc", 3732.5356121995783),
            ("VSA_EState9", 0.0),
            ("EState_VSA1", 12.011146117099809),
        ],
    ),
    (
        "[13CH4]",
        &[
            ("HeavyAtomMolWt", 13.00335484),
            ("BCUT2D_MWHI", 13.00335484),
            ("BCUT2D_CHGHI", -0.07755789119307553),
            ("MaxEStateIndex", 0.0),
            ("NumValenceElectrons", 8.0),
            ("NumRadicalElectrons", 0.0),
        ],
    ),
    (
        "[2H]OC",
        &[
            ("HeavyAtomMolWt", 28.009999999999998),
            ("BCUT2D_MWHI", 16.235703028195374),
            ("BCUT2D_CHGHI", 0.8391720167738221),
            ("MaxEStateIndex", 5.708333333333333),
            ("NumValenceElectrons", 14.0),
            ("NumRadicalElectrons", 0.0),
        ],
    ),
    (
        "CI",
        &[
            ("HeavyAtomMolWt", 138.915),
            ("BCUT2D_MWHI", 126.912703091191),
            ("BCUT2D_CHGHI", 0.9496450859426656),
            ("MaxEStateIndex", 2.1500000000000004),
            ("NumValenceElectrons", 14.0),
            ("NumRadicalElectrons", 0.0),
        ],
    ),
    (
        "C[Hg]C",
        &[
            ("HeavyAtomMolWt", 224.612),
            ("BCUT2D_MWHI", f64::NAN),
            ("BCUT2D_CHGHI", f64::NAN),
            ("MaxEStateIndex", 2.3472222222222223),
            ("NumValenceElectrons", 16.0),
            ("NumRadicalElectrons", 0.0),
        ],
    ),
    (
        "CN(C)C[C-]12C3=C4C5=C1[Fe++]23456789[C-]%10C6=C7C8=C9%10",
        &[
            ("HeavyAtomMolWt", 225.99499999999995),
            ("BCUT2D_MWHI", f64::NAN),
            ("BCUT2D_CHGHI", f64::NAN),
            ("MaxEStateIndex", 2.449583333333333),
            ("NumValenceElectrons", 73.0),
            ("NumRadicalElectrons", 0.0),
        ],
    ),
];

#[test]
fn reference_molecules_match_rdkit() {
    for (smiles, expected) in REFERENCE {
        let v = values(smiles);
        for &(name, want) in *expected {
            let got = v[name];
            let ok = if want.is_nan() {
                got.is_nan()
            } else {
                close(got, want)
            };
            assert!(ok, "{smiles} {name}: {got} != {want}");
        }
    }
}

#[test]
fn eigenvalues_of_small_symmetric_matrices() {
    let eig = spectral::symmetric_eigenvalues(vec![2.0, 1.0, 1.0, 2.0], 2);
    assert!(close(eig[0], 1.0) && close(eig[1], 3.0), "{eig:?}");
    // Diagonal input: the Householder step sees zero scale.
    let eig = spectral::symmetric_eigenvalues(vec![3.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 2.0], 3);
    assert_eq!(eig, vec![1.0, 2.0, 3.0]);
    assert!(spectral::symmetric_eigenvalues(Vec::new(), 0).is_empty());
    // Path graph P4: eigenvalues ±1.618…, ±0.618….
    let a = vec![
        0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0,
    ];
    let eig = spectral::symmetric_eigenvalues(a, 4);
    let golden = (1.0 + 5f64.sqrt()) / 2.0;
    for (got, want) in eig
        .iter()
        .zip([-golden, 1.0 - golden, golden - 1.0, golden])
    {
        assert!(close(*got, want), "{eig:?}");
    }
}

#[test]
fn estate_extremes_of_nothing_are_zero() {
    assert_eq!(estate::estate_extremes(&[]), [0.0; 4]);
}

#[test]
fn ferrocene_morgan_density_matches_rdkit() {
    for smiles in [
        "CN(C)C[C-]12C3=C4C5=C1[Fe++]23456789[C-]%10C6=C7C8=C9%10",
        "CN(C)C[C-]12->[Fe+2]3456789([C]%10=[C]3[C-]4[C]5=[C]%106)[C](=[C]17)[C]8=[C]29",
    ] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let values = super::rdkit_descriptor_map(&mol);
        for (name, expected) in [
            ("FpDensityMorgan1", 16.0 / 15.0),
            ("FpDensityMorgan2", 25.0 / 15.0),
            ("FpDensityMorgan3", 28.0 / 15.0),
        ] {
            let got = values.iter().find(|(key, _)| *key == name).unwrap().1;
            assert!(
                (got - expected).abs() < 1e-12,
                "{smiles}: {name}: {got}, expected {expected}"
            );
        }
    }
}

/// RDKit 2026.09.3: hydrogens kept as atoms count in `NHOHCount`, and the
/// bridgehead count uses RDKit's stored (symmetrized SSSR) rings.
#[test]
fn explicit_h_and_cage_bridgeheads_match_rdkit() {
    assert_eq!(values("[H]/N=C(/N)NCc1cccc(I)c1")["NHOHCount"], 4.0);
    let cage = "OC1(O)C2(Cl)[C@@]3(Cl)C4(Cl)C(Cl)(Cl)C5(Cl)[C@](Cl)(C1(Cl)[C@]53Cl)[C@]24Cl";
    assert_eq!(values(cage)["NumBridgeheadAtoms"], 4.0);
}

#[test]
fn one_read_gives_the_spacial_score_and_radicals_of_the_separate_calls() {
    use chematic_smiles::rdkit as rd;
    for smiles in ["CCO", "[CH2]c1ccccc1", "C[C@H](N)C(=O)O", "[O]N(C)C"] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let (score, radicals) = rd::rdkit_spacial_score_and_radicals(&mol).unwrap();
        assert_eq!(score, rd::rdkit_spacial_score(&mol).unwrap(), "{smiles}");
        let (_, separate) = rd::rdkit_valence_and_radical_electrons(&mol).unwrap();
        assert_eq!(radicals, separate, "{smiles}");
    }
}

#[test]
fn morgan_densities_equal_one_run_per_radius() {
    use chematic_fp::RdkitMorganRadius as R;
    for smiles in ["C", "[Na+].[Cl-]", "CC(=O)Oc1ccccc1C(=O)O", "C1CC2CCC1CC2"] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let heavy = mol.atom_count();
        let separate = [R::R1, R::R2, R::R3].map(|radius| {
            let config = chematic_fp::RdkitMorganConfig {
                radius,
                ..Default::default()
            };
            let fp = chematic_fp::rdkit_morgan_fingerprint(&mol, &config).unwrap();
            fp.sparse_counts.len() as f64 / heavy as f64
        });
        assert_eq!(fp_density_morgan(&mol, heavy), separate, "{smiles}");
    }
}
