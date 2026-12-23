//! Regression test for issue #1906: standard InChI / InChIKey for 30 common
//! molecules (the set from the report), checked against RDKit 2026.09.3
//! (IUPAC InChI 1.07). The pure-Rust approximation must never claim to be
//! standard InChI.

use chematic_smiles::parse;

// (name, SMILES, standard InChI, standard InChIKey) from RDKit 2026.09.3.
#[cfg_attr(not(feature = "native-inchi"), allow(dead_code))]
const COMMON: &[(&str, &str, &str, &str)] = &[
    (
        "ethanol",
        "CCO",
        "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3",
        "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
    ),
    (
        "acetic acid",
        "CC(=O)O",
        "InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)",
        "QTBSBXVTEAMEQO-UHFFFAOYSA-N",
    ),
    (
        "benzene",
        "c1ccccc1",
        "InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H",
        "UHOVQNZJYSORNB-UHFFFAOYSA-N",
    ),
    (
        "toluene",
        "Cc1ccccc1",
        "InChI=1S/C7H8/c1-7-5-3-2-4-6-7/h2-6H,1H3",
        "YXFVVABEGXRONW-UHFFFAOYSA-N",
    ),
    (
        "phenol",
        "Oc1ccccc1",
        "InChI=1S/C6H6O/c7-6-4-2-1-3-5-6/h1-5,7H",
        "ISWSIDIOOBJBQZ-UHFFFAOYSA-N",
    ),
    (
        "pyridine",
        "c1ccncc1",
        "InChI=1S/C5H5N/c1-2-4-6-5-3-1/h1-5H",
        "JUJWROOIHBZHMG-UHFFFAOYSA-N",
    ),
    (
        "cyclohexane",
        "C1CCCCC1",
        "InChI=1S/C6H12/c1-2-4-6-5-3-1/h1-6H2",
        "XDTMQSROBMDMFD-UHFFFAOYSA-N",
    ),
    (
        "acetone",
        "CC(C)=O",
        "InChI=1S/C3H6O/c1-3(2)4/h1-2H3",
        "CSCPPACGZOOCGX-UHFFFAOYSA-N",
    ),
    (
        "(R)-2-butanol",
        "C[C@@H](O)CC",
        "InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3/t4-/m1/s1",
        "BTANRVKWQNVYAZ-SCSAIBSYSA-N",
    ),
    (
        "L-alanine",
        "C[C@H](N)C(=O)O",
        "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1",
        "QNAYBMKLOCPYGJ-REOHCLBHSA-N",
    ),
    (
        "glycine",
        "NCC(=O)O",
        "InChI=1S/C2H5NO2/c3-1-2(4)5/h1,3H2,(H,4,5)",
        "DHMQDGOQFOQNFH-UHFFFAOYSA-N",
    ),
    (
        "benzoic acid",
        "OC(=O)c1ccccc1",
        "InChI=1S/C7H6O2/c8-7(9)6-4-2-1-3-5-6/h1-5H,(H,8,9)",
        "WPYMKLBDIGXBTP-UHFFFAOYSA-N",
    ),
    (
        "aspirin",
        "CC(=O)Oc1ccccc1C(=O)O",
        "InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)",
        "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
    ),
    (
        "caffeine",
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
        "InChI=1S/C8H10N4O2/c1-10-4-9-6-5(10)7(13)12(3)8(14)11(6)2/h4H,1-3H3",
        "RYYVLZVUVIJVGH-UHFFFAOYSA-N",
    ),
    (
        "ibuprofen",
        "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
        "InChI=1S/C13H18O2/c1-9(2)8-11-4-6-12(7-5-11)10(3)13(14)15/h4-7,9-10H,8H2,1-3H3,(H,14,15)",
        "HEFNNWSXXWATRW-UHFFFAOYSA-N",
    ),
    (
        "paracetamol",
        "CC(=O)Nc1ccc(O)cc1",
        "InChI=1S/C8H9NO2/c1-6(10)9-7-2-4-8(11)5-3-7/h2-5,11H,1H3,(H,9,10)",
        "RZVAJINKPMORJF-UHFFFAOYSA-N",
    ),
    (
        "nicotine",
        "CN1CCC[C@H]1c1cccnc1",
        "InChI=1S/C10H14N2/c1-12-7-3-5-10(12)9-4-2-6-11-8-9/h2,4,6,8,10H,3,5,7H2,1H3/t10-/m0/s1",
        "SNICXCGAKADSCV-JTQLQIEISA-N",
    ),
    (
        "glucose",
        "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
        "InChI=1S/C6H12O6/c7-1-2-3(8)4(9)5(10)6(11)12-2/h2-11H,1H2/t2-,3-,4+,5-,6?/m1/s1",
        "WQZGKKKJIJFFOK-GASJEMHNSA-N",
    ),
    (
        "cholesterol",
        "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
        "InChI=1S/C27H46O/c1-18(2)7-6-8-19(3)23-11-12-24-22-10-9-20-17-21(28)13-15-26(20,4)25(22)14-16-27(23,24)5/h9,18-19,21-25,28H,6-8,10-17H2,1-5H3/t19-,21+,22+,23-,24+,25+,26+,27-/m1/s1",
        "HVYWMOMLDIMFJA-DPAQBDIFSA-N",
    ),
    (
        "(E)-2-butene",
        "C/C=C/C",
        "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3+",
        "IAQRGUVFOMOMEM-ONEGZZNKSA-N",
    ),
    (
        "naphthalene",
        "c1ccc2ccccc2c1",
        "InChI=1S/C10H8/c1-2-6-10-8-4-3-7-9(10)5-1/h1-8H",
        "UFWIBTONFRDIAS-UHFFFAOYSA-N",
    ),
    (
        "indole",
        "c1ccc2[nH]ccc2c1",
        "InChI=1S/C8H7N/c1-2-4-8-7(3-1)5-6-9-8/h1-6,9H",
        "SIKJAQJRHWYJAI-UHFFFAOYSA-N",
    ),
    (
        "acetonitrile",
        "CC#N",
        "InChI=1S/C2H3N/c1-2-3/h1H3",
        "WEVYAHXRMPXWCK-UHFFFAOYSA-N",
    ),
    (
        "sodium acetate",
        "CC(=O)[O-].[Na+]",
        "InChI=1S/C2H4O2.Na/c1-2(3)4;/h1H3,(H,3,4);/q;+1/p-1",
        "VMHLLURERBWHNL-UHFFFAOYSA-M",
    ),
    (
        "morphine",
        "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O",
        "InChI=1S/C17H19NO3/c1-18-7-6-17-10-3-5-13(20)16(17)21-15-12(19)4-2-9(14(15)17)8-11(10)18/h2-5,10-11,13,16,19-20H,6-8H2,1H3/t10-,11+,13-,16-,17-/m0/s1",
        "BQJCRHHNABKAKU-KBQPJGBKSA-N",
    ),
    (
        "penicillin G",
        "CC1([C@@H](N2[C@H](S1)[C@@H](C2=O)NC(=O)CC3=CC=CC=C3)C(=O)O)C",
        "InChI=1S/C16H18N2O4S/c1-16(2)12(15(21)22)18-13(20)11(14(18)23-16)17-10(19)8-9-6-4-3-5-7-9/h3-7,11-12,14H,8H2,1-2H3,(H,17,19)(H,21,22)/t11-,12+,14-/m1/s1",
        "JGSARLDLIJGVTE-MBNYWOFBSA-N",
    ),
    (
        "dopamine",
        "NCCc1ccc(O)c(O)c1",
        "InChI=1S/C8H11NO2/c9-4-3-6-1-2-7(10)8(11)5-6/h1-2,5,10-11H,3-4,9H2",
        "VYFYYTLLBUKUHU-UHFFFAOYSA-N",
    ),
    (
        "serotonin",
        "NCCc1c[nH]c2ccc(O)cc12",
        "InChI=1S/C10H12N2O/c11-4-3-7-6-12-10-2-1-8(13)5-9(7)10/h1-2,5-6,12-13H,3-4,11H2",
        "QZAYGJVTTNCVMB-UHFFFAOYSA-N",
    ),
    (
        "urea",
        "NC(N)=O",
        "InChI=1S/CH4N2O/c2-1(3)4/h(H4,2,3,4)",
        "XSQUKJJJFZCRTK-UHFFFAOYSA-N",
    ),
    (
        "chloroform",
        "ClC(Cl)Cl",
        "InChI=1S/CHCl3/c2-1(3)4/h1H",
        "HEDRZPFGACZZDS-UHFFFAOYSA-N",
    ),
];

#[cfg(feature = "native-inchi")]
#[test]
fn standard_inchi_matches_reference_for_common_molecules() {
    let mut failures = Vec::new();
    for &(name, smiles, want_inchi, want_key) in COMMON {
        let mol = parse(smiles).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let got_inchi = chematic_inchi::standard_inchi(&mol).expect(name);
        let got_key = chematic_inchi::standard_inchi_key(&got_inchi).expect(name);
        if got_inchi != want_inchi || got_key != want_key {
            failures.push(format!("{name}: {got_inchi} {got_key}"));
        }
    }
    assert!(failures.is_empty(), "mismatches: {failures:#?}");
}

#[test]
fn pure_rust_inchi_is_marked_non_standard() {
    for &(name, smiles, _, _) in COMMON {
        let mol = parse(smiles).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let approx = chematic_inchi::approximate_inchi(&mol);
        assert!(approx.starts_with("InChI=1/"), "{name}: {approx}");
        assert!(!approx.starts_with("InChI=1S/"), "{name}: {approx}");
    }
}

/// A dative donor keeps its hydrogens (found beside the RDKit issue scan).
#[cfg(feature = "native-inchi")]
#[test]
fn dative_donor_keeps_its_hydrogens() {
    let dative = chematic_smiles::parse("N->[Pt](<-N)(Cl)Cl").unwrap();
    assert_eq!(
        chematic_inchi::standard_inchi(&dative).unwrap(),
        "InChI=1S/2ClH.2H3N.Pt/h2*1H;2*1H3;/q;;;;+2/p-2"
    );
}
