//! `parse_inchi` must give back the structure an InChI was made from: lone-pair
//! stereocentres, one `/m` mark per component, zwitterions.

#![cfg(feature = "native-inchi")]

use chematic_inchi::{parse_inchi, standard_inchi};
use chematic_smiles::parse;

fn round_trips(smiles: &str) {
    let first = standard_inchi(&parse(smiles).unwrap()).unwrap();
    let read = parse_inchi(&first).unwrap();
    assert_eq!(standard_inchi(&read).unwrap(), first, "{smiles}");
    assert!(
        read.atoms()
            .all(|(_, a)| a.element.atomic_number() != 6 || a.charge == 0),
        "{smiles}"
    );
}

#[test]
fn lone_pair_centres_keep_their_configuration() {
    for smiles in [
        "C[S@](=O)CC",
        "CC[S@@](=O)c1ccccc1",
        "COc1ccc2[nH]c(nc2c1)[S@](=O)Cc1ncc(C)c(OC)c1C",
        "NC(=O)C[S@](=O)C(c1ccccc1)c1ccccc1",
        "C[P@](CC)c1ccccc1",
        "C[S@](=N)CC",
    ] {
        round_trips(smiles);
    }
}

#[test]
fn every_component_has_its_own_inversion_mark() {
    for smiles in [
        "C[C@H](F)Cl.C[C@@H](F)Cl",
        "C[C@H](F)Cl.CC[C@@H](F)Cl.CCC[C@H](F)Cl",
        "OC(=O)[C@@H]1C[C@H](O)CN1.OC(=O)[C@H]1C[C@@H](O)CN1",
    ] {
        round_trips(smiles);
    }
}

#[test]
fn zwitterions_are_read_as_ion_pairs_not_radicals() {
    for smiles in [
        "C[N+](C)(C)CC(=O)[O-]",
        "C[N+](C)(C)C[C@H](O)CC(=O)[O-]",
        "C[N+](C)(C)CC([O-])=O.O",
        "[O-]C(=O)C[N+]12CCC(CC1)CC2",
        "C[N+](C)(C)CCS(=O)(=O)[O-]",
        "C[P+](C)(C)CC(=O)[O-]",
    ] {
        round_trips(smiles);
        let inchi = standard_inchi(&parse(smiles).unwrap()).unwrap();
        let read = parse_inchi(&inchi).unwrap();
        assert!(read.atoms().any(|(_, a)| a.charge == 1), "{smiles}");
        assert!(read.atoms().any(|(_, a)| a.charge == -1), "{smiles}");
    }
}

#[test]
fn dative_donor_in_an_aromatic_ring_has_an_inchi() {
    let dative = standard_inchi(&parse("c1ccccn1->[Fe]").unwrap()).unwrap();
    assert_eq!(dative, "InChI=1S/C5H5N.Fe/c1-2-4-6-5-3-1;/h1-5H;");
}

#[test]
fn charged_sulfoxides_read_as_rdkit_reads_them() {
    // Spellings of one enantiomer each, with RDKit 2026.09.3's InChI.
    for (expected, spellings) in [
        (
            "InChI=1S/C5H10O2S/c1-5-4-7-2-3-8(5)6/h5H,2-4H2,1H3/t5?,8-/m1/s1",
            &[
                "C1(COCC[S@@+]1[O-])C",
                "C1([S@+]([O-])CCOC1)C",
                "C1([S@@+](CCOC1)[O-])C",
                "C1C([S@@+](CCO1)[O-])C",
                "C1COCC([S@+]1[O-])C",
                "C1C[S@+](C(C)CO1)[O-]",
                "C1C[S@@+]([O-])C(C)CO1",
                "C1OCC(C)[S@+]([O-])C1",
                "C1OCC[S@+](C1C)[O-]",
                "C1[S@@+]([O-])C(C)COC1",
                "CC1COCC[S@@+]1[O-]",
                "O1CC[S@+](C(C1)C)[O-]",
                "[O-][S@+]1CCOCC1C",
                "[S@+]1(CCOCC1C)[O-]",
                "[S@+]1([O-])C(C)COCC1",
                "[S@@+]1(C(COCC1)C)[O-]",
            ][..],
        ),
        (
            "InChI=1S/C3H8OS/c1-3-5(2)4/h3H2,1-2H3/t5-/m1/s1",
            &[
                "C(C)[S@+]([O-])C",
                "C(C)[S@@+](C)[O-]",
                "CC[S@+]([O-])C",
                "CC[S@@+](C)[O-]",
                "C[S@+](CC)[O-]",
                "C[S@@+]([O-])CC",
                "[O-][S@+](C)CC",
                "[O-][S@@+](CC)C",
                "[S@+](C)(CC)[O-]",
                "[S@@+](C)([O-])CC",
            ][..],
        ),
    ] {
        for smiles in spellings {
            let mol = parse(smiles).unwrap();
            assert_eq!(standard_inchi(&mol).unwrap(), expected, "{smiles}");
            // The writer's spelling reads back the same way.
            let written = chematic_smiles::canonical_smiles(&mol);
            let again = parse(&written).unwrap();
            assert_eq!(
                standard_inchi(&again).unwrap(),
                expected,
                "{smiles} -> {written}"
            );
        }
    }
}

#[test]
fn double_bond_parities_next_to_hydrogens_and_radicals_are_kept() {
    for smiles in [
        "[H]/N=C/C",
        "F/C=N/[H]",
        "C/C(F)=N/[H]",
        "[H]/N=N\\[H]",
        "[H]/N=C1\\CCCO1",
        "C/C=C(C)\\[CH2]",
        "F/C=C/[CH]Cl",
    ] {
        round_trips(smiles);
    }
}

#[test]
fn charge_and_proton_layers_do_not_cancel_into_a_neutral_molecule() {
    for smiles in ["[NH3+]CC[O-]", "[NH3+]CCCC[O-]"] {
        let inchi = standard_inchi(&parse(smiles).unwrap()).unwrap();
        let read = parse_inchi(&inchi).unwrap();
        assert_eq!(standard_inchi(&read).unwrap(), inchi, "{smiles}");
    }
}

#[test]
fn noble_gas_halogen_and_high_charge_metal_compounds_are_read() {
    for smiles in [
        "F[Xe]F",
        "I[I-]I",
        "Cl[I-](Cl)(Cl)Cl",
        "[Al+3].[Cl-].[Cl-].[Cl-].[Cl-]",
        "CC(=O)[O-].CC(=O)[O-].CC(=O)[O-].CC(=O)[O-].[Pb+4]",
    ] {
        let inchi = standard_inchi(&parse(smiles).unwrap()).unwrap();
        let read = parse_inchi(&inchi).unwrap_or_else(|e| panic!("{smiles}: {e}"));
        assert_eq!(standard_inchi(&read).unwrap(), inchi, "{smiles}");
    }
}
