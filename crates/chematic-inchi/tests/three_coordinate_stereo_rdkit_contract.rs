//! Standard InChI of three-coordinate stereocentres (a lone pair, or an
//! implicit hydrogen beside an isotopic one), of lone hydrogens and of
//! isotopic hydrogen atoms, against RDKit 2026.09.3 `MolToInchi` on the same SMILES.
#![cfg(feature = "native-inchi")]

use chematic_inchi::standard_inchi;

fn inchi(smiles: &str) -> String {
    let mol = chematic_smiles::parse(smiles).unwrap();
    let mol = chematic_smiles::rdkit_parsed_molecule(&mol).unwrap_or(mol);
    standard_inchi(&mol).unwrap()
}

#[test]
fn sulfoxide_and_selenoxide_centres_keep_their_configuration() {
    for (smiles, expected) in [
        (
            "C[S@](=O)c1ccccc1",
            "InChI=1S/C7H8OS/c1-9(8)7-5-3-2-4-6-7/h2-6H,1H3/t9-/m0/s1",
        ),
        (
            "C[S@@+]([O-])c1ccccc1",
            "InChI=1S/C7H8OS/c1-9(8)7-5-3-2-4-6-7/h2-6H,1H3/t9-/m1/s1",
        ),
        // The centre written first: the lone pair still counts second.
        (
            "[S@@](=O)(CC)C",
            "InChI=1S/C3H8OS/c1-3-5(2)4/h3H2,1-2H3/t5-/m1/s1",
        ),
        (
            "[S@](=O)(C)CC",
            "InChI=1S/C3H8OS/c1-3-5(2)4/h3H2,1-2H3/t5-/m1/s1",
        ),
        (
            "[Se@](CC)(C)=O",
            "InChI=1S/C3H8OSe/c1-3-5(2)4/h3H2,1-2H3/t5-/m0/s1",
        ),
    ] {
        assert_eq!(inchi(smiles), expected, "{smiles}");
    }
}

#[test]
fn charged_cyclic_sulfoxides_keep_the_same_configuration_when_restarted() {
    // RDKit 2026.09.3 on the same SMILES; the InChI Molfile reader on the
    // original LMSD wedge bonds agrees for LMST03020051 and LMST03020052.
    // With a preceding atom and one ring closure RDKit reads the opposite of
    // the OpenSMILES (and Open Babel) configuration.
    const MAIN_SMILES: &str = r"[S@@+]1([O-])C/C(=C\C=C2\[C@]3([H])CC[C@@]([C@@](C)([H])CCCC(O)(C)C)([H])[C@@]3(C)CCC\2)/C(=C)[C@@H](O)C1";
    let opposite = MAIN_SMILES.replacen("[S@@+]", "[S@+]", 1);
    for (smiles, key) in [
        (MAIN_SMILES, "WOGXXUYWQKFSGA-UGMXJWQDSA-N"),
        (opposite.as_str(), "WOGXXUYWQKFSGA-HBOBPDLOSA-N"),
        ("[S@+]1([O-])CC(C)CC1", "GFDQTQWMQFSCRF-NQPNHJOESA-N"),
        ("[O-][S@+]1CC(C)CC1", "GFDQTQWMQFSCRF-MSZQBOFLSA-N"),
        ("C1C(C)CC[S@+]1[O-]", "GFDQTQWMQFSCRF-MSZQBOFLSA-N"),
    ] {
        let molecule = chematic_smiles::parse(smiles).unwrap();
        let assert_key = |molecule: &_| {
            let identifier = standard_inchi(molecule).unwrap();
            assert_eq!(
                chematic_inchi::standard_inchi_key(&identifier).unwrap(),
                key,
                "{smiles}: {identifier}"
            );
        };
        assert_key(&molecule);
        let rewritten = chematic_smiles::canonical_smiles(&molecule);
        assert_key(&chematic_smiles::parse(&rewritten).unwrap());
    }
}

#[test]
fn charged_sulfoxide_rdkit_model_keeps_its_own_ring_order() {
    for (smiles, expected_key) in [
        ("[S@+]1([O-])CC(C)CC1", "GFDQTQWMQFSCRF-NQPNHJOESA-N"),
        ("[O-][S@+]1CC(C)CC1", "GFDQTQWMQFSCRF-MSZQBOFLSA-N"),
        ("[S@+]([O-])(C)CC", "VTRRCXRVEQTTOE-RXMQYKEDSA-N"),
    ] {
        let molecule = chematic_smiles::parse(smiles).unwrap();
        let identifier = chematic_inchi::standard_inchi_rdkit_smiles_model(&molecule).unwrap();
        assert_eq!(
            chematic_inchi::standard_inchi_key(&identifier).unwrap(),
            expected_key,
            "{smiles}"
        );
    }
}

#[test]
fn implicit_hydrogen_beside_a_deuterium_keeps_the_configuration() {
    for (smiles, expected) in [
        (
            "C[C@H]([2H])O",
            "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/i2D/t2-/m0/s1",
        ),
        (
            "Br[C@H]([2H])F",
            "InChI=1S/CH2BrF/c2-1-3/h1H2/i1D/t1-/m0/s1",
        ),
        (
            "[2H][C@H](Br)F",
            "InChI=1S/CH2BrF/c2-1-3/h1H2/i1D/t1-/m1/s1",
        ),
    ] {
        assert_eq!(inchi(smiles), expected, "{smiles}");
    }
}

#[test]
fn hydrogens_without_heavy_neighbours_are_components() {
    for (smiles, expected) in [
        ("[Na].[H]", "InChI=1S/Na.H"),
        ("[H][H]", "InChI=1S/H2/h1H"),
        ("[2H]", "InChI=1S/H/i1+1"),
        ("[Na+].[H-]", "InChI=1S/Na.H/q+1;-1"),
        ("[200CH4]", "InChI=1S/CH4/h1H4/i1-63"),
    ] {
        assert_eq!(inchi(smiles), expected, "{smiles}");
    }
}

#[test]
fn hydrogens_are_passed_as_rdkit_passes_them() {
    // RDKit lets the library add hydrogens on C, N, O and the halogens
    // unless the atom is a radical, and turns charge-separated perchlorate
    // back into Cl=O before writing.
    for (smiles, expected) in [
        ("O=[Cl](=O)(=O)O", "InChI=1S/ClHO4/c2-1(3,4)5/h(H,2,3,4,5)"),
        (
            "[O-][Cl+3]([O-])([O-])[O-]",
            "InChI=1S/ClHO4/c2-1(3,4)5/h(H,2,3,4,5)/p-1",
        ),
        (
            "O=Cl(=O)(=O)[O-]",
            "InChI=1S/ClHO4/c2-1(3,4)5/h(H,2,3,4,5)/p-1",
        ),
        (
            "FC1=CC=C([I]C2=CC=C(F)C=C2)C=C1",
            "InChI=1S/C12H8F2I/c13-9-1-5-11(6-2-9)15-12-7-3-10(14)4-8-12/h1-8H",
        ),
        (
            "C[N+]1=CC=CC=C1.Cl[I]Cl",
            "InChI=1S/C6H8N.Cl2I/c1-7-5-3-2-4-6-7;1-3-2/h2-6H,1H3;/q+1;",
        ),
        (
            "C1C(OCCCN(C)C)=CC2=C(OC(=CC2=[OH+3])C2=CC=CC=C2)C=1",
            "InChI=1S/C20H21NO3/c1-21(2)11-6-12-23-16-9-10-19-17(13-16)18(22)14-20(24-19)15-7-4-3-5-8-15/h3-5,7-10,13-14H,6,11-12H2,1-2H3/q+3",
        ),
        ("C[C]C", "InChI=1S/C3H6/c1-3-2/h1-2H3"),
        ("C[CH2]", "InChI=1S/C2H5/c1-2/h1H2,2H3"),
    ] {
        assert_eq!(inchi(smiles), expected, "{smiles}");
    }
}

/// Deuterium and tritium written as atoms are atoms for the InChI library
/// too, so double bonds and centres they make stereogenic keep their
/// configuration.
#[test]
fn isotopic_hydrogen_atoms_are_stereo_neighbours() {
    for (smiles, expected) in [
        (r"[2H]/C=C/[2H]", "InChI=1S/C2H4/c1-2/h1-2H2/i1D,2D/b2-1+"),
        (r"[2H]/C=C\[2H]", "InChI=1S/C2H4/c1-2/h1-2H2/i1D,2D/b2-1-"),
        (r"[3H]/C=C/[2H]", "InChI=1S/C2H4/c1-2/h1-2H2/i1D,2T/b2-1+"),
        (
            r"[2H]/C(C)=C/C",
            "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3-/i3D",
        ),
        (r"[2H]/N=C/C", "InChI=1S/C2H5N/c1-2-3/h2-3H,1H3/b3-2+/i/hD"),
        (
            r"[H]/C(F)=C/[2H]",
            "InChI=1S/C2H3F/c1-2-3/h2H,1H2/i1D/b2-1-",
        ),
        (
            r"[2H][C@]([3H])(F)Cl",
            "InChI=1S/CH2ClF/c2-1-3/h1H2/i1TD/t1-/m1/s1",
        ),
        (
            r"[2H][C@@]([3H])(F)Cl",
            "InChI=1S/CH2ClF/c2-1-3/h1H2/i1TD/t1-/m0/s1",
        ),
        (
            r"F[C@]([2H])([3H])Cl",
            "InChI=1S/CH2ClF/c2-1-3/h1H2/i1TD/t1-/m1/s1",
        ),
        (
            r"[2H][C@]([3H])([1H])C",
            "InChI=1S/C2H6/c1-2/h1-2H3/i1TDH/t1-/m0/s1",
        ),
        (
            r"[2H][C@]([3H])(O)C(=O)O",
            "InChI=1S/C2H4O3/c3-1-2(4)5/h3H,1H2,(H,4,5)/i1TD/t1-/m1/s1",
        ),
    ] {
        assert_eq!(inchi(smiles), expected, "{smiles}");
    }
}
