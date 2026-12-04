//! Standard InChI of three-coordinate stereocentres (a lone pair, or an
//! implicit hydrogen beside an isotopic one) and of lone hydrogens, against
//! RDKit 2026.09.3 `MolToInchi` on the same SMILES.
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
