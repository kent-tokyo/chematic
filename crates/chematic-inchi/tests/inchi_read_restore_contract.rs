//! The pure-Rust InChI reader restores bond orders, charges, mobile
//! hydrogens and stereo.
//!
//! `fixtures/inchi_read_rdkit_2026_09_2.tsv`: InChIs from ChEMBL and NCI
//! SMILES (`Chem.MolToInchi`), each with `Chem.MolToSmiles(Chem.MolFromInchi)`
//! from RDKit 2026.09.2. These are the rows where the reader picks the same
//! tautomer and resonance form as RDKit; on other rows it may pick another
//! form of the same InChI (see the round-trip contract).
use chematic_inchi::parse_inchi;
use chematic_smiles::rdkit_canonical_smiles;

#[test]
fn restored_structures_match_rdkit_mol_from_inchi() {
    let fixture = include_str!("fixtures/inchi_read_rdkit_2026_09_2.tsv");
    let mut mismatches = Vec::new();
    let mut rows = 0;
    for line in fixture.lines() {
        let (inchi, expected) = line.split_once('\t').unwrap();
        rows += 1;
        let actual = parse_inchi(inchi)
            .map_err(|e| e.to_string())
            .and_then(|m| rdkit_canonical_smiles(&m).map_err(|e| e.to_string()));
        if actual.as_deref() != Ok(expected) {
            mismatches.push(format!("{inchi}\n  {actual:?}\n  expected {expected}"));
        }
    }
    assert_eq!(rows, 400);
    assert!(mismatches.is_empty(), "{}", mismatches.join("\n"));
}

#[test]
fn bond_orders_charges_and_components_are_restored() {
    let cases = [
        // Kekulé benzene, not six radicals.
        ("InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H", "c1ccccc1"),
        // A list of atoms before H, and a mobile-H group.
        ("InChI=1S/C6H6O/c7-6-4-2-1-3-5-6/h1-5,7H", "Oc1ccccc1"),
        ("InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)", "CC(=O)O"),
        // Total charge placed on the quaternary nitrogen.
        ("InChI=1S/C4H12N/c1-5(2,3)4/h1-4H3/q+1", "C[N+](C)(C)C"),
        // Proton removed from the mobile group; per-component charges.
        (
            "InChI=1S/C2H4O2.Na/c1-2(3)4;/h1H3,(H,3,4);/q;+1/p-1",
            "CC(=O)[O-].[Na+]",
        ),
        // Proton added to ammonia.
        ("InChI=1S/H3N/h1H3/p+1", "[NH4+]"),
        // Nitro written charge-separated, sulfone and nitrile.
        (
            "InChI=1S/C6H5NO2/c8-7(9)6-4-2-1-3-5-6/h1-5H",
            "O=[N+]([O-])c1ccccc1",
        ),
        ("InChI=1S/C2H6O2S/c1-5(2,3)4/h1-2H3", "CS(C)(=O)=O"),
        ("InChI=1S/C2H3N/c1-2-3/h1H3", "CC#N"),
        // Thiophene keeps divalent sulfur.
        ("InChI=1S/C4H4S/c1-2-4-5-3-1/h1-4H", "c1ccsc1"),
        // Identical components and hydrogen-only components.
        ("InChI=1S/2ClH.Ca/h2*1H;/q;;+2/p-2", "[Ca+2].[Cl-].[Cl-]"),
        ("InChI=1S/H2/h1H", "[HH]"),
        // Tetrahedral stereo with /m inversion, and E/Z.
        (
            "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1",
            "C[C@H](N)C(=O)O",
        ),
        (
            "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m1/s1",
            "C[C@@H](N)C(=O)O",
        ),
        ("InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3+", "C/C=C/C"),
        ("InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3-", "C/C=C\\C"),
        // Isotope-only stereocentre.
        (
            "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/i2D/t2-/m0/s1",
            "[2H][C@@H](C)O",
        ),
    ];
    for (inchi, expected) in cases {
        let mol = parse_inchi(inchi).unwrap_or_else(|e| panic!("{inchi}: {e}"));
        assert_eq!(rdkit_canonical_smiles(&mol).unwrap(), expected, "{inchi}");
    }
}

#[test]
fn malformed_or_impossible_inchis_are_rejected() {
    for bad in [
        "InChI=1S/C2H6/c1-3/h1-2H3",
        "InChI=1S/C2H6/c1-2/h1-2H3/q1",
        "InChI=1S/CH5/h1H5",
        "InChI=1S/C/p-1",
        "InChI=1S/C2H6;C/c1-2",
    ] {
        assert!(parse_inchi(bad).is_err(), "{bad}");
    }
}
