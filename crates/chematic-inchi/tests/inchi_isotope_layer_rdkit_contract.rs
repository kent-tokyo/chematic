//! The InChI string parser applies the isotope layer (`/i`) the way RDKit
//! 2026.09.2 `Chem.MolFromInchi` does. Expected SMILES are
//! `Chem.MolToSmiles(Chem.MolFromInchi(inchi))`, where each InChI is
//! `Chem.MolToInchi` of an isotope-labelled SMILES.
use chematic_inchi::parse_inchi;
use chematic_smiles::rdkit_canonical_smiles;

const RDKIT_CASES: &[(&str, &str)] = &[
    ("InChI=1S/CH4/h1H4/i1+1", "[13CH4]"),
    ("InChI=1S/CH4/h1H4/i1D4", "[2H]C([2H])([2H])[2H]"),
    ("InChI=1S/CH4/h1H4/i1D", "[2H]C"),
    ("InChI=1S/CH4/h1H4/i1T", "[3H]C"),
    ("InChI=1S/C2H6/c1-2/h1-2H3/i1+1,2+1", "[13CH3][13CH3]"),
    ("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/i2+1", "C[13CH2]O"),
    ("InChI=1S/CH4/h1H4/i1+0", "C"),
    ("InChI=1S/CH4/h1H4/i1-1", "[11CH4]"),
    ("InChI=1S/H2O/h1H2/i/hD2", "[2H]O[2H]"),
    ("InChI=1S/H2O/h1H2/i/hD", "[2H]O"),
    ("InChI=1S/BrH/h1H/i1-1", "[79BrH]"),
    ("InChI=1S/BrH/h1H/i1+1", "[81BrH]"),
    ("InChI=1S/ClH/h1H/i1+2", "[37ClH]"),
    ("InChI=1S/ClH/h1H/i1+0", "Cl"),
    ("InChI=1S/H3N/h1H3/i1+1", "[15NH3]"),
    ("InChI=1S/C2H6/c1-2/h1-2H3/i1+1D", "[2H][13CH2]C"),
    ("InChI=1S/H2O/h1H2/i1+2", "[18OH2]"),
    (
        "InChI=1S/C4H10/c1-3-4-2/h3-4H2,1-2H3/i3+1,4+1",
        "C[13CH2][13CH2]C",
    ),
    (
        "InChI=1S/C3H8O/c1-2-3-4/h4H,2-3H2,1H3/i1+1,3D2",
        "[2H]C([2H])(O)C[13CH3]",
    ),
    ("InChI=1S/CH4/h1H4/i1H", "[1H]C"),
    ("InChI=1S/H3N/h1H3/i/hD", "[2H]N"),
    (
        "InChI=1S/C4H10/c1-3-4-2/h3-4H2,1-2H3/i1+2,4+2",
        "C[14CH2]C[14CH3]",
    ),
    (
        "InChI=1S/C2H6/c1-2/h1-2H3/i1D3,2D3",
        "[2H]C([2H])([2H])C([2H])([2H])[2H]",
    ),
    ("InChI=1S/CH4O/c1-2/h2H,1H3/i2D", "[2H]OC"),
    ("InChI=1S/C2H7NO/c3-1-2-4/h4H,1-3H2/i4D", "[2H]OCCN"),
    ("InChI=1S/C2H7NO/c3-1-2-4/h4H,1-3H2/i/hD2", "[2H]N([2H])CCO"),
    (
        "InChI=1S/C2H7NO/c3-1-2-4/h4H,1-3H2/i4D/hD2",
        "[2H]OCCN([2H])[2H]",
    ),
    (
        "InChI=1S/CH4O/c1-2/h2H,1H3/i1D3,2D",
        "[2H]OC([2H])([2H])[2H]",
    ),
    ("InChI=1S/CH4O/c1-2/h2H,1H3/i1+1,2D", "[2H]O[13CH3]"),
    ("InChI=1S/H2S/h1H2/i/hD", "[2H]S"),
    ("InChI=1S/H2O/h1H2/i/hT", "[3H]O"),
    ("InChI=1S/C4H10/c1-4(2)3/h4H,1-3H3/i4D", "[2H]C(C)(C)C"),
    ("InChI=1S/C2H6O2/c3-1-2-4/h3-4H,1-2H2/i3D", "[2H]OCCO"),
    ("InChI=1S/C2H6O2/c3-1-2-4/h3-4H,1-2H2/i3D", "[2H]OCCO"),
    (
        "InChI=1S/C2H6O2/c3-1-2-4/h3-4H,1-2H2/i3D,4D",
        "[2H]OCCO[2H]",
    ),
    ("InChI=1S/C2H7NO/c3-1-2-4/h4H,1-3H2/i/hD", "[2H]NCCO"),
    ("InChI=1S/HI/h1H/i1+0", "I"),
    ("InChI=1S/HI/h1H/i1-2", "[125IH]"),
    (
        "InChI=1S/C5H11N/c1-6-4-2-3-5-6/h2-5H2,1H3/i1-1",
        "[11CH3]N1CCCC1",
    ),
    ("InChI=1S/C2H5FO/c3-1-2-4/h4H,1-2H2/i3-1", "OCC[18F]"),
    ("InChI=1S/CHCl3/c2-1(3)4/h1H/i1D", "[2H]C(Cl)(Cl)Cl"),
    ("InChI=1S/BH3/h1H3/i1-1", "[10BH3]"),
    ("InChI=1S/H2S/h1H2/i1+0", "S"),
    ("InChI=1S/H2S/h1H2/i1+2", "[34SH2]"),
    ("InChI=1S/Se/i1-5", "[74Se]"),
    ("InChI=1S/C2H6S/c1-3-2/h1-2H3/i1D3", "[2H]C([2H])([2H])SC"),
    ("InChI=1S/C3H4/c1-2-3-1/h1-2H2/i3+1", "C1C[13C]1"),
];

#[test]
fn isotope_layer_matches_rdkit_mol_from_inchi() {
    let mut mismatches = Vec::new();
    for &(inchi, expected) in RDKIT_CASES {
        let mol = parse_inchi(inchi).unwrap();
        let actual = rdkit_canonical_smiles(&mol).unwrap();
        if actual != expected {
            mismatches.push(format!("{inchi}: {actual} != {expected}"));
        }
    }
    assert!(mismatches.is_empty(), "{mismatches:#?}");
}

#[test]
fn tritium_and_deuterium_on_one_atom_are_both_kept() {
    // RDKit keeps only the first isotopic-H kind here ("[2H][CH]Cl");
    // InChI says one D and one T, so both are kept.
    let mol = parse_inchi("InChI=1S/CH3Cl/c1-2/h1H3/i1TD").unwrap();
    assert_eq!(rdkit_canonical_smiles(&mol).unwrap(), "[2H]C([3H])Cl");
}

#[test]
fn impossible_isotope_entries_are_rejected() {
    for bad in [
        // More isotopic hydrogens than the hydrogen layer gives the atom.
        "InChI=1S/CH4/h1H4/i1D5",
        "InChI=1S/H2O/h1H2/i/hD3",
        "InChI=1S/CH4/h1H4/i/hD",
        // A shift no mass number is written as (beyond a byte).
        "InChI=1S/CH4/h1H4/i1-200",
        "InChI=1S/CH4/h1H4/i1+127",
        // Malformed entries.
        "InChI=1S/CH4/h1H4/i1+",
        "InChI=1S/CH4/h1H4/ix+1",
        "InChI=1S/CH4/h1H4/i1X",
        "InChI=1S/CH4/h1H4/i1D300",
        "InChI=1S/CH4/h1H4/i1D200D200",
    ] {
        assert!(parse_inchi(bad).is_err(), "{bad}");
    }
}

#[test]
fn shifts_beyond_100_read_back_to_a_mass_written_the_same_way() {
    // The InChI library keeps only a byte of a shift beyond 100: RDKit
    // 2026.09.3 writes [200CH4] as /i1-63 and [2Pt] as /i1-115.
    for (inchi, isotope) in [
        ("InChI=1S/CH4/h1H4/i1-63", 200),
        ("InChI=1S/CH4/h1H4/i1-12", 251),
        ("InChI=1S/Pt/i1-115", 2),
        ("InChI=1S/CH4/h1H4/i1+105", 113),
    ] {
        let mol = parse_inchi(inchi).unwrap();
        let (_, atom) = mol
            .atoms()
            .find(|(_, a)| a.element != chematic_core::Element::H)
            .unwrap();
        assert_eq!(atom.isotope, Some(isotope), "{inchi}");
    }
}
