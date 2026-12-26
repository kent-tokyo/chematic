use super::*;
use chematic_core::{Atom, BondOrder, MoleculeBuilder};

fn pdb_from_smiles(smiles: &str) -> Result<String, HubError> {
    let m = chematic_smiles::parse(smiles).unwrap();
    let coords = vec![[0.0; 3]; m.atom_count()];
    let structure = HubStructure::from_molecule(m, Some(coords), "");
    hub_write("pdb", &[structure], &HubOptions::default())
}

#[test]
fn aromatic_benzene_writes_three_repeated_double_bonds() {
    let pdb = pdb_from_smiles("c1ccccc1").unwrap();
    let mut repeats = 0;
    for line in pdb.lines().filter(|line| line.starts_with("CONECT")) {
        let partners = line.as_bytes()[11..]
            .chunks(5)
            .map(|s| {
                std::str::from_utf8(s)
                    .unwrap()
                    .trim()
                    .parse::<u32>()
                    .unwrap()
            })
            .collect::<Vec<_>>();
        repeats += partners
            .windows(2)
            .filter(|pair| pair[0] == pair[1])
            .count();
    }
    // Every bond is emitted at both ends.
    assert_eq!(repeats, 6);
}

#[test]
fn aromatic_heterocycle_kekulizes_and_ordinary_bonds_are_unchanged() {
    for (smiles, repeats) in [("c1cc[nH]c1", 4), ("c1ccncc1", 6), ("CC=C", 2), ("C#N", 4)] {
        let pdb = pdb_from_smiles(smiles).unwrap();
        let mut duplicate_pairs = 0;
        for line in pdb.lines().filter(|line| line.starts_with("CONECT")) {
            let partners: Vec<_> = line.as_bytes()[11..]
                .chunks(5)
                .map(|s| std::str::from_utf8(s).unwrap())
                .collect();
            duplicate_pairs += partners
                .windows(2)
                .filter(|pair| pair[0] == pair[1])
                .count();
        }
        assert_eq!(duplicate_pairs, repeats, "{smiles}\n{pdb}");
    }
}

#[test]
fn non_kekulizable_aromatic_graph_is_rejected() {
    let mut builder = MoleculeBuilder::new();
    let mut atom = Atom::new(Element::C);
    atom.aromatic = true;
    let a = builder.add_atom(atom.clone());
    let b = builder.add_atom(atom.clone());
    let c = builder.add_atom(atom);
    builder.add_bond(a, b, BondOrder::Aromatic).unwrap();
    builder.add_bond(b, c, BondOrder::Aromatic).unwrap();
    builder.add_bond(c, a, BondOrder::Aromatic).unwrap();
    let s = HubStructure::from_molecule(builder.build(), Some(vec![[0.; 3]; 3]), "");
    let err = hub_write("pdb", &[s], &HubOptions::default()).unwrap_err();
    assert!(err.to_string().contains("kekulization failed"), "{err}");
}

#[test]
fn quadruple_bond_writes_four_conect_partners() {
    let pdb = pdb_from_smiles("[Cr]$[Cr]").unwrap();
    let records: Vec<_> = pdb
        .lines()
        .filter(|line| line.starts_with("CONECT"))
        .collect();
    assert_eq!(
        records,
        [
            "CONECT    1    2    2    2    2",
            "CONECT    2    1    1    1    1"
        ]
    );
}

#[test]
fn pdb_rejects_unrepresentable_bond_types() {
    for order in [
        BondOrder::Dative,
        BondOrder::Zero,
        BondOrder::QueryAny,
        BondOrder::QuerySingleOrDouble,
        BondOrder::QuerySingleOrAromatic,
        BondOrder::QueryDoubleOrAromatic,
    ] {
        let mut builder = MoleculeBuilder::new();
        let a = builder.add_atom(Atom::new(Element::N));
        let b = builder.add_atom(Atom::new(Element::C));
        builder.add_bond(a, b, order).unwrap();
        let structure = HubStructure::from_molecule(builder.build(), Some(vec![[0.; 3]; 2]), "");
        let err = hub_write("pdb", &[structure], &HubOptions::default()).unwrap_err();
        let message = err.to_string();
        assert!(message.contains("PDB CONECT cannot represent"), "{message}");
        assert!(message.contains(&format!("{order:?}")), "{message}");
        assert!(message.contains("atoms 1 and 2"), "{message}");
    }
}

#[test]
fn quadruple_bond_multiplicity_survives_split_conect_records() {
    let pdb = pdb_from_smiles("C[Cr]$[Cr]").unwrap();
    let central: Vec<_> = pdb
        .lines()
        .filter(|line| line.starts_with("CONECT    2"))
        .collect();
    assert_eq!(
        central,
        ["CONECT    2    1    3    3    3", "CONECT    2    3"]
    );
}

#[test]
fn coordinates_without_hydrogens_keep_five_membered_rings_unsaturated() {
    for (expected, pdb, xyz) in [
        (
            "NC(=O)c1ccco1",
            include_str!("../../tests/data/hub/furan_amide_noh.pdb"),
            include_str!("../../tests/data/hub/furan_amide_noh.xyz"),
        ),
        (
            "Nc2ccc(-c1ncc[nH]1)cc2",
            include_str!("../../tests/data/hub/aniline_imidazole_noh.pdb"),
            include_str!("../../tests/data/hub/aniline_imidazole_noh.xyz"),
        ),
        (
            "O=C(NC1CC1)c2nccs2",
            include_str!("../../tests/data/hub/cyclopropyl_thiazole_noh.pdb"),
            include_str!("../../tests/data/hub/cyclopropyl_thiazole_noh.xyz"),
        ),
    ] {
        for (from, text) in [("pdb", pdb), ("xyz", xyz)] {
            let out = hub_convert(text, from, "smi", &HubOptions::default()).unwrap();
            assert_eq!(out.split_whitespace().next(), Some(expected), "{from}");
        }
    }
}
