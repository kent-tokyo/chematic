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
        let partners = line[11..]
            .as_bytes()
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
            let partners: Vec<_> = line[11..]
                .as_bytes()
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
