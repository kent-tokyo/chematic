use chematic_core::{AtomIdx, BondOrder};
use chematic_mol::{HubOptions, hub_convert, hub_read, parse_pdb_conect};

const PDB: &str = include_str!("../../../validation/rdkit_issues/pdb-conect/sulfur.pdb");

fn edges(m: &chematic_core::Molecule) -> Vec<(u32, u32, BondOrder)> {
    let mut edges: Vec<_> = m
        .bonds()
        .map(|(_, b)| (b.atom1.0.min(b.atom2.0), b.atom1.0.max(b.atom2.0), b.order))
        .collect();
    edges.sort_by_key(|(a, b, _)| (*a, *b));
    edges
}

#[test]
fn explicit_pdb_graph_survives_conversion_in_both_perception_settings() {
    let source = parse_pdb_conect(PDB).unwrap();
    for perceive_bonds in [true, false] {
        let options = HubOptions {
            pdb_explicit_connectivity: true,
            perceive_bonds,
            ..Default::default()
        };
        let frames = hub_read("pdb", PDB, &options).unwrap();
        assert_eq!(
            edges(&frames[0].graph(&options).unwrap()),
            edges(&source.molecule)
        );
        assert_eq!(
            frames[0].formal_charges,
            Some(vec![None, None, None, Some(-1), Some(-1), None])
        );
        let sdf = hub_convert(PDB, "pdb", "sdf", &options).unwrap();
        let read_options = HubOptions::default();
        let graph = hub_read("sdf", &sdf, &read_options)
            .unwrap()
            .remove(0)
            .molecule
            .unwrap();
        assert_eq!(edges(&graph), edges(&source.molecule));
        assert_eq!(graph.atom(AtomIdx(3)).charge, -1);
        assert_eq!(graph.neighbors(AtomIdx(5)).count(), 0);
    }
}

#[test]
fn absent_or_incomplete_conect_does_not_guess_edges() {
    let atoms = PDB
        .lines()
        .filter(|line| line.starts_with("HETATM"))
        .collect::<Vec<_>>()
        .join("\n");
    let options = HubOptions {
        pdb_explicit_connectivity: true,
        ..Default::default()
    };
    for (input, count) in [
        (format!("{atoms}\nEND\n"), 0),
        (format!("{atoms}\nCONECT   10   20\nEND\n"), 1),
    ] {
        let mol = hub_read("pdb", &input, &options)
            .unwrap()
            .remove(0)
            .graph(&options)
            .unwrap();
        assert_eq!(mol.bond_count(), count);
    }
}

#[test]
fn explicit_mode_rejects_unresolved_or_ambiguous_pdb() {
    let options = HubOptions {
        pdb_explicit_connectivity: true,
        ..Default::default()
    };
    assert!(
        hub_read(
            "pdb",
            &PDB.replace("CONECT   50   10", "CONECT   50  999"),
            &options
        )
        .is_err()
    );
    assert!(hub_read("pdb", &format!("MODEL        1\n{PDB}ENDMDL\n"), &options).is_err());
    let mut alternate = PDB.to_owned();
    alternate.replace_range(16..17, "B");
    assert!(hub_read("pdb", &alternate, &options).is_err());
    assert!(hub_read("xyz", "1\nx\nH 0 0 0\n", &options).is_err());
}
