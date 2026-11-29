//! Structural limits of Tinker XYZ records: empty atom lists, neighbor
//! limits, degenerate cells, oversized headers and oversized JSON.

use chematic_mol::{TinkerAtom, TinkerCell, TinkerXyz, tinker_xyz_from_json, write_tinker_xyz};

fn atom(index: usize, neighbors: Vec<usize>) -> TinkerAtom {
    TinkerAtom {
        index,
        name: "C".to_string(),
        position_angstrom: [index as f64, 0.0, 0.0],
        atom_type: 1,
        neighbors,
    }
}

fn record(atoms: Vec<TinkerAtom>) -> TinkerXyz {
    TinkerXyz {
        title: "t".to_string(),
        cell: None,
        atoms,
    }
}

fn detail(result: Result<impl std::fmt::Debug, chematic_mol::TinkerError>) -> String {
    result.expect_err("must be refused").detail
}

#[test]
fn empty_atom_list_is_refused() {
    assert!(detail(record(vec![]).validate()).contains("atom count"));
}

#[test]
fn too_many_neighbors_is_refused() {
    let mut atoms = vec![atom(1, (2..=66).collect())];
    atoms.extend((2..=66).map(|i| atom(i, vec![1])));
    assert!(detail(record(atoms).validate()).contains("neighbor count"));
}

#[test]
fn flat_cell_angle_is_refused() {
    let mut r = record(vec![atom(1, vec![])]);
    r.cell = Some(TinkerCell {
        lengths_angstrom: [10.0, 10.0, 10.0],
        angles_degrees: [90.0, 90.0, 180.0],
    });
    assert!(detail(r.validate()).contains("strictly between 0 and 180"));
}

#[test]
fn header_longer_than_a_line_is_refused_on_write() {
    let mut r = record(vec![atom(1, vec![])]);
    r.title = "x".repeat(65_536);
    assert!(detail(write_tinker_xyz(&r)).contains("header exceeds"));
}

#[test]
fn oversized_json_is_refused_before_parsing() {
    let json = " ".repeat((64 << 20) + 1);
    assert!(detail(tinker_xyz_from_json(&json)).contains("byte limit"));
}
