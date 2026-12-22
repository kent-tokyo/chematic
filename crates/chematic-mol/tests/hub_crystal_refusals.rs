//! Degenerate lattices and SHELX disorder parts.

use chematic_mol::{HubOptions, hub_convert};

fn convert(text: &str, from: &str, to: &str) -> Result<String, String> {
    hub_convert(text, from, to, &HubOptions::default()).map_err(|e| e.to_string())
}

fn poscar(a: &str, b: &str) -> String {
    format!("x\n1.0\n{a}\n{b}\n0 0 1\nC\n1\nDirect\n0 0 0\n")
}

#[test]
fn singular_poscar_lattice_is_refused() {
    for (a, b) in [("1 0 0", "2 0 0"), ("0 0 0", "0 1 0")] {
        let error = convert(&poscar(a, b), "poscar", "cif").unwrap_err();
        assert!(error.contains("linearly dependent"), "{error}");
    }
}

#[test]
fn sharp_but_valid_cells_are_read() {
    // 0.1 degrees between a and b, and a left-handed cell.
    for (a, b) in [("10 0 0", "10 0.0175 0"), ("0 3 0", "3 0 0")] {
        let cif = convert(&poscar(a, b), "poscar", "cif").unwrap();
        assert!(!cif.contains("NaN"), "{cif}");
    }
}

fn shelx(first: i32, second: i32) -> String {
    format!(
        "TITL t\nCELL 0.71 10 10 10 90 90 90\nZERR 1 0 0 0 0 0 0\nLATT -1\nSFAC C H\nUNIT 4 4\n\
         PART {first}\nC1 1 0.10 0.10 0.10 10.5 0.05\nPART {second}\nC2 1 0.25 0.10 0.10 10.5 0.05\n\
         PART 0\nHKLF 4\nEND\n"
    )
}

#[test]
fn atoms_of_different_shelx_parts_are_not_bonded() {
    let smiles = |first, second| {
        let out = convert(&shelx(first, second), "ins", "smi").unwrap();
        out.split_whitespace().next().unwrap().to_string()
    };
    for (first, second) in [(1, 2), (-1, 1)] {
        assert!(smiles(first, second).contains('.'), "{first} {second}");
    }
    for (first, second) in [(0, 1), (1, 1), (2, 0)] {
        assert!(!smiles(first, second).contains('.'), "{first} {second}");
    }
}
