//! Error texts of 3D stereo assignment and refusals of the strict PDB reader.

use chematic_3d::pdb::{PdbParseLimits, parse_pdb_atoms_strict};
use chematic_3d::stereo3d::StereoAssignment3DError;
use chematic_core::AtomIdx;

#[test]
fn stereo_assignment_errors_name_the_problem() {
    let count = StereoAssignment3DError::CoordinateCount {
        expected: 3,
        actual: 2,
    };
    assert_eq!(count.to_string(), "expected 3 coordinates, got 2");
    let finite = StereoAssignment3DError::NonFiniteCoordinate { atom: AtomIdx(4) };
    assert_eq!(finite.to_string(), "non-finite coordinate at atom 4");
}

#[test]
fn strict_pdb_refuses_each_damaged_field() {
    let line = "ATOM      1  CA  ALA A   1      11.104   6.134  -6.504  1.00  0.00           C";
    assert!(parse_pdb_atoms_strict(line, &PdbParseLimits::default()).is_ok());
    for (at, text) in [
        (6, "    x"),
        (22, "   x"),
        (30, "     nan"),
        (38, "     inf"),
        (46, "       x"),
        (54, "   nan"),
        (60, "     x"),
    ] {
        let mut damaged = line.to_string();
        damaged.replace_range(at..at + text.len(), text);
        assert!(
            parse_pdb_atoms_strict(&damaged, &PdbParseLimits::default()).is_err(),
            "{damaged}"
        );
    }
}
