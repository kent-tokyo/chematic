//! A wiggly bond (V2000 stereo 4, V3000 `CFG=2` on a single bond) declares
//! the configuration at its narrow end explicitly unknown. It survives a
//! MOL round trip and is never reused as a neighbouring centre's wedge
//! (RDKit 2027.03 behaviour, RDKit PR 9637).

use chematic_mol::{parse_mol_with_coords, write_mol_v3000, write_mol_with_coords};

/// Bond rows of a V2000 block: (atom1, atom2, type, stereo).
fn bond_rows(block: &str) -> Vec<(u32, u32, u32, u32)> {
    let lines: Vec<&str> = block.lines().collect();
    let counts = lines[3];
    let atoms: usize = counts[0..3].trim().parse().unwrap();
    let bonds: usize = counts[3..6].trim().parse().unwrap();
    lines[4 + atoms..4 + atoms + bonds]
        .iter()
        .map(|l| {
            let f = |r: std::ops::Range<usize>| l[r].trim().parse::<u32>().unwrap();
            (f(0..3), f(3..6), f(6..9), f(9..12))
        })
        .collect()
}

// 2-bromo-2-chloro... : C1 (centre) with wiggly bond to C2, neighbours F, Cl, Br.
const WIGGLY_AT_CENTRE: &str = "
  test

  5  4  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0
    1.3000    0.7500    0.0000 C   0  0
   -1.3000    0.7500    0.0000 F   0  0
    0.0000   -1.5000    0.0000 Cl  0  0
    0.0000    1.0000    0.0000 Br  0  0
  1  2  1  4
  1  3  1  0
  1  4  1  0
  1  5  1  0
M  END
";

#[test]
fn wiggly_bond_survives_v2000_round_trip() {
    let (mol, meta, coords) = parse_mol_with_coords(WIGGLY_AT_CENTRE).unwrap();
    let out = write_mol_with_coords(&mol, &meta, &coords);
    let rows = bond_rows(&out);
    assert!(rows.contains(&(1, 2, 1, 4)), "{out}");
    // Nothing else is wedged: the centre is explicitly unknown.
    assert_eq!(rows.iter().filter(|r| r.3 != 0).count(), 1, "{out}");
    // And again.
    let (mol2, meta2, coords2) = parse_mol_with_coords(&out).unwrap();
    assert_eq!(
        bond_rows(&write_mol_with_coords(&mol2, &meta2, &coords2)),
        rows
    );
}

#[test]
fn wiggly_bond_is_written_as_v3000_cfg2() {
    let (mol, meta, coords) = parse_mol_with_coords(WIGGLY_AT_CENTRE).unwrap();
    let out = write_mol_v3000(&mol, &meta, &coords);
    let cfg2: Vec<&str> = out.lines().filter(|l| l.contains("CFG=2")).collect();
    assert_eq!(cfg2.len(), 1, "{out}");
    assert!(cfg2[0].contains(" 1 1 2 CFG=2"), "{out}");
}

// A defined centre (C2, wedge to H-less methyl) next to a wiggly bond that
// starts at C1: the wedge must not move onto the wiggly bond.
const WIGGLY_NEXT_TO_DEFINED_CENTRE: &str = "
  test

  7  6  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0
    1.2990    0.7500    0.0000 C   0  0
    2.5981    0.0000    0.0000 O   0  0
    1.2990    2.2500    0.0000 C   0  0
   -1.2990    0.7500    0.0000 F   0  0
    0.0000   -1.5000    0.0000 Cl  0  0
    3.8971    0.7500    0.0000 C   0  0
  1  2  1  4
  2  3  1  0
  2  4  1  1
  1  5  1  0
  1  6  1  0
  3  7  1  0
M  END
";

#[test]
fn wedges_avoid_wiggly_bonds() {
    let (mol, meta, coords) = parse_mol_with_coords(WIGGLY_NEXT_TO_DEFINED_CENTRE).unwrap();
    let out = write_mol_with_coords(&mol, &meta, &coords);
    let rows = bond_rows(&out);
    assert!(rows.contains(&(1, 2, 1, 4)), "{out}");
    let wedges: Vec<_> = rows.iter().filter(|r| matches!(r.3, 1 | 6)).collect();
    assert_eq!(wedges.len(), 1, "{out}");
    assert_eq!(wedges[0].0, 2, "{out}");
    assert_ne!(wedges[0].1, 1, "{out}");
}

#[test]
fn v3000_wiggly_bond_reaches_v2000_once() {
    let (mol, meta, coords) = parse_mol_with_coords(WIGGLY_AT_CENTRE).unwrap();
    let v3k = write_mol_v3000(&mol, &meta, &coords);
    let (mol3, meta3, coords3) = chematic_mol::parse_mol_v3000_with_coords(&v3k).unwrap();
    let again = write_mol_v3000(&mol3, &meta3, &coords3);
    assert_eq!(again.matches("CFG=2").count(), 1, "{again}");
    let v2k = write_mol_with_coords(&mol3, &chematic_mol::MolMetadata::default(), &coords3);
    assert!(bond_rows(&v2k).contains(&(1, 2, 1, 4)), "{v2k}");
}
