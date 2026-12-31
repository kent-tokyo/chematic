//! Double bonds of distorted 3D structures. The E/Z reading must not depend on
//! which substituent of an end comes first.

/// PDB ligand MVH in 4TUN (CC0): one substituent sticks 80 degrees out of the
/// alkene plane.
const PERMUTED: &str = r"

  referee         3D

 13 12  0  0  1  0  0  0  0  0999 V2000
   -7.5640   14.8480    0.5090 O   0  0  0  0  0  0  0  0  0  0  0  0
   -6.5130   13.8940    3.3750 C   0  0  0  0  0  0  0  0  0  0  0  0
   -4.4970   17.1650    5.3780 O   0  0  0  0  0  0  0  0  0  0  0  0
   -3.6140   17.6260    6.3840 C   0  0  0  0  0  0  0  0  0  0  0  0
   -8.6280   16.8760    0.5550 N   0  0  0  0  0  0  0  0  0  0  0  0
   -6.0620   15.2890    2.8990 C   0  0  0  0  0  0  0  0  0  0  0  0
   -3.9500   16.0450    4.2510 P   0  0  0  0  0  0  0  0  0  0  0  0
   -7.2600   16.1590    2.4700 C   0  0  0  0  0  0  0  0  0  0  0  0
   -9.2560   16.7680   -0.7590 C   0  0  0  0  0  0  0  0  0  0  0  0
   -5.5010   15.9420    4.0220 O   0  0  0  0  0  0  0  0  0  0  0  0
   -4.3050   14.5320    4.6260 O   0  0  0  0  0  0  0  0  0  0  0  0
   -3.9680   16.4930    2.8170 O   0  0  0  0  0  0  0  0  0  0  0  0
   -7.8280   15.8930    1.0650 C   0  0  0  0  0  0  0  0  0  0  0  0
  1 13  2  0
  2  6  1  0
  3  4  1  0
  3  7  1  0
  5  9  1  0
  5 13  1  0
  6  8  2  0
  6 10  1  0
  7 10  1  0
  7 11  1  0
  7 12  2  0
  8 13  1  0
M  END
";

#[test]
fn twisted_alkene_keeps_its_geometry() {
    let (mol, _) = chematic_mol::parse_mol(&PERMUTED[1..]).unwrap();
    let smiles = chematic_smiles::canonical_smiles(&mol);
    assert!(smiles.contains('/') || smiles.contains('\\'), "{smiles}");
}

type Arm = (f64, f64);

/// Canonical SMILES of FC(Cl)=C(Br)I along the z axis for all four orders of
/// the substituents. The arms are given in the plane across the double bond.
fn all_carrier_orders(f: Arm, cl: Arm, br: Arm, i: Arm) -> Vec<String> {
    let mut out = Vec::new();
    for swap_first in [false, true] {
        for swap_second in [false, true] {
            let mut first = [("F", f, -0.5), ("Cl", cl, -0.5)];
            let mut second = [("Br", br, 1.8), ("I", i, 1.8)];
            if swap_first {
                first.reverse();
            }
            if swap_second {
                second.reverse();
            }
            let mut atoms = vec![("C", (0.0, 0.0), 0.0), ("C", (0.0, 0.0), 1.3)];
            atoms.extend(first);
            atoms.extend(second);
            let mut block = String::from("\n  test            3D\n\n");
            block.push_str("  6  5  0  0  0  0  0  0  0  0999 V2000\n");
            for (element, (x, y), z) in atoms {
                block.push_str(&format!("{x:10.4}{y:10.4}{z:10.4} {element:<3} 0  0\n"));
            }
            block.push_str("  1  2  2  0\n  1  3  1  0\n  1  4  1  0\n");
            block.push_str("  2  5  1  0\n  2  6  1  0\nM  END\n");
            let (mol, _) = chematic_mol::parse_mol(&block).unwrap();
            out.push(chematic_smiles::canonical_smiles(&mol));
        }
    }
    out
}

fn is_marked(smiles: &str) -> bool {
    smiles.contains('/') || smiles.contains('\\')
}

#[test]
fn contradictory_carrier_pairs_leave_the_bond_unspecified() {
    // Every pair passes the alignment threshold, but F/Br says cis and
    // Cl/Br, which should then be trans, says cis as well.
    let all = all_carrier_orders((1.0, 2.0), (1.0, -2.0), (1.0, 0.0), (-1.0, 0.0));
    assert!(all.iter().all(|s| s == &all[0]), "{all:?}");
    assert!(!is_marked(&all[0]), "{all:?}");
}

#[test]
fn agreeing_carrier_pairs_give_one_answer_in_every_order() {
    let cis = all_carrier_orders((1.0, 0.1), (-1.0, 0.1), (1.0, 0.0), (-1.0, 0.0));
    let trans = all_carrier_orders((-1.0, 0.1), (1.0, 0.1), (1.0, 0.0), (-1.0, 0.0));
    // F is 80 degrees out of the plane; only Cl gives the geometry.
    let one_twisted = all_carrier_orders((0.17, 1.0), (-1.0, 0.1), (1.0, 0.0), (-1.0, 0.0));
    for all in [&cis, &trans, &one_twisted] {
        assert!(all.iter().all(|s| s == &all[0]), "{all:?}");
        assert!(is_marked(&all[0]), "{all:?}");
    }
    assert_ne!(cis[0], trans[0]);
    assert_eq!(cis[0], one_twisted[0]);
}
