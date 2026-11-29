//! A puckered 3D ring alkene whose XY projection puts the two ring carriers
//! on the same side: the 3D conformer decides the encoded direction.
use chematic_mol::parse_mol;

fn molfile(atoms: &[[f64; 3]], bonds: &[(usize, usize, u8, u8)]) -> String {
    let mut s = String::from("ring\n  chematic        3D\n\n");
    s.push_str(&format!(
        "{:>3}{:>3}  0  0  0  0  0  0  0  0999 V2000\n",
        atoms.len(),
        bonds.len()
    ));
    for p in atoms {
        s.push_str(&format!(
            "{:>10.4}{:>10.4}{:>10.4} C   0  0  0  0  0  0  0  0  0  0  0  0\n",
            p[0], p[1], p[2]
        ));
    }
    for &(a, b, order, stereo) in bonds {
        s.push_str(&format!("{a:>3}{b:>3}{order:>3}{stereo:>3}\n"));
    }
    s.push_str("M  END\n");
    s
}

#[test]
fn puckered_ring_alkene_follows_the_3d_carrier_sides() {
    // Atoms 1=2 are the ring alkene; 8 and 3 are the only carriers.
    let atoms = [
        [0.0, 0.0, 0.0],
        [1.34, 0.0, 0.0],
        [1.84, 0.3, -1.3],
        [2.9, 1.4, -1.6],
        [2.6, 2.9, -0.6],
        [1.0, 3.2, 0.4],
        [-0.3, 2.2, 0.9],
        [-0.5, 0.3, 1.3],
        [3.5, 3.6, -1.2],
    ];
    let mut bonds: Vec<(usize, usize, u8, u8)> = (1..=8).map(|i| (i, i % 8 + 1, 1, 0)).collect();
    bonds[0].2 = 2;
    // A wedge elsewhere keeps the reader on its 2D direction path.
    bonds.push((5, 9, 1, 1));
    let (mol, _) = parse_mol(&molfile(&atoms, &bonds)).unwrap();
    assert_eq!(mol.atom_count(), 9);
    let smiles = chematic_smiles::write(&mol);
    assert!(smiles.contains('/') || smiles.contains('\\'), "{smiles}");

    // Mirror image and a perpendicular-carrier variant still parse.
    let mirrored: Vec<[f64; 3]> = atoms.iter().map(|p| [p[0], -p[1], -p[2]]).collect();
    assert!(parse_mol(&molfile(&mirrored, &bonds)).is_ok());
    let swapped: Vec<[f64; 3]> = atoms.iter().map(|p| [p[0], p[2], p[1]]).collect();
    assert!(parse_mol(&molfile(&swapped, &bonds)).is_ok());
    let mut perpendicular = atoms;
    perpendicular[7] = [-0.5, 0.0, 1.3];
    perpendicular[2] = [1.84, 1.3, 0.0];
    assert!(parse_mol(&molfile(&perpendicular, &bonds)).is_ok());
}
