//! Ideal square-planar, trigonal-bipyramidal and octahedral centres in every
//! neighbour order. RDKit 2026.09.3 `Chem.MolFromMolBlock` gives the same
//! canonical SMILES as chematic for all 1,728 blocks (48 SP, 240 TB,
//! 1,440 OH, both mirror images; the square plane is tilted, since a
//! CTAB with every z at zero reads as 2D); here each stereoisomer must get
//! exactly one canonical SMILES.

use crate::mol2000::read_mol_with_diagnostics;
use chematic_core::{AtomIdx, Chirality};

fn block(center: &str, rows: &[(&str, [f64; 3])], extra_h: usize) -> String {
    let atoms = 1 + rows.len() + extra_h;
    let bonds = rows.len() + extra_h;
    let mut text = format!(
        "\n     RDKit          3D\n\n{atoms:3}{bonds:3}  0  0  0  0  0  0  0  0999 V2000\n"
    );
    let atom = |sym: &str, p: [f64; 3]| {
        format!(
            "{:10.4}{:10.4}{:10.4} {sym:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n",
            p[0], p[1], p[2]
        )
    };
    text += &atom(center, [0.0; 3]);
    for (sym, p) in rows {
        text += &atom(sym, [p[0] * 2.0, p[1] * 2.0, p[2] * 2.0]);
    }
    for k in 0..extra_h {
        // Hydrogens bonded to the first ligand, far from the centre.
        text += &atom("H", [5.0 + k as f64, 5.0, 5.0]);
    }
    for i in 0..rows.len() {
        text += &format!("  1{:3}  1  0\n", i + 2);
    }
    for k in 0..extra_h {
        text += &format!("  2{:3}  1  0\n", rows.len() + 2 + k);
    }
    text + "M  END\n"
}

fn permutations(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for rest in permutations(n - 1) {
        for slot in 0..=rest.len() {
            let mut p = rest.clone();
            p.insert(slot, n - 1);
            out.push(p);
        }
    }
    out
}

fn canonical_for(
    center: &str,
    ligands: &[&str],
    shape: &[[f64; 3]],
    order: &[usize],
    mirror: f64,
) -> String {
    let rows: Vec<(&str, [f64; 3])> = ligands
        .iter()
        .zip(order)
        .map(|(&sym, &i)| (sym, [shape[i][0], shape[i][1], shape[i][2] * mirror]))
        .collect();
    let mol = read_mol_with_diagnostics(&block(center, &rows, 0))
        .unwrap()
        .mol;
    let tag = mol.atom(AtomIdx(0)).chirality;
    assert!(
        !matches!(
            tag,
            Chirality::None | Chirality::Clockwise | Chirality::CounterClockwise
        ),
        "{center} {order:?} {mirror}: {tag:?}"
    );
    chematic_smiles::rdkit_canonical_smiles(&mol).unwrap()
}

/// The stereoisomer an arrangement is: its trans pairs of ligands, and for
/// a chiral shape the handedness of one ligand from each pair (octahedral)
/// or of the first axial and first two equatorial ligands (trigonal
/// bipyramid), ligands taken in name order.
fn isomer_key(points: &[[f64; 3]]) -> (Vec<(usize, usize)>, bool) {
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let mut pairs = Vec::new();
    for i in 0..points.len() {
        for j in (i + 1)..points.len() {
            if dot(points[i], points[j]) < -0.9 {
                pairs.push((i, j));
            }
        }
    }
    let triple = |a: usize, b: usize, c: usize| {
        let (u, v, w) = (points[a], points[b], points[c]);
        let cross = [
            v[1] * w[2] - v[2] * w[1],
            v[2] * w[0] - v[0] * w[2],
            v[0] * w[1] - v[1] * w[0],
        ];
        dot(u, cross) > 0.0
    };
    let handed = match points.len() {
        6 => triple(pairs[0].0, pairs[1].0, pairs[2].0),
        5 => {
            let (axial, _) = pairs[0];
            let equatorial: Vec<usize> = (0..5)
                .filter(|&i| i != pairs[0].0 && i != pairs[0].1)
                .collect();
            triple(axial, equatorial[0], equatorial[1])
        }
        _ => false,
    };
    (pairs, handed)
}

/// Centre element, ligands, ideal positions, number of stereoisomers.
type Shape = (&'static str, &'static [&'static str], Vec<[f64; 3]>, usize);

#[test]
fn every_neighbour_order_gives_one_tag_per_isomer() {
    let s3 = 3f64.sqrt() / 2.0;
    let shapes: [Shape; 3] = [
        (
            "Pt",
            &["F", "Cl", "Br", "I"],
            vec![
                [1.0, 0.0, 0.0],
                [0.0, 0.6, 0.8],
                [-1.0, 0.0, 0.0],
                [0.0, -0.6, -0.8],
            ],
            3,
        ),
        (
            "P",
            &["F", "Cl", "Br", "I", "S"],
            vec![
                [0.0, 0.0, 1.0],
                [0.0, 0.0, -1.0],
                [1.0, 0.0, 0.0],
                [-0.5, s3, 0.0],
                [-0.5, -s3, 0.0],
            ],
            20,
        ),
        (
            "W",
            &["F", "Cl", "Br", "I", "S", "Se"],
            vec![
                [1.0, 0.0, 0.0],
                [-1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, -1.0, 0.0],
                [0.0, 0.0, 1.0],
                [0.0, 0.0, -1.0],
            ],
            30,
        ),
    ];
    for (center, ligands, shape, isomers) in shapes {
        let mut by_key = std::collections::HashMap::new();
        let mut by_smiles = std::collections::HashMap::new();
        for order in permutations(shape.len()) {
            for mirror in [1.0, -1.0] {
                let smiles = canonical_for(center, ligands, &shape, &order, mirror);
                let points: Vec<[f64; 3]> = order
                    .iter()
                    .map(|&i| [shape[i][0], shape[i][1], shape[i][2] * mirror])
                    .collect();
                let key = isomer_key(&points);
                let known = by_key.entry(key.clone()).or_insert_with(|| smiles.clone());
                assert_eq!(&smiles, known, "{center} {order:?} {mirror}");
                let known = by_smiles.entry(smiles).or_insert_with(|| key.clone());
                assert_eq!(&key, known, "{center} {order:?} {mirror}");
            }
        }
        assert_eq!(by_key.len(), isomers, "{center}");
    }
}

#[test]
fn partial_shapes_and_implicit_hydrogens_stay_untagged() {
    // T-shape (three neighbours, one trans pair), see-saw (four, one pair)
    // and square pyramid (five, two pairs): RDKit tags them with partial
    // permutations chematic does not store.
    let t_shape = [
        ("F", [1.0, 0.0, 0.0]),
        ("Cl", [-1.0, 0.0, 0.0]),
        ("Br", [0.0, 1.0, 0.0]),
    ];
    let see_saw = [
        ("F", [0.0, 0.0, 1.0]),
        ("Cl", [0.0, 0.0, -1.0]),
        ("Br", [1.0, 0.0, 0.0]),
        ("I", [-0.5, 0.87, 0.0]),
    ];
    let pyramid = [
        ("F", [1.0, 0.0, 0.0]),
        ("Cl", [-1.0, 0.0, 0.0]),
        ("Br", [0.0, 1.0, 0.0]),
        ("I", [0.0, -1.0, 0.0]),
        ("S", [0.0, 0.0, 1.0]),
    ];
    for rows in [&t_shape[..], &see_saw[..], &pyramid[..]] {
        let mol = read_mol_with_diagnostics(&block("Pt", rows, 0))
            .unwrap()
            .mol;
        assert_eq!(mol.atom(AtomIdx(0)).chirality, Chirality::None, "{rows:?}");
    }
    // A square-planar phosphorus keeps an implicit hydrogen (valence 5),
    // which has no slot in the stored order.
    let square = [
        ("C", [1.0, 0.0, 0.0]),
        ("Cl", [0.0, 0.6, 0.8]),
        ("Br", [-1.0, 0.0, 0.0]),
        ("I", [0.0, -0.6, -0.8]),
    ];
    let mol = read_mol_with_diagnostics(&block("P", &square, 0))
        .unwrap()
        .mol;
    assert_eq!(chematic_core::implicit_hcount(&mol, AtomIdx(0)), 1);
    assert_eq!(mol.atom(AtomIdx(0)).chirality, Chirality::None);
}

#[test]
fn zero_order_and_donated_dative_bonds_are_not_stereo_neighbours() {
    use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};
    let mut b = MoleculeBuilder::new();
    let metal = b.add_atom(Atom::new(Element::PT));
    let donor = b.add_atom(Atom::new(Element::N));
    let other = b.add_atom(Atom::new(Element::C));
    let zero = b.add_bond(metal, other, BondOrder::Zero).unwrap();
    let dative = b.add_bond(donor, metal, BondOrder::Dative).unwrap();
    let mol = b.build();
    assert!(!super::bond_affects_chirality(&mol, metal, zero));
    assert!(super::bond_affects_chirality(&mol, metal, dative));
    assert!(!super::bond_affects_chirality(&mol, donor, dative));
}
