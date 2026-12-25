//! Expected strings are RDKit 2026.09.3's `MolToCXSmiles(MolFromSmiles(s))`.

use crate::{parse_cxsmiles, rdkit_cx_smiles};

fn rdkit_cx(input: &str) -> String {
    let cx = parse_cxsmiles(input).expect("parse");
    rdkit_cx_smiles(&cx.mol, &Default::default()).expect("write")
}

#[test]
fn biaryl_wedge_round_trips() {
    let s = "Cc1ccccc1-c1ccccc1C |wU:6.6|";
    assert_eq!(rdkit_cx(s), s);
}

#[test]
fn axes_sharing_an_atom_keep_the_parsed_bond_direction() {
    // The wedge for one axis sits on the other axis, which RDKit's parser
    // reverses; that orientation decides the written wedges.
    assert_eq!(
        rdkit_cx("Cc1ccccc1C(=O)c1ccccc1C |wD:7.7,wU:7.9|"),
        "Cc1ccccc1C(=O)c1ccccc1C |wD:7.7,7.9|"
    );
    assert_eq!(
        rdkit_cx("Cc1ccccc1C(=O)c1ccccc1C |wD:7.9,wU:7.7|"),
        "Cc1ccccc1C(=O)c1ccccc1C |wU:7.7,7.9|"
    );
}

#[test]
fn wedge_replaces_double_bond_direction() {
    assert_eq!(
        rdkit_cx("C/C=C/C=C/C(=O)N1CCN(c2nc(N)c3cc(OC)c(OC)cc3n2)CC1 |wU:5.4|"),
        "C/C=C/C=CC(=O)N1CCN(c2nc(N)c3cc(OC)c(OC)cc3n2)CC1 |wU:5.4|"
    );
}

#[test]
fn small_ring_bond_is_not_an_axis() {
    let cx = parse_cxsmiles("O=C1NCCN(c2cccnc2)N1 |wU:5.4|").expect("parse");
    assert_eq!(cx.mol.atropisomers().len(), 1);
    assert_eq!(
        rdkit_cx_smiles(&cx.mol, &Default::default()).expect("write"),
        "O=C1NCCN(c2cccnc2)N1 |wU:5.4|"
    );
}

#[test]
fn untagged_molecule_writes_no_wedges() {
    assert_eq!(rdkit_cx("Cc1ccccc1-c1ccccc1C"), "Cc1ccccc1-c1ccccc1C");
}

/// The wedge/hash bond lines of `rdkit_mol_block_2d` for a CXSMILES.
fn wedge_lines(input: &str) -> Vec<String> {
    let cx = parse_cxsmiles(input).expect("parse");
    crate::rdkit_mol_block_2d(&cx.mol)
        .expect("write")
        .lines()
        .filter(|l| l.len() == 12 && !l.ends_with(" 0"))
        .map(str::to_string)
        .collect()
}

// Expected lines: RDKit 2026.09.3 `MolToMolBlock` after `Compute2DCoords`
// for the same molecule with its parsed wedges cleared (whole blocks match).

#[test]
fn molblock_biaryl_wedge_follows_2d_coordinates() {
    assert_eq!(
        wedge_lines("Cc1ccccc1-c1ccccc1C |wU:6.6|"),
        ["  8 13  1  1"]
    );
    assert_eq!(
        wedge_lines("Cc1ccccc1-c1ccccc1C |wD:6.6|"),
        ["  7  2  1  1"]
    );
}

#[test]
fn molblock_prefers_a_ring_bond() {
    assert_eq!(
        wedge_lines("O=C(c1ccc(-n2ncc(=O)[nH]c2=O)cc1)c1ccccc1 |wD:1.1|"),
        [" 17 22  1  1"]
    );
}

#[test]
fn molblock_shared_wedge_keeps_first_axis_direction() {
    assert_eq!(
        wedge_lines("CN(N=O)c1ccccc1 |wU:1.1,1.3|"),
        ["  2  1  1  1"]
    );
}

#[test]
fn collinear_or_same_side_ligands_cannot_define_a_wedge() {
    use super::super::mol::{Atom, Bond, BondType, Mol};
    use super::{atropisomer_wedges, bond_orientation};

    let mut mol = Mol::default();
    for _ in 0..6 {
        let mut atom = Atom::new(6);
        atom.no_implicit = true;
        mol.add_atom(atom);
    }
    for (a, b) in [(0, 1), (0, 2), (0, 3), (1, 4), (1, 5)] {
        mol.add_bond(Bond::new(a, b, BondType::Single));
    }
    mol.atropisomers.push((0, true));
    let mut xy = [
        [0., 0.],
        [1., 0.],
        [-1., 1.],
        [-1., -1.],
        [2., 1.],
        [2., -1.],
    ];
    let wedges = |xy: &[[f64; 2]]| atropisomer_wedges(&mol, &mut bond_orientation(&mol), Some(xy));
    assert_eq!(wedges(&xy).len(), 1);
    xy[2][1] = 0.;
    assert_eq!(wedges(&xy).len(), 1);
    xy[3][1] = 0.;
    assert!(wedges(&xy).is_empty());
    xy[2][1] = 1.;
    xy[3][1] = 2.;
    assert!(wedges(&xy).is_empty());
    xy[1] = xy[0];
    assert!(wedges(&xy).is_empty());
}

#[test]
fn removing_one_reference_mirrors_an_axis_with_a_surviving_ligand() {
    use super::super::mol::{Atom, Bond, BondType, Mol};
    use chematic_core::{AtomIdx, Atropisomer};

    let mut source = crate::parse("FC(Cl)CBr").unwrap();
    let (axis, _) = source.bond_between(AtomIdx(1), AtomIdx(3)).unwrap();
    source.set_atropisomer(
        axis,
        Atropisomer {
            clockwise: true,
            references: [AtomIdx(0), AtomIdx(4)],
        },
    );
    let make_graph = |elements: &[u32], edges: &[(usize, usize)]| {
        let mut mol = Mol::default();
        for &element in elements {
            mol.add_atom(Atom::new(element));
        }
        for &(a, b) in edges {
            mol.add_bond(Bond::new(a, b, BondType::Single));
        }
        mol
    };

    let mut with_alternative = make_graph(&[6, 17, 6, 35], &[(0, 1), (0, 2), (2, 3)]);
    super::tag_atropisomers(&mut with_alternative, &source, &[1, 2, 3, 4]);
    assert_eq!(with_alternative.atropisomers, [(1, false)]);
    assert_eq!(with_alternative.atropisomer_begins, [(1, 0)]);

    let mut without_alternative = make_graph(&[6, 6, 35], &[(0, 1), (1, 2)]);
    super::tag_atropisomers(&mut without_alternative, &source, &[1, 3, 4]);
    assert!(without_alternative.atropisomers.is_empty());

    let mut no_axis = make_graph(&[6, 17, 6, 35], &[(0, 1), (2, 3)]);
    super::tag_atropisomers(&mut no_axis, &source, &[1, 2, 3, 4]);
    assert!(no_axis.atropisomers.is_empty());
}
