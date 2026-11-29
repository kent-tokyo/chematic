//! Chemistry-level metamorphic check for the metadata-preserving edit API:
//! permuting atoms of an `AnnotatedMolecule`, with or without a prior
//! insert/remove round trip, never changes the canonical SMILES.

use chematic_core::AtomIdx;
use chematic_core::annotated::AnnotatedMolecule;
use chematic_smiles::{canonical_smiles, parse};

const CORPUS: &[&str] = &[
    "N[C@@H](C)C(=O)O",
    "F/C=C/Cl",
    "F/C=C\\Cl",
    "C[C@H]1CC[C@@H](C)CC1",
    "c1ccc2c(c1)[nH]c1ccccc12",
    "[2H][C@](F)(Cl)Br",
    "CC=[C@AL1]=C(C)F",
    "Cl[Pt@SP1](Cl)(N)N",
    "F[P@TB1](Cl)(Br)(I)N",
    "O=C1N[C@@H](Cc2ccccc2)C(=O)N[C@H]1C",
    "[CH3:1][C@H:2]([OH:3])[CH2:4][NH2:5]",
    "C1CC2CCC1N2",
];

fn shuffled(n: usize, seed: u64) -> Vec<AtomIdx> {
    let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
    let mut order: Vec<AtomIdx> = (0..n as u32).map(AtomIdx).collect();
    for i in (1..n).rev() {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        order.swap(i, (state % (i as u64 + 1)) as usize);
    }
    order
}

#[test]
fn permutations_preserve_canonical_smiles() {
    for smiles in CORPUS {
        let mol = parse(smiles).unwrap();
        let expected = canonical_smiles(&mol);
        let doc = AnnotatedMolecule::new(mol, 0);
        for seed in 0..50 {
            let order = shuffled(doc.molecule().atom_count(), seed);
            let (out, _) = doc.renumber_atoms(&order).unwrap();
            assert_eq!(
                canonical_smiles(out.molecule()),
                expected,
                "{smiles} seed {seed}"
            );
        }
    }
}

#[test]
fn insert_then_remove_preserves_canonical_smiles() {
    for smiles in CORPUS {
        let mol = parse(smiles).unwrap();
        let expected = canonical_smiles(&mol);
        let doc = AnnotatedMolecule::new(mol, 0);
        let guest = AnnotatedMolecule::new(parse("C[C@H](O)CC").unwrap(), 1);
        let (joined, _) = doc.insert_molecule(&guest).unwrap();
        let n = doc.molecule().atom_count() as u32;
        let order = shuffled(joined.molecule().atom_count(), u64::from(n));
        let (moved, map) = joined.renumber_atoms(&order).unwrap();
        let guests: Vec<AtomIdx> = (n..joined.molecule().atom_count() as u32)
            .map(|a| map.map.atom(AtomIdx(a)).unwrap())
            .collect();
        let (back, _) = moved.remove_atoms(&guests).unwrap();
        assert_eq!(canonical_smiles(back.molecule()), expected, "{smiles}");
    }
}

/// The example in docs/reference/metadata-preserving-edits.md.
#[test]
fn documented_example() {
    use chematic_core::annotated::{Conformer, SGroup};
    let mol = parse("CC(=O)O").unwrap();
    let mut doc = AnnotatedMolecule::new(mol, 0);
    doc.set_property("_Name", "acetic acid");
    doc.set_atom_property(AtomIdx(2), "label", "carbonyl O");
    doc.add_conformer(Conformer {
        is_3d: false,
        points: vec![[0.0; 3]; 4],
    })
    .unwrap();
    doc.add_sgroup(SGroup {
        kind: "SUP".into(),
        atoms: vec![AtomIdx(1), AtomIdx(2), AtomIdx(3)],
        bonds: vec![],
        parent: None,
        fields: vec![("label".into(), "COOH".into())],
    })
    .unwrap();

    let identity = [AtomIdx(0), AtomIdx(1), AtomIdx(2), AtomIdx(3)];
    let (same, _) = doc.renumber_atoms(&identity).unwrap();
    assert_eq!(same.property("_Name"), Some("acetic acid"));
    assert_eq!(same.sgroups().len(), 1);

    let reverse = [AtomIdx(3), AtomIdx(2), AtomIdx(1), AtomIdx(0)];
    let (moved, outcome) = doc.renumber_atoms(&reverse).unwrap();
    let o = outcome.map.atom(AtomIdx(2)).unwrap();
    assert_eq!(moved.atom_property(o, "label"), Some("carbonyl O"));
    assert_eq!(moved.atom_source(o).unwrap().index, 2);
}
