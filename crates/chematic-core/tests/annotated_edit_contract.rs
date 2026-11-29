//! Metamorphic and property tests for the metadata-preserving edit contract
//! of `chematic_core::annotated::AnnotatedMolecule` (see its module docs).
//!
//! Random graphs carry a full set of annotations whose values encode the
//! original index, so every surviving object can be checked against what it
//! was before any sequence of edits.

use chematic_core::annotated::{
    AnnotatedMolecule, Conformer, EditError, SGroup, SGroupIndexField, SourceRef,
};
use chematic_core::{
    Atom, AtomIdx, BondIdx, BondOrder, Chirality, Element, MoleculeBuilder, StereoGroup,
    StereoGroupKind,
};

/// Small deterministic PRNG (xorshift64*), so failures are reproducible
/// without a dev-dependency.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    fn shuffle<T>(&mut self, v: &mut [T]) {
        for i in (1..v.len()).rev() {
            let j = self.below(i + 1);
            v.swap(i, j);
        }
    }
}

fn random_doc(rng: &mut Rng) -> AnnotatedMolecule {
    let n = 2 + rng.below(12);
    let mut b = MoleculeBuilder::new();
    for i in 0..n {
        let mut atom = Atom::new([Element::C, Element::N, Element::O][rng.below(3)]);
        atom.atom_map = (rng.below(2) == 0).then_some(i as u16 + 1);
        atom.isotope = (rng.below(5) == 0).then_some(13);
        b.add_atom(atom);
        if rng.below(3) == 0 {
            b.set_tag(AtomIdx(i as u32), Some(100 + i as u16));
        }
    }
    // Random spanning tree plus a few ring bonds.
    for i in 1..n {
        let j = rng.below(i);
        b.add_bond(AtomIdx(j as u32), AtomIdx(i as u32), BondOrder::Single)
            .unwrap();
    }
    for _ in 0..rng.below(3) {
        let (x, y) = (rng.below(n) as u32, rng.below(n) as u32);
        if x != y {
            let _ = b.add_bond(AtomIdx(x), AtomIdx(y), BondOrder::Double);
        }
    }
    let bond_count = b.bond_count();
    if bond_count > 1 {
        b.set_bond_direction(BondIdx(0), BondOrder::Up);
        b.set_bond_direction_anchor(BondIdx(0), AtomIdx(0));
        b.set_bond_stereo_unspecified(BondIdx(bond_count as u32 - 1));
    }
    // A chiral centre with a recorded neighbour frame and an enhanced group.
    let center = AtomIdx(rng.below(n) as u32);
    let frame: Vec<u32> = b.atom_neighbors(center).map(|(_, a)| a.0).collect();
    b.set_stereo_neighbor_order(center, frame);
    b.add_stereo_group_with_bonds(
        StereoGroup::new(StereoGroupKind::Or(1), vec![center]),
        vec![BondIdx(0)],
    );
    let mut mol = b.build();
    mol.set_chirality(center, Chirality::Clockwise);

    let mut doc = AnnotatedMolecule::new(mol, 7);
    doc.set_property("_Name", "random");
    doc.set_property("activity", "1.5");
    for i in 0..n as u32 {
        doc.set_atom_property(AtomIdx(i), "id", i.to_string());
    }
    for i in 0..bond_count as u32 {
        doc.set_bond_property(BondIdx(i), "bid", i.to_string());
    }
    for is_3d in [false, true] {
        let points = (0..n)
            .map(|i| {
                [
                    i as f64,
                    2.0 * i as f64,
                    if is_3d { 0.5 * i as f64 } else { 0.0 },
                ]
            })
            .collect();
        doc.add_conformer(Conformer { is_3d, points }).unwrap();
    }
    for g in 0..1 + rng.below(3) {
        let mut atoms: Vec<AtomIdx> = (0..n as u32).map(AtomIdx).collect();
        rng.shuffle(&mut atoms);
        atoms.truncate(1 + rng.below(n));
        doc.add_sgroup(SGroup {
            kind: ["SUP", "SRU", "DAT"][g % 3].into(),
            atoms,
            bonds: vec![BondIdx(rng.below(bond_count) as u32)],
            parent: g.checked_sub(1),
            fields: vec![("label".into(), format!("g{g}"))],
        })
        .unwrap();
        // An attachment-point style pair (atom, leaving atom) plus a bond
        // reference, so edits must renumber index-bearing fields too.
        let mut pick = || AtomIdx(rng.below(n) as u32);
        let field = SGroupIndexField {
            key: "SAP".into(),
            atoms: vec![Some(pick()), Some(pick()), None],
            bonds: vec![Some(BondIdx(rng.below(bond_count) as u32))],
            text: format!("g{g}"),
        };
        doc.add_sgroup_index_field(g, field).unwrap();
    }
    doc
}

/// Every observable field, in a comparable form.
fn snapshot(doc: &AnnotatedMolecule) -> String {
    let m = doc.molecule();
    let mut s = String::new();
    use std::fmt::Write;
    writeln!(s, "props {:?}", doc.properties()).unwrap();
    for (i, atom) in m.atoms() {
        writeln!(
            s,
            "atom {i:?} {atom:?} nb={:?} tag={:?} label={:?} frame={:?} props={:?} src={:?}",
            m.neighbor_slice(i),
            m.atom_tag(i),
            m.wildcard_label(i),
            m.stereo_neighbor_order(i),
            doc.atom_properties(i),
            doc.atom_source(i),
        )
        .unwrap();
    }
    for (i, bond) in m.bonds() {
        writeln!(
            s,
            "bond {i:?} {:?}-{:?} {:?} dir={:?} anchor={:?} unspec={} props={:?} src={:?}",
            bond.atom1,
            bond.atom2,
            bond.order,
            m.bond_direction(i),
            m.bond_direction_anchor(i),
            m.bond_stereo_is_unspecified(i),
            doc.bond_properties(i),
            doc.bond_source(i),
        )
        .unwrap();
    }
    for (g, group) in m.stereo_groups().iter().enumerate() {
        writeln!(s, "stereo {group:?} {:?}", m.stereo_group_bond_indices(g)).unwrap();
    }
    writeln!(s, "rdkit order {:?}", m.rdkit_bond_order()).unwrap();
    writeln!(s, "conformers {:?}", doc.conformers()).unwrap();
    writeln!(s, "sgroups {:?}", doc.sgroups()).unwrap();
    for g in 0..doc.sgroups().len() {
        writeln!(s, "sgroup refs {g} {:?}", doc.sgroup_index_fields(g)).unwrap();
    }
    s
}

fn identity(doc: &AnnotatedMolecule) -> Vec<AtomIdx> {
    (0..doc.molecule().atom_count() as u32)
        .map(AtomIdx)
        .collect()
}

fn random_order(rng: &mut Rng, doc: &AnnotatedMolecule) -> Vec<AtomIdx> {
    let mut order = identity(doc);
    rng.shuffle(&mut order);
    order
}

/// Each surviving object still carries exactly the annotations of the
/// original object its source reference names.
fn assert_traceable(original: &AnnotatedMolecule, doc: &AnnotatedMolecule) {
    let m = doc.molecule();
    let om = original.molecule();
    for (i, atom) in m.atoms() {
        let src = doc.atom_source(i).expect("every atom keeps its source");
        assert_eq!(src.input, 7);
        let old = AtomIdx(src.index);
        assert_eq!(atom, om.atom(old));
        assert_eq!(m.atom_tag(i), om.atom_tag(old));
        assert_eq!(
            doc.atom_property(i, "id"),
            Some(src.index.to_string().as_str())
        );
        // A chiral frame only names current neighbours, in original order.
        if let Some(frame) = m.stereo_neighbor_order(i) {
            let original_frame = om.stereo_neighbor_order(old).unwrap();
            let mut cursor = original_frame.iter();
            for nb in frame.iter().filter(|nb| **nb < u32::MAX - 1) {
                let source = doc.atom_source(AtomIdx(*nb)).unwrap().index;
                if om.bond_between(old, AtomIdx(source)).is_some() {
                    assert!(
                        m.bond_between(i, AtomIdx(*nb)).is_some(),
                        "stale frame entry"
                    );
                }
                assert!(cursor.any(|o| *o == source), "frame order changed");
            }
        }
        for (c, oc) in doc.conformers().iter().zip(original.conformers()) {
            assert_eq!(c.points[i.0 as usize], oc.points[src.index as usize]);
        }
    }
    for (i, bond) in m.bonds() {
        let src = doc.bond_source(i).expect("every bond keeps its source");
        let old = om.bond(BondIdx(src.index));
        assert_eq!(
            doc.bond_property(i, "bid"),
            Some(src.index.to_string().as_str())
        );
        let ends = |a: AtomIdx| doc.atom_source(a).unwrap().index;
        assert_eq!(
            (ends(bond.atom1), ends(bond.atom2)),
            (old.atom1.0, old.atom2.0)
        );
        assert_eq!(bond.order, old.order);
        assert_eq!(m.bond_direction(i), om.bond_direction(BondIdx(src.index)));
    }
    assert_eq!(doc.properties(), original.properties());
    for g in doc.sgroups() {
        let label = &g.fields[0].1;
        let og = original
            .sgroups()
            .iter()
            .find(|o| &o.fields[0].1 == label)
            .expect("S-group fields survive");
        assert_eq!(g.kind, og.kind);
        for a in &g.atoms {
            assert!(
                og.atoms
                    .contains(&AtomIdx(doc.atom_source(*a).unwrap().index))
            );
        }
        for b in &g.bonds {
            assert!(
                og.bonds
                    .contains(&BondIdx(doc.bond_source(*b).unwrap().index))
            );
        }
        if let Some(p) = g.parent {
            assert!(p < doc.sgroups().len());
        }
    }
    // Index-bearing fields still name the original atoms and bonds (or
    // `None` once removed).
    for (gi, g) in doc.sgroups().iter().enumerate() {
        let label = &g.fields[0].1;
        let og = original
            .sgroups()
            .iter()
            .position(|o| &o.fields[0].1 == label)
            .unwrap();
        let fields = doc.sgroup_index_fields(gi);
        let ofields = original.sgroup_index_fields(og);
        assert_eq!(fields.len(), ofields.len());
        for (f, of) in fields.iter().zip(ofields) {
            assert_eq!((&f.key, &f.text), (&of.key, &of.text));
            for (a, oa) in f.atoms.iter().zip(&of.atoms) {
                if let Some(a) = a {
                    assert_eq!(Some(AtomIdx(doc.atom_source(*a).unwrap().index)), *oa);
                }
            }
            for (b, ob) in f.bonds.iter().zip(&of.bonds) {
                if let Some(b) = b {
                    assert_eq!(Some(BondIdx(doc.bond_source(*b).unwrap().index)), *ob);
                }
            }
        }
    }
}

const CASES: u64 = 400;

#[test]
fn identity_permutation_is_a_no_op() {
    // RDKit (and COSMolKit 0.6.4) drop molecule properties and S-groups here.
    for seed in 1..=CASES {
        let doc = random_doc(&mut Rng(seed));
        let (out, outcome) = doc.renumber_atoms(&identity(&doc)).unwrap();
        assert_eq!(snapshot(&out), snapshot(&doc), "seed {seed}");
        assert!(outcome.dropped_sgroups.is_empty());
        assert_eq!(out.property("_Name"), Some("random"));
    }
}

#[test]
fn permutation_then_inverse_restores_the_document() {
    for seed in 1..=CASES {
        let mut rng = Rng(seed);
        let doc = random_doc(&mut rng);
        let order = random_order(&mut rng, &doc);
        let (moved, outcome) = doc.renumber_atoms(&order).unwrap();
        assert_traceable(&doc, &moved);
        let mut inverse = vec![AtomIdx(0); order.len()];
        for (new, old) in order.iter().enumerate() {
            inverse[old.0 as usize] = AtomIdx(new as u32);
            assert_eq!(outcome.map.atom(*old), Some(AtomIdx(new as u32)));
        }
        let (back, _) = moved.renumber_atoms(&inverse).unwrap();
        assert_eq!(snapshot(&back), snapshot(&doc), "seed {seed}");
    }
}

#[test]
fn renumbering_composes() {
    for seed in 1..=CASES {
        let mut rng = Rng(seed);
        let doc = random_doc(&mut rng);
        let p = random_order(&mut rng, &doc);
        let q = random_order(&mut rng, &doc);
        let (two_step, _) = doc
            .renumber_atoms(&p)
            .and_then(|(d, _)| d.renumber_atoms(&q))
            .unwrap();
        let pq: Vec<AtomIdx> = q.iter().map(|i| p[i.0 as usize]).collect();
        let (one_step, _) = doc.renumber_atoms(&pq).unwrap();
        assert_eq!(snapshot(&two_step), snapshot(&one_step), "seed {seed}");
    }
}

#[test]
fn removal_equals_extraction_of_the_complement() {
    for seed in 1..=CASES {
        let mut rng = Rng(seed);
        let doc = random_doc(&mut rng);
        let mut order = random_order(&mut rng, &doc);
        let removed = order.split_off(rng.below(order.len() + 1));
        let mut kept: Vec<AtomIdx> = order;
        kept.sort();
        let (a, oa) = doc.remove_atoms(&removed).unwrap();
        let (b, ob) = doc.extract_atoms(&kept).unwrap();
        assert_eq!(snapshot(&a), snapshot(&b), "seed {seed}");
        assert_eq!(oa, ob);
        assert_traceable(&doc, &a);
        for r in &removed {
            assert_eq!(oa.map.atom(*r), None);
        }
    }
}

#[test]
fn removal_then_renumber_commutes_with_renumber_then_removal() {
    for seed in 1..=CASES {
        let mut rng = Rng(seed);
        let doc = random_doc(&mut rng);
        let p = random_order(&mut rng, &doc);
        let removed: Vec<AtomIdx> = identity(&doc)
            .into_iter()
            .filter(|_| rng.below(3) == 0)
            .collect();
        // Path 1: renumber by p, remove the images of `removed`.
        let (moved, m1) = doc.renumber_atoms(&p).unwrap();
        let images: Vec<AtomIdx> = removed.iter().map(|a| m1.map.atom(*a).unwrap()).collect();
        let (path1, _) = moved.remove_atoms(&images).unwrap();
        // Path 2: extract the survivors directly in p's order.
        let survivors: Vec<AtomIdx> = p.iter().copied().filter(|a| !removed.contains(a)).collect();
        let (path2, _) = doc.extract_atoms(&survivors).unwrap();
        assert_eq!(snapshot(&path1), snapshot(&path2), "seed {seed}");
    }
}

#[test]
fn insertion_then_removal_of_the_inserted_atoms_restores_the_document() {
    for seed in 1..=CASES {
        let mut rng = Rng(seed);
        let doc = random_doc(&mut rng);
        let mut other = random_doc(&mut rng);
        // Inserted objects keep their own input id.
        for i in 0..other.molecule().atom_count() as u32 {
            other.set_atom_source(AtomIdx(i), Some(SourceRef { input: 9, index: i }));
        }
        let (joined, outcome) = doc.insert_molecule(&other).unwrap();
        let n = doc.molecule().atom_count() as u32;
        assert_eq!(
            joined.molecule().atom_count(),
            n as usize + other.molecule().atom_count()
        );
        assert_eq!(
            joined.sgroups().len(),
            doc.sgroups().len() + other.sgroups().len()
        );
        for (i, _) in other.molecule().atoms() {
            let new = outcome.map.atom(i).unwrap();
            assert_eq!(new.0, i.0 + n);
            assert_eq!(joined.atom_properties(new), other.atom_properties(i));
            assert_eq!(
                joined.atom_source(new),
                Some(SourceRef {
                    input: 9,
                    index: i.0
                })
            );
            assert_eq!(joined.molecule().atom(new), other.molecule().atom(i));
        }
        let inserted: Vec<AtomIdx> = (n..joined.molecule().atom_count() as u32)
            .map(AtomIdx)
            .collect();
        let (back, removal) = joined.remove_atoms(&inserted).unwrap();
        // The inserted S-groups had atom members only from `other`.
        assert_eq!(removal.dropped_sgroups.len(), other.sgroups().len());
        assert_eq!(snapshot(&back), snapshot(&doc), "seed {seed}");
    }
}

#[test]
fn sgroups_are_dropped_only_when_empty_and_always_reported() {
    let mut b = MoleculeBuilder::new();
    for _ in 0..4 {
        b.add_atom(Atom::new(Element::C));
    }
    for i in 0..3 {
        b.add_bond(AtomIdx(i), AtomIdx(i + 1), BondOrder::Single)
            .unwrap();
    }
    let mut doc = AnnotatedMolecule::new(b.build(), 0);
    let sgroup = |atoms: Vec<u32>, bonds: Vec<u32>, parent| SGroup {
        kind: "SUP".into(),
        atoms: atoms.into_iter().map(AtomIdx).collect(),
        bonds: bonds.into_iter().map(BondIdx).collect(),
        parent,
        fields: Vec::new(),
    };
    doc.add_sgroup(sgroup(vec![0], vec![], None)).unwrap(); // 0: dropped
    doc.add_sgroup(sgroup(vec![0, 3], vec![], Some(0))).unwrap(); // 1: shrinks
    doc.add_sgroup(sgroup(vec![], vec![], Some(1))).unwrap(); // 2: no members, kept
    doc.add_sgroup(sgroup(vec![], vec![0], None)).unwrap(); // 3: bond gone, dropped
    let (out, outcome) = doc.remove_atoms(&[AtomIdx(0)]).unwrap();
    assert_eq!(outcome.dropped_sgroups, vec![0, 3]);
    assert_eq!(out.sgroups().len(), 2);
    assert_eq!(out.sgroups()[0].atoms, vec![AtomIdx(2)]);
    assert_eq!(out.sgroups()[0].parent, None); // parent 0 was dropped
    assert_eq!(out.sgroups()[1].parent, Some(0)); // follows its renumbered parent
}

#[test]
fn failed_edits_leave_the_document_unchanged() {
    for seed in 1..=50 {
        let mut doc = random_doc(&mut Rng(seed));
        let before = snapshot(&doc);
        let n = doc.molecule().atom_count() as u32;
        let m = doc.molecule().bond_count() as u32;
        let short: Vec<AtomIdx> = (1..n).map(AtomIdx).collect();
        assert!(matches!(
            doc.apply_renumber_atoms(&short),
            Err(EditError::SizeMismatch { .. })
        ));
        let mut dup = identity(&doc);
        dup[0] = AtomIdx(n - 1);
        assert!(doc.apply_renumber_atoms(&dup).is_err());
        assert!(doc.apply_remove_atoms(&[AtomIdx(n)]).is_err());
        assert!(doc.apply_remove_atoms(&[AtomIdx(0), AtomIdx(0)]).is_err());
        assert!(doc.apply_remove_bonds(&[BondIdx(m)]).is_err());
        assert!(
            doc.apply_replace_atom(AtomIdx(n), Atom::new(Element::S))
                .is_err()
        );
        let bare = AnnotatedMolecule::new(MoleculeBuilder::new().build(), 1);
        assert_eq!(
            doc.apply_insert_molecule(&bare).unwrap_err(),
            EditError::ConformerMismatch
        );
        assert_eq!(snapshot(&doc), before, "seed {seed}");
    }
}

#[test]
fn invalid_annotations_are_refused_at_entry() {
    let mut doc = random_doc(&mut Rng(3));
    let n = doc.molecule().atom_count();
    assert!(matches!(
        doc.add_conformer(Conformer {
            is_3d: true,
            points: vec![[0.0; 3]; n + 1]
        }),
        Err(EditError::SizeMismatch { .. })
    ));
    let bad = |atoms, parent| SGroup {
        kind: "SUP".into(),
        atoms,
        bonds: Vec::new(),
        parent,
        fields: Vec::new(),
    };
    assert!(doc.add_sgroup(bad(vec![AtomIdx(n as u32)], None)).is_err());
    let next = doc.sgroups().len();
    assert!(doc.add_sgroup(bad(vec![], Some(next))).is_err());
}

#[test]
fn replace_atom_keeps_index_annotations_and_frame_when_still_chiral() {
    for seed in 1..=CASES {
        let doc = random_doc(&mut Rng(seed));
        let center = doc
            .molecule()
            .atoms()
            .find(|(_, a)| a.chirality != Chirality::None)
            .map(|(i, _)| i)
            .unwrap();
        let mut atom = doc.molecule().atom(center).clone();
        atom.element = Element::S;
        let out = doc.replace_atom(center, atom.clone()).unwrap();
        assert_eq!(out.molecule().atom(center), &atom);
        assert_eq!(
            out.molecule().stereo_neighbor_order(center),
            doc.molecule().stereo_neighbor_order(center)
        );
        assert_eq!(out.atom_properties(center), doc.atom_properties(center));
        assert_eq!(out.conformers(), doc.conformers());
        assert_eq!(out.sgroups(), doc.sgroups());
        atom.chirality = Chirality::None;
        let flat = doc.replace_atom(center, atom).unwrap();
        assert_eq!(flat.molecule().stereo_neighbor_order(center), None);
    }
}

#[test]
fn random_edit_sequences_stay_traceable() {
    for seed in 1..=CASES {
        let mut rng = Rng(seed);
        let original = random_doc(&mut rng);
        let mut doc = original.clone();
        for _ in 0..6 {
            let n = doc.molecule().atom_count();
            let m = doc.molecule().bond_count();
            match rng.below(3) {
                0 => {
                    let order = random_order(&mut rng, &doc);
                    doc.apply_renumber_atoms(&order).unwrap();
                }
                1 if n > 1 => {
                    doc.apply_remove_atoms(&[AtomIdx(rng.below(n) as u32)])
                        .unwrap();
                    assert_eq!(doc.molecule().atom_count(), n - 1);
                }
                _ if m > 0 => {
                    let victim = BondIdx(rng.below(m) as u32);
                    let source = doc.bond_source(victim);
                    let outcome = doc.apply_remove_bonds(&[victim]).unwrap();
                    assert_eq!(outcome.map.bond(victim), None);
                    assert_eq!(doc.molecule().bond_count(), m - 1);
                    assert_eq!(doc.molecule().atom_count(), n);
                    assert!((0..m as u32 - 1).all(|b| doc.bond_source(BondIdx(b)) != source));
                }
                _ => {}
            }
            assert_traceable(&original, &doc);
        }
    }
}

/// The bulk primitive agrees with the long-standing single-atom removal.
#[test]
fn retain_atoms_matches_with_atom_removed() {
    for seed in 1..=CASES {
        let mut rng = Rng(seed);
        let doc = random_doc(&mut rng);
        let m = doc.molecule();
        let victim = AtomIdx(rng.below(m.atom_count()) as u32);
        let (expected, expected_map) = m.with_atom_removed(victim);
        let keep: Vec<AtomIdx> = identity(&doc)
            .into_iter()
            .filter(|a| *a != victim)
            .collect();
        let (actual, map) = m.retain_atoms(&keep, &[]).unwrap();
        assert_eq!(map.atoms, expected_map);
        let strip = |mol: &chematic_core::Molecule| {
            let doc = AnnotatedMolecule::new(mol.clone(), 0);
            snapshot(&doc)
                .lines()
                .filter(|l| !l.starts_with("rdkit order"))
                .collect::<Vec<_>>()
                .join("\n")
        };
        assert_eq!(strip(&actual), strip(&expected), "seed {seed}");
    }
}

/// Atom permutation through the bulk primitive equals `renumber_atoms`.
#[test]
fn retain_atoms_with_a_permutation_matches_renumber_atoms() {
    for seed in 1..=CASES {
        let mut rng = Rng(seed);
        let doc = random_doc(&mut rng);
        let order = random_order(&mut rng, &doc);
        let a = doc.molecule().renumber_atoms(&order).unwrap();
        let (b, _) = doc.molecule().retain_atoms(&order, &[]).unwrap();
        assert_eq!(
            snapshot(&AnnotatedMolecule::new(a, 0)),
            snapshot(&AnnotatedMolecule::new(b, 0)),
            "seed {seed}"
        );
    }
}
