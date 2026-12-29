use super::*;

fn smi(s: &str) -> Molecule {
    chematic_smiles::parse(s).unwrap()
}

fn statuses(d: &MolDiff) -> Vec<(&'static str, &'static str)> {
    d.aspects
        .iter()
        .map(|a| (a.aspect, a.status.as_str()))
        .collect()
}

fn status(source: &str, target: &str, aspect: &str) -> DiffStatus {
    let d = diff_molecules(&smi(source), &smi(target));
    d.status(aspect)
        .unwrap_or_else(|| panic!("{aspect} missing: {:?}", statuses(&d)))
}

#[test]
fn identical_and_reordered_molecules_are_the_same() {
    for (a, b) in [
        ("CCO", "OCC"),
        ("C[C@H](N)C(=O)O", "OC(=O)[C@H](C)N"),
        ("F/C=C/F", "F\\C=C\\F"),
        ("[13CH3]C(=O)[O-].[Na+]", "[Na+].[O-]C(=O)[13CH3]"),
        ("[CH3:1][OH:2]", "[OH:2][CH3:1]"),
    ] {
        let d = diff_molecules(&smi(a), &smi(b));
        assert!(d.same, "{a} vs {b}: {:?}", statuses(&d));
        assert_eq!(d.worst(), DiffStatus::Preserved, "{a} vs {b}");
    }
}

#[test]
fn representation_changes_are_normalized() {
    let d = diff_molecules(&smi("c1ccccc1O"), &smi("C1=CC=CC=C1O"));
    assert!(d.same);
    assert_eq!(d.status("bond_orders"), Some(DiffStatus::Normalized));
    let d = diff_molecules(&smi("[H]OC([H])([H])[H]"), &smi("CO"));
    assert!(d.same, "{:?}", statuses(&d));
    assert_eq!(d.status("hydrogens"), Some(DiffStatus::Normalized));
}

#[test]
fn stereo_loss_change_and_inference() {
    assert_eq!(
        status("C[C@H](N)O", "CC(N)O", "tetrahedral_stereo"),
        DiffStatus::Lost
    );
    assert_eq!(
        status("C[C@H](N)O", "C[C@@H](N)O", "tetrahedral_stereo"),
        DiffStatus::Changed
    );
    assert_eq!(
        status("CC(N)O", "C[C@H](N)O", "tetrahedral_stereo"),
        DiffStatus::Inferred
    );
    assert_eq!(
        status("F/C=C/F", "FC=CF", "double_bond_stereo"),
        DiffStatus::Lost
    );
    assert_eq!(
        status("F/C=C/F", "F/C=C\\F", "double_bond_stereo"),
        DiffStatus::Changed
    );
    let d = diff_molecules(&smi("F/C=C/F"), &smi("F/C=C\\F"));
    assert_eq!(d.status("tetrahedral_stereo"), Some(DiffStatus::Preserved));
    let lost = d
        .aspects
        .iter()
        .find(|a| a.aspect == "double_bond_stereo")
        .unwrap();
    assert_eq!(lost.source_atoms, vec![1, 2]);
}

#[test]
fn constitution_changes_name_the_atoms() {
    let d = diff_molecules(&smi("CC(=O)[O-]"), &smi("CC(=O)O"));
    assert_eq!(d.status("charges"), Some(DiffStatus::Changed));
    assert_eq!(d.status("hydrogens"), Some(DiffStatus::Changed));
    let charges = d.aspects.iter().find(|a| a.aspect == "charges").unwrap();
    assert_eq!(charges.source_atoms, vec![3]);
    let d = diff_molecules(&smi("C=CC"), &smi("CCC"));
    assert_eq!(d.status("bond_orders"), Some(DiffStatus::Changed));
    assert_eq!(d.status("connectivity"), Some(DiffStatus::Preserved));
    let d = diff_molecules(&smi("CCO"), &smi("COC"));
    assert_eq!(d.status("connectivity"), Some(DiffStatus::Changed));
    assert_eq!(d.status("charges"), Some(DiffStatus::Unverified));
    assert_eq!(status("CCO", "CC", "atoms"), DiffStatus::Lost);
    assert_eq!(status("CCO", "CCN", "atoms"), DiffStatus::Changed);
}

#[test]
fn isotopes_and_maps() {
    assert_eq!(status("[13CH4]", "C", "isotopes"), DiffStatus::Lost);
    assert_eq!(
        status("[13CH4]", "[14CH4]", "isotopes"),
        DiffStatus::Changed
    );
    assert_eq!(status("[CH4:1]", "C", "atom_maps"), DiffStatus::Lost);
    // Isotopes do not disturb the stereo comparison.
    let d = diff_molecules(&smi("[2H][C@](F)(Cl)Br"), &smi("[H][C@](F)(Cl)Br"));
    assert_eq!(d.status("isotopes"), Some(DiffStatus::Lost));
}

#[test]
fn symmetric_molecules_map_without_false_changes() {
    for s in [
        "OC(=O)CC(O)(CC(=O)O)C(=O)O",
        "C[C@H]1CC[C@@H](C)CC1",
        "c1ccc2ccccc2c1",
        "O=C([O-])c1ccccc1C(=O)O",
    ] {
        let m = smi(s);
        let shuffled = chematic_smiles::random_smiles(&m, 7);
        let d = diff_molecules(&m, &smi(&shuffled));
        assert!(d.same, "{s} vs {shuffled}: {:?}", statuses(&d));
    }
}

/// Every corpus molecule against a random respelling of itself, and against
/// its own canonical SMILES and Kekulé MOL block read back. The first 200
/// rows by default; `CHEM_DIFF_ROWS=10000` runs the whole corpus.
#[test]
fn corpus_respellings_are_the_same() {
    let rows: usize = std::env::var("CHEM_DIFF_ROWS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(200);
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
    );
    let text = std::fs::read_to_string(path).unwrap();
    let mut failures = Vec::new();
    let mut n = 0;
    for line in text.lines().take(rows) {
        let s = line.split_whitespace().next().unwrap_or("");
        let Ok(m) = chematic_smiles::parse(s) else {
            continue;
        };
        n += 1;
        let mut others = vec![chematic_smiles::random_smiles(&m, n as u64)];
        if let Ok(c) = chematic_smiles::rdkit_canonical_smiles(&m) {
            others.push(c);
        }
        for other in others {
            let Ok(o) = chematic_smiles::parse(&other) else {
                continue;
            };
            let d = diff_molecules(&m, &o);
            if !d.same {
                failures.push(format!("{s} vs {other}: {:?}", statuses(&d)));
            }
        }
        // A flipped stereocentre must be reported whenever it changes the
        // canonical isomeric SMILES.
        if let Some((idx, atom)) = m.atoms().find(|(_, a)| {
            matches!(
                a.chirality,
                chematic_core::Chirality::Clockwise | chematic_core::Chirality::CounterClockwise
            )
        }) {
            let mut flipped = m.clone();
            let inverted = if atom.chirality == chematic_core::Chirality::Clockwise {
                chematic_core::Chirality::CounterClockwise
            } else {
                chematic_core::Chirality::Clockwise
            };
            flipped.set_chirality(idx, inverted);
            let canon = |x: &Molecule| chematic_smiles::rdkit_canonical_smiles(x).ok();
            if canon(&flipped) != canon(&m) {
                let d = diff_molecules(&m, &flipped);
                if d.status("tetrahedral_stereo") != Some(DiffStatus::Changed) {
                    failures.push(format!("{s} flipped: {:?}", statuses(&d)));
                }
            }
        }
        let block = crate::write_mol(&m, &crate::MolMetadata::default());
        if let Ok((back, _)) = crate::parse_mol(&block) {
            let d = diff_molecules(&m, &back);
            if !d.same {
                failures.push(format!(
                    "{s} via MOL: {:?}",
                    d.differences().collect::<Vec<_>>()
                ));
            }
        }
    }
    eprintln!("{n} molecules, {} differences", failures.len());
    for f in failures.iter().take(40) {
        eprintln!("{f}");
    }
    assert!(failures.is_empty());
}

#[test]
fn status_names_are_lower_case() {
    let all = [
        (DiffStatus::Preserved, "preserved"),
        (DiffStatus::Normalized, "normalized"),
        (DiffStatus::Inferred, "inferred"),
        (DiffStatus::Unverified, "unverified"),
        (DiffStatus::Lost, "lost"),
        (DiffStatus::Changed, "changed"),
    ];
    for (status, name) in all {
        assert_eq!(status.as_str(), name);
    }
}

#[test]
fn stereo_without_cip_labels_is_counted_by_marks() {
    // A flipped centre writes `@@` for `@`: same number of marks, so it is
    // a change, not an inferred centre (strict would have accepted it).
    // Sulfoxide stereo: the canonical forms differ while no CIP label does.
    let lost = status("C[S@](=O)c1ccccc1", "CS(=O)c1ccccc1", "tetrahedral_stereo");
    let added = status("CS(=O)c1ccccc1", "C[S@](=O)c1ccccc1", "tetrahedral_stereo");
    let flipped = status(
        "C[S@](=O)c1ccccc1",
        "C[S@@](=O)c1ccccc1",
        "tetrahedral_stereo",
    );
    assert_eq!(lost, DiffStatus::Lost);
    assert_eq!(added, DiffStatus::Inferred);
    assert_eq!(flipped, DiffStatus::Changed);
}

#[test]
fn isotopes_and_maps_added_or_changed() {
    assert_eq!(status("CC", "[13CH3]C", "isotopes"), DiffStatus::Inferred);
    assert_eq!(status("CO", "[CH3:1]O", "atom_maps"), DiffStatus::Inferred);
    assert_eq!(
        status("[CH3:1]O", "[CH3:2]O", "atom_maps"),
        DiffStatus::Changed
    );
}

#[test]
fn stereo_is_lost_when_the_constitution_also_changes() {
    assert_eq!(
        status("C[C@H](N)O", "CC(N)[O-]", "tetrahedral_stereo"),
        DiffStatus::Lost
    );
    assert_eq!(
        status("CC(N)O", "C[C@H](N)[O-]", "tetrahedral_stereo"),
        DiffStatus::Unverified
    );
    let d = diff_molecules(&smi("*CO"), &smi("*CO"));
    assert!(d.same, "{:?}", statuses(&d));
}
#[test]
fn every_status_has_a_name_and_pairs_report_differences() {
    let names: Vec<&str> = [
        DiffStatus::Preserved,
        DiffStatus::Normalized,
        DiffStatus::Inferred,
        DiffStatus::Unverified,
        DiffStatus::Lost,
        DiffStatus::Changed,
    ]
    .iter()
    .map(|s| s.as_str())
    .collect();
    assert_eq!(
        names,
        [
            "preserved",
            "normalized",
            "inferred",
            "unverified",
            "lost",
            "changed"
        ]
    );
    // Each pair exercises a different comparison; the report must name at
    // least one difference and render every aspect.
    for (a, b) in [
        ("[13CH3]C", "CC"),
        ("CC", "[13CH3]C"),
        ("[13CH3]C", "[14CH3]C"),
        ("[13CH3][13CH3]", "[13CH3]C"),
        ("C[S@](=O)CC", "CS(=O)CC"),
        ("CS(=O)CC", "C[S@](=O)CC"),
        ("C[S@](=O)CC", "C[S@@](=O)CC"),
        ("C[C@H](N)O", "CC(N)CO"),
        ("CC(N)O", "C[C@H](N)CO"),
        ("F/C=C/F", "FC=CCF"),
        ("C[C@H](N)O.[13CH4]", "CC(N)O"),
        ("CCO", "CCN"),
        ("CCO", "CC"),
        ("C", "CC"),
        ("C[NH3+]", "CN"),
        ("[CH3:1]C", "[CH3:2]C"),
        ("CC", "[CH3:2]C"),
        ("[CH3:1][CH3:2]", "[CH3:1]C"),
        ("c1ccccc1", "C1CCCCC1"),
        ("C1CCCCC1", "CCCCCC"),
    ] {
        let d = diff_molecules(&smi(a), &smi(b));
        assert!(!d.same, "{a} vs {b}: {:?}", statuses(&d));
        assert!(d.differences().count() > 0, "{a} vs {b}");
        assert!(d.worst() > DiffStatus::Normalized, "{a} vs {b}");
    }
}
#[test]
fn unusual_pairs_are_compared_without_panicking() {
    for (a, b) in [
        ("[H]C(C)(C)(C)C", "CC(C)(C)C"),
        ("[H]C(C)(C)(C)C", "[H]C(C)(C)(C)C"),
        ("*C", "CC"),
        ("*C", "*C"),
        ("C[C@H](F)Cl", "C[C@@H](F)Cl"),
        ("C1CC1", "CC=C"),
        ("c1ccccc1", "C1=CC=CC=C1"),
        ("[NH4+].[Cl-]", "N.Cl"),
        ("C/C=C/C", "C/C=C\\C"),
        ("C[S@@](=O)c1ccccc1", "C[S@](=O)c1ccccc1"),
        ("CC[N@+](C)(CC)C=C", "CC[N+](C)(CC)C=C"),
    ] {
        let d = diff_molecules(&smi(a), &smi(b));
        for aspect in &d.aspects {
            assert!(!aspect.status.as_str().is_empty(), "{a} vs {b}");
        }
        let _ = d.worst();
    }
}

#[test]
fn wildcard_non_node_hydrogen_changes_are_not_preserved() {
    for (a, b) in [
        ("[*H]C", "*C"),
        ("[13*H-]C", "[13*-]C"),
        ("C[*H2]", "C[*H]"),
    ] {
        let d = diff_molecules(&smi(a), &smi(b));
        assert!(!d.same, "{a} vs {b}: {:?}", statuses(&d));
        assert_eq!(
            d.status("hydrogens"),
            Some(DiffStatus::Changed),
            "{a} vs {b}"
        );
    }
    let unchanged = diff_molecules(&smi("[*H]C"), &smi("C[*H]"));
    assert!(unchanged.same, "{:?}", statuses(&unchanged));
}

#[test]
fn dative_direction_is_compared_without_confusing_atom_order() {
    for (source, target) in [
        ("[C]->[N]", "[C]<-[N]"),
        ("[O-]->[Cu+2]", "[O-]<-[Cu+2]"),
        ("[Na+]->[Cu+2]", "[Na+]<-[Cu+2]"),
    ] {
        for (a, b) in [(source, target), (target, source)] {
            let d = diff_molecules(&smi(a), &smi(b));
            assert!(!d.same, "{a} vs {b}: {:?}", statuses(&d));
            assert_eq!(
                d.status("bond_orders"),
                Some(DiffStatus::Changed),
                "{a} vs {b}"
            );
        }
    }
    for (a, b) in [
        ("[C]->[N]", "[N]<-[C]"),
        ("[O-]->[Cu+2]", "[Cu+2]<-[O-]"),
        ("[C]->[C]", "[C]<-[C]"),
    ] {
        let d = diff_molecules(&smi(a), &smi(b));
        assert!(d.same, "{a} vs {b}: {:?}", statuses(&d));
    }
}

#[test]
fn aromatic_bonds_are_not_equated_with_dative_or_triple_bonds() {
    let mol = smi("c1ccccc1");
    let make_side = |m: Molecule| Side {
        to_input: (0..m.atom_count()).collect(),
        mol: m,
        explicit_h: false,
        aromatic_bonds: true,
        smiles: None,
    };
    let source = make_side(mol.clone());
    let map: Vec<usize> = (0..mol.atom_count()).collect();
    for order in [BondOrder::Dative, BondOrder::Triple, BondOrder::Zero] {
        let mut target = mol.clone();
        target.set_bond_order(BondIdx(0), order);
        let target = make_side(target);
        assert!(
            !bond_order_changes(&source, &target, &map).0.is_empty(),
            "{order:?}"
        );
        assert!(
            !bond_order_changes(&target, &source, &map).0.is_empty(),
            "{order:?}"
        );
    }
}

#[test]
fn dative_diff_is_stable_across_random_atom_orderings() {
    for smiles in [
        "[C]->[N]",
        "[C]->[C]",
        "[O-]->[Cu+2]",
        "N->[Cu+2]<-N",
        "F[C@H](Cl)N->[Cu+2]",
    ] {
        let source = smi(smiles);
        for seed in 0..30 {
            let alternate = chematic_smiles::random_smiles(&source, seed);
            let d = diff_molecules(&source, &smi(&alternate));
            assert!(d.same, "{smiles} vs {alternate}: {:?}", statuses(&d));
        }
    }
}

#[test]
fn directed_three_atom_chains_match_exhaustive_graph_isomorphism() {
    use chematic_core::{Atom, Element, MoleculeBuilder};
    let permutations = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    let edges = |mask: u8| -> Vec<(usize, usize)> {
        (0..2)
            .map(|i| {
                if mask & (1 << i) == 0 {
                    (i, i + 1)
                } else {
                    (i + 1, i)
                }
            })
            .collect()
    };
    let make = |elements: [Element; 3], mask: u8, order: [usize; 3]| {
        let mut builder = MoleculeBuilder::new();
        let mut ids = [AtomIdx(0); 3];
        for original in order {
            let mut atom = Atom::new(elements[original]);
            atom.hydrogen_count = Some(0);
            ids[original] = builder.add_atom(atom);
        }
        for (a, b) in edges(mask) {
            builder.add_bond(ids[a], ids[b], BondOrder::Dative).unwrap();
        }
        builder.build()
    };
    for elements in [
        [Element::C, Element::C, Element::C],
        [Element::C, Element::N, Element::O],
    ] {
        for source in 0..4 {
            for target in 0..4 {
                let expected = permutations.iter().any(|p| {
                    (0..3).all(|i| elements[i] == elements[p[i]])
                        && edges(source)
                            .iter()
                            .all(|&(a, b)| edges(target).contains(&(p[a], p[b])))
                });
                for order in permutations {
                    let a = make(elements, source, [0, 1, 2]);
                    let b = make(elements, target, order);
                    let diff = diff_molecules(&a, &b);
                    assert_eq!(
                        diff.same,
                        expected,
                        "elements={elements:?} source={source} target={target} order={order:?} {:?}",
                        statuses(&diff)
                    );
                }
            }
        }
    }
}

#[test]
fn dative_canonical_fallback_does_not_hide_stereo_loss() {
    let diff = diff_molecules(&smi("F[C@H](Cl)N->[Cu+2]"), &smi("FC(Cl)N->[Cu+2]"));
    assert!(!diff.same, "{:?}", statuses(&diff));
    assert_eq!(diff.status("tetrahedral_stereo"), Some(DiffStatus::Lost));
}

#[test]
fn charge_changes_do_not_make_unchanged_dative_directions_depend_on_order() {
    let source = smi("[C]->[C]->[C]");
    for target in ["[C]->[C]->[C-]", "[C-]->[C]->[C]"] {
        let target = smi(target);
        for seed in 0..30 {
            let alternate = chematic_smiles::random_smiles(&target, seed);
            let diff = diff_molecules(&source, &smi(&alternate));
            assert_eq!(
                diff.status("charges"),
                Some(DiffStatus::Changed),
                "{alternate}"
            );
            assert_eq!(
                diff.status("bond_orders"),
                Some(DiffStatus::Preserved),
                "{alternate}: {:?}",
                statuses(&diff)
            );
        }
    }
}

#[test]
fn directed_four_atom_graphs_match_independent_isomorphism() {
    use chematic_core::{Atom, Element, MoleculeBuilder};
    let permutations: Vec<[usize; 4]> = (0..4)
        .flat_map(|a| {
            (0..4).flat_map(move |b| (0..4).flat_map(move |c| (0..4).map(move |d| [a, b, c, d])))
        })
        .filter(|p| {
            let mut q = *p;
            q.sort_unstable();
            q == [0, 1, 2, 3]
        })
        .collect();
    let directed = |edges: &[(usize, usize)], mask: u8| -> Vec<(usize, usize)> {
        edges
            .iter()
            .enumerate()
            .map(|(i, &(a, b))| if mask & (1 << i) == 0 { (a, b) } else { (b, a) })
            .collect()
    };
    let make = |elements: [Element; 4], edges: &[(usize, usize)], mask: u8, order: [usize; 4]| {
        let mut builder = MoleculeBuilder::new();
        let mut ids = [AtomIdx(0); 4];
        for original in order {
            let mut atom = Atom::new(elements[original]);
            atom.hydrogen_count = Some(0);
            ids[original] = builder.add_atom(atom);
        }
        for (a, b) in directed(edges, mask) {
            builder.add_bond(ids[a], ids[b], BondOrder::Dative).unwrap();
        }
        builder.build()
    };
    let chain = [(0, 1), (1, 2), (2, 3)];
    let star = [(0, 1), (0, 2), (0, 3)];
    let cycle = [(0, 1), (1, 2), (2, 3), (3, 0)];
    let colors = [
        [Element::C, Element::C, Element::C, Element::C],
        [Element::C, Element::N, Element::O, Element::S],
        [Element::C, Element::N, Element::N, Element::C],
    ];
    let mut checked = 0;
    for (edges, count) in [(&chain[..], 3), (&star[..], 1), (&cycle[..], 1)] {
        for &elements in &colors[..count] {
            for source in 0..(1 << edges.len()) {
                for target in 0..(1 << edges.len()) {
                    let target_edges = directed(edges, target);
                    let expected = permutations.iter().any(|p| {
                        (0..4).all(|i| elements[i] == elements[p[i]])
                            && directed(edges, source)
                                .iter()
                                .all(|&(a, b)| target_edges.contains(&(p[a], p[b])))
                    });
                    let a = make(elements, edges, source, [0, 1, 2, 3]);
                    for &order in &permutations {
                        let b = make(elements, edges, target, order);
                        let diff = diff_molecules(&a, &b);
                        assert_eq!(
                            diff.same,
                            expected,
                            "edges={edges:?} elements={elements:?} source={source} target={target} order={order:?} {:?}",
                            statuses(&diff)
                        );
                        checked += 1;
                    }
                }
            }
        }
    }
    assert_eq!(checked, 12288);
}

#[test]
fn aromatic_normalization_does_not_hide_partial_or_complete_hydrogenation() {
    for target in ["C1=CCC=CC1", "C1CCCCC1"] {
        for (a, b) in [("c1ccccc1", target), (target, "c1ccccc1")] {
            let diff = diff_molecules(&smi(a), &smi(b));
            assert_eq!(
                diff.status("bond_orders"),
                Some(DiffStatus::Changed),
                "{a} vs {b}: {:?}",
                statuses(&diff)
            );
        }
    }
    for (a, b) in [
        ("c1ccccc1[O-]", "C1=CC=CC=C1O"),
        ("C1=CC=CC=C1O", "c1ccccc1[O-]"),
    ] {
        let diff = diff_molecules(&smi(a), &smi(b));
        assert_eq!(
            diff.status("bond_orders"),
            Some(DiffStatus::Preserved),
            "{a} vs {b}: {:?}",
            statuses(&diff)
        );
        assert_eq!(diff.status("charges"), Some(DiffStatus::Changed));
    }
    let same = diff_molecules(&smi("c1ccccc1"), &smi("C1=CC=CC=C1"));
    assert!(same.same);
    assert_eq!(same.status("bond_orders"), Some(DiffStatus::Normalized));
}

#[test]
fn failed_aromatic_perception_is_not_reported_as_preserved() {
    let mut mol = smi("c1cccc1");
    mol.set_atom_aromatic(AtomIdx(0), false);
    assert!(chematic_perception::assign_aromaticity_rdkit_parity_experimental(&mol).is_err());
    let mut modified = mol.clone();
    modified.set_bond_order(BondIdx(0), BondOrder::Single);
    let side = |m: Molecule| Side {
        to_input: (0..m.atom_count()).collect(),
        mol: m,
        explicit_h: false,
        aromatic_bonds: true,
        smiles: None,
    };
    let map: Vec<_> = (0..mol.atom_count()).collect();
    let (src, tgt) = (side(mol), side(modified));
    let (changed, unverified) = bond_order_changes(&src, &tgt, &map);
    assert!(changed.is_empty());
    assert!(!unverified.is_empty());
    let mut aspects = Vec::new();
    compare_constitution(&src, &tgt, false, Some(&map), &mut aspects);
    let orders = aspects.iter().find(|a| a.aspect == "bond_orders").unwrap();
    assert_eq!(orders.status, DiffStatus::Unverified);
    assert_eq!(orders.source_atoms, unverified);
}

#[test]
fn stereo_comparison_without_a_mapping_reports_uncertainty() {
    let src = side(&smi("F/C=C/F"));
    let tgt = side(&smi("F/C=C\\F"));
    let mut aspects = Vec::new();
    compare_stereo(&src, &tgt, None, true, &mut aspects);
    assert_eq!(aspects.len(), 2);
    assert_eq!(aspects[0].aspect, "tetrahedral_stereo");
    assert_eq!(aspects[1].aspect, "double_bond_stereo");
    for aspect in aspects {
        assert_eq!(aspect.status, DiffStatus::Unverified);
        assert!(aspect.source_atoms.is_empty());
    }
}
