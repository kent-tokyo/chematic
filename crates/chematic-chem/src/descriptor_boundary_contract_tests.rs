//! Fixed-version references for less common elements, rings, and explicit H.
use crate::{descriptors::*, topo_descriptors::*};
use chematic_core::MoleculeBuilder;
use serde_json::Value;

#[test]
fn descriptor_distance_limits_and_diagnostics_are_explicit() {
    use crate::descriptor_distances::{
        DescriptorDistanceError, MAX_DESCRIPTOR_FEATURES, MAX_DESCRIPTOR_ROWS,
        euclidean_distance_matrix_checked,
    };

    let variants = [
        DescriptorDistanceError::RowLimit,
        DescriptorDistanceError::FeatureLimit,
        DescriptorDistanceError::Ragged {
            row: 2,
            expected: 3,
            actual: 1,
        },
        DescriptorDistanceError::Nonfinite { row: 1, column: 2 },
        DescriptorDistanceError::WorkLimit,
        DescriptorDistanceError::Allocation,
        DescriptorDistanceError::NumericalRange {
            first: 3,
            second: 1,
        },
    ];
    for error in variants {
        assert!(!error.to_string().is_empty());
        assert!(std::error::Error::source(&error).is_none());
    }

    let too_many_rows = vec![Vec::<f64>::new(); MAX_DESCRIPTOR_ROWS + 1];
    assert_eq!(
        euclidean_distance_matrix_checked(&too_many_rows),
        Err(DescriptorDistanceError::RowLimit)
    );
    let too_wide = vec![vec![0.0; MAX_DESCRIPTOR_FEATURES + 1]];
    assert_eq!(
        euclidean_distance_matrix_checked(&too_wide),
        Err(DescriptorDistanceError::FeatureLimit)
    );
    assert!(matches!(
        euclidean_distance_matrix_checked(&[vec![0.0, 1.0], vec![2.0]]),
        Err(DescriptorDistanceError::Ragged { row: 1, .. })
    ));
    assert_eq!(
        euclidean_distance_matrix_checked(&[vec![0.0], vec![f64::NAN]]),
        Err(DescriptorDistanceError::Nonfinite { row: 1, column: 0 })
    );
    let costly = vec![vec![0.0; MAX_DESCRIPTOR_FEATURES]; MAX_DESCRIPTOR_ROWS];
    assert_eq!(
        euclidean_distance_matrix_checked(&costly),
        Err(DescriptorDistanceError::WorkLimit)
    );
    assert!(matches!(
        euclidean_distance_matrix_checked(&[vec![f64::MAX], vec![-f64::MAX]]),
        Err(DescriptorDistanceError::NumericalRange {
            first: 1,
            second: 0
        })
    ));
    assert_eq!(
        euclidean_distance_matrix_checked(&[Vec::<f64>::new(), Vec::new()]).unwrap(),
        vec![0.0]
    );
}

#[test]
fn carbon_distance_edges_match_closed_form_stars_and_double_stars() {
    use chematic_core::{Atom, BondOrder, Element};
    let mut graphs = Vec::new();
    let inv_sqrt2 = 1.0 / 2.0_f64.sqrt();
    for degree in 1..=4 {
        let mut builder = MoleculeBuilder::new();
        let center = builder.add_atom(Atom::new(Element::C));
        for _ in 0..degree {
            let leaf = builder.add_atom(Atom::new(Element::C));
            builder.add_bond(center, leaf, BondOrder::Single).unwrap();
        }
        let mut expected = [0.0; 10];
        if degree == 1 {
            expected[0] = 1.0;
        } else {
            expected[0] = f64::from(degree * (degree - 1) / 2) * inv_sqrt2;
            expected[degree as usize - 1] = f64::from(degree);
        }
        graphs.push((builder.build(), expected));
    }
    for (a, b, slot) in [
        (2, 2, 4),
        (2, 3, 5),
        (2, 4, 6),
        (3, 3, 7),
        (3, 4, 8),
        (4, 4, 9),
    ] {
        let mut builder = MoleculeBuilder::new();
        let left = builder.add_atom(Atom::new(Element::C));
        let right = builder.add_atom(Atom::new(Element::C));
        builder.add_bond(left, right, BondOrder::Single).unwrap();
        for (center, degree) in [(left, a), (right, b)] {
            for _ in 1..degree {
                let leaf = builder.add_atom(Atom::new(Element::C));
                builder.add_bond(center, leaf, BondOrder::Single).unwrap();
            }
        }
        let (la, lb) = ((a - 1) as f64, (b - 1) as f64);
        let mut expected = [0.0; 10];
        expected[0] =
            (la * (la - 1.0) + lb * (lb - 1.0)) * 0.5 * inv_sqrt2 + la * lb / 3.0_f64.sqrt();
        expected[a - 1] += la + lb * inv_sqrt2;
        expected[b - 1] += lb + la * inv_sqrt2;
        expected[slot] = 1.0;
        graphs.push((builder.build(), expected));
    }
    for (mol, expected) in graphs {
        let actual = mde_carbon(&mol);
        for (actual, expected) in actual.into_iter().zip(expected) {
            assert!((actual - expected).abs() < 1e-12);
        }
        let disconnected =
            chematic_smiles::parse(&format!("{}.N", chematic_smiles::write(&mol))).unwrap();
        for (actual, expected) in mde_carbon(&disconnected).into_iter().zip(expected) {
            assert!((actual - expected).abs() < 1e-12);
        }
    }
    for mol in [
        MoleculeBuilder::new().build(),
        chematic_smiles::parse("[H][H]").unwrap(),
        chematic_smiles::parse("N.O.C").unwrap(),
    ] {
        assert_eq!(mde_carbon(&mol), [0.0; 10]);
    }
}

#[test]
fn condensed_formula_branches_and_diagnostics_preserve_context() {
    use crate::condensed::{CondensedError, parse_condensed};
    for (source, smiles) in [("C(C)C", "CCC"), ("CCOOH", "CC(=O)O"), ("CCHO", "CC=O")] {
        let actual = parse_condensed(source).unwrap();
        let expected = chematic_smiles::parse(smiles).unwrap();
        assert_eq!(
            chematic_smiles::rdkit_canonical_smiles(&actual).unwrap(),
            chematic_smiles::rdkit_canonical_smiles(&expected).unwrap()
        );
    }
    for source in ["", "c", "C@", "Cq", "2C", "C(C", "C)C"] {
        let error = parse_condensed(source).err().unwrap();
        assert!(!error.to_string().is_empty());
        match source {
            "" => assert!(matches!(error, CondensedError::EmptyInput)),
            "C(C" | "C)C" => assert!(matches!(error, CondensedError::UnbalancedParens)),
            "2C" => assert!(matches!(error, CondensedError::ParseError(_))),
            _ => assert!(matches!(error, CondensedError::UnknownElement(_))),
        }
    }
}

#[test]
fn isotope_envelopes_are_sorted_normalized_and_keep_explicit_labels_pure() {
    use chematic_core::{Atom, Element};
    // Single atoms with H suppressed isolate natural isotope tables from
    // convolution. The peak count follows the natural-abundance source table.
    for (element, peaks) in [
        (Element::F, 1),
        (Element::NA, 1),
        (Element::SI, 3),
        (Element::P, 1),
        (Element::S, 4),
        (Element::K, 3),
        (Element::AS, 1),
        (Element::SE, 6),
        (Element::I, 1),
    ] {
        let mut builder = MoleculeBuilder::new();
        let mut atom = Atom::new(element);
        atom.hydrogen_count = Some(0);
        builder.add_atom(atom);
        let mol = builder.build();
        let distribution = crate::isotope_distribution(&mol, 0.0);
        assert_eq!(distribution.len(), peaks, "{element:?}");
        assert!(distribution.windows(2).all(|x| x[0].0 < x[1].0));
        assert!(
            distribution
                .iter()
                .all(|&(mass, intensity)| mass > 0.0 && intensity > 0.0 && intensity <= 1.0)
        );
        assert!(distribution.iter().any(|&(_, intensity)| intensity == 1.0));
        let mut builder = MoleculeBuilder::new();
        let mut atom = mol.atom(chematic_core::AtomIdx(0)).clone();
        atom.isotope = Some(u16::MAX);
        builder.add_atom(atom);
        assert_eq!(
            crate::isotope_distribution(&builder.build(), 0.0),
            Vec::<(f64, f64)>::new()
        );
    }
}

#[test]
fn catalog_salt_removal_keeps_the_largest_organic_fragment_and_its_stereo() {
    use crate::standardize::{SaltCatalog, remove_salts_with_catalog};
    let catalog = SaltCatalog::new();
    for (source, parent) in [
        ("[Na+].CC(=O)[O-]", "CC(=O)[O-]"),
        ("[Cl-].N[C@@H](C)C(=O)O", "N[C@@H](C)C(=O)O"),
        ("O.CCO.C", "CCO"),
        ("[Na+].[Cl-]", "[Na+]"),
    ] {
        let mol = chematic_smiles::parse(source).unwrap();
        let result = remove_salts_with_catalog(&mol, &catalog);
        assert_eq!(
            chematic_smiles::rdkit_canonical_smiles(&result).unwrap(),
            chematic_smiles::rdkit_canonical_smiles(&chematic_smiles::parse(parent).unwrap())
                .unwrap(),
            "{source}"
        );
    }
    assert_eq!(
        remove_salts_with_catalog(&MoleculeBuilder::new().build(), &catalog).atom_count(),
        0
    );
}

#[test]
fn detailed_alerts_preserve_catalog_names_and_original_heavy_atom_indices() {
    use crate::alerts::*;
    for text in [
        "CCO",
        "Oc1ccccc1O",
        "C[N+](=O)[O-]",
        "O=C1CSC(=S)N1",
        "O=C1C=CC(=O)C=C1",
    ] {
        let mol = chematic_smiles::parse(text).unwrap();
        for (names, detailed) in [
            (pains_matches(&mol), pains_matches_detailed(&mol)),
            (brenk_matches(&mol), brenk_matches_detailed(&mol)),
        ] {
            assert_eq!(
                names,
                detailed.iter().map(|(name, _)| *name).collect::<Vec<_>>(),
                "{text}"
            );
            for (_, atoms) in detailed {
                assert!(
                    !atoms.is_empty(),
                    "bounded molecule must complete enumeration: {text}"
                );
                assert!(atoms.windows(2).all(|pair| pair[0] < pair[1]));
                assert!(atoms.iter().all(|idx| (idx.0 as usize) < mol.atom_count()
                    && mol.atom(*idx).element.atomic_number() != 1));
            }
        }
        let (passes, names) = brenk_passes_and_matches(&mol);
        assert_eq!(passes, names.is_empty());
        assert_eq!(names, brenk_matches(&mol));
    }
    let catechol = chematic_smiles::parse("Oc1ccccc1O").unwrap();
    let hits = pains_matches_detailed(&catechol);
    let atoms = &hits
        .iter()
        .find(|(name, _)| *name == "catechol_A(92)")
        .unwrap()
        .1;
    assert_eq!(atoms.len(), 8);
}
fn near(actual: f64, expected: f64, label: &str) {
    assert!(
        (actual - expected).abs() < 1e-8,
        "{label}: actual={actual}, expected={expected}"
    );
}
#[test]
fn descriptor_boundary_references_match_rdkit_2026_03_1() {
    let fixture: Value = serde_json::from_str(include_str!(
        "../../../validation/rdkit-2026.03.1-descriptor-boundary.json"
    ))
    .unwrap();
    assert_eq!(fixture["rdkit_version"], "2026.03.1");
    for row in fixture["rows"].as_array().unwrap() {
        let text = row["smiles"].as_str().unwrap();
        let mol = if text.is_empty() {
            MoleculeBuilder::new().build()
        } else {
            chematic_smiles::parse(text).unwrap()
        };
        let mq: Vec<u32> = row["mqn"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_u64().unwrap() as u32)
            .collect();
        assert_eq!(mqn(&mol), mq, "MQN {text}");
        let contributions = chematic_smiles::rdkit_crippen_contribs_no_hs(&mol).unwrap();
        let expected = row["crippen_no_hs"].as_array().unwrap();
        assert_eq!(contributions.len(), expected.len(), "Crippen {text}");
        for (i, (logp, mr)) in contributions.iter().enumerate() {
            near(
                *logp,
                expected[i][0].as_f64().unwrap(),
                &format!("atom {i} logP {text}"),
            );
            near(
                *mr,
                expected[i][1].as_f64().unwrap(),
                &format!("atom {i} MR {text}"),
            );
        }
        near(
            hall_kier_alpha(&mol),
            row["alpha"].as_f64().unwrap(),
            &format!("alpha {text}"),
        );
        for (i, f) in [chi0v, chi1v, chi2v, chi3v, chi4v].iter().enumerate() {
            near(
                f(&mol),
                row["chi_v"][i].as_f64().unwrap(),
                &format!("chi{i}v {text}"),
            );
        }
        assert_eq!(
            rdkit_num_rings(&mol),
            row["rings"].as_u64().unwrap() as usize,
            "rings {text}"
        );
        let c = carbon_types(&mol);
        let actual = [
            c.c1sp1, c.c2sp1, c.c1sp2, c.c2sp2, c.c3sp2, c.c1sp3, c.c2sp3, c.c3sp3,
        ];
        let expected: Vec<u32> = row["carbon_types"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_u64().unwrap() as u32)
            .collect();
        assert_eq!(actual.as_slice(), expected, "carbon types {text}");
        let counts = [
            num_carbons(&mol),
            num_nitrogens(&mol),
            num_oxygens(&mol),
            num_fluorines(&mol),
            num_chlorines(&mol),
            num_bromines(&mol),
            num_iodines(&mol),
            num_sulfurs(&mol),
            num_phosphorus(&mol),
        ];
        let expected: Vec<usize> = row["counts"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_u64().unwrap() as usize)
            .collect();
        assert_eq!(counts.as_slice(), expected, "element counts {text}");
    }
}
#[test]
fn empty_and_isolated_graph_descriptors_remain_defined() {
    for mol in [
        MoleculeBuilder::new().build(),
        chematic_smiles::parse("[H]").unwrap(),
        chematic_smiles::parse("[He]").unwrap(),
    ] {
        assert_eq!(fraction_rotatable_bonds(&mol), 0.0);
        assert_eq!(mde_carbon(&mol), [0.0; 10]);
        let bundle = distance_descriptor_bundle(&mol);
        assert_eq!(bundle.autocorr_2d, vec![0.0; 7]);
        assert_eq!(bundle.moran, vec![0.0; 7]);
        assert_eq!(bundle.geary, vec![1.0; 7]);
        assert_eq!(padmakar_ivan_index(&mol), 0);
        assert!(labute_asa_per_atom(&mol).iter().all(|x| x.is_finite()));
    }
}
#[test]
fn cns_mpo_piecewise_scores_respect_the_documented_boundaries() {
    // Methane has no ionizable center, so logD=logP at pH 7.4.
    let mol = chematic_smiles::parse("C").unwrap();
    near(
        cns_mpo_from_parts(&mol, 2.0, 40.0, 360.0, 0, 8.0),
        6.0,
        "maximum",
    );
    near(
        cns_mpo_from_parts(&mol, 5.0, 120.0, 500.0, 2, 10.0),
        0.0,
        "minimum",
    );
    near(
        cns_mpo_from_parts(&mol, 3.0, 20.0, 430.0, 1, 9.0),
        3.5,
        "interior",
    );
    for psa in [-1.0, 121.0] {
        near(
            cns_mpo_from_parts(&mol, 2.0, psa, 360.0, 0, 8.0),
            5.0,
            "PSA outside",
        );
    }
    near(
        cns_mpo_from_parts(&mol, 2.0, 105.0, 360.0, 0, 8.0),
        5.5,
        "PSA descending",
    );
}

#[test]
fn xlogp_atom_contributions_are_invariant_under_atom_reordering_and_fragment_addition() {
    use crate::{xlogp3, xlogp3_per_atom};
    use chematic_core::AtomIdx;
    for source in [
        "C#C",
        "CC#N",
        "C1=CCCCC1",
        "CC(C)(C)C",
        "CN",
        "CNC",
        "CN(C)C",
        "[NH4+]",
        "N(=O)O",
        "c1ccncc1",
        "c1cc[nH]c1",
        "C=N",
        "C=NC",
        "C1=NCCCC1",
        "C1CCNCC1",
        "c1ccoc1",
        "S",
        "CSC",
        "C=S",
        "CS(=O)C",
        "CS(=O)(=O)C",
        "c1ccsc1",
        "CP(=O)(O)O",
        "FC(Cl)(Br)I",
        "[SiH4]",
        "[H][H]",
    ] {
        let mol = chematic_smiles::parse(source).unwrap();
        let expected = xlogp3_per_atom(&mol);
        let mut builder = MoleculeBuilder::new();
        for index in (0..mol.atom_count()).rev() {
            builder.add_atom(mol.atom(AtomIdx(index as u32)).clone());
        }
        let reverse = |i: AtomIdx| AtomIdx((mol.atom_count() - 1 - i.0 as usize) as u32);
        for (_, bond) in mol.bonds() {
            builder
                .add_bond(reverse(bond.atom1), reverse(bond.atom2), bond.order)
                .unwrap();
        }
        let reversed = builder.build();
        let actual = xlogp3_per_atom(&reversed);
        assert_eq!(
            actual,
            expected.iter().rev().copied().collect::<Vec<_>>(),
            "{source}"
        );
        near(xlogp3(&mol), xlogp3(&reversed), source);
        assert!(actual.iter().all(|x| x.is_finite()));
        let combined = chematic_smiles::parse(&format!("{source}.CC")).unwrap();
        near(
            xlogp3(&combined),
            xlogp3(&mol) + xlogp3(&chematic_smiles::parse("CC").unwrap()),
            source,
        );
    }
}

#[test]
fn typed_legacy_charges_conserve_total_charge_and_follow_atom_permutations() {
    for source in [
        "C",
        "C=C",
        "C#N",
        "c1ccccc1",
        "c1ccncc1",
        "c1cc[nH]c1",
        "CCN",
        "CC(=O)N",
        "CC(=O)NC(=O)C",
        "CO",
        "COC",
        "CC=O",
        "CC(=O)O",
        "CC(=O)OC",
        "CC(=O)[O-]",
        "CS",
        "CSC",
        "CSSC",
        "CS(=O)C",
        "CS(=O)(=O)C",
        "c1ccsc1",
        "CP(=O)(O)O",
        "C[SiH3]",
        "CF",
        "CCl",
        "CBr",
        "CI",
        "[NH4+]",
        "[H][H]",
    ] {
        let mol = crate::add_hydrogens(&chematic_smiles::parse(source).unwrap());
        let charges = crate::mmff94_bci::mmff94_charges_typed(&mol);
        let expected = mol.atoms().map(|(_, a)| f64::from(a.charge)).sum::<f64>();
        near(charges.iter().sum(), expected, source);
        let mut builder = MoleculeBuilder::new();
        let n = mol.atom_count();
        for i in (0..n).rev() {
            builder.add_atom(mol.atom(chematic_core::AtomIdx(i as u32)).clone());
        }
        for (_, b) in mol.bonds() {
            builder
                .add_bond(
                    chematic_core::AtomIdx((n - 1 - b.atom1.0 as usize) as u32),
                    chematic_core::AtomIdx((n - 1 - b.atom2.0 as usize) as u32),
                    b.order,
                )
                .unwrap();
        }
        let reversed = crate::mmff94_bci::mmff94_charges_typed(&builder.build());
        for (a, b) in charges.iter().rev().zip(reversed) {
            near(*a, b, source);
        }
    }
}

#[test]
fn potential_stereo_atom_sets_match_the_reference_or_known_native_residuals() {
    let fixture: Value = serde_json::from_str(include_str!(
        "../../../validation/rdkit-2026.03.1-potential-stereo-boundary.json"
    ))
    .unwrap();
    assert_eq!(fixture["rdkit_version"], "2026.03.1");
    let mut failures = Vec::new();
    for row in fixture["rows"].as_array().unwrap() {
        let source = row["smiles"].as_str().unwrap();
        let mol = chematic_smiles::parse(source).unwrap();
        let actual: Vec<u32> = potential_stereocenter_indices(&mol)
            .into_iter()
            .map(|a| a.0)
            .collect();
        let expected: Vec<u32> = serde_json::from_value(row["centers"].clone()).unwrap();
        if actual != expected {
            failures.push(format!("{source}: {actual:?} != {expected:?}"));
        }
    }
    // The native CIP/Rule-5 approximation does not reproduce RDKit's
    // dependent ring stereo or arsenic perception for these five cases.
    // Retain the full external reference and fail on any residual change.
    assert_eq!(
        failures,
        [
            "O[C@H](C1C[C@H](F)CCC1)C1C[C@H](F)CCC1: [2, 4, 9, 11] != [1, 2, 4, 9, 11]",
            "O[C@H](C1C[C@@H](F)CCC1)C1C[C@@H](F)CCC1: [2, 4, 9, 11] != [1, 2, 4, 9, 11]",
            "C[C@H]1CC[C@@H](C)CC1: [] != [1, 4]",
            "C[C@H]1CC[C@H](C)CC1: [] != [1, 4]",
            "C[As@](F)Cl: [] != [1]",
        ]
    );
}

#[test]
fn tetrahedral_neighbors_agree_when_text_provenance_is_replaced_by_graph_order() {
    use crate::cip::tetrahedral_stereo_neighbors;
    use chematic_core::AtomIdx;
    for source in [
        "[C@H](F)(Cl)Br",
        "[C@@H](F)(Cl)Br",
        "F[C@H](Cl)Br",
        "F[C@@H](Cl)Br",
        "F[C@](Cl)(Br)I",
        "F[C@@](Cl)(Br)I",
    ] {
        let mol = chematic_smiles::parse(source).unwrap();
        let mut builder = MoleculeBuilder::new();
        for (_, a) in mol.atoms() {
            builder.add_atom(a.clone());
        }
        for (_, b) in mol.bonds() {
            builder.add_bond(b.atom1, b.atom2, b.order).unwrap();
        }
        let rebuilt = builder.build();
        for i in 0..mol.atom_count() {
            let idx = AtomIdx(i as u32);
            assert_eq!(
                tetrahedral_stereo_neighbors(&mol, idx),
                tetrahedral_stereo_neighbors(&rebuilt, idx),
                "{source} atom {i}"
            );
        }
    }
}

#[test]
fn heavy_topological_descriptors_normalize_ordinary_explicit_hydrogens_in_smiles() {
    use crate::topo_descriptors::*;
    for source in [
        "CCO",
        "CC#N",
        "C1CCCCC1",
        "c1ccncc1",
        "CC(=O)N",
        "F[Si](F)(F)F",
        "B(O)(O)O",
        "P(=O)(O)(O)O",
        "CCS",
        "C[As](C)C",
        "C[Se]C",
        "CBr",
        "CI",
    ] {
        let mol = chematic_smiles::parse(source).unwrap();
        let explicit =
            chematic_smiles::parse(&chematic_smiles::write(&crate::add_hydrogens(&mol))).unwrap();
        for f in [
            kappa1, kappa2, kappa3, chi0, chi1, chi2, chi3, chi4, bertz_ct, labute_asa,
        ] {
            let a = f(&mol);
            let b = f(&explicit);
            assert!((a - b).abs() < 1e-9, "{source}: {a} != {b}");
        }
        assert_eq!(kappa_all(&mol), kappa_all(&explicit));
    }
}

#[test]
fn graph_descriptor_resource_sentinels_and_analytic_path_matchings_are_defined() {
    use crate::topo_descriptors::*;
    use chematic_core::{Atom, Element, MoleculeBuilder};
    let empty = MoleculeBuilder::new().build();
    assert_eq!(hosoya_index(&empty), 1);
    for (source, matchings) in [
        ("C", 1),
        ("CC", 2),
        ("CCC", 3),
        ("CCCC", 5),
        ("CCCCC", 8),
        ("CCCCCC", 13),
    ] {
        assert_eq!(
            hosoya_index(&chematic_smiles::parse(source).unwrap()),
            matchings
        );
    }
    let mut builder = MoleculeBuilder::new();
    for _ in 0..1001 {
        builder.add_atom(Atom::new(Element::C));
    }
    let large = builder.build();
    assert_eq!(hosoya_index(&large), 0);
    assert_eq!(padmakar_ivan_index(&large), u64::MAX);
    for (z, valence) in [
        (2, 2),
        (3, 1),
        (4, 2),
        (5, 3),
        (6, 4),
        (7, 5),
        (8, 6),
        (9, 7),
        (10, 8),
        (11, 1),
        (12, 2),
        (13, 3),
        (14, 4),
        (15, 5),
        (16, 6),
        (17, 7),
        (18, 8),
        (35, 7),
        (53, 7),
    ] {
        let mut builder = MoleculeBuilder::new();
        let mut atom = Atom::new(Element::from_atomic_number(z).unwrap());
        atom.hydrogen_count = Some(0);
        builder.add_atom(atom);
        let mol = builder.build();
        assert_eq!(num_valence_electrons(&mol), valence);
        assert!(hall_kier_alpha(&mol).is_finite());
        assert!(vabc(&mol).is_finite() && vabc(&mol) > 0.0);
    }
}

#[test]
fn precomputed_admet_scores_and_fallible_descriptors_agree_with_molecule_apis() {
    use crate::admet::*;
    for source in [
        "CCO",
        "CC(=O)O",
        "c1ccncc1",
        "CN(C)CCC(c1ccccc1)c1ccccc1",
        "NCC(=O)O",
    ] {
        let mol = chematic_smiles::parse(source).unwrap();
        let (mw, lp, polar) = (molecular_weight(&mol), logp_crippen(&mol), tpsa(&mol));
        assert_eq!(bbb_score_from_parts(polar, lp), bbb_score(&mol));
        assert_eq!(caco2_precomputed(polar, lp), caco2_permeability(&mol));
        assert_eq!(
            cyp3a4_precomputed(mw, lp, num_aromatic_heterocycles(&mol), hba_count(&mol)),
            cyp3a4_inhibition_risk(&mol)
        );
        assert_eq!(herg_risk_precomputed(&mol, lp, mw), herg_risk_score(&mol));
        assert_eq!(
            crate::pka::pka_both(&mol),
            (crate::pka::pka_acid(&mol), crate::pka::pka_base(&mol))
        );
        assert_eq!(try_balaban_j(&mol).unwrap(), balaban_j(&mol));
        assert_eq!(try_ipc(&mol).unwrap(), ipc(&mol));
        let crippen = crippen_types_rdkit_model(&mol).unwrap();
        assert_eq!(crippen.len(), crate::add_hydrogens(&mol).atom_count());
        assert!(crippen.iter().all(Option::is_some));
    }
    let mut builder = MoleculeBuilder::new();
    for _ in 0..=1_000 {
        builder.add_atom(chematic_core::Atom::new(chematic_core::Element::C));
    }
    let large = builder.build();
    for result in [try_balaban_j(&large), try_ipc(&large)] {
        let error = result.unwrap_err();
        assert!(error.to_string().contains(&large.atom_count().to_string()));
        assert!(error.to_string().contains(&error.max_atoms.to_string()));
    }
}

#[test]
fn legacy_charge_models_conserve_formal_charge_and_ignore_bond_storage_orientation() {
    use crate::mmff94_bci::{mmff94_charges_bci, mmff94_charges_typed, try_mmff94_charges_bci};
    use chematic_core::{AtomIdx, Element};
    // These are legacy BCI models, not the RDKit MMFF numeric typer. This
    // checks charge conservation and graph-index invariance, not accuracy.
    for source in [
        "CC",
        "C=C",
        "C#C",
        "CN",
        "C=N",
        "C#N",
        "CO",
        "C=O",
        "CF",
        "CCl",
        "CBr",
        "CI",
        "CS",
        "C=S",
        "CP",
        "NO",
        "N=O",
        "OS",
        "O=S=O",
        "OP",
        "O=P(O)O",
        "CC(=O)NC",
        "CC(=O)OC",
        "c1ccccc1N",
        "c1ccccc1O",
        "c1ccccc1F",
        "c1ccccc1Cl",
        "c1ccccc1Br",
        "c1ccccc1I",
        "c1ccoc1",
        "c1ccsc1",
        "c1ccncc1",
        "c1nn[nH]c1",
        "[NH4+]",
        "[O-]C=O",
        "[H]",
    ] {
        let base = chematic_smiles::parse(source).unwrap();
        for mol in [base.clone(), crate::add_hydrogens(&base)] {
            let mut builder = MoleculeBuilder::new();
            for (_, atom) in mol.atoms() {
                builder.add_atom(atom.clone());
            }
            for (_, bond) in mol.bonds() {
                builder
                    .add_bond(bond.atom2, bond.atom1, bond.order)
                    .unwrap();
            }
            let reversed = builder.build();
            let formal: f64 = mol.atoms().map(|(_, atom)| f64::from(atom.charge)).sum();
            assert_eq!(
                try_mmff94_charges_bci(&mol).unwrap(),
                mmff94_charges_bci(&mol)
            );
            for model in [mmff94_charges_bci, mmff94_charges_typed] {
                let charges = model(&mol);
                assert_eq!(charges.len(), mol.atom_count());
                assert!(charges.iter().all(|q| q.is_finite()));
                assert!(
                    (charges.iter().sum::<f64>() - formal).abs() < 1e-12,
                    "{source}"
                );
                for (forward, reversed) in charges.into_iter().zip(model(&reversed)) {
                    assert!((forward - reversed).abs() < 1e-12, "{source}");
                }
            }
        }
    }
    let mut unsupported = MoleculeBuilder::new();
    unsupported.add_atom(chematic_core::Atom::new(Element::C));
    unsupported.add_atom(chematic_core::Atom::new(Element::FE));
    let error = try_mmff94_charges_bci(&unsupported.build()).unwrap_err();
    assert_eq!(error.atom_index, AtomIdx(1).0 as usize);
    assert_eq!(error.atomic_number, 26);
    assert!(error.to_string().contains("atom 1 (atomic number 26)"));
}
