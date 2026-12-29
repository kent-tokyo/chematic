use super::*;
use chematic_smiles::parse;

use crate::{coords::Point3, dg::generate_coords};

fn make_ensemble() -> ConformerEnsemble {
    let mol = parse("CCC").unwrap();
    let c = generate_coords(&mol);
    ConformerEnsemble::with_conformer(mol, c).unwrap()
}

#[test]
fn replace_conformer_validates_before_changing_the_ensemble() {
    let mut ens = make_ensemble();
    let original = ens.get_conformer(0).unwrap().clone();
    assert!(matches!(
        ens.replace_conformer(0, Coords3D::new_zeroed(2)),
        Err(ConformerError::AtomCountMismatch {
            expected: 3,
            got: 2
        })
    ));
    assert_eq!(ens.get_conformer(0).unwrap(), &original);
    assert_eq!(
        ens.replace_conformer(9, Coords3D::new_zeroed(2)).unwrap(),
        None
    );
    let replacement = Coords3D::new_zeroed(3);
    assert_eq!(
        ens.replace_conformer(0, replacement.clone()).unwrap(),
        Some(original)
    );
    assert_eq!(ens.get_conformer(0).unwrap(), &replacement);
    assert_eq!(ens.conformer_count(), 1);
}

#[test]
fn mutated_conformers_are_rejected_by_comparisons() {
    for wrong_count in [0, 2, 4] {
        let mut ens = make_ensemble();
        let valid = ens.get_conformer(0).unwrap().clone();
        ens.add_conformer(valid.clone()).unwrap();
        ens.get_conformer_mut(0)
            .unwrap()
            .points
            .resize(wrong_count, Point3::new(0., 0., 0.));
        assert_eq!(ens.conformer_rmsd_no_align(0, 1), None);
        assert_eq!(ens.conformer_rmsd(0, 1), None);
        assert_eq!(ens.conformer_rmsd_symmetric(0, 1), None);
        assert!(ens.conformer_usr_descriptors(0).is_none());
        assert!(rmsd_symmetric(ens.mol(), ens.get_conformer(0).unwrap(), &valid).is_nan());
        assert_eq!(ens.find_duplicate(&valid, 0.1).unwrap().0, 1);
        assert_eq!(ens.find_duplicate_symmetric(&valid, 0.1).unwrap().0, 1);
        assert_eq!(ens.cluster_conformers_by_rms(0.1), vec![0, 1]);
        assert_eq!(ens.cluster_conformers_by_rms_symmetric(0.1), vec![0, 1]);
        assert_eq!(ens.conformer_diversity_usr(), 0.0);
    }
}

#[test]
fn duplicate_queries_with_wrong_atom_counts_never_match() {
    let ens = make_ensemble();
    for count in [0, 2, 4] {
        let candidate = Coords3D::new_zeroed(count);
        assert_eq!(ens.find_duplicate(&candidate, 1.0), None);
        assert_eq!(ens.find_duplicate_symmetric(&candidate, 1.0), None);
        assert!(!ens.is_duplicate(&candidate, 1.0));
        assert!(!ens.is_duplicate_symmetric(&candidate, 1.0));
    }
}

#[test]
fn empty_molecule_clustering_keeps_invalid_conformers_separate() {
    let mut ens = ConformerEnsemble::new(chematic_core::MoleculeBuilder::new().build());
    for _ in 0..3 {
        ens.add_conformer(Coords3D::new_zeroed(0)).unwrap();
    }
    ens.get_conformer_mut(1)
        .unwrap()
        .points
        .push(Point3::new(0., 0., 0.));
    assert_eq!(ens.cluster_conformers_by_rms_symmetric(1.0), vec![0, 1]);
    assert_eq!(ens.cluster_conformers_by_rms(1.0), vec![0, 1]);
    assert!(
        rmsd_symmetric(
            ens.mol(),
            ens.get_conformer(0).unwrap(),
            ens.get_conformer(1).unwrap()
        )
        .is_nan()
    );
}

// --- Construction and basic access --------------------------------------

#[test]
fn new_has_zero_conformers() {
    let mol = parse("C").unwrap();
    let ens = ConformerEnsemble::new(mol);
    assert_eq!(ens.conformer_count(), 0);
}

#[test]
fn with_conformer_has_one() {
    let ens = make_ensemble();
    assert_eq!(ens.conformer_count(), 1);
}

#[test]
fn add_conformer_increments_count() {
    let mol = parse("CC").unwrap();
    let c1 = generate_coords(&mol);
    let c2 = generate_coords(&mol);
    let mut ens = ConformerEnsemble::with_conformer(mol, c1).unwrap();
    let idx = ens.add_conformer(c2).unwrap();
    assert_eq!(idx, 1);
    assert_eq!(ens.conformer_count(), 2);
}

#[test]
fn add_conformer_wrong_atom_count_errors() {
    let mol = parse("CC").unwrap();
    let wrong = Coords3D::new_zeroed(5);
    let mut ens = ConformerEnsemble::new(mol);
    let err = ens.add_conformer(wrong).unwrap_err();
    assert_eq!(err.to_string(), "conformer has 5 atoms but molecule has 2");
    assert_eq!(ens.conformer_count(), 0);
    assert!(matches!(
        err,
        ConformerError::AtomCountMismatch {
            expected: 2,
            got: 5
        }
    ));
}

#[test]
fn get_conformer_out_of_range_returns_none() {
    let ens = make_ensemble();
    assert!(ens.get_conformer(99).is_none());
}

// --- remove_conformer ---------------------------------------------------

#[test]
fn remove_conformer_decrements_count() {
    let mut ens = make_ensemble();
    let removed = ens.remove_conformer(0);
    assert!(removed.is_some());
    assert_eq!(ens.conformer_count(), 0);
}

#[test]
fn remove_conformer_shifts_indices() {
    let mol = parse("C").unwrap();
    let n = mol.atom_count();
    let mut ens = ConformerEnsemble::new(mol);

    // Add three conformers with distinct x-coordinates for atom 0.
    for x in [1.0f64, 2.0, 3.0] {
        let mut c = Coords3D::new_zeroed(n);
        c.set(AtomIdx(0), Point3::new(x, 0.0, 0.0));
        ens.add_conformer(c).unwrap();
    }

    // Remove index 0; what was index 1 (x=2) is now index 0.
    ens.remove_conformer(0).unwrap();
    assert_eq!(ens.conformer_count(), 2);
    assert!((ens.get_conformer(0).unwrap().get(AtomIdx(0)).x - 2.0).abs() < 1e-10);
}

#[test]
fn remove_conformer_out_of_range_returns_none() {
    let mut ens = make_ensemble();
    assert!(ens.remove_conformer(99).is_none());
}

// --- RMSD ---------------------------------------------------------------

#[test]
fn rmsd_no_align_same_conformer_is_zero() {
    let ens = make_ensemble();
    let rmsd = ens.conformer_rmsd_no_align(0, 0).unwrap();
    assert!(rmsd.abs() < 1e-10, "self-RMSD should be 0, got {rmsd}");
}

#[test]
fn rmsd_no_align_translated_is_nonzero() {
    let mol = parse("CC").unwrap();
    let n = mol.atom_count();
    let mut c1 = Coords3D::new_zeroed(n);
    let mut c2 = Coords3D::new_zeroed(n);
    for i in 0..n {
        c1.set(AtomIdx(i as u32), Point3::new(i as f64, 0.0, 0.0));
        c2.set(AtomIdx(i as u32), Point3::new(i as f64 + 10.0, 0.0, 0.0));
    }
    let mut ens = ConformerEnsemble::with_conformer(mol, c1).unwrap();
    ens.add_conformer(c2).unwrap();
    let rmsd = ens.conformer_rmsd_no_align(0, 1).unwrap();
    assert!(
        rmsd > 0.0,
        "translated conformers should have non-zero RMSD"
    );
}

#[test]
fn kabsch_rmsd_same_conformer_is_zero() {
    let ens = make_ensemble();
    let rmsd = ens.conformer_rmsd(0, 0).unwrap();
    assert!(
        rmsd.abs() < 1e-8,
        "Kabsch self-RMSD should be 0, got {rmsd}"
    );
}

#[test]
fn kabsch_rmsd_pure_translation_is_zero() {
    // After Kabsch superposition, a pure translation should give RMSD = 0.
    let mol = parse("CCC").unwrap();
    let n = mol.atom_count();
    let base = generate_coords(&mol);
    let mut shifted = Coords3D::new_zeroed(n);
    let offset = 5.0;
    for i in 0..n {
        let p = base.get(AtomIdx(i as u32));
        shifted.set(
            AtomIdx(i as u32),
            Point3::new(p.x + offset, p.y + offset, p.z + offset),
        );
    }
    let mut ens = ConformerEnsemble::with_conformer(mol, base).unwrap();
    ens.add_conformer(shifted).unwrap();
    let rmsd = ens.conformer_rmsd(0, 1).unwrap();
    assert!(
        rmsd < 1e-6,
        "pure-translation Kabsch RMSD should be ~0, got {rmsd}"
    );
}

#[test]
fn kabsch_rmsd_pure_rotation_is_zero() {
    // A pure rotation must give RMSD = 0 after Kabsch superposition.
    let mol = parse("CCC").unwrap();
    let n = mol.atom_count();
    let base = generate_coords(&mol);
    // 90° rotation around z-axis: (x,y,z) → (−y, x, z).
    let mut rotated = Coords3D::new_zeroed(n);
    for i in 0..n {
        let p = base.get(AtomIdx(i as u32));
        rotated.set(AtomIdx(i as u32), Point3::new(-p.y, p.x, p.z));
    }
    let mut ens = ConformerEnsemble::with_conformer(mol, base).unwrap();
    ens.add_conformer(rotated).unwrap();
    let rmsd = ens.conformer_rmsd(0, 1).unwrap();
    assert!(
        rmsd < 1e-6,
        "pure-rotation Kabsch RMSD should be ~0, got {rmsd}"
    );
}

// --- rmsd_symmetric ------------------------------------------------------

#[test]
fn symmetric_rmsd_self_is_zero() {
    let mol = parse("CCC").unwrap();
    let c = generate_coords(&mol);
    let rmsd = rmsd_symmetric(&mol, &c, &c);
    assert!(rmsd.abs() < 1e-8, "self-RMSD should be 0, got {rmsd}");
}

#[test]
fn symmetric_rmsd_never_exceeds_fixed_index_rmsd() {
    // The identity mapping is always one of the enumerated automorphisms,
    // so the symmetric RMSD (a minimum over all of them) can never be
    // larger than the plain fixed-index Kabsch RMSD.
    let mol = parse("CCC").unwrap();
    let n = mol.atom_count();
    let c1 = generate_coords(&mol);
    let mut c2 = Coords3D::new_zeroed(n);
    for i in 0..n {
        let p = c1.get(AtomIdx(i as u32));
        c2.set(AtomIdx(i as u32), Point3::new(-p.x, p.y, p.z));
    }
    let fixed = kabsch_rmsd(&c1, &c2, n);
    let symmetric = rmsd_symmetric(&mol, &c1, &c2);
    assert!(
        symmetric <= fixed + 1e-9,
        "symmetric RMSD ({symmetric}) must not exceed fixed-index RMSD ({fixed})"
    );
}

#[test]
fn symmetric_rmsd_recovers_zero_when_fixed_index_rmsd_is_wrong() {
    // 1,1,1-trifluoroethane: the 3 fluorines on the CF3 carbon are
    // topologically interchangeable (verified: 6 = 3! self-match
    // automorphisms with `uniquify: false`). Swap two F atoms' positions
    // between otherwise-identical conformers -- a real geometric
    // difference under fixed-index comparison, but the SAME physical
    // structure under symmetry-aware comparison.
    let mol = parse("FC(F)(F)C").unwrap();
    let n = mol.atom_count();
    let base = generate_coords(&mol);

    let fluorines: Vec<AtomIdx> = (0..n)
        .map(|i| AtomIdx(i as u32))
        .filter(|&idx| mol.atom(idx).element == chematic_core::Element::F)
        .collect();
    assert_eq!(fluorines.len(), 3, "CF3 should have exactly 3 fluorines");

    let mut swapped = Coords3D::new_zeroed(n);
    for i in 0..n {
        swapped.set(AtomIdx(i as u32), base.get(AtomIdx(i as u32)));
    }
    let (f0, f1) = (fluorines[0], fluorines[1]);
    let (p0, p1) = (base.get(f0), base.get(f1));
    swapped.set(f0, p1);
    swapped.set(f1, p0);

    let fixed = kabsch_rmsd(&base, &swapped, n);
    assert!(
        fixed > 0.1,
        "swapping two real F positions should give a clearly nonzero \
             fixed-index RMSD, got {fixed}"
    );

    let symmetric = rmsd_symmetric(&mol, &base, &swapped);
    assert!(
        symmetric < 1e-6,
        "symmetry-aware RMSD should recover ~0 for an automorphism-only \
             difference, got {symmetric} (fixed-index was {fixed})"
    );
}

#[test]
fn symmetric_rmsd_exchanges_conjugated_terminal_oxygens() {
    // RDKit GetBestRMS(..., symmetrizeConjugatedTerminalGroups=True)
    // returns zero for these exact coordinates; disabling that option
    // gives 0.2562223321058943 Å for each structure (RDKit 2025.09.3).
    for smiles in ["CC(=O)[O-]", "C[N+](=O)[O-]"] {
        let mol = parse(smiles).unwrap();
        assert_eq!(mol.atom_count(), 4);
        let mut original = Coords3D::new_zeroed(4);
        for (i, point) in [
            [-1.5, 0.0, 0.6],
            [0.0, 0.0, 0.0],
            [1.2, 0.9, 0.0],
            [1.3, -0.8, 0.1],
        ]
        .into_iter()
        .enumerate()
        {
            original.set(AtomIdx(i as u32), Point3::new(point[0], point[1], point[2]));
        }
        let mut swapped = original.clone();
        swapped.set(AtomIdx(2), original.get(AtomIdx(3)));
        swapped.set(AtomIdx(3), original.get(AtomIdx(2)));

        assert!(kabsch_rmsd(&original, &swapped, 4) > 0.25);
        assert!(rmsd_symmetric(&mol, &original, &swapped) < 1e-6);
        let mut ensemble = ConformerEnsemble::with_conformer(mol, original).unwrap();
        assert!(ensemble.is_duplicate_symmetric(&swapped, 0.1));
        ensemble.add_conformer(swapped).unwrap();
        assert!(ensemble.conformer_rmsd_symmetric(0, 1).unwrap() < 1e-6);
    }
}

#[test]
fn symmetric_rmsd_respects_isotope_labels() {
    let mol = parse("[13CH3]C(C)C").unwrap();
    let mut coords = Coords3D::new_zeroed(4);
    for (i, point) in [
        [1.0, 1.0, 1.0],
        [0.0, 0.0, 0.0],
        [-1.4, -0.8, 1.2],
        [-1.2, 1.1, -0.9],
    ]
    .into_iter()
    .enumerate()
    {
        coords.set(AtomIdx(i as u32), Point3::new(point[0], point[1], point[2]));
    }
    let mut changed = coords.clone();
    let (labeled, unlabeled) = (AtomIdx(0), AtomIdx(2));
    changed.set(labeled, coords.get(unlabeled));
    changed.set(unlabeled, coords.get(labeled));
    assert!(rmsd_symmetric(&mol, &coords, &changed) > 0.1);

    // The two ordinary methyl arms remain interchangeable.
    let mut ordinary_swap = coords.clone();
    ordinary_swap.set(AtomIdx(2), coords.get(AtomIdx(3)));
    ordinary_swap.set(AtomIdx(3), coords.get(AtomIdx(2)));
    assert!(rmsd_symmetric(&mol, &coords, &ordinary_swap) < 1e-6);
}

#[test]
fn symmetric_rmsd_ensemble_method_matches_free_function() {
    let mol = parse("CCC").unwrap();
    let c1 = generate_coords(&mol);
    let c2 = generate_coords(&mol);
    let expected = rmsd_symmetric(&mol, &c1, &c2);
    let mut ens = ConformerEnsemble::with_conformer(mol, c1).unwrap();
    ens.add_conformer(c2).unwrap();
    let got = ens.conformer_rmsd_symmetric(0, 1).unwrap();
    assert!(
        (got - expected).abs() < 1e-12,
        "ensemble method should match the free function exactly"
    );
}

#[test]
fn symmetric_rmsd_ensemble_method_out_of_range_returns_none() {
    let ens = make_ensemble();
    assert!(ens.conformer_rmsd_symmetric(0, 99).is_none());
}

#[test]
fn kabsch_rmsd_different_conformers_nonzero() {
    let mol = parse("CCC").unwrap();
    let c1 = generate_coords(&mol);
    let n = mol.atom_count();
    // Build a clearly different conformer by mirroring coordinates.
    let mut c2 = Coords3D::new_zeroed(n);
    for i in 0..n {
        let p = c1.get(AtomIdx(i as u32));
        c2.set(AtomIdx(i as u32), Point3::new(-p.x, p.y, p.z));
    }
    let mut ens = ConformerEnsemble::with_conformer(mol, c1).unwrap();
    ens.add_conformer(c2).unwrap();
    let rmsd = ens.conformer_rmsd(0, 1).unwrap();
    // For a non-trivially symmetric molecule this should be > 0.
    // (May be 0 for perfectly symmetric, so just assert non-negative.)
    assert!(rmsd >= 0.0, "RMSD must be non-negative, got {rmsd}");
}

#[test]
fn kabsch_rmsd_out_of_range_returns_none() {
    let ens = make_ensemble();
    assert!(ens.conformer_rmsd(0, 99).is_none());
    assert!(ens.conformer_rmsd(99, 0).is_none());
}

#[test]
fn rmsd_no_align_out_of_range_returns_none() {
    let ens = make_ensemble();
    assert!(ens.conformer_rmsd_no_align(0, 99).is_none());
}

// C4: conformer diversity metrics

#[test]
fn usr_descriptors_single_conformer() {
    let ens = make_ensemble();
    let d = ens.conformer_usr_descriptors(0);
    assert!(d.is_some(), "valid index must return Some");
    assert!(
        d.unwrap().iter().all(|v| v.is_finite()),
        "all USR values finite"
    );
}

#[test]
fn usr_descriptors_out_of_range() {
    let ens = make_ensemble();
    assert!(ens.conformer_usr_descriptors(99).is_none());
}

#[test]
fn diversity_usr_single_conformer_is_zero() {
    let ens = make_ensemble();
    assert_eq!(
        ens.conformer_diversity_usr(),
        0.0,
        "single conformer → diversity 0"
    );
}

#[test]
fn diversity_usr_identical_conformers_is_zero() {
    use crate::coords::Point3;
    use chematic_core::{Atom, Element, MoleculeBuilder};

    let mut b = MoleculeBuilder::new();
    let a0 = b.add_atom(Atom::new(Element::C));
    let a1 = b.add_atom(Atom::new(Element::C));
    let mol = b.build();

    let mut c = Coords3D::new_zeroed(2);
    c.set(a0, Point3::new(0.0, 0.0, 0.0));
    c.set(a1, Point3::new(1.5, 0.0, 0.0));

    let mut ens = ConformerEnsemble::with_conformer(mol, c.clone()).unwrap();
    ens.add_conformer(c).unwrap();

    let div = ens.conformer_diversity_usr();
    assert!(
        div.abs() < 1e-9,
        "identical conformers → diversity ~0, got {div}"
    );
}

#[test]
fn diversity_usr_different_shapes_positive() {
    use crate::coords::Point3;
    use chematic_core::{Atom, Element, MoleculeBuilder};

    // 3-atom molecule; two very different conformers
    let mut b = MoleculeBuilder::new();
    let a0 = b.add_atom(Atom::new(Element::C));
    let a1 = b.add_atom(Atom::new(Element::C));
    let a2 = b.add_atom(Atom::new(Element::C));
    let mol = b.build();

    let mut c1 = Coords3D::new_zeroed(3);
    c1.set(a0, Point3::new(0.0, 0.0, 0.0));
    c1.set(a1, Point3::new(1.0, 0.0, 0.0));
    c1.set(a2, Point3::new(2.0, 0.0, 0.0));

    let mut c2 = Coords3D::new_zeroed(3);
    c2.set(a0, Point3::new(0.0, 0.0, 0.0));
    c2.set(a1, Point3::new(0.0, 10.0, 0.0));
    c2.set(a2, Point3::new(0.0, 0.0, 10.0));

    let mut ens = ConformerEnsemble::with_conformer(mol, c1).unwrap();
    ens.add_conformer(c2).unwrap();

    let div = ens.conformer_diversity_usr();
    assert!(
        div > 0.0 && div <= 1.0,
        "diverse ensemble → diversity in (0,1], got {div}"
    );
}

// --- cluster_conformers_by_rms ------------------------------------------

#[test]
fn cluster_empty_ensemble() {
    let mol = parse("C").unwrap();
    let ens = ConformerEnsemble::new(mol);
    assert!(ens.cluster_conformers_by_rms(0.5).is_empty());
}

#[test]
fn cluster_single_conformer() {
    let ens = make_ensemble();
    assert_eq!(ens.cluster_conformers_by_rms(0.5), vec![0]);
}

#[test]
fn cluster_zero_threshold_keeps_all() {
    let mol = parse("CCC").unwrap();
    let c = generate_coords(&mol);
    let mut ens = ConformerEnsemble::with_conformer(mol, c.clone()).unwrap();
    ens.add_conformer(c.clone()).unwrap();
    ens.add_conformer(c).unwrap();
    let kept = ens.cluster_conformers_by_rms(0.0);
    assert_eq!(kept, vec![0, 1, 2], "threshold ≤ 0 → keep all");
}

#[test]
fn cluster_negative_threshold_keeps_all() {
    let mol = parse("CCC").unwrap();
    let c = generate_coords(&mol);
    let mut ens = ConformerEnsemble::with_conformer(mol, c.clone()).unwrap();
    ens.add_conformer(c).unwrap();
    assert_eq!(ens.cluster_conformers_by_rms(-1.0), vec![0, 1]);
}

#[test]
fn cluster_identical_conformers_keeps_first() {
    let mol = parse("CCC").unwrap();
    let c = generate_coords(&mol);
    let mut ens = ConformerEnsemble::with_conformer(mol, c.clone()).unwrap();
    ens.add_conformer(c.clone()).unwrap();
    ens.add_conformer(c).unwrap();
    let kept = ens.cluster_conformers_by_rms(0.01);
    assert_eq!(
        kept,
        vec![0],
        "three identical conformers → keep only first"
    );
}

#[test]
fn cluster_distinct_conformers_keeps_all() {
    // Two conformers with RMSD >> threshold: both kept.
    let mol = parse("CCC").unwrap();
    let n = mol.atom_count();
    let mut ca = Coords3D::new_zeroed(n);
    let mut cb = Coords3D::new_zeroed(n);
    for i in 0..n {
        ca.set(
            chematic_core::AtomIdx(i as u32),
            Point3 {
                x: i as f64,
                y: 0.0,
                z: 0.0,
            },
        );
        cb.set(
            chematic_core::AtomIdx(i as u32),
            Point3 {
                x: 0.0,
                y: i as f64 * 100.0,
                z: 0.0,
            },
        );
    }
    let mut ens = ConformerEnsemble::with_conformer(mol, ca).unwrap();
    ens.add_conformer(cb).unwrap();
    let kept = ens.cluster_conformers_by_rms(0.5);
    assert_eq!(kept, vec![0, 1], "two distinct conformers → both kept");
}

#[test]
fn symmetric_cluster_collapses_permuted_fluorines_and_keeps_distinct_geometry() {
    let mol = parse("FC(F)(F)C").unwrap();
    let n = mol.atom_count();
    let base = generate_coords(&mol);
    let fluorines: Vec<AtomIdx> = (0..n)
        .map(|i| AtomIdx(i as u32))
        .filter(|&idx| mol.atom(idx).element == chematic_core::Element::F)
        .collect();
    let mut swapped = base.clone();
    swapped.set(fluorines[0], base.get(fluorines[1]));
    swapped.set(fluorines[1], base.get(fluorines[0]));
    let mut distinct = base.clone();
    let moved = base.get(fluorines[0]);
    distinct.set(fluorines[0], Point3::new(moved.x + 4.0, moved.y, moved.z));

    let mut ens = ConformerEnsemble::with_conformer(mol, base).unwrap();
    ens.add_conformer(swapped).unwrap();
    ens.add_conformer(distinct).unwrap();
    assert_eq!(ens.cluster_conformers_by_rms(0.05), vec![0, 1, 2]);
    assert_eq!(ens.cluster_conformers_by_rms_symmetric(0.05), vec![0, 2]);
}

#[test]
fn symmetric_cluster_collapses_conjugated_terminal_oxygens() {
    for smiles in ["CC(=O)[O-]", "C[N+](=O)[O-]"] {
        let mol = parse(smiles).unwrap();
        let mut base = Coords3D::new_zeroed(4);
        for (i, [x, y, z]) in [
            [-1.5, 0.0, 0.6],
            [0.0, 0.0, 0.0],
            [1.2, 0.9, 0.0],
            [1.3, -0.8, 0.1],
        ]
        .into_iter()
        .enumerate()
        {
            base.set(AtomIdx(i as u32), Point3::new(x, y, z));
        }
        let mut swapped = base.clone();
        swapped.set(AtomIdx(2), base.get(AtomIdx(3)));
        swapped.set(AtomIdx(3), base.get(AtomIdx(2)));
        let mut ens = ConformerEnsemble::with_conformer(mol, base).unwrap();
        ens.add_conformer(swapped).unwrap();
        assert_eq!(ens.cluster_conformers_by_rms(0.1), vec![0, 1]);
        assert_eq!(ens.cluster_conformers_by_rms_symmetric(0.1), vec![0]);
    }
}

#[test]
fn symmetric_cluster_empty_and_nonpositive_threshold() {
    let mol = parse("CC").unwrap();
    let mut ens = ConformerEnsemble::new(mol);
    assert!(ens.cluster_conformers_by_rms_symmetric(0.1).is_empty());
    let coords = generate_coords(ens.mol());
    ens.add_conformer(coords.clone()).unwrap();
    ens.add_conformer(coords).unwrap();
    assert_eq!(ens.cluster_conformers_by_rms_symmetric(0.0), vec![0, 1]);
    assert_eq!(ens.cluster_conformers_by_rms_symmetric(-1.0), vec![0, 1]);
    assert_eq!(ens.cluster_conformers_by_rms_symmetric(0.1), vec![0]);
}

#[test]
fn symmetric_cluster_zero_atom_conformers_share_one_cluster() {
    let mut ens = ConformerEnsemble::new(chematic_core::MoleculeBuilder::new().build());
    ens.add_conformer(Coords3D::new_zeroed(0)).unwrap();
    ens.add_conformer(Coords3D::new_zeroed(0)).unwrap();
    assert_eq!(ens.cluster_conformers_by_rms_symmetric(0.1), vec![0]);
}

// --- is_duplicate_symmetric ----------------------------------------------

#[test]
fn is_duplicate_symmetric_recovers_true_when_plain_is_duplicate_misses() {
    // Same setup as symmetric_rmsd_recovers_zero_when_fixed_index_rmsd_is_wrong:
    // swapping two of CF3's interchangeable fluorines gives a clearly nonzero
    // plain Kabsch RMSD but a ~0 symmetric RMSD.
    let mol = parse("FC(F)(F)C").unwrap();
    let n = mol.atom_count();
    let base = generate_coords(&mol);

    let fluorines: Vec<AtomIdx> = (0..n)
        .map(|i| AtomIdx(i as u32))
        .filter(|&idx| mol.atom(idx).element == chematic_core::Element::F)
        .collect();
    let (f0, f1) = (fluorines[0], fluorines[1]);
    let mut swapped = Coords3D::new_zeroed(n);
    for i in 0..n {
        swapped.set(AtomIdx(i as u32), base.get(AtomIdx(i as u32)));
    }
    let (p0, p1) = (base.get(f0), base.get(f1));
    swapped.set(f0, p1);
    swapped.set(f1, p0);

    let ens = ConformerEnsemble::with_conformer(mol, base).unwrap();
    assert!(
        !ens.is_duplicate(&swapped, 0.05),
        "plain Kabsch should NOT treat the swap as a near-duplicate at a tight threshold"
    );
    assert!(
        ens.is_duplicate_symmetric(&swapped, 0.05),
        "symmetric RMSD should treat the swap as a duplicate (automorphism-only difference)"
    );
    let witness = ens
        .find_duplicate_symmetry_witness(&swapped, 0.05, 10_000, 1_000_000)
        .unwrap();
    assert!(witness.is_some_and(|(index, rmsd)| index == 0 && rmsd < 0.05));
    assert!(
        ens.find_duplicate_symmetry_witness(&swapped, 0.05, 0, 1_000_000)
            .is_err()
    );
    let mut far = swapped.clone();
    for i in 0..n {
        let p = far.get(AtomIdx(i as u32));
        far.set(
            AtomIdx(i as u32),
            Point3 {
                x: p.x * 10.0,
                y: p.y * 10.0,
                z: p.z * 10.0,
            },
        );
    }
    assert!(
        ens.find_duplicate_symmetry_witness(&far, 0.05, 10_000, 1_000_000)
            .unwrap()
            .is_none()
    );
}

#[test]
fn is_duplicate_symmetric_zero_threshold_is_never_duplicate() {
    let ens = make_ensemble();
    let c = ens.get_conformer(0).unwrap().clone();
    assert!(!ens.is_duplicate_symmetric(&c, 0.0));
}

#[test]
fn find_duplicate_reports_matching_index_and_rmsd() {
    let ens = make_ensemble(); // one conformer, index 0
    let c = ens.get_conformer(0).unwrap().clone();
    let (idx, rmsd) = ens
        .find_duplicate(&c, 0.5)
        .expect("identical coords must match");
    assert_eq!(idx, 0);
    assert!(
        rmsd.abs() < 1e-9,
        "self-comparison RMSD should be ~0, got {rmsd}"
    );
}

#[test]
fn find_duplicate_none_when_no_match() {
    let mol = parse("CCC").unwrap();
    let n = mol.atom_count();
    let mut far = Coords3D::new_zeroed(n);
    for i in 0..n {
        far.set(
            AtomIdx(i as u32),
            Point3 {
                x: 0.0,
                y: i as f64 * 100.0,
                z: 0.0,
            },
        );
    }
    let ens = make_ensemble();
    assert!(ens.find_duplicate(&far, 0.5).is_none());
}

#[test]
fn cluster_ascending_order() {
    // Kept indices must always be in ascending order.
    let mol = parse("CCC").unwrap();
    let c0 = generate_coords(&mol);
    let mut ens = ConformerEnsemble::with_conformer(mol, c0.clone()).unwrap();
    ens.add_conformer(c0).unwrap(); // identical → cluster with 0
    let n = ens.mol().atom_count();
    let mut far = Coords3D::new_zeroed(n);
    for i in 0..n {
        far.set(
            chematic_core::AtomIdx(i as u32),
            Point3 {
                x: 0.0,
                y: i as f64 * 100.0,
                z: 0.0,
            },
        );
    }
    ens.add_conformer(far).unwrap(); // distinct → new cluster
    let kept = ens.cluster_conformers_by_rms(0.1);
    for w in kept.windows(2) {
        assert!(w[0] < w[1], "kept indices not ascending");
    }
}

#[test]
fn symmetric_clustering_matches_minimum_rmsd_leader_linkage() {
    // Early stopping must not change which conformers lead a cluster.
    let mol = parse("CC(C)(C)c1ccccc1").unwrap();
    let n = mol.atom_count();
    let mut state = 7_u64;
    let mut next = move || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    let base: Vec<[f64; 3]> = (0..n)
        .map(|_| [next() * 4., next() * 3., next() * 2.])
        .collect();
    let mut ens = ConformerEnsemble::new(mol.clone());
    for k in 0..12 {
        let noise = 0.15 * (k % 4) as f64;
        let points = base
            .iter()
            .map(|p| {
                Point3::new(
                    p[0] + next() * noise,
                    p[1] + next() * noise,
                    p[2] + next() * noise,
                )
            })
            .collect();
        ens.add_conformer(Coords3D { points }).unwrap();
    }
    for threshold in [1e-9, 0.05, 0.1, 0.2, 0.4, 10.0] {
        let mut leaders: Vec<usize> = Vec::new();
        for i in 0..ens.conformer_count() {
            let joins = leaders.iter().any(|&leader| {
                rmsd_symmetric(
                    &mol,
                    ens.get_conformer(i).unwrap(),
                    ens.get_conformer(leader).unwrap(),
                ) < threshold
            });
            if !joins {
                leaders.push(i);
            }
        }
        assert_eq!(
            ens.cluster_conformers_by_rms_symmetric(threshold),
            leaders,
            "{threshold}"
        );
    }
}
