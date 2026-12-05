use super::*;
use crate::stereo_constraints::verify_stereo;
use chematic_core::{Coords3D, Point3};

#[test]
fn zero_seed_quality_profile_searches_new_batches() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCCCCCO").unwrap());
    let options = RdkitEmbedOptions {
        random_seed: 0,
        ..Default::default()
    };
    let prepared = prepare_fragments(&molecule, &options).unwrap();
    assert!(!corrected_torsion_gradient_can_differ(&prepared));
    let mut batches = Vec::new();
    for offset in [0, 3, 6] {
        let coords = embed_prepared_multiple_confs(&prepared, 3, offset, &options, false).unwrap();
        batches.push(optimize_mmff_molecule(&molecule, coords, 0).unwrap());
    }
    assert_ne!(batches[0][0].coords, batches[1][0].coords);
    assert_ne!(batches[1][0].coords, batches[2][0].coords);
    let best_energy = batches
        .iter()
        .flatten()
        .map(|c| c.energy)
        .min_by(f64::total_cmp)
        .unwrap();
    let selected =
        etkdg_embed_multiple_confs_mmff_best_gradient(&molecule, 3, &options, 0).unwrap();
    assert_eq!(selected.len(), 3);
    assert_eq!(selected[0].energy, best_energy);
    assert!(
        selected
            .iter()
            .all(|chosen| batches.iter().flatten().any(|c| chosen.coords == c.coords))
    );
}

#[test]
fn quality_profile_uses_new_seeds_when_gradients_match() {
    let molecule = chematic_chem::add_hydrogens(
        &chematic_smiles::parse("CC(C)Cc1ccc(cc1)C(C)C(=O)O").unwrap(),
    );
    let options = RdkitEmbedOptions::default();
    let prepared = prepare_fragments(&molecule, &options).unwrap();
    assert!(!corrected_torsion_gradient_can_differ(&prepared));

    let first = rdkit_embed_multiple_confs_mmff(&molecule, 4, &options, 200).unwrap();
    let next_coords = embed_prepared_multiple_confs(&prepared, 4, 4, &options, false).unwrap();
    let next = optimize_mmff_molecule(&molecule, next_coords, 200).unwrap();
    let third_coords = embed_prepared_multiple_confs(&prepared, 4, 8, &options, false).unwrap();
    let third = optimize_mmff_molecule(&molecule, third_coords, 200).unwrap();
    let fourth_coords = embed_prepared_multiple_confs(&prepared, 4, 12, &options, false).unwrap();
    let fourth = optimize_mmff_molecule(&molecule, fourth_coords, 200).unwrap();
    assert_eq!(first.len(), 4);
    assert_eq!(next.len(), 4);
    assert_eq!(third.len(), 4);
    assert!(first.iter().zip(&next).any(|(a, b)| a.coords != b.coords));
    assert!(next.iter().zip(&third).any(|(a, b)| a.coords != b.coords));

    let selected =
        etkdg_embed_multiple_confs_mmff_best_gradient(&molecule, 4, &options, 200).unwrap();
    let best = |ensemble: &[RdkitMmffConformer]| {
        ensemble
            .iter()
            .map(|candidate| candidate.energy)
            .min_by(f64::total_cmp)
            .unwrap()
    };
    assert_eq!(selected.len(), 4);
    assert!(best(&selected) <= best(&first).min(best(&next)).min(best(&third)));
    assert!(selected.iter().all(|chosen| {
        first
            .iter()
            .chain(&next)
            .chain(&third)
            .chain(&fourth)
            .any(|original| chosen.coords == original.coords)
    }));
}

#[test]
fn torsion_search_does_not_raise_best_converged_energy() {
    let molecule = chematic_chem::add_hydrogens(
        &chematic_smiles::parse("COc1cc2nc(N3CCN(S(=O)(=O)c4cccs4)CC3)nc(N)c2cc1OC").unwrap(),
    );
    let options = RdkitEmbedOptions::default();
    let baseline =
        etkdg_embed_multiple_confs_mmff_best_gradient(&molecule, 20, &options, 200).unwrap();
    let improved =
        etkdg_embed_multiple_confs_mmff_torsion_search(&molecule, 20, &options, 200).unwrap();
    let best_converged = |rows: &[RdkitMmffConformer]| {
        rows.iter()
            .filter(|row| row.status == 0)
            .map(|row| row.energy)
            .min_by(f64::total_cmp)
            .unwrap()
    };
    assert_eq!(baseline.len(), improved.len());
    let before = best_converged(&baseline);
    let after = best_converged(&improved);
    assert!(
        after <= before + 1e-6,
        "torsion search: {before} -> {after}"
    );
    // ETKDG and BFGS can enter different basins across builds and targets.
    // A separate fixed-input test checks that a known basin can be improved.
}

#[test]
fn torsion_search_improves_fixed_conformer() {
    let molecule = chematic_chem::add_hydrogens(
        &chematic_smiles::parse("COc1cc2nc(N3CCN(S(=O)(=O)c4cccs4)CC3)nc(N)c2cc1OC").unwrap(),
    );
    let coords: Vec<[f64; 3]> = include_str!("../../../tests/fixtures/torsion-search-source.dat")
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let values: Vec<f64> = line
                .split_whitespace()
                .map(|x| x.parse().unwrap())
                .collect();
            values.try_into().unwrap()
        })
        .collect();
    assert_eq!(coords.len(), molecule.atom_count());
    let field =
        chematic_ff::rdkit_mmff::RdkitMmffField::new(&molecule, &coords, 100.0, true).unwrap();
    let before = field.energy(coords.as_flattened());
    assert!((before - (-52.54888168575265)).abs() < 1e-6);
    let source = RdkitMmffConformer {
        status: 0,
        energy: before,
        coords,
    };
    let result = refine_best_with_torsion_moves(&molecule, vec![source], 200, None);
    assert_eq!(result.len(), 1);
    let after = &result[0];
    assert_eq!(after.status, 0);
    assert!(
        after.energy < before - 0.5,
        "torsion search: {before} -> {}",
        after.energy
    );
    let rescored =
        chematic_ff::rdkit_mmff::RdkitMmffField::new(&molecule, &after.coords, 100.0, true)
            .unwrap()
            .energy(after.coords.as_flattened());
    assert!((rescored - after.energy).abs() < 1e-6);
    let checked = Coords3D {
        points: after
            .coords
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect(),
    };
    let stereo = verify_stereo(&molecule, &checked);
    assert_eq!(stereo.n_violations(), 0);
    assert_eq!(stereo.n_unevaluable(), 0);
}

#[test]
fn torsion_search_pool_preserves_output_count_and_legacy_result() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCCO").unwrap());
    let options = RdkitEmbedOptions::default();
    let legacy =
        etkdg_embed_multiple_confs_mmff_torsion_search(&molecule, 4, &options, 200).unwrap();
    let same =
        etkdg_embed_multiple_confs_mmff_torsion_search_with_pool(&molecule, 4, 4, &options, 200)
            .unwrap();
    assert_eq!(
        legacy
            .iter()
            .map(|row| (row.status, row.energy))
            .collect::<Vec<_>>(),
        same.iter()
            .map(|row| (row.status, row.energy))
            .collect::<Vec<_>>()
    );
    let pooled =
        etkdg_embed_multiple_confs_mmff_torsion_search_with_pool(&molecule, 4, 8, &options, 200)
            .unwrap();
    assert_eq!(pooled.len(), 4);
    assert!(
        pooled
            .iter()
            .any(|row| row.status == 0 && row.energy.is_finite())
    );
    assert!(
        etkdg_embed_multiple_confs_mmff_torsion_search_with_pool(&molecule, 4, 3, &options, 200,)
            .is_err()
    );
}

#[test]
fn quality_profile_extends_search_after_third_batch_improves() {
    let molecule = chematic_chem::add_hydrogens(
        &chematic_smiles::parse(
            "c1ccc2c(c1)c1cc[n+]2Cc2ccc(cc2)-c2ccc(cc2)C[n+]2ccc(c3ccccc32)NCCCCCCCCCCN1",
        )
        .unwrap(),
    );
    let options = RdkitEmbedOptions::default();
    let prepared = prepare_fragments(&molecule, &options).unwrap();
    assert!(!corrected_torsion_gradient_can_differ(&prepared));

    let first_three = rdkit_embed_multiple_confs_mmff(&molecule, 24, &options, 1000).unwrap();
    let before = lowest_finite_energy(&first_three).unwrap();
    let selected =
        etkdg_embed_multiple_confs_mmff_best_gradient(&molecule, 8, &options, 1000).unwrap();
    let after = lowest_finite_energy(&selected).unwrap();
    assert!(selected.iter().all(|candidate| candidate.status == 0));
    // With RDKit 2026.09.3 bounds the first three batches already reach this
    // minimum; the extended search must not lose it.
    assert!(after <= before, "fourth batch: {before} -> {after}");
}

#[test]
fn quality_profile_retries_best_unconverged_candidate() {
    let molecule = chematic_chem::add_hydrogens(
        &chematic_smiles::parse("COc1cc(N2CCN(c3cc(OC)c(OC)c(OC)c3)CC2)cc(OC)c1OC").unwrap(),
    );
    let options = RdkitEmbedOptions::default();
    let initial = rdkit_embed_multiple_confs_mmff(&molecule, 40, &options, 200).unwrap();
    assert_eq!(initial.len(), 40);
    assert!(initial.iter().all(|candidate| candidate.status != 0));
    let best_initial = initial
        .iter()
        .map(|candidate| candidate.energy)
        .min_by(f64::total_cmp)
        .unwrap();

    let selected =
        etkdg_embed_multiple_confs_mmff_best_gradient(&molecule, 20, &options, 200).unwrap();
    assert_eq!(selected.len(), 20);
    assert_eq!(selected[0].status, 0);
    assert!(selected[0].energy <= best_initial);
    let coordinates = Coords3D {
        points: selected[0]
            .coords
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect(),
    };
    let stereo = verify_stereo(&molecule, &coordinates);
    assert_eq!(stereo.n_violations(), 0);
    assert_eq!(stereo.n_unevaluable(), 0);
}

#[test]
fn quality_profile_retries_unfinished_minimum_even_with_other_converged_candidates() {
    let molecule = chematic_chem::add_hydrogens(
        &chematic_smiles::parse("O=C(C1CCCCN1)N1CCN(Cc2cccnc2)CC1").unwrap(),
    );
    let options = RdkitEmbedOptions::default();
    let initial = rdkit_embed_multiple_confs_mmff(&molecule, 40, &options, 200).unwrap();
    let best = initial
        .iter()
        .min_by(|left, right| left.energy.total_cmp(&right.energy))
        .unwrap();
    let previous_converged_energy = initial
        .iter()
        .filter(|candidate| candidate.status == 0)
        .map(|candidate| candidate.energy)
        .min_by(f64::total_cmp)
        .unwrap();
    let best_energy = best.energy;

    let selected =
        etkdg_embed_multiple_confs_mmff_best_gradient(&molecule, 20, &options, 200).unwrap();
    assert_eq!(selected[0].status, 0);
    if best.status != 0 && best_energy < previous_converged_energy {
        // An unfinished candidate holds the lowest energy: the retry must
        // finish it below every converged candidate.
        assert!(selected[0].energy < previous_converged_energy - 0.1);
    } else {
        // RDKit 2026.09.3 bounds: the minimum already converges.
        assert!(selected[0].energy <= best_energy + 1e-9);
    }
}

#[test]
fn quality_profile_retries_new_seed_batch_minimum() {
    let molecule = chematic_chem::add_hydrogens(
        &chematic_smiles::parse("COc1cc2nc(N3CCN(/C(S)=N/c4ccccc4)CC3)nc(N)c2cc1OC").unwrap(),
    );
    let selected = etkdg_embed_multiple_confs_mmff_best_gradient(
        &molecule,
        20,
        &RdkitEmbedOptions::default(),
        200,
    )
    .unwrap();
    assert_eq!(selected.len(), 20);
    let best = selected
        .iter()
        .min_by(|left, right| left.energy.total_cmp(&right.energy))
        .unwrap();
    assert_eq!(best.status, 0);
    assert!(best.energy < -46.6, "energy: {}", best.energy);
    let coords = Coords3D {
        points: best
            .coords
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect(),
    };
    let stereo = verify_stereo(&molecule, &coords);
    assert_eq!(stereo.n_violations(), 0);
    assert_eq!(stereo.n_unevaluable(), 0);
}

#[test]
fn quality_pool_retains_best_energy_and_converged_candidates_from_both_batches() {
    let candidate = |energy, status, marker| RdkitMmffConformer {
        coords: vec![[marker, 0.0, 0.0]],
        status,
        energy,
    };
    let compatibility = vec![
        candidate(-8.0, 0, 1.0),
        candidate(-7.0, 0, 2.0),
        candidate(-6.0, 1, 3.0),
    ];
    let alternative = vec![
        candidate(-10.0, 1, 4.0),
        candidate(-9.0, 1, 5.0),
        candidate(-5.0, 1, 6.0),
    ];
    let selected = select_quality_candidates(compatibility, alternative, 3);
    assert_eq!(selected.len(), 3);
    assert_eq!(
        selected
            .iter()
            .map(|candidate| candidate.energy)
            .collect::<Vec<_>>(),
        vec![-10.0, -8.0, -7.0]
    );
    assert_eq!(
        selected
            .iter()
            .filter(|candidate| candidate.status == 0)
            .count(),
        2
    );
}

#[test]
fn corrected_ensemble_preserves_single_seed_and_opt_in_boundary() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("CS(=O)(=O)NCC").unwrap());
    let options = RdkitEmbedOptions::default();
    let single = etkdg_embed_molecule_corrected(&molecule, &options).unwrap();
    let corrected = etkdg_embed_multiple_confs_corrected(&molecule, 2, &options).unwrap();
    let compatibility = rdkit_embed_multiple_confs(&molecule, 2, &options).unwrap();
    assert_eq!(corrected.len(), 2);
    assert_eq!(compatibility.len(), 2);
    assert_eq!(corrected[0], single);
    // RDKit 2026.09.2 fixed #8715 itself, so the compatibility path now uses
    // the exact sixth-order gradient too; the two modes differ only by the
    // evaluation order of that gradient.
    let optimized = etkdg_embed_multiple_confs_mmff_corrected(&molecule, 2, &options, 200).unwrap();
    assert_eq!(optimized.len(), 2);
    assert!(
        optimized
            .iter()
            .all(|candidate| candidate.energy.is_finite())
    );
    let selected =
        etkdg_embed_multiple_confs_mmff_best_gradient(&molecule, 2, &options, 200).unwrap();
    let compatibility = rdkit_embed_multiple_confs_mmff(&molecule, 2, &options, 200).unwrap();
    let best = |ensemble: &[RdkitMmffConformer]| {
        ensemble
            .iter()
            .map(|candidate| candidate.energy)
            .fold(f64::INFINITY, f64::min)
    };
    assert_eq!(selected.len(), 2);
    assert!(best(&selected) <= best(&compatibility));
    assert!(best(&selected) <= best(&optimized));
}

#[test]
fn corrected_checked_ensemble_verifies_the_returned_gradient() {
    let molecule = chematic_chem::add_hydrogens(
        &chematic_smiles::parse("CC(C)([NH3+])CNc1nc(-c2ccncc2)cc2cnccc12").unwrap(),
    );
    let options = RdkitEmbedOptions::default();
    let original = etkdg_embed_multiple_confs_mmff_corrected(&molecule, 20, &options, 200).unwrap();
    let checked =
        etkdg_embed_multiple_confs_mmff_corrected_checked(&molecule, 20, &options, 200).unwrap();
    let embedded = etkdg_embed_multiple_confs_corrected(&molecule, 20, &options).unwrap();
    let prepared_field =
        chematic_ff::rdkit_mmff::RdkitMmffField::new(&molecule, &embedded[0], 100.0, true).unwrap();
    assert_eq!(original.len(), checked.len());
    for (before, after) in original.iter().zip(&checked) {
        assert_eq!(before.coords, after.coords);
        assert_eq!(
            after.energy,
            prepared_field.energy(after.coords.as_flattened())
        );
        if after.status == 0 {
            let field =
                chematic_ff::rdkit_mmff::RdkitMmffField::new(&molecule, &after.coords, 100.0, true)
                    .unwrap();
            let flat = after.coords.as_flattened();
            let mut gradient = vec![0.0; flat.len()];
            field.gradient(flat, &mut gradient);
            assert!(gradient.iter().all(|v| v.is_finite() && v.abs() <= 0.01));
        }
    }
    #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
    assert!(
        original
            .iter()
            .zip(&checked)
            .any(|(before, after)| before.status == 0 && after.status == 1)
    );
}

#[cfg(all(target_os = "linux", target_arch = "x86_64"))]
#[test]
fn corrected_checked_ensemble_preserves_macrocycle_double_bond_stereo() {
    // Exposed Prime development case: candidate 43 crosses an E double bond
    // during unconstrained MMFF optimization on the Linux reference runner.
    let smiles = "CO[C@H]1C[C@H](CC[C@@H](C)[C@H](O)[C@H](C)[C@H]2OC(=O)/C=C/C(C)=C/C[C@H](O)C[C@@H]3C=CC[C@@H](C[C@H](OC)[C@@H](C)[C@@H](O)C[C@@H](O)[C@H](C)[C@@H]([C@@H](C)[C@@H](O)[C@@H](C)CC[C@H]4C[C@H](OC)C[C@H](C)O4)OC(=O)/C=C/C(C)=C\\C[C@@H](O)C[C@@H]4C=CC[C@@H](C[C@H](OC)[C@@H](C)[C@@H](O)C[C@@H](O)[C@@H]2C)O4)O3)O[C@@H](C)C1";
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
    // The ensemble seed schedule maps base 42, index 43 to 1848. Running just
    // that seed keeps the regression fast; the Python oracle checks the full
    // 44-candidate ensemble separately.
    let options = RdkitEmbedOptions {
        random_seed: 1848,
        ..Default::default()
    };
    let embedded = etkdg_embed_multiple_confs_corrected(&molecule, 1, &options).unwrap();
    let unchecked = etkdg_embed_multiple_confs_mmff_corrected(&molecule, 1, &options, 200).unwrap();
    let checked =
        etkdg_embed_multiple_confs_mmff_corrected_checked(&molecule, 1, &options, 200).unwrap();
    assert_eq!(embedded.len(), 1);
    assert_eq!(unchecked.len(), 1);
    assert_eq!(checked.len(), 1);
    assert!(stereo_safe_retry(&molecule, &embedded[0]));
    assert!(
        checked
            .iter()
            .all(|candidate| stereo_safe_retry(&molecule, &candidate.coords))
    );
    if stereo_safe_retry(&molecule, &unchecked[0].coords) {
        // RDKit 2026.09.3 bounds: none of the first 80 ensemble seeds crosses
        // the E bond any more, so the checked path keeps the optimized pose.
        assert_eq!(checked[0].coords, unchecked[0].coords);
    } else {
        assert_eq!(checked[0].coords, embedded[0]);
        assert_eq!(checked[0].status, 1);
        let field =
            chematic_ff::rdkit_mmff::RdkitMmffField::new(&molecule, &embedded[0], 100.0, true)
                .unwrap();
        assert_eq!(checked[0].energy, field.energy(embedded[0].as_flattened()));
    }
}

#[test]
fn corrected_repair_is_bounded_and_stereo_safe() {
    let molecule = chematic_chem::add_hydrogens(
        &chematic_smiles::parse("CC(C)([NH3+])CNc1nc(-c2ccncc2)cc2cnccc12").unwrap(),
    );
    let options = RdkitEmbedOptions::default();
    let checked =
        etkdg_embed_multiple_confs_mmff_corrected_checked(&molecule, 20, &options, 200).unwrap();
    let disabled =
        etkdg_embed_multiple_confs_mmff_corrected_repair(&molecule, 20, &options, 200, 0).unwrap();
    let repaired =
        etkdg_embed_multiple_confs_mmff_corrected_repair(&molecule, 20, &options, 200, 400)
            .unwrap();
    assert_eq!(checked.len(), repaired.len());
    for ((initial, no_retry), after) in checked.iter().zip(&disabled).zip(&repaired) {
        assert_eq!(initial.coords, no_retry.coords);
        assert_eq!(initial.energy, no_retry.energy);
        assert_eq!(initial.status, no_retry.status);
        if initial.coords != after.coords {
            assert_eq!(after.status, 0);
            assert!(after.energy <= initial.energy);
            assert!(stereo_safe_retry(&molecule, &after.coords));
        }
    }
    #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
    assert!(
        checked
            .iter()
            .zip(&repaired)
            .any(|(a, b)| a.coords != b.coords)
    );
}

#[cfg(all(target_os = "macos", target_arch = "aarch64"))]
#[test]
fn near_linear_mmff_consistent_gradient_matches_energy_difference() {
    let molecule = chematic_chem::add_hydrogens(
        &chematic_smiles::parse("CC(C)([NH3+])CNc1nc(-c2ccncc2)cc2cnccc12").unwrap(),
    );
    let options = RdkitEmbedOptions::default();
    let rows =
        etkdg_embed_multiple_confs_mmff_corrected_checked(&molecule, 20, &options, 200).unwrap();
    for index in [9, 16, 17] {
        let coords = &rows[index].coords;
        let field = chematic_ff::rdkit_mmff::RdkitMmffField::with_terms(
            &molecule,
            coords,
            chematic_ff::rdkit_mmff::MmffVariant::Mmff94,
            100.0,
            true,
            [false, false, false, false, true, false, false],
        )
        .unwrap();
        let mut flat = coords.as_flattened().to_vec();
        let mut gradient = vec![0.0; flat.len()];
        field.gradient_with_consistent_torsions(&flat, &mut gradient);
        for axis in 0..flat.len() {
            let step = 1e-10;
            flat[axis] += step;
            let plus = field.energy(&flat);
            flat[axis] -= 2.0 * step;
            let minus = field.energy(&flat);
            flat[axis] += step;
            let finite = (plus - minus) / (2.0 * step);
            assert!(gradient[axis].is_finite() && finite.is_finite());
            assert!(
                (gradient[axis] - finite).abs() < 0.02 * (1.0 + finite.abs()),
                "conformer {index} axis {axis}: analytic {} finite {}",
                gradient[axis],
                finite
            );
        }
    }
}

#[cfg(all(target_os = "macos", target_arch = "aarch64"))]
#[test]
fn near_linear_mmff_plane_gradient_matches_energy_difference() {
    let molecule = chematic_chem::add_hydrogens(
        &chematic_smiles::parse("CC(C)([NH3+])CNc1nc(-c2ccncc2)cc2cnccc12").unwrap(),
    );
    let options = RdkitEmbedOptions::default();
    let rows =
        etkdg_embed_multiple_confs_mmff_corrected_checked(&molecule, 20, &options, 200).unwrap();
    for index in [9, 16, 17] {
        let coords = &rows[index].coords;
        let field = chematic_ff::rdkit_mmff::RdkitMmffField::with_terms(
            &molecule,
            coords,
            chematic_ff::rdkit_mmff::MmffVariant::Mmff94,
            100.0,
            true,
            [false, false, false, true, false, false, false],
        )
        .unwrap();
        let mut flat = coords.as_flattened().to_vec();
        let mut gradient = vec![0.0; flat.len()];
        field.gradient_with_consistent_planes(&flat, &mut gradient);
        for axis in 0..flat.len() {
            let step = 1e-8;
            flat[axis] += step;
            let plus = field.energy(&flat);
            flat[axis] -= 2.0 * step;
            let minus = field.energy(&flat);
            flat[axis] += step;
            let finite = (plus - minus) / (2.0 * step);
            assert!(gradient[axis].is_finite() && finite.is_finite());
            assert!(
                (gradient[axis] - finite).abs() < 0.02 * (1.0 + finite.abs()),
                "conformer {index} axis {axis}: analytic {} finite {}",
                gradient[axis],
                finite
            );
        }
    }
}

#[test]
fn compatible_checked_ensemble_preserves_declared_stereo() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](O)F").unwrap());
    let options = RdkitEmbedOptions::default();
    let conformers =
        etkdg_embed_multiple_confs_mmff_compatible_checked(&molecule, 5, &options, 200, 0).unwrap();
    assert!(!conformers.is_empty());
    assert!(conformers.iter().all(|candidate| {
        candidate.energy.is_finite() && stereo_safe_retry(&molecule, &candidate.coords)
    }));
    assert!(
        etkdg_embed_multiple_confs_mmff_compatible_checked(&molecule, 0, &options, 200, 0)
            .unwrap()
            .is_empty()
    );
}

#[test]
fn mixed_checked_uses_disjoint_seed_ranges_and_preserves_stereo() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("CS(=O)(=O)NCC").unwrap());
    let options = RdkitEmbedOptions::default();
    let compatible =
        etkdg_embed_multiple_confs_mmff_compatible_checked(&molecule, 4, &options, 200, 0).unwrap();
    let corrected =
        etkdg_embed_multiple_confs_mmff_corrected_repair(&molecule, 4, &options, 200, 0).unwrap();
    let mixed =
        etkdg_embed_multiple_confs_mmff_mixed_checked(&molecule, 4, &options, 200, 0).unwrap();
    assert_eq!(compatible.len(), 4);
    assert_eq!(corrected.len(), 4);
    assert_eq!(mixed.len(), 4);
    for index in 0..4 {
        let expected = if index < 2 {
            &compatible[index]
        } else {
            &corrected[index]
        };
        assert_eq!(mixed[index].coords, expected.coords);
        assert_eq!(mixed[index].status, expected.status);
        assert_eq!(mixed[index].energy, expected.energy);
        assert!(stereo_safe_retry(&molecule, &mixed[index].coords));
    }
    let odd =
        etkdg_embed_multiple_confs_mmff_mixed_checked(&molecule, 3, &options, 200, 0).unwrap();
    assert_eq!(odd.len(), 3);
    assert_eq!(odd[0].coords, compatible[0].coords);
    assert_eq!(odd[1].coords, corrected[1].coords);
    assert_eq!(odd[2].coords, corrected[2].coords);
    assert!(
        etkdg_embed_multiple_confs_mmff_mixed_checked(&molecule, 0, &options, 200, 0)
            .unwrap()
            .is_empty()
    );
}

#[test]
fn mixed_fallback_keeps_coordinates_when_mmff_is_unavailable() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("CB(C)C").unwrap());
    let options = RdkitEmbedOptions::default();
    let rows =
        etkdg_embed_multiple_confs_mixed_checked_with_fallback(&molecule, 2, &options, 200, 0)
            .unwrap();
    assert!(!rows.is_empty());
    for row in rows {
        assert_eq!(row.status, -1);
        assert!(row.energy.is_none());
        assert!(row.force_field_error.is_some());
        assert_eq!(row.coords.len(), molecule.atom_count());
        assert!(stereo_safe_retry(&molecule, &row.coords));
    }
}

#[test]
fn mixed_fallback_matches_checked_when_mmff_is_available() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](O)F").unwrap());
    let options = RdkitEmbedOptions::default();
    let checked =
        etkdg_embed_multiple_confs_mmff_mixed_checked(&molecule, 2, &options, 200, 0).unwrap();
    let fallback =
        etkdg_embed_multiple_confs_mixed_checked_with_fallback(&molecule, 2, &options, 200, 0)
            .unwrap();
    assert!(!checked.is_empty());
    assert_eq!(checked.len(), fallback.len());
    for (expected, actual) in checked.iter().zip(fallback) {
        assert_eq!(actual.coords, expected.coords);
        assert_eq!(actual.status, expected.status);
        assert_eq!(actual.energy, Some(expected.energy));
        assert!(actual.force_field_error.is_none());
    }
}

#[test]
fn mixed_fallback_rejects_unevaluable_declared_stereo() {
    use crate::coords::{Coords3D, Point3};
    use crate::stereo_constraints::verify_stereo;
    for smiles in [
        "O=C(O[I@SP3]1OB(O)c2c(F)cccc21)C(F)(F)F",
        "Brc1ccc2c3c(cccc13)[Se@@](c1ccccc1)=[Se@SP3]2Br",
    ] {
        let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
        let options = RdkitEmbedOptions::default();
        let embedded = embed_mixed(&molecule, 4, &options).unwrap();
        assert!(!embedded.is_empty(), "{smiles}");
        for points in &embedded {
            let coords = Coords3D {
                points: points
                    .iter()
                    .map(|&[x, y, z]| Point3::new(x, y, z))
                    .collect(),
            };
            let result = verify_stereo(&molecule, &coords);
            assert!(result.n_unevaluable() > 0, "{smiles}: {result:?}");
        }
        let result =
            etkdg_embed_multiple_confs_mixed_checked_diagnostics(&molecule, 4, &options, 200, 0)
                .unwrap();
        assert!(result.conformers.is_empty());
        assert_eq!(result.embedded, embedded.len());
        assert!(result.force_field_error.is_some());
        assert_eq!(result.stereo_unevaluable, Some(result.embedded));
    }
}

#[test]
fn selenonium_stereo_matches_rdkit_geometry_and_its_mirror() {
    use crate::coords::{Coords3D, Point3};
    use crate::stereo_constraints::verify_stereo;
    // RDKit 2026.09.2 ETKDGv3 seed 42, C[Se@+](F)Cl after AddHs.
    // AssignStereochemistryFrom3D reports the declared S configuration.
    let points = [
        [-0.9098322676, -0.0271193915, -0.1615559462],
        [1.0202174729, -0.1321201833, -0.3582772553],
        [1.7479441569, -1.5475371567, 0.5157868944],
        [1.9011236305, 1.7857172284, 0.3473650004],
        [-1.3495264962, -0.9248538279, -0.6253486617],
        [-1.2763198342, 0.9177381076, -0.6352367972],
        [-1.1336066623, -0.0718247766, 0.9172667656],
    ];
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[Se@+](F)Cl").unwrap());
    let coords = Coords3D {
        points: points
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect(),
    };
    let mirror = Coords3D {
        points: points
            .iter()
            .map(|&[x, y, z]| Point3::new(-x, y, z))
            .collect(),
    };
    let forward = verify_stereo(&molecule, &coords);
    let reversed = verify_stereo(&molecule, &mirror);
    assert_eq!(forward.n_violations(), 0, "{forward:?}");
    assert_eq!(forward.n_unevaluable(), 0, "{forward:?}");
    assert_eq!(reversed.n_violations(), 1, "{reversed:?}");
}

#[test]
fn corrected_fallback_keeps_successful_corrected_ensemble() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](O)F").unwrap());
    let options = RdkitEmbedOptions::default();
    let corrected =
        etkdg_embed_multiple_confs_mmff_corrected_repair(&molecule, 2, &options, 200, 0).unwrap();
    assert!(!corrected.is_empty());
    let fallback =
        etkdg_embed_multiple_confs_mmff_corrected_fallback(&molecule, 2, &options, 200, 0).unwrap();
    assert_eq!(corrected.len(), fallback.len());
    for (a, b) in corrected.iter().zip(&fallback) {
        assert_eq!(a.coords, b.coords);
        assert_eq!(a.status, b.status);
        assert_eq!(a.energy, b.energy);
    }
    assert!(
        etkdg_embed_multiple_confs_mmff_corrected_fallback(&molecule, 0, &options, 200, 0)
            .unwrap()
            .is_empty()
    );
}

#[test]
#[ignore = "large exposed macrocycle regression; run explicitly in release mode"]
fn corrected_fallback_recovers_exposed_macrocycle() {
    let smiles = "CC(=O)N[C@H](C(=O)N[C@@H](CO)C(=O)N[C@@H](Cc1ccccc1)C(=O)N[C@@H](C)C(=O)N[C@@H](CCC(=O)O)C(=O)N[C@@H](Cc1ccc(O)cc1)C(=O)N[C@@H](Cc1c[nH]c2ccccc12)C(=O)N[C@H]1CCCCN[C@@H](S)SC[C@@H](C(N)=O)NC(=O)[C@H](CO)NC(=O)[C@H](CC(C)C)NC(=O)[C@H](CC(C)C)NC1=O)[C@@H](C)O";
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
    let conformers = etkdg_embed_multiple_confs_mmff_corrected_fallback(
        &molecule,
        20,
        &RdkitEmbedOptions::default(),
        200,
        400,
    )
    .unwrap();
    assert!(!conformers.is_empty());
    assert!(
        conformers
            .iter()
            .all(|c| stereo_safe_retry(&molecule, &c.coords))
    );
}

#[test]
fn preembedded_checked_optimization_matches_original_and_rejects_invalid_coordinates() {
    for smiles in ["CCO", "CB(C)C", "F[C@](Cl)(Br)I"] {
        let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
        let options = RdkitEmbedOptions::default();
        let embedded = etkdg_embed_multiple_confs_corrected(&molecule, 1, &options).unwrap();
        let expected =
            etkdg_embed_multiple_confs_mixed_checked_diagnostics(&molecule, 1, &options, 200, 0)
                .unwrap();
        let actual = optimize_embedded_checked_diagnostics(&molecule, embedded, 200, 0).unwrap();
        assert_eq!(actual.embedded, expected.embedded, "{smiles}");
        assert_eq!(
            actual.force_field_error, expected.force_field_error,
            "{smiles}"
        );
        assert_eq!(actual.stereo_violated, expected.stereo_violated, "{smiles}");
        assert_eq!(
            actual.stereo_unevaluable, expected.stereo_unevaluable,
            "{smiles}"
        );
        assert_eq!(
            actual.invalid_coordinates, expected.invalid_coordinates,
            "{smiles}"
        );
        assert_eq!(
            actual.conformers.len(),
            expected.conformers.len(),
            "{smiles}"
        );
        for (a, b) in actual.conformers.iter().zip(expected.conformers.iter()) {
            assert_eq!(
                (a.status, a.energy, &a.coords, &a.force_field_error),
                (b.status, b.energy, &b.coords, &b.force_field_error),
                "{smiles}"
            );
        }
        assert!(
            optimize_embedded_checked_diagnostics(&molecule, vec![vec![[0.0; 3]]], 1, 0).is_err()
        );
        let bad = vec![[f64::NAN, 0.0, 0.0]; molecule.atom_count()];
        assert!(optimize_embedded_checked_diagnostics(&molecule, vec![bad], 1, 0).is_err());
    }
    let empty = chematic_core::MoleculeBuilder::new().build();
    assert!(optimize_embedded_checked_diagnostics(&empty, vec![vec![]], 1, 0).is_err());
}

#[test]
fn prepared_corrected_embedding_matches_individual_attempts() {
    for smiles in ["CCO", "CB(C)C", "F[C@](Cl)(Br)I", "CC.O"] {
        let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
        let options = RdkitEmbedOptions::default();
        let prepared = PreparedCorrectedEmbedding::new(&molecule, &options).unwrap();
        for seed in [0, 2, 42, 84] {
            let opts = RdkitEmbedOptions {
                random_seed: seed,
                ..options.clone()
            };
            let single = etkdg_embed_multiple_confs_corrected(&molecule, 1, &opts).unwrap();
            assert_eq!(
                prepared.embed(seed).unwrap(),
                single.into_iter().next(),
                "{smiles}, seed {seed}"
            );
        }
        assert!(prepared.embed(-1).is_err());
    }
    let empty = chematic_core::MoleculeBuilder::new().build();
    assert!(PreparedCorrectedEmbedding::new(&empty, &RdkitEmbedOptions::default()).is_err());
}

#[test]
fn prepared_corrected_embedding_preserves_nondefault_options() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("C1CCCCC1C").unwrap());
    let options = RdkitEmbedOptions {
        max_iterations: 1,
        use_small_ring_torsions: true,
        ..Default::default()
    };
    let prepared = PreparedCorrectedEmbedding::new(&molecule, &options).unwrap();
    for seed in [0, 42, 84] {
        let single_options = RdkitEmbedOptions {
            random_seed: seed,
            ..options.clone()
        };
        let single = etkdg_embed_multiple_confs_corrected(&molecule, 1, &single_options).unwrap();
        assert_eq!(prepared.embed(seed).unwrap(), single.into_iter().next());
    }
}

#[test]
fn corrected_with_fallback_keeps_coordinates_when_mmff_is_unavailable() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("CB(C)C").unwrap());
    let options = RdkitEmbedOptions::default();
    assert!(matches!(
        etkdg_embed_multiple_confs_mmff_corrected_repair(&molecule, 2, &options, 200, 0),
        Err(RdkitEmbedMmffError::ForceField(_))
    ));
    let diagnostics =
        etkdg_embed_multiple_confs_mmff_corrected_with_fallback(&molecule, 2, &options, 200, 0)
            .unwrap();
    assert!(diagnostics.force_field_error.is_some());
    assert_eq!(diagnostics.embedded, 2);
    let embedded = etkdg_embed_multiple_confs_corrected(&molecule, 2, &options).unwrap();
    assert_eq!(diagnostics.conformers.len(), embedded.len());
    for (row, coords) in diagnostics.conformers.iter().zip(&embedded) {
        assert_eq!(row.status, -1);
        assert!(row.energy.is_none());
        assert!(row.force_field_error.is_some());
        assert_eq!(&row.coords, coords);
    }
}

#[test]
fn corrected_with_fallback_matches_repair_when_mmff_is_available() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](O)F").unwrap());
    let options = RdkitEmbedOptions::default();
    let repaired =
        etkdg_embed_multiple_confs_mmff_corrected_repair(&molecule, 3, &options, 200, 400).unwrap();
    let diagnostics =
        etkdg_embed_multiple_confs_mmff_corrected_with_fallback(&molecule, 3, &options, 200, 400)
            .unwrap();
    assert!(!repaired.is_empty());
    assert!(diagnostics.force_field_error.is_none());
    assert_eq!(repaired.len(), diagnostics.conformers.len());
    for (expected, actual) in repaired.iter().zip(&diagnostics.conformers) {
        assert_eq!(actual.coords, expected.coords);
        assert_eq!(actual.status, expected.status);
        assert_eq!(actual.energy, Some(expected.energy));
    }
    assert!(
        etkdg_embed_multiple_confs_mmff_corrected_with_fallback(&molecule, 0, &options, 200, 0)
            .unwrap()
            .conformers
            .is_empty()
    );
}

fn assert_outcome_matches_row(outcome: CheckedConformerOutcome, row: &CheckedConformer) {
    use CheckedConformerOutcome::*;
    match outcome {
        Converged => assert_eq!(row.status, 0),
        NotConverged | EmbeddedRetained => assert_eq!(row.status, 1),
        LineSearchFailed | MmffUnavailable => assert_eq!(row.status, -1),
    }
    assert_eq!(row.energy.is_some(), outcome.has_energy());
    assert_eq!(row.force_field_error.is_some(), outcome == MmffUnavailable);
}

#[test]
fn corrected_report_marks_mmff_unavailable_rows_as_unminimized_without_energy() {
    let options = RdkitEmbedOptions::default();
    for smiles in ["CB(C)C", "C[Hg]C", "FP(F)(F)(F)F", "CS(F)(F)(F)(F)F"] {
        let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
        let report =
            etkdg_embed_multiple_confs_mmff_corrected_report(&molecule, 3, &options, 200, 0)
                .unwrap();
        let plain =
            etkdg_embed_multiple_confs_mmff_corrected_with_fallback(&molecule, 3, &options, 200, 0)
                .unwrap();
        assert!(report.diagnostics.force_field_error.is_some(), "{smiles}");
        assert!(!report.outcomes.is_empty(), "{smiles}");
        assert_eq!(report.outcomes.len(), report.diagnostics.conformers.len());
        assert_eq!(report.diagnostics.conformers.len(), plain.conformers.len());
        for ((outcome, row), expected) in report
            .outcomes
            .iter()
            .zip(&report.diagnostics.conformers)
            .zip(&plain.conformers)
        {
            assert_eq!(*outcome, CheckedConformerOutcome::MmffUnavailable);
            assert!(!outcome.is_minimized());
            assert!(!outcome.has_energy());
            assert_eq!(outcome.as_str(), "mmff_unavailable");
            assert_outcome_matches_row(*outcome, row);
            assert_eq!(row.coords, expected.coords);
        }
    }
}

#[test]
fn corrected_report_separates_converged_from_iteration_limited_rows() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](O)F").unwrap());
    let options = RdkitEmbedOptions::default();
    let converged =
        etkdg_embed_multiple_confs_mmff_corrected_report(&molecule, 3, &options, 500, 0).unwrap();
    assert!(converged.diagnostics.force_field_error.is_none());
    assert!(
        converged
            .outcomes
            .contains(&CheckedConformerOutcome::Converged)
    );
    let limited =
        etkdg_embed_multiple_confs_mmff_corrected_report(&molecule, 3, &options, 1, 0).unwrap();
    assert!(!limited.outcomes.is_empty());
    for report in [&converged, &limited] {
        assert_eq!(report.outcomes.len(), report.diagnostics.conformers.len());
        for (outcome, row) in report.outcomes.iter().zip(&report.diagnostics.conformers) {
            assert!(outcome.has_energy());
            assert_outcome_matches_row(*outcome, row);
        }
    }
    assert!(
        limited
            .outcomes
            .iter()
            .all(|outcome| *outcome != CheckedConformerOutcome::Converged)
    );
    let plain =
        etkdg_embed_multiple_confs_mmff_corrected_with_fallback(&molecule, 3, &options, 1, 0)
            .unwrap();
    for (actual, expected) in limited.diagnostics.conformers.iter().zip(&plain.conformers) {
        assert_eq!(actual.coords, expected.coords);
        assert_eq!(actual.status, expected.status);
        assert_eq!(actual.energy, expected.energy);
    }
}

#[test]
fn mixed_report_matches_mixed_diagnostics() {
    let options = RdkitEmbedOptions::default();
    for smiles in ["CB(C)C", "C[C@H](O)F"] {
        let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
        let report =
            etkdg_embed_multiple_confs_mixed_checked_report(&molecule, 2, &options, 200, 0)
                .unwrap();
        let plain =
            etkdg_embed_multiple_confs_mixed_checked_diagnostics(&molecule, 2, &options, 200, 0)
                .unwrap();
        assert_eq!(report.diagnostics.embedded, plain.embedded);
        assert_eq!(report.outcomes.len(), plain.conformers.len());
        for (outcome, row) in report.outcomes.iter().zip(&plain.conformers) {
            assert_outcome_matches_row(*outcome, row);
        }
    }
}

#[test]
fn outcome_classifier_keeps_overloaded_statuses_apart() {
    use super::checked_fallback::classify_minimized;
    use CheckedConformerOutcome::*;
    assert_eq!(classify_minimized(0, false), Converged);
    assert_eq!(classify_minimized(0, true), Converged);
    assert_eq!(classify_minimized(1, false), NotConverged);
    assert_eq!(classify_minimized(1, true), EmbeddedRetained);
    assert_eq!(classify_minimized(-1, false), LineSearchFailed);
    assert!(EmbeddedRetained.has_energy() && !EmbeddedRetained.is_minimized());
    assert!(LineSearchFailed.is_minimized() && NotConverged.is_minimized());
    let names: std::collections::BTreeSet<_> = [
        Converged,
        NotConverged,
        LineSearchFailed,
        EmbeddedRetained,
        MmffUnavailable,
    ]
    .map(CheckedConformerOutcome::as_str)
    .into();
    assert_eq!(names.len(), 5);
}

#[test]
fn quality_optimization_keeps_energy_at_the_returned_position() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("OC=O").unwrap());
    let coords = vec![
        [
            0.8114645723961205,
            -0.5565199639517356,
            -0.032899019737270656,
        ],
        [
            -0.4213011561770332,
            -0.028262610369312137,
            0.00511147989301422,
        ],
        [-0.6034689799517199, 1.1735975377935703, 0.05313380526027172],
        [
            1.4084582364914275,
            0.22065666301556594,
            -0.012327306322399144,
        ],
        [
            -1.1951526727587973,
            -0.8094716264880775,
            -0.013018959093618493,
        ],
    ];
    let field =
        chematic_ff::rdkit_mmff::RdkitMmffField::new(&molecule, &coords, 100.0, true).unwrap();
    let retry = optimize_mmff_conformer_at_position(&field, coords.clone(), 200);
    assert!((retry.energy - field.energy(retry.coords.as_flattened())).abs() < 1e-10);
    let batch = optimize_mmff_molecule(&molecule, vec![coords], 200).unwrap();
    assert_eq!(batch.len(), 1);
    assert!((batch[0].energy - field.energy(batch[0].coords.as_flattened())).abs() < 1e-10);
}

#[test]
fn preembedded_report_names_outcomes_and_rejects_invalid_ensembles() {
    let options = RdkitEmbedOptions {
        et_version: 4,
        ..Default::default()
    };
    for smiles in ["C[C@H](O)F", "CB(C)C"] {
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
        let coordinates = etkdg_embed_multiple_confs_corrected(&mol, 1, &options).unwrap();
        let actual = optimize_embedded_checked_report(&mol, coordinates.clone(), 500, 0).unwrap();
        let expected =
            etkdg_embed_multiple_confs_mmff_corrected_report(&mol, 1, &options, 500, 0).unwrap();
        assert_eq!(actual.outcomes, expected.outcomes, "{smiles}");
        assert_eq!(
            actual.diagnostics.conformers.len(),
            expected.diagnostics.conformers.len()
        );
        for (a, b) in actual
            .diagnostics
            .conformers
            .iter()
            .zip(&expected.diagnostics.conformers)
        {
            assert_eq!(
                (a.status, a.energy, &a.coords),
                (b.status, b.energy, &b.coords)
            );
        }
        let mut bad = coordinates[0].clone();
        bad[0][0] = f64::NAN;
        assert!(
            optimize_embedded_checked_report(&mol, vec![coordinates[0].clone(), bad], 500, 0)
                .is_err()
        );
        assert!(optimize_embedded_checked_report(&mol, vec![vec![[0.0; 3]]], 500, 0).is_err());
        let empty = optimize_embedded_checked_report(&mol, Vec::new(), 500, 0).unwrap();
        assert_eq!(empty.diagnostics.embedded, 0);
        assert!(empty.outcomes.is_empty());
    }
}

#[test]
fn stereo_safe_quality_profiles_reject_enhanced_groups() {
    let mut mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](O)F").unwrap());
    let coords = etkdg_embed_multiple_confs_corrected(&mol, 1, &RdkitEmbedOptions::default())
        .unwrap()
        .remove(0);
    assert!(stereo_safe_retry(&mol, &coords));
    mol.set_stereo_groups(vec![chematic_core::StereoGroup::new(
        chematic_core::StereoGroupKind::Or(1),
        vec![chematic_core::AtomIdx(1)],
    )]);
    assert!(!stereo_safe_retry(&mol, &coords));
    let opts = RdkitEmbedOptions::default();
    for n in [1, 0] {
        for error in [
            etkdg_embed_multiple_confs_mmff_best_gradient(&mol, n, &opts, 1).unwrap_err(),
            etkdg_embed_multiple_confs_mmff_torsion_search(&mol, n, &opts, 1).unwrap_err(),
            etkdg_embed_multiple_confs_mmff_torsion_search_with_pool(&mol, n, n, &opts, 1)
                .unwrap_err(),
            rdkit_embed_multiple_confs_mmff_adaptive(&mol, n, &opts, 1, 1, 1).unwrap_err(),
            rdkit_embed_multiple_confs_mmff_rescue(&mol, n, &opts, 1, 1, 1).unwrap_err(),
            rdkit_embed_multiple_confs_mmff_gradient_rescue(&mol, n, &opts, 1, 1, 1, 0.01)
                .unwrap_err(),
        ] {
            assert!(
                error.to_string().contains("enhanced stereo groups"),
                "{error}"
            );
        }
    }
}

#[test]
fn generated_checked_reports_reject_unverified_stereo_classes() {
    let mut mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](O)F").unwrap());
    mol.set_stereo_groups(vec![chematic_core::StereoGroup::new(
        chematic_core::StereoGroupKind::Or(1),
        vec![chematic_core::AtomIdx(1)],
    )]);
    for n in [1, 0] {
        let opts = RdkitEmbedOptions::default();
        let mixed =
            etkdg_embed_multiple_confs_mixed_checked_report(&mol, n, &opts, 0, 0).unwrap_err();
        assert!(
            mixed.to_string().contains("enhanced stereo groups"),
            "{mixed}"
        );
        let corrected =
            etkdg_embed_multiple_confs_mmff_corrected_report(&mol, n, &opts, 0, 0).unwrap_err();
        assert!(
            corrected.to_string().contains("enhanced stereo groups"),
            "{corrected}"
        );
        for error in [
            etkdg_embed_multiple_confs_mmff_corrected_checked(&mol, n, &opts, 0).unwrap_err(),
            etkdg_embed_multiple_confs_mmff_corrected_repair(&mol, n, &opts, 0, 0).unwrap_err(),
            etkdg_embed_multiple_confs_mmff_compatible_checked(&mol, n, &opts, 0, 0).unwrap_err(),
            etkdg_embed_multiple_confs_mmff_mixed_checked(&mol, n, &opts, 0, 0).unwrap_err(),
            etkdg_embed_multiple_confs_mmff_corrected_fallback(&mol, n, &opts, 0, 0).unwrap_err(),
            etkdg_embed_multiple_confs_mixed_checked_diagnostics(&mol, n, &opts, 0, 0).unwrap_err(),
        ] {
            assert!(
                error.to_string().contains("enhanced stereo groups"),
                "{error}"
            );
        }
    }
}

#[test]
fn preembedded_report_rejects_unverified_stereo_classes() {
    for smiles in ["CC=[C@AL1]=C(C)F", "Cl[Pt@SP1](Cl)(N)N"] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let coords = vec![[0.0; 3]; mol.atom_count()];
        let err = optimize_embedded_checked_report(&mol, vec![coords.clone()], 1, 0).unwrap_err();
        assert!(
            err.to_string().contains("cannot verify atom stereo"),
            "{smiles}: {err}"
        );
        let err = optimize_embedded_checked_diagnostics(&mol, vec![coords], 1, 0).unwrap_err();
        assert!(
            err.to_string().contains("cannot verify atom stereo"),
            "{smiles}: {err}"
        );
        assert!(optimize_embedded_checked_diagnostics(&mol, Vec::new(), 1, 0).is_err());
    }
    let mut mol = chematic_smiles::parse("C[C@H](O)F").unwrap();
    mol.set_stereo_groups(vec![chematic_core::StereoGroup::new(
        chematic_core::StereoGroupKind::Or(1),
        vec![chematic_core::AtomIdx(1)],
    )]);
    let coords = vec![[0.0; 3]; mol.atom_count()];
    let err = optimize_embedded_checked_report(&mol, vec![coords.clone()], 1, 0).unwrap_err();
    assert!(err.to_string().contains("enhanced stereo groups"), "{err}");
    let err = optimize_embedded_checked_diagnostics(&mol, vec![coords], 1, 0).unwrap_err();
    assert!(err.to_string().contains("enhanced stereo groups"), "{err}");
    assert!(optimize_embedded_checked_diagnostics(&mol, Vec::new(), 1, 0).is_err());
}

#[test]
fn preembedded_checked_uses_each_conformers_nonbonded_pairs() {
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCCC").unwrap());
    let normal = etkdg_embed_multiple_confs_corrected(&mol, 1, &RdkitEmbedOptions::default())
        .unwrap()
        .remove(0);
    let stretched: Vec<_> = normal.iter().map(|p| p.map(|v| v * 1000.0)).collect();
    for max_iters in [0, 10] {
        let single =
            optimize_embedded_checked_report(&mol, vec![normal.clone()], max_iters, 0).unwrap();
        let batch = optimize_embedded_checked_report(
            &mol,
            vec![stretched.clone(), normal.clone()],
            max_iters,
            0,
        )
        .unwrap();
        assert_eq!(batch.diagnostics.conformers.len(), 2);
        assert_eq!(
            batch.diagnostics.conformers[1].energy,
            single.diagnostics.conformers[0].energy
        );
        assert_eq!(
            batch.diagnostics.conformers[1].coords,
            single.diagnostics.conformers[0].coords
        );
        assert_eq!(batch.outcomes[1], single.outcomes[0]);
        let batch_reversed = optimize_embedded_checked_report(
            &mol,
            vec![normal.clone(), stretched.clone()],
            max_iters,
            0,
        )
        .unwrap();
        let single_stretched =
            optimize_embedded_checked_report(&mol, vec![stretched.clone()], max_iters, 0).unwrap();
        assert_eq!(
            batch_reversed.diagnostics.conformers[0].energy,
            single.diagnostics.conformers[0].energy
        );
        assert_eq!(
            batch_reversed.diagnostics.conformers[1].energy,
            single_stretched.diagnostics.conformers[0].energy
        );
        assert_eq!(
            batch_reversed.diagnostics.conformers[1].coords,
            single_stretched.diagnostics.conformers[0].coords
        );
    }
    let inputs: Vec<_> = (0..17)
        .map(|i| {
            if i % 2 == 0 {
                stretched.clone()
            } else {
                normal.clone()
            }
        })
        .collect();
    let batch = optimize_embedded_checked_report(&mol, inputs.clone(), 0, 0).unwrap();
    assert_eq!(batch.diagnostics.conformers.len(), inputs.len());
    for (input, actual) in inputs.into_iter().zip(&batch.diagnostics.conformers) {
        let expected = optimize_embedded_checked_report(&mol, vec![input], 0, 0).unwrap();
        assert_eq!(actual.energy, expected.diagnostics.conformers[0].energy);
    }
}

#[test]
fn preembedded_checked_rejects_nonfinite_actual_energy() {
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CC").unwrap());
    let coords = vec![[0.0; 3]; mol.atom_count()];
    let field = chematic_ff::rdkit_mmff::RdkitMmffField::new(&mol, &coords, 100.0, true).unwrap();
    assert!(!field.energy(coords.as_flattened()).is_finite());
    let error = optimize_embedded_checked_report(&mol, vec![coords], 200, 0).unwrap_err();
    assert!(
        error.to_string().contains("non-finite MMFF energy"),
        "{error}"
    );
}

#[test]
fn preembedded_checked_rejects_out_of_range_finite_coordinates() {
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CC").unwrap());
    let coords = etkdg_embed_multiple_confs_corrected(&mol, 1, &RdkitEmbedOptions::default())
        .unwrap()
        .remove(0);
    let limit = crate::geometry_check::MAX_GEOMETRY_CHECK_COORDINATE;
    for value in [limit + 1.0, -limit - 1.0, 1e200] {
        let mut invalid = coords.clone();
        invalid[0][0] = value;
        let err =
            optimize_embedded_checked_report(&mol, vec![coords.clone(), invalid.clone()], 1, 0)
                .unwrap_err();
        assert!(err.to_string().contains("out-of-range"), "{err}");
        assert!(optimize_embedded_checked_diagnostics(&mol, vec![invalid], 1, 0).is_err());
    }
    // The boundary itself is allowed; translate the molecule without
    // changing its geometry so the largest x coordinate equals the limit.
    let max_x = coords
        .iter()
        .map(|p| p[0])
        .fold(f64::NEG_INFINITY, f64::max);
    let mut translated = coords;
    for point in &mut translated {
        point[0] += limit - max_x;
    }
    assert!(optimize_embedded_checked_report(&mol, vec![translated.clone()], 0, 0).is_ok());
    for point in &mut translated {
        point[0] = -point[0];
    }
    assert!(optimize_embedded_checked_report(&mol, vec![translated], 0, 0).is_ok());
}

#[test]
fn preembedded_diagnostics_rejects_valid_geometry_with_enhanced_stereo() {
    // A geometrically valid conformer must not be returned as stereo checked
    // when enhanced group semantics have not been evaluated.
    let mut valid = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](O)F").unwrap());
    let embedded =
        etkdg_embed_multiple_confs_corrected(&valid, 1, &RdkitEmbedOptions::default()).unwrap();
    assert_eq!(embedded.len(), 1);
    assert_eq!(
        optimize_embedded_checked_diagnostics(&valid, embedded.clone(), 0, 0)
            .unwrap()
            .conformers
            .len(),
        1
    );
    valid.set_stereo_groups(vec![chematic_core::StereoGroup::new(
        chematic_core::StereoGroupKind::Or(1),
        vec![chematic_core::AtomIdx(1)],
    )]);
    let err = optimize_embedded_checked_diagnostics(&valid, embedded, 0, 0).unwrap_err();
    assert!(err.to_string().contains("enhanced stereo groups"), "{err}");
}

#[test]
fn checked_mmff_reports_energy_at_returned_coordinates_after_failed_step() {
    let fixture: serde_json::Value = serde_json::from_str(include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/mmff-checked-stale-energy.json"
    )))
    .unwrap();
    let smiles = fixture["smiles"].as_str().unwrap();
    let mh = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
    let coords: Vec<[f64; 3]> = serde_json::from_value(fixture["coords"].clone()).unwrap();
    let field = chematic_ff::rdkit_mmff::RdkitMmffField::new(&mh, &coords, 100.0, true).unwrap();
    let report = optimize_embedded_checked_report(&mh, vec![coords], 500, 0).unwrap();
    assert_eq!(report.diagnostics.conformers.len(), 1);
    let conformer = &report.diagnostics.conformers[0];
    let actual = field.energy(conformer.coords.as_flattened());
    let reported = conformer.energy.unwrap();
    assert!(
        (reported - actual).abs() < 1e-9,
        "reported {reported}, actual {actual}"
    );
}

#[test]
fn near_linear_aromatic_carbon_retry_rescues_checked_mmff() {
    let fixture: serde_json::Value = serde_json::from_str(include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/mmff-checked-stale-energy.json"
    )))
    .unwrap();
    let mh = chematic_chem::add_hydrogens(
        &chematic_smiles::parse(fixture["smiles"].as_str().unwrap()).unwrap(),
    );
    let coords: Vec<[f64; 3]> = serde_json::from_value(fixture["coords"].clone()).unwrap();
    let before = optimize_embedded_checked_report(&mh, vec![coords.clone()], 500, 0).unwrap();
    let after = optimize_embedded_checked_report(&mh, vec![coords], 500, 500).unwrap();
    assert_eq!(before.diagnostics.conformers.len(), 1);
    assert_eq!(after.diagnostics.conformers.len(), 1);
    let before = &before.diagnostics.conformers[0];
    let after = &after.diagnostics.conformers[0];
    assert!(after.energy.unwrap() <= before.energy.unwrap());
    assert!(stereo_safe_retry(&mh, &after.coords));
    let field =
        chematic_ff::rdkit_mmff::RdkitMmffField::new(&mh, &after.coords, 100.0, true).unwrap();
    let mut gradient = vec![0.0; 3 * mh.atom_count()];
    field.gradient(after.coords.as_flattened(), &mut gradient);
    if after.status == 0 {
        assert!(gradient.iter().all(|x| x.is_finite() && x.abs() <= 0.01));
    }
    #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
    {
        assert_eq!(before.status, 1);
        assert_eq!(after.status, 0);
        assert!(after.energy.unwrap() < before.energy.unwrap() - 10.0);
    }
}

#[test]
fn near_linear_nonaromatic_carbon_does_not_trigger_checked_retry() {
    let mh = chematic_chem::add_hydrogens(&chematic_smiles::parse("CC(=O)O").unwrap());
    let mut coords = rdkit_embed_molecule(&mh, &RdkitEmbedOptions::default()).unwrap();
    let a = coords[0];
    let b = coords[2];
    for axis in 0..3 {
        coords[1][axis] = (a[axis] + b[axis]) / 2.0;
    }
    coords[1][2] += 1e-4;
    let baseline = optimize_embedded_checked_report(&mh, vec![coords.clone()], 0, 0).unwrap();
    let retried = optimize_embedded_checked_report(&mh, vec![coords], 0, 500).unwrap();
    assert_eq!(baseline.diagnostics.conformers.len(), 1);
    assert_eq!(retried.diagnostics.conformers.len(), 1);
    let a = &baseline.diagnostics.conformers[0];
    let b = &retried.diagnostics.conformers[0];
    assert_eq!(a.status, 1);
    assert_eq!(
        (a.status, a.energy, &a.coords),
        (b.status, b.energy, &b.coords)
    );
}

#[cfg(all(target_os = "macos", target_arch = "aarch64"))]
#[test]
fn aromatic_repair_remains_stable_across_rigid_rotations() {
    let fixture: serde_json::Value = serde_json::from_str(include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/mmff-checked-stale-energy.json"
    )))
    .unwrap();
    let mh = chematic_chem::add_hydrogens(
        &chematic_smiles::parse(fixture["smiles"].as_str().unwrap()).unwrap(),
    );
    let coords: Vec<[f64; 3]> = serde_json::from_value(fixture["coords"].clone()).unwrap();
    let permutations = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    let mut reference_energy: Option<f64> = None;
    let mut count = 0;
    for perm in permutations {
        let inversions = usize::from(perm[0] > perm[1])
            + usize::from(perm[0] > perm[2])
            + usize::from(perm[1] > perm[2]);
        for sx in [-1.0, 1.0] {
            for sy in [-1.0, 1.0] {
                for sz in [-1.0, 1.0] {
                    let parity = if inversions % 2 == 0 { 1.0 } else { -1.0 };
                    if parity * sx * sy * sz != 1.0 {
                        continue;
                    }
                    let signs = [sx, sy, sz];
                    let translation = [11.0, -7.0, 4.0];
                    let rotated: Vec<_> = coords
                        .iter()
                        .map(|p| core::array::from_fn(|i| signs[i] * p[perm[i]] + translation[i]))
                        .collect();
                    let report =
                        optimize_embedded_checked_report(&mh, vec![rotated], 500, 500).unwrap();
                    assert_eq!(report.diagnostics.conformers.len(), 1);
                    let result = &report.diagnostics.conformers[0];
                    assert_eq!(result.status, 0);
                    let energy = result.energy.unwrap();
                    if let Some(reference) = reference_energy {
                        assert!(
                            (energy - reference).abs() < 1e-4,
                            "energy {energy}, reference {reference}"
                        );
                    } else {
                        reference_energy = Some(energy);
                    }
                    count += 1;
                }
            }
        }
    }
    assert_eq!(count, 24);
}

#[test]
fn torsion_pool_checked_validates_gradients_and_options() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCCO").unwrap());
    let options = RdkitEmbedOptions::default();
    let result = etkdg_embed_multiple_confs_mmff_torsion_search_with_pool_checked(
        &molecule, 2, 3, &options, 200, 0.01,
    )
    .unwrap();
    assert_eq!(result.len(), 2);
    for candidate in &result {
        if candidate.status == 0 {
            let field = chematic_ff::rdkit_mmff::RdkitMmffField::new(
                &molecule,
                &candidate.coords,
                100.0,
                true,
            )
            .unwrap();
            let mut gradient = vec![0.0; candidate.coords.len() * 3];
            field.gradient(candidate.coords.as_flattened(), &mut gradient);
            assert!(gradient.iter().all(|g| g.is_finite() && g.abs() <= 0.01));
        }
    }
    for threshold in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(
            etkdg_embed_multiple_confs_mmff_torsion_search_with_pool_checked(
                &molecule, 0, 0, &options, 0, threshold,
            )
            .is_err()
        );
    }
    let mut grouped = molecule;
    grouped.set_stereo_groups(vec![chematic_core::StereoGroup::new(
        chematic_core::StereoGroupKind::Or(1),
        vec![chematic_core::AtomIdx(1)],
    )]);
    let error = etkdg_embed_multiple_confs_mmff_torsion_search_with_pool_checked(
        &grouped, 0, 0, &options, 0, 0.01,
    )
    .unwrap_err();
    assert!(
        error.to_string().contains("enhanced stereo groups"),
        "{error}"
    );
}

#[test]
fn enlarged_pool_keeps_the_baseline_minimum_and_omits_exact_duplicates() {
    let candidate = |status, energy, x| RdkitMmffConformer {
        status,
        energy,
        coords: vec![[x, 0.0, 0.0]],
    };
    let baseline = vec![candidate(0, -10.0, 0.0), candidate(0, -8.0, 1.0)];
    let expanded = vec![
        candidate(0, -10.0, 0.0),
        candidate(0, -9.0, 2.0),
        candidate(1, -10.0, 0.0),
    ];
    let added = omit_identical_pool_candidates(&baseline, expanded);
    assert_eq!(added.len(), 2);
    assert!(added.iter().any(|c| c.status == 1));
    let selected = select_quality_candidates(baseline, added, 2);
    assert_eq!(selected.len(), 2);
    assert_eq!(selected[0].energy, -10.0);
}

#[test]
fn quality_retry_continues_unfinished_without_increasing_energy() {
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](O)CC").unwrap());
    let opts = RdkitEmbedOptions::default();
    let before = etkdg_embed_multiple_confs_mmff_best_gradient(&mol, 4, &opts, 1).unwrap();
    let disabled =
        etkdg_embed_multiple_confs_mmff_best_gradient_with_retry(&mol, 4, &opts, 1, 400, 0)
            .unwrap();
    assert_eq!(
        before
            .iter()
            .map(|c| (&c.coords, c.status, c.energy.to_bits()))
            .collect::<Vec<_>>(),
        disabled
            .iter()
            .map(|c| (&c.coords, c.status, c.energy.to_bits()))
            .collect::<Vec<_>>()
    );
    let after = etkdg_embed_multiple_confs_mmff_best_gradient_with_retry(&mol, 4, &opts, 1, 400, 4)
        .unwrap();
    assert_eq!(before.len(), after.len());
    assert!(before.iter().any(|c| c.status != 0));
    assert!(
        after.iter().filter(|c| c.status == 0).count()
            > before.iter().filter(|c| c.status == 0).count()
    );
    for (old, new) in before.iter().zip(&after) {
        assert!(new.energy <= old.energy);
        if new.coords != old.coords {
            assert!(super::quality_retry::stereo_safe_retry(&mol, &new.coords));
        }
    }
}

#[test]
fn quality_diversity_prefers_distinct_shapes_and_fills_duplicate_slots() {
    let mol = chematic_smiles::parse("CCCC").unwrap();
    let coords = vec![[0., 0., 0.], [1., 0., 0.], [2., 1., 0.], [3., 1., 1.]];
    let shifted: Vec<_> = coords
        .iter()
        .map(|p| [p[0] + 10., p[1] - 4., p[2] + 3.])
        .collect();
    let mut distinct = coords.clone();
    distinct[3][2] += 2.;
    let c = |energy, coords| RdkitMmffConformer {
        energy,
        coords,
        status: 0,
    };
    let first = vec![c(0., coords.clone()), c(1., shifted.clone())];
    let second = vec![c(2., distinct)];
    let selected = select_quality_candidates_with_diversity(&mol, first.clone(), second, 2, 0.1);
    assert_eq!(
        selected.iter().map(|x| x.energy).collect::<Vec<_>>(),
        [0., 2.]
    );
    let filled = select_quality_candidates_with_diversity(&mol, first.clone(), vec![], 2, 0.1);
    assert_eq!(
        filled.iter().map(|x| x.energy).collect::<Vec<_>>(),
        [0., 1.]
    );
    let unchanged = select_quality_candidates_with_diversity(&mol, first.clone(), vec![], 2, 0.0);
    assert_eq!(
        unchanged.iter().map(|x| x.energy).collect::<Vec<_>>(),
        [0., 1.]
    );
    let opts = RdkitEmbedOptions::default();
    assert!(
        etkdg_embed_multiple_confs_mmff_best_gradient_diverse_with_retry(
            &mol,
            0,
            &opts,
            1,
            0,
            0,
            f64::NAN
        )
        .is_err()
    );
    assert!(
        etkdg_embed_multiple_confs_mmff_best_gradient_diverse_with_retry(
            &mol, 0, &opts, 1, 0, 0, -0.1
        )
        .is_err()
    );
}

#[test]
fn checked_quality_demotes_candidates_at_zero_tolerance() {
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCO").unwrap());
    let opts = RdkitEmbedOptions::default();
    let baseline = etkdg_embed_multiple_confs_mmff_best_gradient_diverse_with_retry(
        &mol, 4, &opts, 200, 0, 0, 0.0,
    )
    .unwrap();
    let strict = etkdg_embed_multiple_confs_mmff_best_gradient_checked_with_retry(
        &mol, 4, &opts, 200, 0, 0, 0.0, 0.0,
    )
    .unwrap();
    assert_eq!(baseline.len(), strict.len());
    assert!(baseline.iter().any(|candidate| candidate.status == 0));
    assert!(strict.iter().all(|candidate| candidate.status == 1));
    for tolerance in [f64::NAN, f64::INFINITY, -1.0] {
        assert!(
            etkdg_embed_multiple_confs_mmff_best_gradient_checked_with_retry(
                &mol, 0, &opts, 1, 0, 0, 0.0, tolerance,
            )
            .is_err()
        );
    }
}
