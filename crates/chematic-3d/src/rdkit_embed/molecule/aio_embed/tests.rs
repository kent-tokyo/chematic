use super::*;

#[test]
fn explicit_seed_batch_matches_independent_single_calls() {
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](F)CCO").unwrap());
    let options = RdkitEmbedOptions {
        random_seed: -1, // The explicit seed list, not this field, controls the batch.
        max_iterations: 2,
        use_small_ring_torsions: true,
        ..Default::default()
    };
    let seeds = [42, 43, 42, 0];
    for fused in [false, true] {
        let batch = etkdg_v4_aio_embed_seeds(
            &mol,
            &seeds,
            &options,
            AioGradientMode::RdkitCompatible,
            fused,
        )
        .unwrap();
        assert_eq!(batch.len(), seeds.len());
        for (result, seed) in batch.iter().zip(seeds) {
            let mut single_options = options.clone();
            single_options.random_seed = seed;
            let single = if fused {
                etkdg_v4_aio_embed_molecule_fused_distances(
                    &mol,
                    &single_options,
                    AioGradientMode::RdkitCompatible,
                )
            } else {
                etkdg_v4_aio_embed_molecule(&mol, &single_options, AioGradientMode::RdkitCompatible)
            }
            .unwrap();
            assert_eq!(result.attempts, single.attempts);
            assert_eq!(result.coordinates, single.coordinates);
        }
    }
    assert!(
        etkdg_v4_aio_embed_seeds(&mol, &[], &options, AioGradientMode::Corrected, false,)
            .unwrap()
            .is_empty()
    );
    assert!(
        etkdg_v4_aio_embed_seeds(&mol, &[42, -1], &options, AioGradientMode::Corrected, false,)
            .is_err()
    );
}

#[test]
fn fixed_seed_is_reproducible_and_returns_checked_conformers() {
    for smiles in [
        "CCCCO",
        "CC#CC",
        "CC(=O)NCC",
        "c1ccccc1CC",
        "C[C@H](F)Cl",
        "F/C=C/F",
    ] {
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
        let opts = RdkitEmbedOptions {
            use_small_ring_torsions: true,
            ..Default::default()
        };
        let a = etkdg_v4_aio_embed_molecule(&mol, &opts, AioGradientMode::RdkitCompatible).unwrap();
        let b = etkdg_v4_aio_embed_molecule(&mol, &opts, AioGradientMode::RdkitCompatible).unwrap();
        assert_eq!(a.attempts, b.attempts, "{smiles}");
        assert_eq!(a.coordinates, b.coordinates, "{smiles}");
        assert!(
            a.coordinates.as_ref().is_some_and(
                |p| p.len() == mol.atom_count() && p.iter().flatten().all(|x| x.is_finite())
            ),
            "{smiles}: {:?}",
            a.attempts
        );
        assert_eq!(a.attempts.last(), Some(&AioEmbedAttempt::Accepted));
    }
}

#[test]
fn respects_single_attempt_limit() {
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCCO").unwrap());
    let opts = RdkitEmbedOptions {
        max_iterations: 1,
        ..Default::default()
    };
    let result =
        etkdg_v4_aio_embed_molecule(&mol, &opts, AioGradientMode::RdkitCompatible).unwrap();
    assert_eq!(result.attempts.len(), 1);
    assert_eq!(
        result.coordinates.is_some(),
        result.attempts == [AioEmbedAttempt::Accepted]
    );
}

#[test]
fn invalid_seed_and_fragments_are_rejected() {
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CC").unwrap());
    let opts = RdkitEmbedOptions {
        random_seed: -1,
        ..Default::default()
    };
    assert!(etkdg_v4_aio_embed_molecule(&mol, &opts, AioGradientMode::Corrected).is_err());
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("C.C").unwrap());
    assert!(
        etkdg_v4_aio_embed_molecule(
            &mol,
            &RdkitEmbedOptions::default(),
            AioGradientMode::Corrected
        )
        .is_err()
    );
}

#[cfg(all(target_os = "macos", target_arch = "aarch64"))]
#[test]
#[ignore = "seeded wheel corpus comparison; run explicitly"]
fn compare_seeded_embeddings_with_wheel() {
    let rows: serde_json::Value =
        serde_json::from_str(include_str!("wheel_seed42_fixture.json")).unwrap();
    let mut results = Vec::new();
    for row in rows.as_array().unwrap() {
        let index = row["index"].as_u64().unwrap();
        if let Some(skip) = row["skip"].as_str() {
            results.push(serde_json::json!({"index":index,"skip":skip}));
            continue;
        }
        let smiles = row["smiles"].as_str().unwrap();
        let wheel_ok = row["result"].as_i64().unwrap() >= 0;
        let parsed = match chematic_smiles::parse(smiles) {
            Ok(m) => m,
            Err(e) => {
                results.push(serde_json::json!({"index":index,"wheel_ok":wheel_ok,"error":format!("parse: {e:?}")}));
                continue;
            }
        };
        let mol = chematic_chem::add_hydrogens(&parsed);
        let atoms: Vec<_> = mol
            .atoms()
            .map(|(_, a)| u64::from(a.element.atomic_number()))
            .collect();
        let reference_atoms: Vec<_> = row["atoms"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_u64().unwrap())
            .collect();
        if atoms != reference_atoms {
            results
                .push(serde_json::json!({"index":index,"wheel_ok":wheel_ok,"error":"atom_order"}));
            continue;
        }
        let opts = RdkitEmbedOptions {
            random_seed: 42,
            max_iterations: 5,
            use_small_ring_torsions: true,
            ..Default::default()
        };
        let result = match etkdg_v4_aio_embed_molecule(
            &mol,
            &opts,
            AioGradientMode::RdkitCompatible,
        ) {
            Ok(output) => {
                let (rmsd, max_delta) = match (&output.coordinates, wheel_ok) {
                    (Some(coords), true) => {
                        let raw = row["coordinates"].as_array().unwrap();
                        let mut sum = 0.0_f64;
                        let mut max = 0.0_f64;
                        for (point, want) in coords.iter().zip(raw) {
                            for k in 0..3 {
                                let d = (point[k] - want[k].as_f64().unwrap()).abs();
                                sum += d * d;
                                max = max.max(d);
                            }
                        }
                        (Some((sum / mol.atom_count() as f64).sqrt()), Some(max))
                    }
                    _ => (None, None),
                };
                serde_json::json!({"index":index,"wheel_ok":wheel_ok,"accepted":output.coordinates.is_some(),"attempts":format!("{:?}",output.attempts),"rmsd":rmsd,"max_delta":max_delta,"coordinates":output.coordinates})
            }
            Err(e) => serde_json::json!({"index":index,"wheel_ok":wheel_ok,"error":e.to_string()}),
        };
        eprintln!(
            "index {index}: accepted={}, wheel_ok={wheel_ok}",
            result["accepted"]
        );
        results.push(result);
    }
    if let Ok(path) = std::env::var("CHEMATIC_AIO_EMBED_REPORT") {
        std::fs::write(path, serde_json::to_string_pretty(&results).unwrap() + "\n").unwrap();
    }
}

#[test]
#[ignore = "diagnostic"]
fn inspect_selected_attempts() {
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../benchmarks/2026-12-06-etkdg-v4-python-wasm/druglike-492.json");
    let manifest: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(source).unwrap()).unwrap();
    for index in [278_u64, 141, 462, 413, 303, 237, 375, 457, 238] {
        let row = manifest["cases"]
            .as_array()
            .unwrap()
            .iter()
            .find(|v| v["index"].as_u64() == Some(index))
            .unwrap();
        let mol = chematic_chem::add_hydrogens(
            &chematic_smiles::parse(row["smiles"].as_str().unwrap()).unwrap(),
        );
        let opts = RdkitEmbedOptions {
            random_seed: 42,
            max_iterations: 5,
            use_small_ring_torsions: true,
            ..Default::default()
        };
        let result = etkdg_v4_aio_embed_molecule_fused_distances(
            &mol,
            &opts,
            AioGradientMode::RdkitCompatible,
        );
        eprintln!("{index}: {:?}", result.as_ref().map(|v| &v.attempts));
    }
}

#[test]
#[ignore = "macOS wheel diagnostic"]
fn inspect_case278_shared_initial_coordinates() {
    let case: serde_json::Value =
        serde_json::from_str(include_str!("diagnostics/case278.json")).unwrap();
    let mol = chematic_chem::add_hydrogens(
        &chematic_smiles::parse(case["smiles"].as_str().unwrap()).unwrap(),
    );
    let opts = RdkitEmbedOptions {
        random_seed: 42,
        max_iterations: 5,
        et_version: 4,
        use_small_ring_torsions: true,
        ..Default::default()
    };
    let parts = prepare_fragments(&mol, &opts).unwrap();
    let fragment = &parts[0];
    let dim = if fragment.chiral.is_empty() { 3 } else { 4 };
    let mut rng = MinstdRand::new(42);
    let mut distances = SymmMatrix::new(mol.atom_count());
    let mut position = vec![0.0; mol.atom_count() * dim];
    let mut chosen = false;
    for i in 1..=5 {
        pick_random_dist_mat_fused(&fragment.bounds, &mut distances, &mut rng);
        chosen = compute_initial_coords(&distances, &mut position, dim, &mut rng, true, 1).unwrap();
        eprintln!("initial attempt {i}: {chosen}");
        if chosen {
            break;
        }
    }
    assert!(chosen);
    assert_eq!(dim, 3);
    let reference: Vec<[f64; 3]> = case["initial"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| std::array::from_fn(|i| p[i].as_f64().unwrap()))
        .collect();
    let initial_max = position
        .iter()
        .zip(reference.iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0.0, f64::max);
    eprintln!("initial max component delta {initial_max:e}");
    let optimized = super::super::aio_optimize::etkdg_v4_aio_optimize_checked(
        &mol,
        &reference,
        &opts,
        AioGradientMode::RdkitCompatible,
        1,
    )
    .unwrap();
    let expected = case["final"].as_array().unwrap();
    let max = optimized
        .coordinates
        .iter()
        .zip(expected)
        .flat_map(|(a, b)| (0..3).map(move |i| (a[i] - b[i].as_f64().unwrap()).abs()))
        .fold(0.0, f64::max);
    eprintln!(
        "shared initial validation {:?}, final max delta {max:e}",
        optimized.validation
    );
}

#[cfg(all(target_os = "macos", target_arch = "aarch64"))]
#[test]
#[ignore = "492-case macOS wheel comparison; run explicitly"]
fn measure_candidate_492() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../benchmarks/2026-12-06-etkdg-v4-python-wasm/druglike-492.json");
    let manifest: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let mut rows = Vec::new();
    let rounding = std::env::var("CHEMATIC_AIO_ROUNDING").unwrap_or_else(|_| "separate".into());
    assert!(rounding == "fused" || rounding == "separate");
    let limit = std::env::var("CHEMATIC_AIO_CASE_LIMIT")
        .ok()
        .map(|v| v.parse::<usize>().unwrap())
        .unwrap_or(usize::MAX);
    for (ordinal, case) in manifest["cases"]
        .as_array()
        .unwrap()
        .iter()
        .take(limit)
        .enumerate()
    {
        let index = case["index"].as_u64().unwrap();
        let mol = chematic_chem::add_hydrogens(
            &chematic_smiles::parse(case["smiles"].as_str().unwrap()).unwrap(),
        );
        let atoms: Vec<_> = mol
            .atoms()
            .map(|(_, a)| a.element.atomic_number())
            .collect();
        let mut edges: Vec<_> = mol
            .bonds()
            .map(|(_, b)| [b.atom1.0.min(b.atom2.0), b.atom1.0.max(b.atom2.0)])
            .collect();
        edges.sort_unstable();
        let opts = RdkitEmbedOptions {
            random_seed: 42,
            max_iterations: 5,
            use_small_ring_torsions: true,
            ..Default::default()
        };
        let embed = if rounding == "fused" {
            etkdg_v4_aio_embed_molecule_fused_distances
        } else {
            etkdg_v4_aio_embed_molecule
        };
        let row = match embed(&mol, &opts, AioGradientMode::RdkitCompatible) {
            Ok(result) => {
                serde_json::json!({"index":index,"ok":result.coordinates.is_some(),"atoms":atoms,"edges":edges,"coordinates":result.coordinates,"attempts":format!("{:?}",result.attempts)})
            }
            Err(error) => serde_json::json!({"index":index,"ok":false,"error":error.to_string()}),
        };
        rows.push(row);
        if (ordinal + 1) % 25 == 0 {
            eprintln!("candidate: {}/492", ordinal + 1);
        }
    }
    let output = std::env::var("CHEMATIC_AIO_CANDIDATE_REPORT").expect("set report path");
    std::fs::write(
        output,
        serde_json::to_string_pretty(&serde_json::json!({"kind":if rounding == "fused" { "rust_fused" } else { "rust_unfused_control" },"rows":rows}))
            .unwrap()
            + "\n",
    )
    .unwrap();
}

#[cfg(all(target_os = "macos", target_arch = "aarch64"))]
#[test]
fn fused_random_distances_match_pinned_native_wheel() {
    let cases: serde_json::Value =
        serde_json::from_str(include_str!("diagnostics/wheel-pick-fixture.json")).unwrap();
    let mut separated_differences = 0;
    for case in cases.as_array().unwrap() {
        let n = case["n"].as_u64().unwrap() as usize;
        let seed = case["seed"].as_u64().unwrap() as u32;
        let raw = case["bounds_bits"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| f64::from_bits(v.as_u64().unwrap()))
            .collect();
        let bounds = BoundsMatrix::from_raw(n, raw);
        let want: Vec<_> = case["packed_bits"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_u64().unwrap())
            .collect();
        let mut fused = SymmMatrix::new(n);
        let mut separated = SymmMatrix::new(n);
        let largest = pick_random_dist_mat_fused(&bounds, &mut fused, &mut MinstdRand::new(seed));
        super::super::super::dg::pick_random_dist_mat(
            &bounds,
            &mut separated,
            &mut MinstdRand::new(seed),
        );
        let mut legacy_rng = MinstdRand::new(seed);
        for i in 1..n {
            for j in 0..i {
                let lo = bounds.lower(i, j);
                let expected = chematic_ff::rdkit_fp::fmadd(
                    legacy_rng.next_f64(),
                    bounds.upper(i, j) - lo,
                    lo,
                );
                assert_eq!(separated.get(i, j).to_bits(), expected.to_bits());
            }
        }
        assert_eq!(largest.to_bits(), case["largest_bits"].as_u64().unwrap());
        assert_eq!(
            fused.data.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            want
        );
        if separated
            .data
            .iter()
            .zip(&want)
            .any(|(a, b)| a.to_bits() != *b)
        {
            separated_differences += 1;
        }
    }
    eprintln!(
        "separate rounding differs from wheel in {separated_differences} / {} cases",
        cases.as_array().unwrap().len()
    );
    assert!(separated_differences > 0);
}
