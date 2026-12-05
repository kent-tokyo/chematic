use super::*;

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
