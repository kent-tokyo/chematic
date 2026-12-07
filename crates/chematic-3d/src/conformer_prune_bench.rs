//! Manual pruning benchmark, kept out of coverage (see coverage.yml).

use super::*;

fn mol(smiles: &str) -> Molecule {
    chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap())
}

/// Run with `CHEMATIC_PRUNE_BENCH_INPUT` pointing to the decompressed
/// fixed PDB candidate fixture. This measures pruning only, not embedding
/// or minimization, and prints the individual elapsed times in nanoseconds.
#[test]
#[ignore = "manual fixed-input performance comparison"]
fn benchmark_two_stage_pruning_on_fixed_candidates() {
    use std::hint::black_box;
    use std::time::Instant;

    let path = std::env::var("CHEMATIC_PRUNE_BENCH_INPUT").unwrap();
    let data: serde_json::Value = serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
    let rows = data["rows"].as_array().unwrap();
    assert_eq!(rows.len(), 16);
    for row in rows {
        let smiles = row["smiles"].as_str().unwrap();
        let molecule = mol(smiles);
        let candidates = row["candidates"].as_array().unwrap();
        assert_eq!(candidates.len(), 50);
        let conformers: Vec<Vec<[f64; 3]>> = candidates
            .iter()
            .map(|item| serde_json::from_value(item["coords"].clone()).unwrap())
            .collect();
        assert!(conformers.iter().all(|c| c.len() == molecule.atom_count()));
        let legacy = || {
            let mut kept = prune_with_limit(&molecule, &conformers, 1.0, true, 10);
            let count = kept.len();
            if count < 10 {
                let mut is_primary = vec![false; conformers.len()];
                for &i in &kept {
                    is_primary[i] = true;
                }
                let mut order = kept.clone();
                order.extend((0..conformers.len()).filter(|&i| !is_primary[i]));
                let reranked: Vec<_> = order.iter().map(|&i| conformers[i].clone()).collect();
                kept = prune_with_limit(&molecule, &reranked, 0.5, true, 10)
                    .into_iter()
                    .map(|i| order[i])
                    .collect();
            }
            (kept, count)
        };
        let optimized = || prune_with_fill(&molecule, &conformers, 1.0, 0.5, true, 10);
        let reference = legacy();
        assert_eq!(reference, optimized());
        let mut baseline_ns = Vec::new();
        let mut optimized_ns = Vec::new();
        for repeat in 0..7 {
            let mut run = |old: bool| {
                let start = Instant::now();
                let result = if old { legacy() } else { optimized() };
                let elapsed = start.elapsed().as_nanos();
                assert_eq!(black_box(result), reference);
                if old {
                    baseline_ns.push(elapsed)
                } else {
                    optimized_ns.push(elapsed)
                }
            };
            run(repeat % 2 == 0);
            run(repeat % 2 != 0);
        }
        println!(
            "{}",
            serde_json::json!({
                "name": row["name"], "primary_count": reference.1,
                "selected_ranked_indices": reference.0,
                "legacy_ns": baseline_ns, "reused_ns": optimized_ns,
            })
        );
    }
}
