//! Compare sequential snapshot scans with `VerifiedSnapshot` access policies.
//!
//! Usage: `cargo run --release -p chematic-fp --example
//! verified_snapshot_access_bench -- <smiles-file> [repeats] [copies]`.
//! Uses ECFP4, the first 100 parsed molecules as queries,
//! top-10, and reports median milliseconds per search (single queries) or
//! per batch (100 queries), plus candidate shares. Results of every policy are
//! asserted identical to the sequential scan. `copies` repeats the corpus to
//! test larger files.
use std::time::Instant;

use chematic_fp::bitvec::BitVec2048;
use chematic_fp::search::{FpType, PreparedFingerprintIndex};
use chematic_fp::snapshot_scan::{
    SnapshotScanOptions, scan_snapshot_batch_file, scan_snapshot_file,
};
use chematic_fp::verified_snapshot::{
    VerifiedAccessPolicy, VerifiedBatchLimits, VerifiedQuery, VerifiedSnapshot,
};

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    v[v.len() / 2]
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = args.get(1).expect("smiles file");
    let repeats: usize = args.get(2).map_or(5, |s| s.parse().unwrap());
    let copies: usize = args.get(3).map_or(1, |s| s.parse().unwrap());
    let text = std::fs::read_to_string(path).unwrap();
    let molecules: Vec<_> = text
        .lines()
        .filter_map(|l| l.split_whitespace().next())
        .filter_map(|s| chematic_smiles::parse(s).ok())
        .collect();
    let mut db = Vec::new();
    for _ in 0..copies {
        db.extend(molecules.iter().cloned());
    }
    let index = PreparedFingerprintIndex::try_new(&db, FpType::Ecfp4).unwrap();
    let n = index.len();
    let dir = tempfile::tempdir().unwrap();
    let file = dir.path().join("fps.chfp");
    index.save_snapshot_atomic(&file).unwrap();
    let queries: Vec<BitVec2048> = molecules[..100].iter().map(chematic_fp::ecfp4).collect();
    let started = Instant::now();
    let mut handle =
        VerifiedSnapshot::open(std::fs::File::open(&file).unwrap(), FpType::Ecfp4, n).unwrap();
    println!(
        "entries {n}  open {:.2} ms",
        started.elapsed().as_secs_f64() * 1e3
    );
    let opts = |threshold| SnapshotScanOptions {
        threshold,
        k: 10,
        max_entries: n,
        max_results: 10,
    };
    let policies = [
        VerifiedAccessPolicy::Auto,
        VerifiedAccessPolicy::Sequential,
        VerifiedAccessPolicy::Candidates,
    ];
    println!("single query, median ms/search over 100 queries x {repeats}");
    println!("thr   scan    auto    seq     cand    cand%  auto-choice");
    for threshold in [0.3, 0.5, 0.7, 0.9, 0.99, 1.0] {
        let mut scan = Vec::new();
        let mut per_policy = vec![Vec::new(); 3];
        let mut shares = Vec::new();
        let mut choices = std::collections::BTreeMap::new();
        for _ in 0..repeats {
            for q in &queries {
                let t = Instant::now();
                let expected =
                    scan_snapshot_file(&file, FpType::Ecfp4, q, opts(threshold)).unwrap();
                scan.push(t.elapsed().as_secs_f64() * 1e3);
                for (slot, policy) in policies.iter().enumerate() {
                    handle.set_access_policy(*policy);
                    let t = Instant::now();
                    let (got, stats) = handle.search(q, opts(threshold)).unwrap();
                    per_policy[slot].push(t.elapsed().as_secs_f64() * 1e3);
                    assert_eq!(got.hits, expected.hits);
                    assert_eq!(got.matching_count, expected.matching_count);
                    if slot == 0 {
                        shares.push(stats.population_candidates as f64 * 100.0 / n as f64);
                        *choices.entry(format!("{:?}", stats.access)).or_insert(0) += 1;
                    }
                }
            }
        }
        let [a, s, c] = [0, 1, 2].map(|i| median(per_policy[i].clone()));
        println!(
            "{threshold:<5} {:.3}  {a:.3}  {s:.3}  {c:.3}  {:5.1}  {choices:?}",
            median(scan),
            median(shares)
        );
    }
    println!("batch of 100 queries, median ms/batch over {repeats}");
    println!("thr   scan    auto    seq     cand    union%  auto-choice");
    let limits = VerifiedBatchLimits {
        max_queries: 100,
        max_results_per_query: 10,
        max_total_results: 1000,
    };
    for threshold in [0.3, 0.5, 0.7, 0.9, 0.99, 1.0] {
        let batch: Vec<_> = queries
            .iter()
            .map(|fingerprint| VerifiedQuery {
                fingerprint,
                threshold,
                k: 10,
            })
            .collect();
        let mut scan = Vec::new();
        let mut per_policy = vec![Vec::new(); 3];
        let mut union = 0.0;
        let mut choice = String::new();
        for _ in 0..repeats {
            let t = Instant::now();
            let expected = scan_snapshot_batch_file(
                &file,
                FpType::Ecfp4,
                &queries,
                opts(threshold),
                100,
                1000,
            )
            .unwrap();
            scan.push(t.elapsed().as_secs_f64() * 1e3);
            for (slot, policy) in policies.iter().enumerate() {
                handle.set_access_policy(*policy);
                let t = Instant::now();
                let got = handle.search_batch(&batch, limits).unwrap();
                per_policy[slot].push(t.elapsed().as_secs_f64() * 1e3);
                for (r, e) in got.reports.iter().zip(&expected) {
                    assert_eq!(r.hits, e.hits);
                    assert_eq!(r.matching_count, e.matching_count);
                }
                if slot == 0 {
                    union = got.union_candidates as f64 * 100.0 / n as f64;
                    choice = format!("{:?}", got.access);
                }
            }
        }
        let [a, s, c] = [0, 1, 2].map(|i| median(per_policy[i].clone()));
        println!(
            "{threshold:<5} {:.3}  {a:.3}  {s:.3}  {c:.3}  {union:5.1}  {choice}",
            median(scan)
        );
    }
}
