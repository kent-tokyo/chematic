//! Many-SMARTS x many-molecules benchmark (reaction-template style workload).
//!
//! Usage: `cargo run --release -p chematic-smarts --example smarts_set_bench --
//!   SMARTS_FILE SMILES_FILE [--threads N] [--out PAIRS.bin] [--ref REF.bin]`
//!
//! Each input file holds one pattern / molecule per line. Matching pairs are
//! written as little-endian `(reactant u32, query u32)` records, sorted by
//! reactant then query, so a run can be compared with any other matcher.

use std::time::Instant;

use chematic_smarts::{MatchConfig, QueryMolecule, SmartsSet, has_match_with_config, parse_smarts};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut pos = Vec::new();
    let (mut threads, mut out, mut reference, mut use_set) = (1usize, None, None, false);
    let mut screen_only = false;
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--threads" => threads = it.next().expect("--threads N").parse().expect("int"),
            "--out" => out = it.next().cloned(),
            "--ref" => reference = it.next().cloned(),
            "--set" => use_set = true,
            "--screen-only" => screen_only = true,
            _ => pos.push(a.clone()),
        }
    }
    let smarts = std::fs::read_to_string(&pos[0]).expect("smarts file");
    let smiles = std::fs::read_to_string(&pos[1]).expect("smiles file");

    let t = Instant::now();
    let queries: Vec<QueryMolecule> = smarts
        .lines()
        .map(|s| parse_smarts(s).unwrap_or_else(|e| panic!("{s}: {e:?}")))
        .collect();
    let query_prep = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let mols: Vec<_> = smiles
        .lines()
        .map(|s| chematic_smiles::parse(s).unwrap_or_else(|e| panic!("{s}: {e:?}")))
        .collect();
    let mol_prep = t.elapsed().as_secs_f64();

    let config = MatchConfig::default();
    let t = Instant::now();
    let set = use_set.then(|| SmartsSet::new(queries.clone()));
    let compile = t.elapsed().as_secs_f64();
    let searched = std::sync::atomic::AtomicUsize::new(0);
    let t = Instant::now();
    let chunk = mols.len().div_ceil(threads);
    let per: Vec<Vec<u32>> = std::thread::scope(|s| {
        let handles: Vec<_> = mols
            .chunks(chunk)
            .map(|part| {
                let queries = &queries;
                let config = &config;
                let set = set.as_ref();
                let searched = &searched;
                s.spawn(move || {
                    part.iter()
                        .map(|m| {
                            if let Some(set) = set
                                && screen_only
                            {
                                let c = set.candidates(m);
                                searched.fetch_add(c.len(), std::sync::atomic::Ordering::Relaxed);
                                return Vec::new();
                            }
                            if let Some(set) = set {
                                let (hits, st) = set.matching_indices_with_stats(m);
                                searched
                                    .fetch_add(st.searched, std::sync::atomic::Ordering::Relaxed);
                                return hits.into_iter().map(|i| i as u32).collect();
                            }
                            (0..queries.len() as u32)
                                .filter(|&q| has_match_with_config(&queries[q as usize], m, config))
                                .collect::<Vec<u32>>()
                        })
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|h| h.join().unwrap())
            .collect()
    });
    let match_secs = t.elapsed().as_secs_f64();
    let matches: usize = per.iter().map(Vec::len).sum();
    let mut bytes = Vec::with_capacity(matches * 8);
    for (r, f) in per.iter().enumerate() {
        for &q in f {
            bytes.extend_from_slice(&(r as u32).to_le_bytes());
            bytes.extend_from_slice(&q.to_le_bytes());
        }
    }
    println!(
        "mode {} compile {compile:.3}s searched {} queries {} mols {} threads {threads} query_prep {query_prep:.3}s mol_prep {mol_prep:.3}s match {match_secs:.3}s ({:.0} ns/pair) matches {matches}",
        if use_set { "set" } else { "naive" },
        searched.into_inner(),
        queries.len(),
        mols.len(),
        match_secs * 1e9 * threads as f64 / (queries.len() * mols.len()) as f64
    );
    if let Some(p) = out {
        std::fs::write(p, &bytes).unwrap();
    }
    if let Some(p) = reference {
        let rb = std::fs::read(p).unwrap();
        let set = |b: &[u8]| -> std::collections::BTreeSet<(u32, u32)> {
            b.as_chunks::<8>()
                .0
                .iter()
                .map(|c| {
                    (
                        u32::from_le_bytes(c[..4].try_into().unwrap()),
                        u32::from_le_bytes(c[4..].try_into().unwrap()),
                    )
                })
                .collect()
        };
        let (a, b) = (set(&bytes), set(&rb));
        println!(
            "reference {} missing {} extra {}",
            b.len(),
            b.difference(&a).count(),
            a.difference(&b).count()
        );
    }
}
