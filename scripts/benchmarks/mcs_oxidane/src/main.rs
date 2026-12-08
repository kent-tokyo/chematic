use chematic_smarts::{
    McsConfig, McsObjective, McsOutcome, find_mcs_with_objective_checked, mcs_query_to_smarts,
};
use oxidane::{
    graph_algorithms::mcsplit::{AtomComparison, BondComparison, McsOptions, find_common_core},
    prelude::*,
};
use serde_json::json;
use std::{
    env, fs,
    time::{Duration, Instant},
};

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 5, "CORPUS PAIRS REPEATS TIMEOUT_MS");
    let input = fs::read_to_string(&args[1]).unwrap();
    let pairs: usize = args[2].parse().unwrap();
    let repeats: usize = args[3].parse().unwrap();
    let timeout: u64 = args[4].parse().unwrap();
    let rows: Vec<_> = input
        .lines()
        .filter(|s| !s.trim().is_empty())
        .take(pairs * 2)
        .map(|s| s.split_whitespace().next().unwrap())
        .collect();
    assert_eq!(rows.len(), pairs * 2);
    let config = McsConfig {
        timeout_ms: Some(timeout),
        max_search_nodes: None,
        ..Default::default()
    };
    let options = McsOptions {
        atoms: AtomComparison::Elements,
        bonds: BondComparison::Order,
        connected: true,
        ..Default::default()
    };
    for (index, pair) in rows.as_chunks::<2>().0.iter().enumerate() {
        let first = match chematic_smiles::parse(pair[0]) {
            Ok(v) => v,
            Err(e) => {
                println!(
                    "{}",
                    json!({"pair":index,"status":"chematic_parse_error","error":e.to_string()})
                );
                continue;
            }
        };
        let second = match chematic_smiles::parse(pair[1]) {
            Ok(v) => v,
            Err(e) => {
                println!(
                    "{}",
                    json!({"pair":index,"status":"chematic_parse_error","error":e.to_string()})
                );
                continue;
            }
        };
        let oa = match MolecularGraph::from_smiles_single(pair[0]) {
            Ok(v) => v,
            Err(e) => {
                println!(
                    "{}",
                    json!({"pair":index,"status":"oxidane_parse_error","error":format!("{e:?}")})
                );
                continue;
            }
        };
        let ob = match MolecularGraph::from_smiles_single(pair[1]) {
            Ok(v) => v,
            Err(e) => {
                println!(
                    "{}",
                    json!({"pair":index,"status":"oxidane_parse_error","error":format!("{e:?}")})
                );
                continue;
            }
        };
        let molecules = [oa, ob];
        for run in 0..repeats {
            let chem = || {
                let t = Instant::now();
                let o = find_mcs_with_objective_checked(
                    &[&first, &second],
                    &config,
                    McsObjective::BondCount,
                );
                let elapsed = t.elapsed().as_nanos();
                let (status, q) = match o {
                    McsOutcome::Exhaustive(q) => ("complete", q),
                    McsOutcome::TimedOut(q) => ("timeout", q),
                    McsOutcome::ResourceLimited(q) => ("limited", q),
                };
                json!({"status":status,"atoms":q.atoms.len(),"bonds":q.bonds.len(),"ns":elapsed as u64,"smarts":mcs_query_to_smarts(&q).ok()})
            };
            let ox = || {
                let t = Instant::now();
                let o =
                    find_common_core(&molecules, &options, Some(Duration::from_millis(timeout)));
                let elapsed = t.elapsed().as_nanos();
                match o {
                    Some(c) => {
                        json!({"status":if c.timed_out {"timeout"} else {"complete"},"atoms":c.reference_atoms.len(),"bonds":c.reference_bonds.len(),"ns":elapsed as u64,"smarts":c.smarts(&molecules[0], &options).0})
                    }
                    None => {
                        json!({"status":"no_bond_core","atoms":0,"bonds":0,"ns":elapsed as u64})
                    }
                }
            };
            let (c, o) = if (index + run) % 2 == 0 {
                (chem(), ox())
            } else {
                let o = ox();
                (chem(), o)
            };
            println!(
                "{}",
                json!({"pair":index,"repeat":run,"chematic":c,"oxidane":o})
            );
        }
    }
}
