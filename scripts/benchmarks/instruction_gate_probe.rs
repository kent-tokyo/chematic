//! Workloads for `instruction_gate.py`. Built against two checkouts, so it
//! uses only public functions that released versions already have.

use std::hint::black_box;

fn main() {
    let mut args = std::env::args().skip(1);
    let mode = args.next().expect("workload");
    let path = args.next().expect("input file");
    let input = std::fs::read_to_string(path).expect("read input");
    if mode == "mol3d" {
        for record in input.split("$$$$").filter(|r| !r.trim().is_empty()) {
            let block = record.trim_start_matches(['\r', '\n']);
            let block = format!("{}M  END\n", block.split("M  END").next().unwrap());
            let (mol, _) = chematic_mol::parse_mol(&block).expect("MOL record");
            black_box(chematic_smiles::canonical_smiles(&mol));
        }
        return;
    }
    for line in input.lines() {
        let Some(smiles) = line.split_whitespace().next() else {
            continue;
        };
        let Ok(mol) = chematic_smiles::parse(smiles) else {
            continue;
        };
        match mode.as_str() {
            "parse" => drop(black_box(mol)),
            "canonical" => drop(black_box(chematic_smiles::canonical_smiles(&mol))),
            "ecfp4" => drop(black_box(chematic_fp::ecfp4(&mol))),
            "gasteiger" => drop(black_box(chematic_chem::gasteiger_charges(&mol))),
            "layout2d" => drop(black_box(chematic_depict::compute_layout(&mol).coords)),
            _ => panic!("unknown workload {mode}"),
        }
    }
}
