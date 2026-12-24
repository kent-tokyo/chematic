//! Feature dump for `scripts/generators/train_nmr_shift_model.py`.
//!
//! `-- smiles FILE` reads one SMILES per line; `-- sd FILE` reads an SD file.
//! Each output line is `record <TAB> canonical SMILES <TAB> carbons`, where a
//! carbon is `index:class:hydrogens:kind:usable:required:features:p13:p1`.
//! `p13` and `p1` are rough textbook shifts, used only to make the first
//! assignment of unassigned peaks.

use std::io::{BufRead, Write};

use chematic_chem::nmr_predict::carbon_environments;
use chematic_core::{AtomIdx, BondOrder, Molecule};

fn join(keys: &[u64]) -> String {
    let parts: Vec<String> = keys.iter().map(|k| format!("{k:x}")).collect();
    parts.join(",")
}

fn element(mol: &Molecule, atom: AtomIdx) -> u8 {
    mol.atom(atom).element.atomic_number()
}

fn double_bonded(mol: &Molecule, atom: AtomIdx) -> Option<AtomIdx> {
    mol.neighbors(atom)
        .find(|&(_, bond)| mol.bond(bond).order == BondOrder::Double)
        .map(|(other, _)| other)
}

/// Textbook starting guesses for the 13C shift of a carbon and the 1H shift of
/// its hydrogens.
fn priors(mol: &Molecule, atom: AtomIdx, hydrogens: u8) -> (f64, f64) {
    let aromatic = mol.atom(atom).aromatic;
    let double = double_bonded(mol, atom);
    let hetero: Vec<u8> = mol
        .neighbors(atom)
        .map(|(other, _)| element(mol, other))
        .filter(|&z| z != 6 && z != 1)
        .collect();
    let triple = mol
        .neighbors(atom)
        .any(|(_, bond)| mol.bond(bond).order == BondOrder::Triple);
    let carbonyl = double.is_some_and(|other| element(mol, other) == 8);
    let carbon = if carbonyl {
        if hetero.len() > 1 { 170.0 } else { 197.0 }
    } else if aromatic || double.is_some() {
        let base = if hetero.contains(&8) {
            146.0
        } else if hetero.contains(&7) {
            140.0
        } else {
            128.0
        };
        base + if hydrogens == 0 { 5.0 } else { 0.0 }
    } else if triple {
        if hetero.contains(&7) { 118.0 } else { 82.0 }
    } else {
        let shift: f64 = hetero
            .iter()
            .map(|z| match z {
                7 => 22.0,
                8 => 38.0,
                9 => 55.0,
                17 => 22.0,
                16 => 8.0,
                _ => 10.0,
            })
            .sum();
        38.0 - 6.0 * f64::from(hydrogens) + shift
    };
    let proton = if carbonyl {
        9.8
    } else if aromatic {
        7.4
    } else if double.is_some() {
        5.8
    } else {
        let mut value = 0.9 + 0.35 * f64::from(3u8.saturating_sub(hydrogens));
        value += hetero
            .iter()
            .map(|z| match z {
                7 => 1.8,
                8 => 2.6,
                9 => 3.3,
                17 => 2.4,
                16 => 1.6,
                _ => 1.0,
            })
            .sum::<f64>();
        for (other, _) in mol.neighbors(atom) {
            if mol.atom(other).aromatic {
                value += 1.4;
            } else if double_bonded(mol, other).is_some() {
                value += 1.0;
            }
        }
        value
    };
    (carbon, proton)
}

fn emit(out: &mut impl Write, record: usize, mol: &Molecule) {
    if mol.atom_count() > 80 {
        return;
    }
    let aromatic = chematic_perception::apply_aromaticity(mol);
    let carbons: Vec<String> = carbon_environments(mol)
        .iter()
        .map(|e| {
            let (p13, p1) = priors(&aromatic, e.atom, e.hydrogens);
            format!(
                "{}:{}:{}:{:x}:{}:{}:{}:{p13:.1}:{p1:.2}",
                e.atom.0,
                e.class,
                e.hydrogens,
                e.kind,
                u8::from(e.refusal.is_none()),
                join(&e.required),
                join(&e.features)
            )
        })
        .collect();
    if carbons.is_empty() {
        return;
    }
    let smiles = chematic_smiles::canonical_smiles(mol);
    writeln!(out, "{record}\t{smiles}\t{}", carbons.join(";")).expect("write");
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [mode, path] = args.as_slice() else {
        panic!("usage: nmr_features smiles|sd FILE");
    };
    let file = std::io::BufReader::new(std::fs::File::open(path).expect("open"));
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    if mode == "smiles" {
        for (record, line) in file.lines().enumerate() {
            let line = line.expect("read");
            if let Ok(mol) = chematic_smiles::parse(line.trim()) {
                emit(&mut out, record, &mol);
            }
        }
        return;
    }
    let mut block = String::new();
    let mut record = 0;
    for line in file.split(b'\n') {
        let line = String::from_utf8_lossy(&line.expect("read")).into_owned();
        if line.trim_end() != "$$$$" {
            block.push_str(&line);
            block.push('\n');
            continue;
        }
        let end = block.find("M  END").map(|at| &block[..at]);
        if let Some(head) = end
            && let Ok((mol, _)) = chematic_mol::parse_mol(&format!("{head}M  END\n"))
        {
            emit(&mut out, record, &mol);
        }
        record += 1;
        block.clear();
    }
}
