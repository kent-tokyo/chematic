//! Counts, sums and the descriptors RDKit itself defines.

use std::sync::LazyLock;

use chematic_core::{AtomIdx, BondOrder, Molecule};
use chematic_smarts::{MatchConfig, QueryMolecule, parse_smarts};
use rustc_hash::FxHashMap;

use super::matrices::distance_matrix;
use super::properties::{charges, property, table};
use super::{Context, Values, tables};
use crate::rdkit_descriptor_list::estate::{rdkit_atomic_number, total_hs};

const HALOGENS: [u32; 6] = [9, 17, 35, 53, 85, 117];

/// RDKit names of the values Mordred takes from RDKit unchanged.
const FROM_RDKIT: [(&str, &str); 12] = [
    ("SLogP", "MolLogP"),
    ("SMR", "MolMR"),
    ("TopoPSA(NO)", "TPSA"),
    ("nHBAcc", "NumHAcceptors"),
    ("nHBDon", "NumHDonors"),
    ("nRot", "NumRotatableBonds"),
    ("nSpiro", "NumSpiroAtoms"),
    ("nBridgehead", "NumBridgeheadAtoms"),
    ("nHetero", "NumHeteroatoms"),
    ("BertzCT", "BertzCT"),
    ("LabuteASA", "LabuteASA"),
    ("FCSP3", "FractionCSP3"),
];

const ACIDIC: &str =
    "[$([O;H1]-[C,S,P]=O),$([*;-;!$(*~[*;+])]),$([NH](S(=O)=O)C(F)(F)F),$(n1nnnc1)]";
const BASIC: &str = "[$([NH2]-[CX4]),$([NH](-[CX4])-[CX4]),$(N(-[CX4])(-[CX4])-[CX4]),$([*;+;!$(*~[*;-])]),$(N=C-N),$(N-C=N)]";

const LOGS_TERMS: [(&str, f64); 16] = [
    ("[NH0;X3;v3]", 0.71535),
    ("[NH2;X3;v3]", 0.41056),
    ("[nH0;X3]", 0.82535),
    ("[OH0;X2;v2]", 0.31464),
    ("[OH0;X1;v2]", 0.14787),
    ("[OH1;X2;v2]", 0.62998),
    ("[CH2;!R]", -0.35634),
    ("[CH3;!R]", -0.33888),
    ("[CH0;R]", -0.21912),
    ("[CH2;R]", -0.23057),
    ("[ch0]", -0.3757),
    ("[ch1]", -0.22435),
    ("F", -0.21728),
    ("Cl", -0.49721),
    ("Br", -0.57982),
    ("I", -0.51547),
];

fn query(s: &str) -> QueryMolecule {
    parse_smarts(s).unwrap_or_else(|e| panic!("built-in pattern '{s}': {e}"))
}

static ACIDIC_QUERY: LazyLock<QueryMolecule> = LazyLock::new(|| query(ACIDIC));
static BASIC_QUERY: LazyLock<QueryMolecule> = LazyLock::new(|| query(BASIC));
static LOGS_QUERIES: LazyLock<Vec<QueryMolecule>> =
    LazyLock::new(|| LOGS_TERMS.iter().map(|(s, _)| query(s)).collect());

fn ratio(n: f64, d: f64) -> f64 {
    if d == 0.0 { f64::NAN } else { n / d }
}

/// Matches of a single-atom pattern.
fn matches(query: &QueryMolecule, mol: &Molecule, rings: &chematic_perception::RingSet) -> usize {
    let config = MatchConfig {
        max_visit_budget: Some(10_000_000),
        ..Default::default()
    };
    let (found, _) =
        chematic_smarts::find_matches_with_rings_and_config_checked(query, mol, rings, &config);
    let mut atoms: Vec<u32> = found
        .iter()
        .filter_map(|m| m.get(&0).map(|a| a.0))
        .collect();
    atoms.sort_unstable();
    atoms.dedup();
    atoms.len()
}

/// Phosphorus and sulfur polar surface area, which RDKit's TPSA leaves out.
fn phosphorus_sulfur_area(mol: &Molecule, z: &[u32]) -> f64 {
    let mut area = 0.0;
    for (idx, atom) in mol.atoms() {
        let element = z[idx.0 as usize];
        if (element != 15 && element != 16) || atom.charge != 0 {
            continue;
        }
        let mut h = total_hs(mol, idx);
        let (mut single, mut double, mut aromatic, mut other) = (h, 0, 0, 0);
        for (next, bond) in mol.neighbors(idx) {
            h += i32::from(z[next.0 as usize] == 1);
            match mol.bond(bond).order {
                BondOrder::Single | BondOrder::Up | BondOrder::Down => single += 1,
                BondOrder::Double => double += 1,
                BondOrder::Aromatic => aromatic += 1,
                _ => other += 1,
            }
        }
        if other != 0 {
            continue;
        }
        let bonds = (single, double, aromatic);
        area += match (element, atom.aromatic, h, bonds) {
            (15, false, 1, (3, 1, 0)) => 23.47,
            (15, false, 0, (3, 0, 0)) => 13.59,
            (15, false, 0, (1, 1, 0)) => 34.14,
            (15, false, 0, (3, 1, 0)) => 9.81,
            (16, true, 0, (0, 0, 2)) => 28.24,
            (16, true, 0, (0, 1, 2)) => 21.7,
            (16, false, 1, (2, 0, 0)) => 38.8,
            (16, false, 0, (2, 0, 0)) => 25.3,
            (16, false, 0, (0, 1, 0)) => 32.09,
            (16, false, 0, (2, 1, 0)) => 19.21,
            (16, false, 0, (2, 2, 0)) => 8.38,
            _ => 0.0,
        };
    }
    area
}

/// Acyclic atoms on chains between rings.
fn linker_atoms(mol: &Molecule, ring: &[bool]) -> usize {
    let n = mol.atom_count();
    let mut degree: Vec<usize> = (0..n).map(|a| mol.degree(AtomIdx(a as u32))).collect();
    let mut alive = vec![true; n];
    let mut stack: Vec<usize> = (0..n).filter(|&a| !ring[a] && degree[a] <= 1).collect();
    while let Some(a) = stack.pop() {
        if !alive[a] {
            continue;
        }
        alive[a] = false;
        for (b, _) in mol.neighbors(AtomIdx(a as u32)) {
            let b = b.0 as usize;
            if alive[b] {
                degree[b] -= 1;
                if !ring[b] && degree[b] <= 1 {
                    stack.push(b);
                }
            }
        }
    }
    (0..n).filter(|&a| alive[a] && !ring[a]).count()
}

pub(super) fn compute(ctx: &Context<'_>, out: &mut Values) {
    let mol = ctx.heavy;
    let n = mol.atom_count();
    let z: Vec<u32> = (0..ctx.full.atom_count())
        .map(|a| rdkit_atomic_number(&ctx.full, AtomIdx(a as u32)))
        .collect();
    let rdkit: FxHashMap<&str, f64> = ctx.rdkit.iter().copied().collect();
    let value = |name: &str| rdkit.get(name).copied().unwrap_or(f64::NAN);
    let degree: Vec<f64> = (0..n)
        .map(|a| mol.degree(AtomIdx(a as u32)) as f64)
        .collect();
    let dist = distance_matrix(mol);

    from_rdkit(out, &value);
    atoms_and_bonds(ctx, out, &z);
    carbon_types(mol, out, &z);
    graph_indices(mol, out, &z, &degree, &dist);
    composition(ctx, out, &z);
    weights_and_rules(ctx, out, &z, &value);
    charge_shares(ctx, out);
    molecular_ids(ctx, out, &z[..n]);
    distance_edges(mol, out, &z[..n], &degree, &dist);
}

/// Values taken from RDKit's descriptor list.
fn from_rdkit(out: &mut Values, value: &dyn Fn(&str) -> f64) {
    for (mordred, name) in FROM_RDKIT {
        out.set(mordred, value(name));
    }
    for (prefix, count) in [
        ("PEOE_VSA", 13),
        ("SMR_VSA", 9),
        ("SlogP_VSA", 11),
        ("EState_VSA", 10),
        ("VSA_EState", 9),
    ] {
        for k in 1..=count {
            let name = format!("{prefix}{k}");
            out.set(&name, value(&name));
        }
    }
}

fn atoms_and_bonds(ctx: &Context<'_>, out: &mut Values, z: &[u32]) {
    let (mol, full) = (ctx.heavy, &ctx.full);
    let (n, nf) = (mol.atom_count(), full.atom_count());
    let heavy_bonds = mol.bond_count() as f64;
    // Atoms and bonds.
    out.set("nAtom", nf as f64);
    out.set("nHeavyAtom", n as f64);
    for (name, element) in [
        ("nH", 1),
        ("nB", 5),
        ("nC", 6),
        ("nN", 7),
        ("nO", 8),
        ("nS", 16),
        ("nP", 15),
        ("nF", 9),
        ("nCl", 17),
        ("nBr", 35),
        ("nI", 53),
    ] {
        // `nH` counts the hydrogen-explicit molecule, the rest the other.
        let atoms = if element == 1 { z } else { &z[..n] };
        out.set(name, atoms.iter().filter(|&&x| x == element).count() as f64);
    }
    out.set(
        "nX",
        z[..n].iter().filter(|x| HALOGENS.contains(x)).count() as f64,
    );
    let aromatic_atoms = mol.atoms().filter(|(_, a)| a.aromatic).count();
    out.set("nAromAtom", aromatic_atoms as f64);
    let count = |m: &Molecule, order: BondOrder| {
        m.bonds()
            .filter(|(_, b)| {
                b.order == order
                    || (order == BondOrder::Single
                        && matches!(b.order, BondOrder::Up | BondOrder::Down))
            })
            .count() as f64
    };
    let aromatic_bonds = count(mol, BondOrder::Aromatic);
    out.set("nAromBond", aromatic_bonds);
    out.set("nBonds", full.bond_count() as f64);
    out.set("nBondsO", heavy_bonds);
    out.set("nBondsS", count(full, BondOrder::Single));
    out.set("nBondsD", count(mol, BondOrder::Double));
    out.set("nBondsT", count(mol, BondOrder::Triple));
    out.set("nBondsA", aromatic_bonds);
    out.set("nBondsM", heavy_bonds - count(mol, BondOrder::Single));
    for (name, order) in [
        ("nBondsKS", BondOrder::Single),
        ("nBondsKD", BondOrder::Double),
    ] {
        let source = if order == BondOrder::Single {
            &ctx.kekule_full
        } else {
            &ctx.kekule
        };
        out.set(
            name,
            source.as_ref().map_or(f64::NAN, |k| {
                k.iter().filter(|&&o| o == order).count() as f64
            }),
        );
    }
}

fn carbon_types(mol: &Molecule, out: &mut Values, z: &[u32]) {
    let n = mol.atom_count();
    // Carbon types, on the Kekulé molecule's hybridization.
    let hybridization = crate::descriptors::hybridization_per_atom(mol);
    let mut types = [[0u32; 5]; 4];
    for a in 0..n {
        if z[a] != 6 {
            continue;
        }
        let idx = AtomIdx(a as u32);
        let carbons = mol
            .neighbors(idx)
            .filter(|(b, _)| z[b.0 as usize] == 6)
            .count();
        let sp = usize::from(hybridization[a]).min(3);
        types[sp][carbons.min(4)] += 1;
    }
    for (carbons, sp) in [
        (1, 1),
        (2, 1),
        (1, 2),
        (2, 2),
        (3, 2),
        (1, 3),
        (2, 3),
        (3, 3),
        (4, 3),
    ] {
        out.set(&format!("C{carbons}SP{sp}"), f64::from(types[sp][carbons]));
    }
    let sum = |sp: usize| f64::from(types[sp].iter().sum::<u32>());
    out.set("HybRatio", ratio(sum(3), sum(2) + sum(3)));
}

fn graph_indices(mol: &Molecule, out: &mut Values, z: &[u32], degree: &[f64], dist: &[f64]) {
    let n = mol.atom_count();
    let heavy_bonds = mol.bond_count() as f64;
    // Bond-degree indices.
    let (mut abc, mut abcgg, mut zagreb2, mut mzagreb2, mut balaban) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let row_sum: Vec<f64> = (0..n)
        .map(|i| dist[i * n..(i + 1) * n].iter().sum())
        .collect();
    for (_, bond) in mol.bonds() {
        let (u, v) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        let (du, dv) = (degree[u], degree[v]);
        abc += ((du + dv - 2.0) / (du * dv)).sqrt();
        let nu = (0..n)
            .filter(|&k| dist[u * n + k] < dist[v * n + k])
            .count() as f64;
        let nv = (0..n)
            .filter(|&k| dist[v * n + k] < dist[u * n + k])
            .count() as f64;
        abcgg += ((nu + nv - 2.0) / (nu * nv)).sqrt();
        zagreb2 += du * dv;
        mzagreb2 += 1.0 / (du * dv);
        balaban += 1.0 / (row_sum[u] * row_sum[v]).sqrt();
    }
    out.set("ABC", abc);
    out.set("ABCGG", abcgg);
    out.set("Zagreb1", degree.iter().map(|d| d * d).sum());
    out.set(
        "mZagreb1",
        if degree.contains(&0.0) {
            f64::NAN
        } else {
            degree.iter().map(|d| 1.0 / (d * d)).sum()
        },
    );
    out.set("Zagreb2", zagreb2);
    out.set("mZagreb2", mzagreb2);
    let mu = heavy_bonds - n as f64 + 1.0;
    out.set(
        "BalabanJ",
        if mu + 1.0 == 0.0 {
            0.0
        } else {
            heavy_bonds / (mu + 1.0) * balaban
        },
    );
    out.set("VAdjMat", {
        let m = mol
            .bonds()
            .filter(|(_, b)| z[b.atom1.0 as usize] != 1 && z[b.atom2.0 as usize] != 1)
            .count();
        if m == 0 {
            f64::NAN
        } else {
            1.0 + (m as f64).log2()
        }
    });

    // Distances.
    out.set("WPath", (0.5 * dist.iter().sum::<f64>()).trunc());
    out.set(
        "WPol",
        (0.5 * dist.iter().filter(|&&d| d == 3.0).count() as f64).trunc(),
    );
    let eccentricity: Vec<f64> = (0..n)
        .map(|i| dist[i * n..(i + 1) * n].iter().copied().fold(0.0, f64::max))
        .collect();
    let radius = eccentricity.iter().copied().fold(f64::INFINITY, f64::min);
    let diameter = eccentricity.iter().copied().fold(0.0, f64::max);
    out.set("Radius", radius);
    out.set("Diameter", diameter);
    out.set("TopoShapeIndex", ratio(diameter - radius, radius));
    out.set("PetitjeanIndex", ratio(diameter - radius, diameter));
    out.set(
        "ECIndex",
        eccentricity.iter().zip(degree).map(|(e, d)| e * d).sum(),
    );
}

fn composition(ctx: &Context<'_>, out: &mut Values, z: &[u32]) {
    let (mol, full) = (ctx.heavy, &ctx.full);
    let (n, nf) = (mol.atom_count(), full.atom_count());
    let heavy_bonds = mol.bond_count() as f64;
    // Composition.
    let non_carbon = z[..n].iter().filter(|&&x| x != 6).count() as f64;
    let (a, b) = (n as f64, heavy_bonds);
    out.set("fragCpx", (b * b - a * a + a).abs() + non_carbon / 100.0);
    let ring = chematic_perception::ring_atom_flags(mol);
    let framework = linker_atoms(mol, &ring) + ring.iter().filter(|&&r| r).count();
    out.set("fMF", ratio(framework as f64, nf as f64));
    let total = |t: &[f64]| -> f64 { z.iter().map(|&x| table(t, x)).sum() };
    out.set(
        "VMcGowan",
        total(&tables::MCGOWAN) - full.bond_count() as f64 * 6.56,
    );
    out.set("apol", total(&tables::POLARIZABILITY));
    out.set(
        "bpol",
        full.bonds()
            .map(|(_, bond)| {
                let p = |i: AtomIdx| table(&tables::POLARIZABILITY, z[i.0 as usize]);
                (p(bond.atom1) - p(bond.atom2)).abs()
            })
            .sum(),
    );
    let connected_carbon = chematic_smiles::parse("C").expect("methane");
    for name in ["Z", "m", "v", "se", "pe", "are", "p", "i"] {
        let carbon = property(&connected_carbon, name).map_or(f64::NAN, |v| v[0]);
        let s = property(full, name).map_or(f64::NAN, |v| v.iter().map(|x| x / carbon).sum());
        out.set(&format!("S{name}"), s);
        out.set(&format!("M{name}"), s / nf as f64);
    }
    let bondi = |x: u32| -> f64 {
        let r: f64 = match x {
            1 => 1.2,
            5 => 2.13,
            6 => 1.7,
            7 => 1.55,
            8 => 1.52,
            9 => 1.47,
            14 => 2.1,
            15 | 16 => 1.8,
            17 => 1.75,
            33 | 35 => 1.85,
            34 => 1.9,
            _ => f64::NAN,
        };
        4.0 / 3.0 * std::f64::consts::PI * r.powi(3)
    };
    let rings = super::rings(mol);
    let aromatic_rings = rings
        .iter()
        .filter(|r| r.iter().all(|&i| mol.atom(i).aromatic))
        .count();
    out.set(
        "Vabc",
        z.iter().map(|&x| bondi(x)).sum::<f64>()
            - 5.92 * full.bond_count() as f64
            - 14.7 * aromatic_rings as f64
            - 3.8 * (rings.len() - aromatic_rings) as f64,
    );
}

fn weights_and_rules(ctx: &Context<'_>, out: &mut Values, z: &[u32], value: &dyn Fn(&str) -> f64) {
    let mol = ctx.heavy;
    let nf = ctx.full.atom_count();
    let heavy_bonds = mol.bond_count() as f64;
    // Weights and rules.
    let (exact, average) = (value("ExactMolWt"), value("MolWt"));
    out.set("MW", exact);
    out.set("AMW", ratio(exact, nf as f64));
    let (logp, mr) = (value("MolLogP"), value("MolMR"));
    let flag = |b: bool| f64::from(u8::from(b));
    out.set(
        "Lipinski",
        flag(
            value("NumHDonors") <= 5.0
                && value("NumHAcceptors") <= 10.0
                && exact <= 500.0
                && logp <= 5.0,
        ),
    );
    out.set(
        "GhoseFilter",
        flag(
            (160.0..=480.0).contains(&exact)
                && (20..=70).contains(&nf)
                && (-0.4..=5.6).contains(&logp)
                && (40.0..=130.0).contains(&mr),
        ),
    );
    let sssr = chematic_perception::find_sssr(mol);
    let mut log_s = 0.89823 - 0.10369 * average.sqrt();
    for ((_, weight), q) in LOGS_TERMS.iter().zip(LOGS_QUERIES.iter()) {
        log_s += matches(q, mol, &sssr) as f64 * weight;
    }
    out.set("FilterItLogS", log_s);
    out.set("nAcid", matches(&ACIDIC_QUERY, mol, &sssr) as f64);
    out.set("nBase", matches(&BASIC_QUERY, mol, &sssr) as f64);
    out.set("RotRatio", ratio(value("NumRotatableBonds"), heavy_bonds));
    out.set("TopoPSA", value("TPSA") + phosphorus_sulfur_area(mol, z));
}

fn charge_shares(ctx: &Context<'_>, out: &mut Values) {
    let full = &ctx.full;
    // Charge-weighted shares of the most charged atom of each sign.
    let q = charges(full);
    for (name, sign) in [("RNCG", -1.0), ("RPCG", 1.0)] {
        let side: Vec<f64> = q.iter().map(|&x| x * sign).filter(|&x| x > 0.0).collect();
        let value = if q.iter().any(|x| !x.is_finite()) {
            f64::NAN
        } else if side.is_empty() {
            0.0
        } else {
            side.iter().copied().fold(0.0, f64::max) / side.iter().sum::<f64>()
        };
        out.set(name, value);
    }
}

/// Randic's weighted path identification numbers.
fn molecular_ids(ctx: &Context<'_>, out: &mut Values, z: &[u32]) {
    let mol = ctx.heavy;
    let n = mol.atom_count();
    let adj: Vec<Vec<(usize, f64)>> = (0..n)
        .map(|a| {
            let da = mol.degree(AtomIdx(a as u32));
            mol.neighbors(AtomIdx(a as u32))
                .map(|(b, _)| (b.0 as usize, (da * mol.degree(b)) as f64))
                .collect()
        })
        .collect();
    fn search(
        adj: &[Vec<(usize, f64)>],
        seen: &mut [bool],
        at: usize,
        weight: f64,
        id: &mut f64,
        budget: &mut u64,
    ) {
        for &(b, w) in &adj[at] {
            if seen[b] || *budget == 0 {
                continue;
            }
            *budget -= 1;
            let w = w * weight;
            *id += 1.0 / w.sqrt();
            if w < 1e20 {
                seen[b] = true;
                search(adj, seen, b, w, id, budget);
                seen[b] = false;
            }
        }
    }
    let mut budget = 20_000_000u64;
    let mut seen = vec![false; n];
    let ids: Vec<f64> = (0..n)
        .map(|a| {
            let mut id = 0.0;
            seen[a] = true;
            search(&adj, &mut seen, a, 1.0, &mut id, &mut budget);
            seen[a] = false;
            1.0 + id / 2.0
        })
        .collect();
    let usable = ctx.connected && budget > 0;
    type Check = fn(u32) -> bool;
    let kinds: [(&str, Check); 6] = [
        ("", |_| true),
        ("_h", |z| z != 1 && z != 6),
        ("_C", |z| z == 6),
        ("_N", |z| z == 7),
        ("_O", |z| z == 8),
        ("_X", |z| HALOGENS.contains(&z)),
    ];
    for (suffix, check) in kinds {
        let v: f64 = if usable {
            (0..n).filter(|&a| check(z[a])).map(|a| ids[a]).sum()
        } else {
            f64::NAN
        };
        out.set(&format!("MID{suffix}"), v);
        out.set(&format!("AMID{suffix}"), v / n as f64);
    }
}

/// Molecular distance-edge indices between atoms of one element and given
/// degrees.
fn distance_edges(mol: &Molecule, out: &mut Values, z: &[u32], degree: &[f64], dist: &[f64]) {
    let n = mol.atom_count();
    for (element, symbol) in [(6, "C"), (8, "O"), (7, "N")] {
        let top = 10 - element as usize;
        for a in 1..=top {
            for b in a..=top {
                let (mut count, mut logs) = (0u32, 0.0);
                for i in 0..n {
                    for j in i + 1..n {
                        let degrees = (degree[i] as usize, degree[j] as usize);
                        if z[i] == element
                            && z[j] == element
                            && (degrees == (a, b) || degrees == (b, a))
                        {
                            count += 1;
                            logs += dist[i * n + j].ln();
                        }
                    }
                }
                let value = if count == 0 {
                    f64::NAN
                } else {
                    let mean = (logs / (2.0 * f64::from(count))).exp();
                    f64::from(count) / (mean * mean)
                };
                out.set(&format!("MDE{symbol}-{a}{b}"), value);
            }
        }
    }
}
