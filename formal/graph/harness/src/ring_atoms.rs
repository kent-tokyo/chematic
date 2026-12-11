//! `[R]` / `[!R]` per atom, for Lean's simple-cycle reference.
use std::io::{self, Write};
use std::sync::Arc;

use chematic_core::{Atom, BondOrder, Element, Molecule, molecule::MoleculeBuilder};
use chematic_smarts::{
    QueryMolecule, find_matches_with_config,
    match_vf2::{MatchConfig, PreparedQuery},
    parse_smarts,
};

use super::{Rng, random_simple_edges};

struct Queries {
    ring: QueryMolecule,
    chain: QueryMolecule,
    prepared_ring: PreparedQuery,
    prepared_chain: PreparedQuery,
}

impl Queries {
    fn new() -> Self {
        let ring = parse_smarts("[R]").expect("valid SMARTS");
        let chain = parse_smarts("[!R]").expect("valid SMARTS");
        Self {
            prepared_ring: PreparedQuery::new(Arc::new(ring.clone())),
            prepared_chain: PreparedQuery::new(Arc::new(chain.clone())),
            ring,
            chain,
        }
    }
}

fn matched_atoms(query: &QueryMolecule, mol: &Molecule) -> Vec<u32> {
    let mut atoms: Vec<u32> = find_matches_with_config(query, mol, &MatchConfig::default())
        .iter()
        .filter_map(|m| m.get(&0).map(|a| a.0))
        .collect();
    atoms.sort_unstable();
    atoms
}

/// Only ordinary covalent bonds: the graph Lean models.
fn covalent_only(mol: &Molecule) -> bool {
    mol.bonds().all(|(_, b)| {
        matches!(
            b.order,
            BondOrder::Single
                | BondOrder::Up
                | BondOrder::Down
                | BondOrder::Double
                | BondOrder::Triple
                | BondOrder::Aromatic
        )
    })
}

fn emit_case(out: &mut impl Write, q: &Queries, id: &str, mol: &Molecule) -> io::Result<()> {
    let config = MatchConfig::default();
    write!(
        out,
        "{id} {} {} {} |",
        mol.atom_count(),
        u8::from(q.prepared_ring.has_match_perceived(mol, &config)),
        u8::from(q.prepared_chain.has_match_perceived(mol, &config)),
    )?;
    for (_, bond) in mol.bonds() {
        write!(out, " {} {}", bond.atom1.0, bond.atom2.0)?;
    }
    write!(out, " |")?;
    for a in matched_atoms(&q.ring, mol) {
        write!(out, " {a}")?;
    }
    write!(out, " |")?;
    for a in matched_atoms(&q.chain, mol) {
        write!(out, " {a}")?;
    }
    writeln!(out)
}

/// Chains, single, fused, spiro and bridged rings, and rings joined by a
/// chain or a single bond. Lean judges every atom; the ids say which shape.
const FIXTURES: [(&str, &str); 14] = [
    ("chain", "CCCCC"),
    ("branched-chain", "CC(C)C(C)(C)C"),
    ("single-ring", "C1CCCCC1"),
    ("ring-with-substituents", "CC1CCC(CC)CC1"),
    ("fused", "C1CCC2CCCCC2C1"),
    ("spiro", "C1CCC2(CC1)CCCC2"),
    ("bridged", "C1CC2CCC1C2"),
    ("rings-joined-by-chain", "C1CC1CCCC1CC1"),
    ("rings-joined-by-bond", "C1CCCCC1C1CCCCC1"),
    ("ring-chain-ring-written-as-ring-closures", "C1CC1CC2CC2"),
    ("cubane", "C12C3C4C1C5C2C3C45"),
    ("macrocycle-with-tail", "C1CCCCCCCCCCC1CCN"),
    ("two-components", "C1CC1.CCC"),
    ("aromatic-fused", "c1ccc2ccccc2c1CC"),
];

fn random_graph(rng: &mut Rng) -> Molecule {
    let elements = [Element::C, Element::C, Element::N, Element::O];
    let n = 1 + rng.below(10) as usize;
    let mut builder = MoleculeBuilder::new();
    let atoms: Vec<_> = (0..n)
        .map(|_| {
            builder.add_atom(Atom::new(
                elements[rng.below(elements.len() as u64) as usize],
            ))
        })
        .collect();
    // Sparse graphs: trees, single cycles, and a few fused or joined systems.
    let p = 8 + rng.below(30);
    for (x, y) in random_simple_edges(rng, n, p) {
        builder
            .add_bond(atoms[x], atoms[y], BondOrder::Single)
            .unwrap();
    }
    builder.build()
}

pub(super) fn run(out: &mut impl Write, seed: u64, count: usize) -> io::Result<()> {
    let q = Queries::new();
    for (id, smiles) in FIXTURES {
        let mol = chematic_smiles::parse(smiles).expect("valid fixture SMILES");
        emit_case(out, &q, &format!("fixed-{id}"), &mol)?;
    }
    let mut rng = Rng(seed);
    for i in 0..count {
        emit_case(
            out,
            &q,
            &format!("ring-{seed}-{i}"),
            &random_graph(&mut rng),
        )?;
    }
    Ok(())
}

/// Real molecules up to `limit` atoms with only ordinary covalent bonds.
pub(super) fn run_smiles(
    out: &mut impl Write,
    limit: usize,
    mols: &[(String, Molecule)],
) -> io::Result<()> {
    let q = Queries::new();
    for (id, mol) in mols {
        if mol.atom_count() <= limit && covalent_only(mol) {
            emit_case(out, &q, id, mol)?;
        }
    }
    Ok(())
}
