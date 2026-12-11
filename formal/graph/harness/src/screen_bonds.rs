//! Export the bond and two-bond-path screen bits PreparedQuery builds, with
//! the graphs they come from, so Lean can recompute them and check them.
use std::io::{self, Write};
use std::sync::Arc;

use chematic_core::{Atom, BondOrder, Element, Molecule, molecule::MoleculeBuilder};
use chematic_smarts::{
    AtomPrimitive, AtomQuery, BondPrimitive, BondQuery, QueryMolecule, find_matches_with_config,
    has_match_perceived,
    match_vf2::{
        MatchConfig, PreparedQuery, query_bond_path_signature, target_bond_path_signature,
    },
    parse_smarts,
};

use super::{Rng, random_simple_edges, screen::emit_query};

fn emit_bits(out: &mut impl Write, words: &[u64; 16]) -> io::Result<()> {
    write!(out, " |")?;
    for (w, word) in words.iter().enumerate() {
        for b in 0..64 {
            if word >> b & 1 == 1 {
                write!(out, " {}", w * 64 + b)?;
            }
        }
    }
    Ok(())
}

fn emit_case(
    out: &mut impl Write,
    id: &str,
    query: &QueryMolecule,
    target: &Molecule,
) -> io::Result<()> {
    let config = MatchConfig {
        max_matches: Some(1),
        ..MatchConfig::default()
    };
    let hit = find_matches_with_config(query, target, &config)
        .into_iter()
        .next();
    let prepared = PreparedQuery::new(Arc::new(query.clone()))
        .has_match_perceived(target, &MatchConfig::default());
    let perceived = has_match_perceived(query, target, &MatchConfig::default());
    write!(out, "{id} {} {} |", u8::from(prepared), u8::from(perceived))?;
    for (_, atom) in target.atoms() {
        let z = if atom.wildcard {
            0
        } else {
            atom.element.atomic_number()
        };
        write!(out, " {z} {}", u8::from(atom.aromatic))?;
    }
    write!(out, " |")?;
    for (_, bond) in target.bonds() {
        write!(out, " {} {}", bond.atom1.0, bond.atom2.0)?;
    }
    write!(out, " |")?;
    for atom in &query.atoms {
        emit_query(out, &atom.query)?;
    }
    write!(out, " |")?;
    for bond in &query.bonds {
        write!(out, " {} {}", bond.atom1, bond.atom2)?;
    }
    emit_bits(out, &query_bond_path_signature(query))?;
    emit_bits(out, &target_bond_path_signature(target))?;
    write!(out, " |")?;
    if let Some(hit) = hit {
        for i in 0..query.atoms.len() {
            write!(out, " {}", hit.get(&i).map_or(usize::MAX, |a| a.0 as usize))?;
        }
    }
    writeln!(out)
}

/// Fixed cases: reversed traversal, branches, repeated elements, wildcards.
/// Every query here embeds in its target unless the id ends in `-none`.
pub(super) const FIXTURES: [(&str, &str, &str); 18] = [
    ("cno-reversed-target", "[#6]-[#7]-[#8]", "ONC"),
    ("cno-reversed-query", "[#8]-[#7]-[#6]", "CNO"),
    ("cno-inside-chain", "[#6]~[#7]~[#8]", "CCCN(C)OC"),
    ("cno-ring", "[#6]~[#7]~[#8]", "C1CON1"),
    ("cno-wrong-middle-none", "[#6]-[#7]-[#8]", "CON"),
    ("branch-three", "[#6](-[#7])(-[#8])-[#17]", "ClC(O)N"),
    ("branch-star", "[#7](-[#6])(-[#6])-[#6]", "CN(C)C"),
    (
        "branch-only-chain-none",
        "[#6](-[#7])(-[#8])-[#17]",
        "ClCC(O)N",
    ),
    ("repeat-chain", "[#6]-[#6]-[#6]-[#6]", "CC(C)CC"),
    ("repeat-branch", "[#6](-[#6])(-[#6])-[#6]", "CC(C)(C)C"),
    ("repeat-ends", "[#7]-[#6]-[#7]", "NC(=O)N"),
    ("wildcard-middle", "[#6]-*-[#8]", "CSO"),
    ("wildcard-end", "*-[#7]-[#8]", "ClNO"),
    ("wildcard-only", "*~*~*", "CCO"),
    ("target-dummy", "[#6]-[#0]-[#8]", "C*O"),
    ("or-same-element", "[#6]-[#7,#7&a]-[#8]", "CNO"),
    ("or-two-elements", "[#6]-[#7,#8]-[#8]", "COO"),
    ("ring-closure", "[#6]1~[#6]~[#7]~1", "C1CN1"),
];

fn random_target(rng: &mut Rng) -> Molecule {
    let elements = [Element::C, Element::C, Element::N, Element::O, Element::CL];
    let n = 1 + rng.below(8) as usize;
    let mut builder = MoleculeBuilder::new();
    let atoms: Vec<_> = (0..n)
        .map(|_| {
            let mut atom = Atom::new(elements[rng.below(elements.len() as u64) as usize]);
            atom.wildcard = rng.chance(1, 10);
            builder.add_atom(atom)
        })
        .collect();
    let p = 20 + rng.below(50);
    for (x, y) in random_simple_edges(rng, n, p) {
        builder
            .add_bond(atoms[x], atoms[y], BondOrder::Single)
            .unwrap();
    }
    builder.build()
}

fn number(z: u8) -> AtomQuery {
    AtomQuery::Primitive(AtomPrimitive::AtomicNum(z))
}

/// A query atom accepted by a target atom with atomic number `z`.
fn accepting(rng: &mut Rng, z: u8) -> AtomQuery {
    match rng.below(6) {
        0 => AtomQuery::Primitive(AtomPrimitive::Wildcard),
        1 => AtomQuery::Or(
            Box::new(number(z)),
            Box::new(number(if z == 6 { 7 } else { 6 })),
        ),
        2 => AtomQuery::And(
            Box::new(number(z)),
            Box::new(AtomQuery::Primitive(AtomPrimitive::Aromatic(false))),
        ),
        _ => number(z),
    }
}

/// A query that embeds in `target`: some of its atoms (in shuffled order) and
/// some of the bonds between them, listed with random orientation.
fn planted(rng: &mut Rng, target: &Molecule, max_atoms: usize) -> QueryMolecule {
    let mut picked: Vec<usize> = (0..target.atom_count()).collect();
    rng.shuffle(&mut picked);
    picked.truncate(1 + rng.below(picked.len().min(max_atoms) as u64) as usize);
    let mut query = QueryMolecule::new();
    for &t in &picked {
        let atom = target.atom(chematic_core::molecule::AtomIdx(t as u32));
        let z = if atom.wildcard {
            0
        } else {
            atom.element.atomic_number()
        };
        query.add_atom(accepting(rng, z));
    }
    let slot = |t: u32| picked.iter().position(|&p| p == t as usize);
    for (_, bond) in target.bonds() {
        if let (Some(a), Some(b)) = (slot(bond.atom1.0), slot(bond.atom2.0))
            && rng.chance(4, 5)
        {
            let (a, b) = if rng.chance(1, 2) { (a, b) } else { (b, a) };
            query.add_bond(a, b, BondQuery::Primitive(BondPrimitive::Any));
        }
    }
    query
}

/// An unrelated random query; usually has no embedding.
fn random_query(rng: &mut Rng) -> QueryMolecule {
    let n = 1 + rng.below(4) as usize;
    let mut query = QueryMolecule::new();
    for _ in 0..n {
        let z = [0, 6, 6, 7, 8, 17][rng.below(6) as usize];
        query.add_atom(accepting(rng, z));
    }
    for (a, b) in random_simple_edges(rng, n, 60) {
        query.add_bond(a, b, BondQuery::Primitive(BondPrimitive::Any));
    }
    query
}

pub(super) fn run(out: &mut impl Write, seed: u64, count: usize) -> io::Result<()> {
    for (id, smarts, smiles) in FIXTURES {
        let query = parse_smarts(smarts).expect("valid fixture SMARTS");
        let target = chematic_smiles::parse(smiles).expect("valid fixture SMILES");
        emit_case(out, &format!("fixed-{id}"), &query, &target)?;
    }
    let mut rng = Rng(seed);
    for i in 0..count {
        let target = random_target(&mut rng);
        let query = if rng.chance(3, 4) {
            planted(&mut rng, &target, 8)
        } else {
            random_query(&mut rng)
        };
        emit_case(out, &format!("bonds-{seed}-{i}"), &query, &target)?;
    }
    Ok(())
}

/// Real molecules as targets, each with a planted query of up to 8 atoms.
pub(super) fn run_smiles(out: &mut impl Write, mols: &[(String, Molecule)]) -> io::Result<()> {
    let mut rng = Rng(17);
    for (id, target) in mols {
        if target.atom_count() == 0 {
            continue;
        }
        let query = planted(&mut rng, target, 8);
        emit_case(out, id, &query, target)?;
    }
    Ok(())
}
