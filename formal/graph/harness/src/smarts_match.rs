//! Bonded SMARTS on small graphs: the plain, perceived and prepared matchers'
//! answers, with the graphs each one searched, for Lean's exhaustive reference.
use std::io::{self, Write};
use std::sync::Arc;

use chematic_core::{Atom, BondOrder, Element, Molecule, molecule::MoleculeBuilder};
use chematic_smarts::{
    AtomPrimitive, AtomQuery, BondPrimitive, BondQuery, QueryMolecule, has_match_perceived,
    has_match_with_config,
    match_vf2::{MatchConfig, PreparedQuery},
    parse_smarts,
    perceived::with_perceived_target,
};

use super::{Rng, random_simple_edges, screen::emit_query};

fn order_code(order: BondOrder) -> u8 {
    match order {
        BondOrder::Single | BondOrder::Up | BondOrder::Down => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Aromatic => 4,
        other => panic!("unsupported target bond order {other:?}"),
    }
}

fn bond_code(query: &BondQuery) -> &'static str {
    match query {
        BondQuery::Primitive(BondPrimitive::Single) => "s",
        BondQuery::Primitive(BondPrimitive::Double) => "d",
        BondQuery::Primitive(BondPrimitive::Any) => "a",
        BondQuery::Any => "u",
        other => panic!("unsupported query bond {other:?}"),
    }
}

fn emit_target(out: &mut impl Write, mol: &Molecule) -> io::Result<()> {
    write!(out, " |")?;
    for (_, atom) in mol.atoms() {
        let z = if atom.wildcard {
            0
        } else {
            atom.element.atomic_number()
        };
        write!(out, " {z} {}", u8::from(atom.aromatic))?;
    }
    write!(out, " |")?;
    for (_, bond) in mol.bonds() {
        write!(
            out,
            " {} {} {}",
            bond.atom1.0,
            bond.atom2.0,
            order_code(bond.order)
        )?;
    }
    Ok(())
}

fn emit_case(
    out: &mut impl Write,
    id: &str,
    query: &QueryMolecule,
    target: &Molecule,
) -> io::Result<()> {
    assert!(query.atoms.len() <= 4 && target.atom_count() <= 6);
    let config = MatchConfig::default();
    let plain = has_match_with_config(query, target, &config);
    let perceived = has_match_perceived(query, target, &config);
    let prepared = PreparedQuery::new(Arc::new(query.clone())).has_match_perceived(target, &config);
    let view = with_perceived_target(target, Molecule::clone);
    write!(
        out,
        "{id} {} {} {}",
        u8::from(plain),
        u8::from(perceived),
        u8::from(prepared)
    )?;
    emit_target(out, target)?;
    emit_target(out, &view)?;
    write!(out, " |")?;
    for atom in &query.atoms {
        emit_query(out, &atom.query)?;
    }
    write!(out, " |")?;
    for bond in &query.bonds {
        write!(
            out,
            " {} {} {}",
            bond.atom1,
            bond.atom2,
            bond_code(&bond.query)
        )?;
    }
    writeln!(out)
}

/// Bond-type edge cases; the perceived target of a Kekulé ring is aromatic.
const FIXTURES: [(&str, &str, &str); 17] = [
    ("unspecified-single", "CC", "CC"),
    ("unspecified-not-double", "CC", "C=C"),
    ("unspecified-not-triple", "CC", "C#C"),
    ("unspecified-aromatic", "cc", "c1ccccc1"),
    ("single-not-aromatic", "c-c", "c1ccccc1"),
    ("any-triple", "C~C", "C#C"),
    ("any-aromatic", "c~c", "c1ccccc1"),
    ("double", "C=O", "CC=O"),
    ("double-not-single", "C=O", "CCO"),
    ("double-reversed", "O=C", "CC=O"),
    ("kekule-ring", "C=C", "C1=CC=CC=C1"),
    ("non-induced-chain-in-ring", "C~C~C", "C1CC1"),
    ("branch", "C(=O)O", "CC(=O)O"),
    ("branch-wrong-bond", "C(=O)=O", "CC(=O)O"),
    ("repeat-element", "CCCC", "CCC(C)C"),
    ("repeat-element-branched-none", "CCCC", "CC(C)C"),
    ("wildcard", "*=*", "N=O"),
];

fn random_target(rng: &mut Rng) -> Molecule {
    let elements = [Element::C, Element::C, Element::N, Element::O, Element::CL];
    let orders = [
        BondOrder::Single,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Triple,
        BondOrder::Aromatic,
    ];
    let n = 1 + rng.below(6) as usize;
    let mut builder = MoleculeBuilder::new();
    let atoms: Vec<_> = (0..n)
        .map(|_| {
            let mut atom = Atom::new(elements[rng.below(elements.len() as u64) as usize]);
            atom.wildcard = rng.chance(1, 10);
            builder.add_atom(atom)
        })
        .collect();
    let p = 25 + rng.below(50);
    for (x, y) in random_simple_edges(rng, n, p) {
        let order = orders[rng.below(orders.len() as u64) as usize];
        builder.add_bond(atoms[x], atoms[y], order).unwrap();
    }
    let mut mol = builder.build();
    let aromatic: Vec<_> = mol
        .bonds()
        .filter(|(_, b)| b.order == BondOrder::Aromatic)
        .map(|(_, b)| (b.atom1, b.atom2))
        .collect();
    for (x, y) in aromatic {
        mol.set_atom_aromatic(x, true);
        mol.set_atom_aromatic(y, true);
    }
    mol
}

fn random_atom(rng: &mut Rng, z: u8) -> AtomQuery {
    let number = |z| AtomQuery::Primitive(AtomPrimitive::AtomicNum(z));
    match rng.below(7) {
        0 => AtomQuery::Primitive(AtomPrimitive::Wildcard),
        1 => AtomQuery::Or(
            Box::new(number(z)),
            Box::new(number(if z == 6 { 7 } else { 6 })),
        ),
        2 => AtomQuery::And(
            Box::new(number(z)),
            Box::new(AtomQuery::Primitive(AtomPrimitive::Aromatic(
                rng.chance(1, 2),
            ))),
        ),
        3 => AtomQuery::Not(Box::new(number(if z == 8 { 7 } else { 8 }))),
        _ => number(z),
    }
}

fn random_bond(rng: &mut Rng) -> BondQuery {
    match rng.below(4) {
        0 => BondQuery::Primitive(BondPrimitive::Single),
        1 => BondQuery::Primitive(BondPrimitive::Double),
        2 => BondQuery::Primitive(BondPrimitive::Any),
        _ => BondQuery::Any,
    }
}

/// Up to four target atoms in shuffled order and some bonds between them,
/// each with a random bond predicate (so it may or may not still match).
fn planted(rng: &mut Rng, target: &Molecule) -> QueryMolecule {
    let mut picked: Vec<usize> = (0..target.atom_count()).collect();
    rng.shuffle(&mut picked);
    picked.truncate(1 + rng.below(picked.len().min(4) as u64) as usize);
    let mut query = QueryMolecule::new();
    for &t in &picked {
        let atom = target.atom(chematic_core::molecule::AtomIdx(t as u32));
        let z = if atom.wildcard {
            0
        } else {
            atom.element.atomic_number()
        };
        query.add_atom(random_atom(rng, z));
    }
    let slot = |t: u32| picked.iter().position(|&p| p == t as usize);
    for (_, bond) in target.bonds() {
        if let (Some(a), Some(b)) = (slot(bond.atom1.0), slot(bond.atom2.0))
            && rng.chance(4, 5)
        {
            let (a, b) = if rng.chance(1, 2) { (a, b) } else { (b, a) };
            query.add_bond(a, b, random_bond(rng));
        }
    }
    query
}

fn random_query(rng: &mut Rng) -> QueryMolecule {
    let n = 1 + rng.below(4) as usize;
    let mut query = QueryMolecule::new();
    for _ in 0..n {
        let z = [0, 6, 6, 7, 8, 17][rng.below(6) as usize];
        query.add_atom(random_atom(rng, z));
    }
    for (a, b) in random_simple_edges(rng, n, 60) {
        query.add_bond(a, b, random_bond(rng));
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
        let query = if rng.chance(2, 3) {
            planted(&mut rng, &target)
        } else {
            random_query(&mut rng)
        };
        emit_case(out, &format!("match-{seed}-{i}"), &query, &target)?;
    }
    Ok(())
}
