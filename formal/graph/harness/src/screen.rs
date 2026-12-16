//! Exercise the element screens with atom-only SMARTS and independent Lean matches.
use std::io::{self, Write};

use chematic_core::{Atom, Element, Molecule, molecule::MoleculeBuilder};
use chematic_smarts::{
    AtomPrimitive, AtomQuery, find_matches_with_config, has_match_with_config,
    match_vf2::{MatchConfig, element_presence, required_element_mask},
    parse_smarts,
};

use super::Rng;

pub(super) fn emit_query(out: &mut impl Write, query: &AtomQuery) -> io::Result<()> {
    match query {
        AtomQuery::Primitive(AtomPrimitive::AtomicNum(z)) => write!(out, " {z}"),
        AtomQuery::Primitive(AtomPrimitive::Symbol(symbol)) => {
            let number = match symbol.as_str() {
                "C" => 6,
                "N" => 7,
                "O" => 8,
                "Cl" => 17,
                _ => panic!("unsupported fixture element {symbol}"),
            };
            write!(out, " {number}")
        }
        AtomQuery::Primitive(AtomPrimitive::Aromatic(true)) => write!(out, " arom"),
        AtomQuery::Primitive(AtomPrimitive::Aromatic(false)) => write!(out, " aliph"),
        AtomQuery::Primitive(AtomPrimitive::Wildcard) => write!(out, " any"),
        AtomQuery::And(left, right) | AtomQuery::Or(left, right) => {
            let op = if matches!(query, AtomQuery::And(..)) {
                "and"
            } else {
                "or"
            };
            write!(out, " {op}")?;
            emit_query(out, left)?;
            emit_query(out, right)
        }
        AtomQuery::Not(inner) => {
            write!(out, " not")?;
            emit_query(out, inner)
        }
        AtomQuery::Primitive(other) => panic!("unsupported fixture predicate {other:?}"),
    }
}

fn emit_case(out: &mut impl Write, id: &str, smarts: &str, target: &Molecule) -> io::Result<()> {
    let query = parse_smarts(smarts).expect("valid fixture SMARTS");
    assert!(!query.atoms.is_empty() && query.bonds.is_empty());
    let config = MatchConfig {
        max_matches: Some(1),
        ..MatchConfig::default()
    };
    let exists = has_match_with_config(&query, target, &config);
    let finds = !find_matches_with_config(&query, target, &config).is_empty();
    write!(
        out,
        "{id} {} {} {} {}",
        u8::from(exists),
        u8::from(finds),
        required_element_mask(&query),
        element_presence(target),
    )?;
    for (_, atom) in target.atoms() {
        let number = if atom.wildcard {
            0
        } else {
            atom.element.atomic_number()
        };
        write!(out, " {number} {}", u8::from(atom.aromatic))?;
    }
    write!(out, " /")?;
    for atom in &query.atoms {
        emit_query(out, &atom.query)?;
    }
    writeln!(out)
}

pub(super) fn run(out: &mut impl Write, seed: u64, count: usize) -> io::Result<()> {
    for (id, query, target) in [
        ("mixed-or", "[#6,#7].[#8]", "N.O"),
        ("shared-or", "[#6&A,#6&a]", "C"),
        ("branch-without-element", "[#6,a]", "n1ccnc1"),
        ("negation", "[!#6].[#7]", "O.N"),
        ("duplicate-element", "[#6].[#6]", "C.N"),
        ("duplicate-element-match", "[#6].[#6]", "C.C"),
        ("symbol-or-number", "[Cl,#17]", "Cl"),
        ("wildcard-number", "[#0].C", "*.C"),
        ("wildcard-is-not-carbon", "[#6].[#6]", "*.C"),
        ("size", "*.*", "C"),
    ] {
        let target = chematic_smiles::parse(target).expect("valid fixture SMILES");
        emit_case(out, id, query, &target)?;
    }

    let mut rng = Rng(seed);
    let clauses = [
        "*",
        "C",
        "N",
        "Cl",
        "c",
        "[a]",
        "[A]",
        "[#0]",
        "[#6]",
        "[#7]",
        "[#8]",
        "[#6,#7]",
        "[#6,A]",
        "[#6&A,#6&a]",
        "[#6;!a]",
        "[!#6]",
        "[!#6;#7]",
        "[#7;#6]",
    ];
    let elements = [Element::C, Element::N, Element::O, Element::CL];
    for i in 0..count {
        let mut builder = MoleculeBuilder::new();
        for _ in 0..rng.below(7) {
            let element = elements[rng.below(elements.len() as u64) as usize];
            let mut atom = Atom::new(element);
            atom.aromatic = rng.chance(1, 3);
            atom.wildcard = rng.chance(1, 8);
            builder.add_atom(atom);
        }
        let query = (0..=rng.below(3))
            .map(|_| clauses[rng.below(clauses.len() as u64) as usize])
            .collect::<Vec<_>>()
            .join(".");
        emit_case(out, &format!("screen-{seed}-{i}"), &query, &builder.build())?;
    }
    Ok(())
}
