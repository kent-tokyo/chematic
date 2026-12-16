//! Export the atom-label screen PreparedQuery builds (labels, target property
//! words and signature words 0..8), with every target atom each query atom's
//! predicate accepts, so Lean can recompute the bits and check that the
//! label is a necessary condition.
use std::io::{self, Write};
use std::sync::Arc;

use chematic_core::Molecule;
use chematic_smarts::{
    BondPrimitive, BondQuery, QueryMolecule, find_matches_with_config, has_match_perceived,
    match_vf2::{
        MatchConfig, PreparedQuery, atom_label_features, query_atom_label_signature,
        query_atom_labels, target_atom_label_signature, target_atom_props,
    },
    parse_smarts,
};

use super::Rng;

fn emit_bits(out: &mut impl Write, words: &[u64; 8]) -> io::Result<()> {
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

/// Target atoms the predicate of query atom `i` accepts on its own.
fn accepted(query: &QueryMolecule, i: usize, target: &Molecule) -> Vec<usize> {
    let mut single = QueryMolecule::new();
    single.add_atom(query.atoms[i].query.clone());
    let mut hits: Vec<usize> = find_matches_with_config(&single, target, &MatchConfig::default())
        .into_iter()
        .filter_map(|m| m.get(&0).map(|a| a.0 as usize))
        .collect();
    hits.sort_unstable();
    hits.dedup();
    hits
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
    for (mask, value) in query_atom_labels(query) {
        write!(out, " {mask} {value}")?;
    }
    write!(out, " |")?;
    for props in target_atom_props(target) {
        write!(out, " {props}")?;
    }
    emit_bits(out, &query_atom_label_signature(query))?;
    emit_bits(out, &target_atom_label_signature(target))?;
    write!(out, " |")?;
    for i in 0..query.atoms.len() {
        for t in accepted(query, i, target) {
            write!(out, " {i} {t}")?;
        }
    }
    write!(out, " |")?;
    if let Some(hit) = hit {
        for i in 0..query.atoms.len() {
            write!(out, " {}", hit.get(&i).map_or(usize::MAX, |a| a.0 as usize))?;
        }
    }
    writeln!(out)
}

/// Fixed cases: charges, explicit and isotopic H, aromaticity, wildcards,
/// symbol forms that imply aromaticity, and contradictions. Every query here
/// embeds in its target unless the id ends in `-none`.
pub(super) const FIXTURES: [(&str, &str, &str); 22] = [
    ("charge-neg", "[O-]", "CC(=O)[O-]"),
    ("charge-neg-none", "[O-]", "CC(=O)O"),
    ("charge-pos2", "[Fe+2]", "[Fe+2]"),
    ("charge-zero", "[N+0]", "C[NH3+].N"),
    ("hcount", "[CH3]", "CCO"),
    ("hcount-none", "[CH4]", "CCO"),
    ("explicit-h-neighbour", "[CH4]", "[H]C([H])([H])[H]"),
    ("isotopic-h", "[CH4]", "[2H]C([2H])[2H]"),
    ("degree", "[ND3]", "CN(C)C"),
    ("degree-none", "[ND3]", "CNC"),
    ("aromatic-symbol", "[n]", "c1ccncc1"),
    ("aliphatic-symbol-none", "[N]", "c1ccncc1"),
    ("aromatic-flag", "[#7&a]", "c1cc[nH]c1"),
    ("wildcard-target", "[#6]-*", "C*"),
    ("contradiction-none", "[C&N]", "CN"),
    ("or-not-pinned", "[C,N;H2]", "CN"),
    ("not-field", "[!#6;H0;D2]", "COC"),
    ("charge-and-h", "[NH3+]", "C[NH3+]"),
    ("all-fields", "[#8;A;-;H0;D1]", "C[O-]"),
    ("two-atoms", "[OH]-[CH2]", "OCC"),
    ("two-atoms-none", "[OH]-[CH3]", "OCC=O"),
    ("ring-aromatic", "[c;H1;D2]:[n;H0]", "c1ccncc1"),
];

/// One label primitive of a target atom with property word `props`; `exact`
/// keeps the target's value, otherwise the value is random.
fn primitive(rng: &mut Rng, props: u64, exact: bool) -> String {
    let z = (props & 0xff) as u8;
    let arom = props >> 8 & 1 == 1;
    let charge = (props >> 16 & 0xff) as u8 as i8;
    let h = (props >> 24 & 0xff) as u8;
    let d = (props >> 32 & 0xff) as u8;
    let jitter = |rng: &mut Rng, v: i64| {
        if exact {
            v
        } else {
            v + rng.below(3) as i64 - 1
        }
    };
    match rng.below(9) {
        0 | 1 => format!("#{}", jitter(rng, i64::from(z)).max(0)),
        2 => (if arom == exact { "a" } else { "A" }).to_string(),
        3 => {
            let c = jitter(rng, i64::from(charge));
            match c {
                0 => "+0".to_string(),
                c if c > 0 => format!("+{c}"),
                c => format!("-{}", -c),
            }
        }
        4 => format!("H{}", jitter(rng, i64::from(h)).max(0)),
        5 => format!("D{}", jitter(rng, i64::from(d)).max(0)),
        6 => {
            let symbol = match (z, arom) {
                (6, false) => "C",
                (6, true) => "c",
                (7, false) => "N",
                (7, true) => "n",
                (8, false) => "O",
                (8, true) => "o",
                _ => "*",
            };
            if exact {
                symbol.to_string()
            } else {
                "C".to_string()
            }
        }
        // Fields the label does not cover, and a negated other element.
        7 => ["R", "!R", "X1", "X2", "v4", "r6", "x2"][rng.below(7) as usize].to_string(),
        _ => format!("!#{}", if exact { u64::from(z) + 1 } else { 6 }),
    }
}

/// A query atom (as SMARTS) for a target atom with property word `props`: a few primitives joined
/// by `&` / `;`, sometimes with an `,` alternative or a negation.
fn atom_smarts(rng: &mut Rng, props: u64, exact: bool) -> String {
    let n = 1 + rng.below(4) as usize;
    let mut s = String::new();
    for k in 0..n {
        if k > 0 {
            s.push(if rng.chance(1, 2) { '&' } else { ';' });
        }
        let p = primitive(rng, props, exact);
        if rng.chance(1, 8) {
            let other = primitive(rng, props, false);
            s.push_str(&format!("{p},{other}"));
        } else {
            s.push_str(&p);
        }
    }
    format!("[{s}]")
}

fn atom_query(smarts: &str) -> Option<chematic_smarts::AtomQuery> {
    let q = parse_smarts(smarts).ok()?;
    (q.atoms.len() == 1).then(|| q.atoms[0].query.clone())
}

/// A query on up to `max_atoms` target atoms with the bonds among them; atoms
/// built from the target's own values usually embed, jittered ones seldom.
fn planted(rng: &mut Rng, target: &Molecule, max_atoms: usize) -> Option<QueryMolecule> {
    let mut picked: Vec<usize> = (0..target.atom_count()).collect();
    rng.shuffle(&mut picked);
    picked.truncate(1 + rng.below(picked.len().min(max_atoms) as u64) as usize);
    let exact = rng.chance(3, 4);
    let props = target_atom_props(target);
    let mut query = QueryMolecule::new();
    for &t in &picked {
        query.add_atom(atom_query(&atom_smarts(rng, props[t], exact))?);
    }
    let slot = |t: u32| picked.iter().position(|&p| p == t as usize);
    for (_, bond) in target.bonds() {
        if let (Some(a), Some(b)) = (slot(bond.atom1.0), slot(bond.atom2.0))
            && rng.chance(4, 5)
        {
            query.add_bond(a, b, BondQuery::Primitive(BondPrimitive::Any));
        }
    }
    Some(query)
}

/// Small targets covering charges, H forms, aromatic rings and wildcards.
const TARGETS: [&str; 16] = [
    "CC(=O)[O-]",
    "C[NH3+]",
    "[H]C([H])([H])O",
    "[2H]C([2H])([2H])N",
    "c1ccncc1",
    "c1cc[nH]c1",
    "C*C",
    "[Fe+2].[Cl-].[Cl-]",
    "O=S(=O)(O)c1ccccc1",
    "C[N+](C)(C)C",
    "[CH2]C",
    "N#CC(=O)N",
    "o1cccc1C(F)(F)F",
    "[O-][n+]1ccccc1",
    "CC(C)(C)[Si](C)(C)O",
    "B(O)(O)c1ccccc1",
];

pub(super) fn run(out: &mut impl Write, seed: u64, count: usize) -> io::Result<()> {
    let features: Vec<String> = atom_label_features().iter().map(u64::to_string).collect();
    writeln!(out, "features {}", features.join(" "))?;
    for (id, smarts, smiles) in FIXTURES {
        let query = parse_smarts(smarts).expect("valid fixture SMARTS");
        let target = chematic_smiles::parse(smiles).expect("valid fixture SMILES");
        emit_case(out, &format!("fixed-{id}"), &query, &target)?;
    }
    let targets: Vec<Molecule> = TARGETS
        .iter()
        .map(|s| chematic_smiles::parse(s).expect("valid target SMILES"))
        .collect();
    let mut rng = Rng(seed);
    for i in 0..count {
        let target = &targets[rng.below(targets.len() as u64) as usize];
        // Labels of one target's atoms screened against another target too.
        let source = &targets[rng.below(targets.len() as u64) as usize];
        let from = if rng.chance(3, 4) { target } else { source };
        if let Some(query) = planted(&mut rng, from, 4) {
            emit_case(out, &format!("atoms-{seed}-{i}"), &query, target)?;
        }
    }
    Ok(())
}

/// Real molecules as targets, each with a planted query of up to 6 atoms.
pub(super) fn run_smiles(out: &mut impl Write, mols: &[(String, Molecule)]) -> io::Result<()> {
    let features: Vec<String> = atom_label_features().iter().map(u64::to_string).collect();
    writeln!(out, "features {}", features.join(" "))?;
    let mut rng = Rng(23);
    for (id, target) in mols {
        if target.atom_count() == 0 {
            continue;
        }
        if let Some(query) = planted(&mut rng, target, 6) {
            emit_case(out, id, &query, target)?;
        }
    }
    Ok(())
}
