//! Headings of chapter 29 read from functional groups. Every atom other than
//! carbon and hydrogen has to belong to a recognised group, otherwise there is
//! no answer: an unrecognised group could move the product to a later heading.
use chematic_core::{BondOrder, Molecule};
use chematic_smarts::{MatchConfig, find_match_atom_sets_perceived, parse_smarts};
use chemilva_core::Error;
use std::collections::BTreeSet;

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Reading {
    /// `None` when the structure is outside the rules.
    pub heading: Option<&'static str>,
    pub groups: Vec<&'static str>,
    pub reason: Option<&'static str>,
}

/// (label, heading, SMARTS). Atom 0.. of each match account for heteroatoms.
const GROUPS: &[(&str, &str, &str)] = &[
    ("carboxylic acid", "acid", "[CX3](=O)[OX2H1]"),
    ("ester", "acid", "[CX3](=O)[OX2][#6]"),
    ("amide", "2924", "[CX3](=O)[NX3]"),
    ("nitrile", "2926", "[CX2]#[NX1]"),
    ("aldehyde", "2912", "[CX3H1](=O)[#6]"),
    ("formaldehyde", "2912", "[CX3H2]=O"),
    ("ketone", "2914", "[#6][CX3](=O)[#6]"),
    ("phenol", "2907", "[OX2H]c"),
    ("alcohol", "alcohol", "[OX2H][CX4]"),
    ("epoxide", "2910", "[OX2r3]1[CX4r3][CX4r3]1"),
    ("ether", "2909", "[OX2;!r]([#6;!$(C=O)])[#6;!$(C=O)]"),
    ("amine", "2921", "[NX3;!$(NC=O);!$(N=*);!r]"),
    ("nitro", "2904", "[$([NX3](=O)=O),$([NX3+](=O)[O-])]"),
    ("organo-sulphur", "2930", "[SX2;!r]([#6])[#1,#6]"),
    ("thiol", "2930", "[SX2H][#6]"),
    ("halogen on carbon", "2903", "[F,Cl,Br,I][#6]"),
    ("oxygen heterocycle", "2932", "[o,O;r;!r3]"),
    ("nitrogen heterocycle", "2933", "[n,N;r]"),
];

/// (label, heading, matched atoms).
type Found = Vec<(&'static str, &'static str, Vec<usize>)>;

fn matches(smarts: &str, mol: &Molecule) -> Result<Vec<Vec<usize>>, Error> {
    let query = parse_smarts(smarts).map_err(|e| Error(format!("{smarts}: {e:?}")))?;
    Ok(
        find_match_atom_sets_perceived(&query, mol, &MatchConfig::default())
            .into_iter()
            .map(|set| set.into_iter().collect())
            .collect(),
    )
}

fn outside(reason: &'static str) -> Reading {
    Reading {
        heading: None,
        groups: Vec::new(),
        reason: Some(reason),
    }
}

fn is_element(mol: &Molecule, index: usize, symbol: &str) -> bool {
    mol.atoms()
        .any(|(i, a)| i.0 as usize == index && a.element.symbol() == symbol)
}

/// (neighbour, bond order) of one atom.
fn neighbours(mol: &Molecule, index: usize) -> impl Iterator<Item = (usize, BondOrder)> + '_ {
    mol.bonds().filter_map(move |(_, b)| {
        let (a, z) = (b.atom1.0 as usize, b.atom2.0 as usize);
        if a == index {
            Some((z, b.order))
        } else {
            (z == index).then_some((a, b.order))
        }
    })
}

/// The carbon of a C(=O) among the atoms of an acid or ester match.
fn carbonyl(mol: &Molecule, atoms: &[usize]) -> Option<usize> {
    atoms.iter().copied().find(|&a| {
        is_element(mol, a, "C")
            && neighbours(mol, a)
                .any(|(n, order)| order == BondOrder::Double && is_element(mol, n, "O"))
    })
}

fn acid_heading(
    mol: &Molecule,
    start: usize,
    acids: &[usize],
    found: &Found,
) -> Result<&'static str, Error> {
    // Everything reachable from the carbonyl carbon without crossing its
    // single-bonded oxygen.
    let barrier: Vec<usize> = neighbours(mol, start)
        .filter(|&(n, order)| order == BondOrder::Single && is_element(mol, n, "O"))
        .map(|(n, _)| n)
        .collect();
    let mut side = BTreeSet::from([start]);
    let mut queue = vec![start];
    while let Some(atom) = queue.pop() {
        for (next, _) in neighbours(mol, atom) {
            if !barrier.contains(&next) && side.insert(next) {
                queue.push(next);
            }
        }
    }
    let other_function = found.iter().any(|(label, _, atoms)| {
        matches!(
            *label,
            "alcohol" | "phenol" | "ketone" | "aldehyde" | "ether"
        ) && atoms
            .iter()
            .any(|&a| side.contains(&a) && is_element(mol, a, "O"))
    });
    let cyclic = matches("[R]", mol)?
        .iter()
        .flatten()
        .any(|a| side.contains(a));
    let unsaturated = side.iter().any(|&a| {
        is_element(mol, a, "C")
            && neighbours(mol, a).any(|(n, order)| {
                matches!(order, BondOrder::Double | BondOrder::Triple) && is_element(mol, n, "C")
            })
    });
    Ok(if other_function {
        "2918"
    } else if acids.iter().filter(|a| side.contains(a)).count() > 1 {
        "2917"
    } else if cyclic || unsaturated {
        "2916"
    } else {
        "2915"
    })
}

/// Every recognised group, or `None` when a heteroatom is left unexplained.
fn groups_of(mol: &Molecule, hetero: &BTreeSet<usize>) -> Result<Option<Found>, Error> {
    let mut found = Found::new();
    let mut explained = BTreeSet::new();
    for &(label, heading, smarts) in GROUPS {
        for atoms in matches(smarts, mol)? {
            explained.extend(atoms.iter().copied());
            found.push((label, heading, atoms));
        }
    }
    Ok(hetero
        .iter()
        .all(|a| explained.contains(a))
        .then_some(found))
}

/// The headings the groups point to; never empty.
fn headings_of(mol: &Molecule, found: &Found, ring: bool) -> Result<BTreeSet<&'static str>, Error> {
    let oxygen_functions = found
        .iter()
        .any(|f| matches!(f.0, "alcohol" | "phenol" | "ketone" | "aldehyde" | "ether"));
    let acids: Vec<usize> = found
        .iter()
        .filter(|f| f.1 == "acid")
        .filter_map(|f| carbonyl(mol, &f.2))
        .collect();
    let has = |label: &str| found.iter().any(|f| f.0 == label);

    let mut headings = BTreeSet::new();
    for &(label, heading, _) in found {
        let heading = match heading {
            "acid" => continue,
            "alcohol" if ring => "2906",
            "alcohol" => "2905",
            // Amines that also carry an oxygen function.
            _ if label == "amine" && (oxygen_functions || !acids.is_empty()) => "2922",
            h => h,
        };
        headings.insert(heading);
    }
    // An ester is named after its acid (note 5), so only the acid's side counts.
    for &start in &acids {
        headings.insert(acid_heading(mol, start, &acids, found)?);
    }
    if has("amine") && (oxygen_functions || !acids.is_empty()) {
        headings.insert("2922");
    }
    if headings.is_empty() {
        // Hydrocarbons.
        headings.insert(if ring { "2902" } else { "2901" });
    }
    Ok(headings)
}

pub(crate) fn read(smiles: &str) -> Result<Reading, Error> {
    let mol = chematic_smiles::parse(smiles).map_err(|e| Error(format!("invalid SMILES: {e}")))?;
    if smiles.contains('.') {
        return Ok(outside("a salt, adduct or mixture of structures"));
    }
    let mut carbons = 0;
    let mut hetero = BTreeSet::new();
    for (index, atom) in mol.atoms() {
        if atom.charge != 0 && !smiles.contains("[N+](=O)[O-]") {
            return Ok(outside("a charged species"));
        }
        match atom.element.symbol() {
            "C" => carbons += 1,
            "H" => {}
            "O" | "N" | "S" | "F" | "Cl" | "Br" | "I" => {
                hetero.insert(index.0 as usize);
            }
            _ => return Ok(outside("an element these rules do not read")),
        }
    }
    if carbons == 0 {
        return Ok(outside("no carbon: see chapter 28"));
    }
    let ring = !matches("[R]", &mol)?.is_empty();
    let Some(found) = groups_of(&mol, &hetero)? else {
        return Ok(outside("a group these rules do not recognise"));
    };
    // Anhydrides, peroxides, imides, carbonates and similar need their own notes.
    for smarts in [
        "O=C[OX2]C=O",
        "[OX2][OX2]",
        "O=C[NX3]C=O",
        "[OX2]C(=O)[OX2]",
    ] {
        if !matches(smarts, &mol)?.is_empty() {
            return Ok(outside("anhydride, peroxide, imide or carbonate"));
        }
    }
    let headings = headings_of(&mol, &found, ring)?;
    // Chapter 29 note 3: the last heading in numerical order.
    let heading = headings.iter().next_back().copied();
    let mut groups: Vec<_> = found.iter().map(|f| f.0).collect();
    groups.sort_unstable();
    groups.dedup();
    if mol.bonds().any(|(_, b)| b.order == BondOrder::Zero) {
        return Ok(outside("a coordination compound"));
    }
    Ok(Reading {
        heading,
        groups,
        reason: None,
    })
}
