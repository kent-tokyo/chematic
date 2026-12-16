//! Canonical SMILES of renumbered molecules, for Lean's isomorphism
//! certificates (`graph-check canon`).
//!
//! One line per variant: `id variant | smiles | G labels | G bonds |
//! P labels | P bonds | order`, where `P` is the graph parsed back from the
//! canonical string and `order[k]` the atom of `G` written `k`-th.
//! Stage 1 covers molecules without stereo (no tetrahedral or other atom
//! chirality, no `/` `\` bond directions).
use std::io::{self, Write};

use chematic_core::{
    Atom, BondOrder, Chirality, Element, Molecule,
    molecule::{AtomIdx, MoleculeBuilder},
};
use chematic_smiles::canonical_smiles_with_atom_order;

use super::{Rng, random_simple_edges};

fn has_stereo(mol: &Molecule) -> bool {
    mol.atoms().any(|(_, a)| a.chirality != Chirality::None)
        || mol.bonds().any(|(bidx, b)| {
            matches!(b.order, BondOrder::Up | BondOrder::Down) || mol.bond_direction(bidx).is_some()
        })
}

/// Atom label: element, charge, total hydrogens, isotope, aromatic flag.
fn atom_label(mol: &Molecule, i: usize) -> u64 {
    let idx = AtomIdx(i as u32);
    let a = mol.atom(idx);
    let z = u64::from(a.element.atomic_number());
    let charge = (i64::from(a.charge) + 16) as u64;
    let h = u64::from(mol.implicit_hydrogen_count(idx));
    let iso = u64::from(a.isotope.unwrap_or(0));
    let arom = u64::from(a.aromatic);
    (((iso * 2 + arom) * 64 + h) * 64 + charge) * 256 + z
}

fn bond_label(order: BondOrder) -> u64 {
    match order {
        BondOrder::Zero => 0,
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
        BondOrder::Aromatic => 5,
        // Directed (`a->b`): Lean keeps labels >= 100 in their written direction.
        BondOrder::Dative => 100,
        other => 10 + other as u64,
    }
}

fn write_graph(out: &mut impl Write, mol: &Molecule) -> io::Result<()> {
    for i in 0..mol.atom_count() {
        write!(out, " {}", atom_label(mol, i))?;
    }
    write!(out, " |")?;
    for (_, b) in mol.bonds() {
        write!(out, " {} {} {}", b.atom1.0, b.atom2.0, bond_label(b.order))?;
    }
    write!(out, " |")
}

/// `mol` with atoms in a random order and bonds in a random order and
/// orientation (a fresh molecule: no SMILES provenance is kept).
fn shuffled(rng: &mut Rng, mol: &Molecule) -> Molecule {
    let n = mol.atom_count();
    let mut perm: Vec<usize> = (0..n).collect();
    rng.shuffle(&mut perm);
    let mut pos = vec![0usize; n];
    for (new, &old) in perm.iter().enumerate() {
        pos[old] = new;
    }
    let mut b = MoleculeBuilder::new();
    let atoms: Vec<AtomIdx> = perm
        .iter()
        .map(|&old| b.add_atom(mol.atom(AtomIdx(old as u32)).clone()))
        .collect();
    let mut bonds: Vec<(usize, usize, BondOrder)> = mol
        .bonds()
        .map(|(_, bd)| {
            let (x, y) = (pos[bd.atom1.0 as usize], pos[bd.atom2.0 as usize]);
            if bd.order == BondOrder::Dative || rng.chance(1, 2) {
                (x, y, bd.order)
            } else {
                (y, x, bd.order)
            }
        })
        .collect();
    rng.shuffle(&mut bonds);
    for (x, y, order) in bonds {
        b.add_bond(atoms[x], atoms[y], order)
            .expect("bond of a valid molecule");
    }
    b.build()
}

fn emit_variant(out: &mut impl Write, id: &str, variant: usize, mol: &Molecule) -> io::Result<()> {
    let (smiles, order) = canonical_smiles_with_atom_order(mol);
    write!(out, "{id} {variant} | {smiles} |")?;
    write_graph(out, mol)?;
    match chematic_smiles::parse(&smiles) {
        Ok(parsed) => write_graph(out, &parsed)?,
        Err(_) => write!(out, " PARSE_FAILED | |")?,
    }
    for a in order {
        write!(out, " {}", a.0)?;
    }
    writeln!(out)
}

fn emit_case(
    out: &mut impl Write,
    rng: &mut Rng,
    id: &str,
    mol: &Molecule,
    variants: usize,
) -> io::Result<()> {
    emit_variant(out, id, 0, mol)?;
    for v in 1..=variants {
        emit_variant(out, id, v, &shuffled(rng, mol))?;
    }
    Ok(())
}

/// Highly symmetric and tie-heavy fixtures (canonical ranking must break
/// ties consistently).
const FIXTURES: [(&str, &str); 14] = [
    ("benzene", "c1ccccc1"),
    ("naphthalene", "c1ccc2ccccc2c1"),
    ("cubane", "C12C3C4C1C5C2C3C45"),
    ("adamantane", "C1C2CC3CC1CC(C2)C3"),
    ("decalin", "C1CCC2CCCCC2C1"),
    ("spiro", "C1CCC2(CC1)CCCC2"),
    ("neopentane", "CC(C)(C)C"),
    ("two-rings-two-components", "C1CC1.C1CC1"),
    ("charged-components", "[Na+].[Cl-]"),
    ("isotopes", "[13CH3]C[13CH3]"),
    ("pyridinium", "c1cc[nH+]cc1"),
    ("prism", "C12C3C1C4C2C34"),
    ("k33-like", "C1CC2CCC1CC2"),
    ("macrocycle", "C1CCCCCCCCCCCCCCCCCC1"),
];

fn random_molecule(rng: &mut Rng) -> Molecule {
    let elements = [
        Element::C,
        Element::C,
        Element::C,
        Element::N,
        Element::O,
        Element::S,
    ];
    let n = 1 + rng.below(9) as usize;
    let mut b = MoleculeBuilder::new();
    let atoms: Vec<AtomIdx> = (0..n)
        .map(|_| {
            let mut a = Atom::new(elements[rng.below(elements.len() as u64) as usize]);
            if rng.chance(1, 12) {
                a.charge = if rng.chance(1, 2) { 1 } else { -1 };
            }
            b.add_atom(a)
        })
        .collect();
    let p = 15 + rng.below(40);
    for (x, y) in random_simple_edges(rng, n, p) {
        let order = if rng.chance(1, 6) {
            BondOrder::Double
        } else {
            BondOrder::Single
        };
        b.add_bond(atoms[x], atoms[y], order).unwrap();
    }
    b.build()
}

pub(super) fn run(out: &mut impl Write, seed: u64, count: usize) -> io::Result<()> {
    let mut rng = Rng(seed);
    for (id, smiles) in FIXTURES {
        let mol = chematic_smiles::parse(smiles).expect("valid fixture SMILES");
        emit_case(out, &mut rng, &format!("fixed-{id}"), &mol, 8)?;
    }
    for i in 0..count {
        let mol = random_molecule(&mut rng);
        // Valence-breaking graphs have no SMILES that parses back.
        if !chematic_core::validate_valence(&mol).is_empty() {
            continue;
        }
        emit_case(out, &mut rng, &format!("canon-{seed}-{i}"), &mol, 3)?;
    }
    Ok(())
}

/// Real molecules up to `limit` atoms, without stereo.
pub(super) fn run_smiles(
    out: &mut impl Write,
    limit: usize,
    mols: &[(String, Molecule)],
) -> io::Result<()> {
    let mut rng = Rng(17);
    for (id, mol) in mols {
        if mol.atom_count() <= limit && !has_stereo(mol) {
            emit_case(out, &mut rng, id, mol, 3)?;
        }
    }
    Ok(())
}
