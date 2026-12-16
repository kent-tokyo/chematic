//! Ring sets (SSSR) for Lean's cycle-basis certificate check.
//!
//! One line per molecule and ring algorithm:
//! `id n | u v u v ... | ring atoms , ring atoms , ...`
//! where the bonds are the ring-eligible bonds (the graph the SSSR code
//! works on), renumbered `0 … m-1`.
use std::io::{self, Write};

use chematic_core::{Atom, BondOrder, Element, Molecule, molecule::MoleculeBuilder};
use chematic_perception::{find_sssr, sssr::find_sssr_horton_reference};

use super::{Rng, random_simple_edges};

/// The bond orders `chematic-perception`'s SSSR treats as ring bonds.
fn ring_eligible(order: BondOrder) -> bool {
    matches!(
        order,
        BondOrder::Single
            | BondOrder::Double
            | BondOrder::Triple
            | BondOrder::Quadruple
            | BondOrder::Aromatic
            | BondOrder::Up
            | BondOrder::Down
    )
}

fn emit(
    out: &mut impl Write,
    id: &str,
    n: usize,
    bonds: &[(usize, usize)],
    rings: &[Vec<usize>],
) -> io::Result<()> {
    write!(out, "{id} {n} |")?;
    for (u, v) in bonds {
        write!(out, " {u} {v}")?;
    }
    write!(out, " |")?;
    for (i, ring) in rings.iter().enumerate() {
        if i > 0 {
            write!(out, " ,")?;
        }
        for a in ring {
            write!(out, " {a}")?;
        }
    }
    writeln!(out)
}

fn emit_case(out: &mut impl Write, id: &str, mol: &Molecule) -> io::Result<()> {
    let n = mol.atom_count();
    let bonds: Vec<(usize, usize)> = mol
        .bonds()
        .filter(|(_, b)| ring_eligible(b.order))
        .map(|(_, b)| (b.atom1.0 as usize, b.atom2.0 as usize))
        .collect();
    let atoms = |r: &[chematic_core::AtomIdx]| r.iter().map(|a| a.0 as usize).collect();
    let sssr: Vec<Vec<usize>> = find_sssr(mol).rings().iter().map(|r| atoms(r)).collect();
    emit(out, &format!("{id}/sssr"), n, &bonds, &sssr)?;
    let horton: Vec<Vec<usize>> = find_sssr_horton_reference(mol)
        .rings()
        .iter()
        .map(|r| atoms(r))
        .collect();
    emit(out, &format!("{id}/horton"), n, &bonds, &horton)
    // `rdkit_sssr` is left out on purpose: it ports RDKit 2026.03's
    // Figueras search, which can return fewer rings than the cycle rank on
    // dense cages (e.g. `CC1C23CC14C2C34`: 3 rings, rank 4), as RDKit
    // 2026.03 itself does.
}

/// Fused, spiro, bridged and cage systems, several components, and
/// non-ring-eligible bonds that must not count.
const FIXTURES: [(&str, &str); 16] = [
    ("chain", "CCCCC"),
    ("single-ring", "C1CCCCC1"),
    ("fused", "C1CCC2CCCCC2C1"),
    ("spiro", "C1CCC2(CC1)CCCC2"),
    ("bridged", "C1CC2CCC1C2"),
    ("norbornane", "C1CC2CC1C2"),
    ("adamantane", "C1C2CC3CC1CC(C2)C3"),
    ("cubane", "C12C3C4C1C5C2C3C45"),
    ("rings-joined-by-bond", "C1CCCCC1C1CCCCC1"),
    ("two-components", "C1CC1.C1CCC1"),
    ("aromatic-fused", "c1ccc2ccccc2c1CC"),
    ("pyrene", "c1cc2ccc3cccc4ccc(c1)c2c34"),
    ("ring-through-zero-order-bond", "C1CC~1"),
    ("dative-in-ring", "C1CC[N+]1->[Cu]"),
    ("macrocycle", "C1CCCCCCCCCCCCCCCCCCC1"),
    ("k4", "C12C3C1C23"),
];

fn random_graph(rng: &mut Rng) -> Molecule {
    let elements = [Element::C, Element::C, Element::N, Element::O];
    let n = 1 + rng.below(12) as usize;
    let mut builder = MoleculeBuilder::new();
    let atoms: Vec<_> = (0..n)
        .map(|_| {
            builder.add_atom(Atom::new(
                elements[rng.below(elements.len() as u64) as usize],
            ))
        })
        .collect();
    // From trees to dense graphs (many dependent cycles).
    let p = 8 + rng.below(60);
    for (x, y) in random_simple_edges(rng, n, p) {
        let order = if rng.chance(1, 8) {
            BondOrder::Zero
        } else {
            BondOrder::Single
        };
        builder.add_bond(atoms[x], atoms[y], order).unwrap();
    }
    builder.build()
}

pub(super) fn run(out: &mut impl Write, seed: u64, count: usize) -> io::Result<()> {
    for (id, smiles) in FIXTURES {
        let Ok(mol) = chematic_smiles::parse(smiles) else {
            continue;
        };
        emit_case(out, &format!("fixed-{id}"), &mol)?;
    }
    let mut rng = Rng(seed);
    for i in 0..count {
        emit_case(out, &format!("cycle-{seed}-{i}"), &random_graph(&mut rng))?;
    }
    Ok(())
}

/// Real molecules up to `limit` atoms.
pub(super) fn run_smiles(
    out: &mut impl Write,
    limit: usize,
    mols: &[(String, Molecule)],
) -> io::Result<()> {
    for (id, mol) in mols {
        if mol.atom_count() <= limit {
            emit_case(out, id, mol)?;
        }
    }
    Ok(())
}
