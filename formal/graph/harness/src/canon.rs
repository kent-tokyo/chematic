//! Canonical SMILES of renumbered molecules, for Lean's isomorphism
//! certificates (`graph-check canon`).
//!
//! One line per variant: `id variant | smiles | G labels | G bonds |
//! P labels | P bonds | order`, where `P` is the graph parsed back from the
//! canonical string and `order[k]` the atom of `G` written `k`-th.
//! Two trailing fields give the tetrahedral centers of `G` and `P` as
//! `atom tag l1 l2 l3 l4 ,` (`tag` 1 for `@@`; an implicit hydrogen is the
//! center atom itself). Molecules with `/` `\\` bond directions, allene or
//! non-tetrahedral stereo, or a center whose frame does not name four
//! ligands are skipped.
use std::io::{self, Write};

use chematic_core::{
    Atom, BondOrder, Chirality, Element, Molecule, STEREO_H_SENTINEL,
    molecule::{AtomIdx, MoleculeBuilder},
};
use chematic_smiles::canonical_smiles_with_atom_order;

use super::{Rng, random_simple_edges};

/// Tetrahedral centers `(atom, frame, tag)` as the chirality tags mean them,
/// or `None` for stereo outside the model.
fn centers(mol: &Molecule) -> Option<Vec<(u32, [u32; 4], bool)>> {
    if mol.bonds().any(|(bidx, b)| {
        matches!(b.order, BondOrder::Up | BondOrder::Down) || mol.bond_direction(bidx).is_some()
    }) {
        return None;
    }
    let mut out = Vec::new();
    for (idx, atom) in mol.atoms() {
        let clockwise = match atom.chirality {
            Chirality::None => continue,
            Chirality::Clockwise => true,
            Chirality::CounterClockwise => false,
            _ => return None,
        };
        if mol.is_allene_stereo(idx) {
            return None;
        }
        let frame = mol.stereo_neighbor_order(idx)?;
        let frame: Vec<u32> = frame
            .iter()
            .map(|&x| if x == STEREO_H_SENTINEL { idx.0 } else { x })
            .collect();
        let frame: [u32; 4] = frame.try_into().ok()?;
        // The SMILES reader's trivalent-N convention for a center with one
        // ring closure is stored flipped (see `Molecule`'s provenance notes).
        let flip = mol.has_smiles_trivalent_nitrogen_parity(idx)
            && mol.smiles_ring_closure_count(idx) == 1;
        out.push((idx.0, frame, clockwise != flip));
    }
    Some(out)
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

fn write_centers(
    out: &mut impl Write,
    centers: &Option<Vec<(u32, [u32; 4], bool)>>,
) -> io::Result<()> {
    match centers {
        Some(cs) => {
            for (atom, frame, tag) in cs {
                write!(out, " {atom} {}", u8::from(*tag))?;
                for x in frame {
                    write!(out, " {x}")?;
                }
                write!(out, " ,")?;
            }
            Ok(())
        }
        None => write!(out, " UNSUPPORTED"),
    }
}

fn emit_variant(out: &mut impl Write, id: &str, variant: usize, mol: &Molecule) -> io::Result<()> {
    let (smiles, order) = canonical_smiles_with_atom_order(mol);
    write!(out, "{id} {variant} | {smiles} |")?;
    write_graph(out, mol)?;
    let parsed = chematic_smiles::parse(&smiles).ok();
    match &parsed {
        Some(p) => write_graph(out, p)?,
        None => write!(out, " PARSE_FAILED | |")?,
    }
    for a in order {
        write!(out, " {}", a.0)?;
    }
    write!(out, " |")?;
    write_centers(out, &centers(mol))?;
    write!(out, " |")?;
    write_centers(out, &parsed.as_ref().and_then(centers))?;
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
    let stereo = mol.atoms().any(|(_, a)| a.chirality != Chirality::None);
    for v in 1..=variants {
        // Stereo molecules are renumbered with `renumber_atoms`, which
        // remaps the stereo frames; plain ones are rebuilt with shuffled bonds.
        let variant = if stereo {
            let mut perm: Vec<AtomIdx> = (0..mol.atom_count() as u32).map(AtomIdx).collect();
            rng.shuffle(&mut perm);
            mol.renumber_atoms(&perm).expect("a permutation renumbers")
        } else {
            shuffled(rng, mol)
        };
        emit_variant(out, id, v, &variant)?;
    }
    Ok(())
}

/// Highly symmetric and tie-heavy fixtures (canonical ranking must break
/// ties consistently).
const FIXTURES: [(&str, &str); 20] = [
    ("alanine", "N[C@@H](C)C(=O)O"),
    ("implicit-h-first", "[C@H](F)(Cl)Br"),
    ("ring-cis", "C[C@H]1CC[C@@H](C)CC1"),
    ("ring-trans", "C[C@H]1CC[C@H](C)CC1"),
    ("ring-closure-center", "[C@@]12(C)CCC1CC2"),
    ("two-centers", "O[C@@H](C)[C@H](O)C"),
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

/// Real molecules up to `limit` atoms, without stereo outside the model.
pub(super) fn run_smiles(
    out: &mut impl Write,
    limit: usize,
    mols: &[(String, Molecule)],
) -> io::Result<()> {
    let mut rng = Rng(17);
    for (id, mol) in mols {
        if mol.atom_count() <= limit && centers(mol).is_some() {
            emit_case(out, &mut rng, id, mol, 3)?;
        }
    }
    Ok(())
}
