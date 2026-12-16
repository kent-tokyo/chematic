//! Exports `kekulize` inputs and results for the Lean differential checker.
//!
//! ```text
//! kekule-diff-harness random <seed> <count>   # random graphs, arbitrary must-sets
//! kekule-diff-harness smiles <file>...        # real molecules, real chemistry rules
//! kekule-diff-harness roundtrip-random <seed> <count> # aromatize -> kekulize round trip
//! kekule-diff-harness roundtrip <file>...     # the same on real molecules
//! ```
//!
//! Output format is documented in `../lean/Main.lean`.

use std::io::{BufWriter, Write};

use chematic_core::{
    Atom, BondOrder, Element, Molecule, atom_must_be_matched, kekulize, kekulize_with,
    molecule::{AtomIdx, MoleculeBuilder},
};

/// Small deterministic PRNG (SplitMix64) so runs are reproducible without deps.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    fn chance(&mut self, num: u64, den: u64) -> bool {
        self.below(den) < num
    }
}

/// Random edge set over `n` atoms: either G(n, p) or a fused-ring system
/// (rings sharing an edge, plus occasional chords), which is where odd cycles
/// and blossoms show up.
fn random_edges(rng: &mut Rng) -> (usize, Vec<(usize, usize)>) {
    let mut edges: Vec<(usize, usize)> = Vec::new();
    let add = |edges: &mut Vec<(usize, usize)>, a: usize, b: usize| {
        if a != b && !edges.iter().any(|&(x, y)| (x, y) == (a, b) || (x, y) == (b, a)) {
            edges.push((a, b));
        }
    };
    if rng.chance(1, 3) {
        let n = 2 + rng.below(13) as usize;
        let p = 15 + rng.below(40);
        for a in 0..n {
            for b in a + 1..n {
                if rng.below(100) < p {
                    add(&mut edges, a, b);
                }
            }
        }
        return (n, edges);
    }
    // Fused rings.
    let first = 3 + rng.below(6) as usize;
    let mut n = first;
    for i in 0..first {
        add(&mut edges, i, (i + 1) % first);
    }
    for _ in 0..rng.below(4) {
        // Fuse a new ring of size k onto a random existing edge (a, b).
        let (a, b) = edges[rng.below(edges.len() as u64) as usize];
        let k = 3 + rng.below(6) as usize;
        let mut prev = a;
        for _ in 0..k - 2 {
            add(&mut edges, prev, n);
            prev = n;
            n += 1;
        }
        add(&mut edges, prev, b);
    }
    for _ in 0..rng.below(3) {
        if rng.chance(1, 3) {
            let a = rng.below(n as u64) as usize;
            let b = rng.below(n as u64) as usize;
            add(&mut edges, a, b);
        }
    }
    (n, edges)
}

fn emit_case(
    out: &mut impl Write,
    id: &str,
    mol: &Molecule,
    must: &[bool],
    excl: &[u32],
    result: Result<chematic_core::KekuleResult, chematic_core::KekuleError>,
) -> std::io::Result<()> {
    let aromatic: Vec<_> = mol
        .bonds()
        .filter(|(_, b)| b.order == BondOrder::Aromatic)
        .collect();
    writeln!(out, "c {id}")?;
    write!(out, "e")?;
    for (_, b) in &aromatic {
        write!(out, " {} {}", b.atom1.0, b.atom2.0)?;
    }
    writeln!(out)?;
    write!(out, "m")?;
    for (i, _) in must.iter().enumerate().filter(|(_, m)| **m) {
        write!(out, " {i}")?;
    }
    writeln!(out)?;
    write!(out, "x")?;
    for x in excl {
        write!(out, " {x}")?;
    }
    writeln!(out)?;
    match result {
        Ok(map) => {
            write!(out, "r ok")?;
            for (k, (bidx, _)) in aromatic.iter().enumerate() {
                if map.get(bidx) == Some(&BondOrder::Double) {
                    write!(out, " {k}")?;
                }
            }
            writeln!(out)?;
        }
        Err(_) => writeln!(out, "r err")?,
    }
    writeln!(out, "end")
}

fn aromatic_atoms(mol: &Molecule) -> Vec<bool> {
    let mut on = vec![false; mol.atom_count()];
    for (_, b) in mol.bonds() {
        if b.order == BondOrder::Aromatic {
            on[b.atom1.0 as usize] = true;
            on[b.atom2.0 as usize] = true;
        }
    }
    on
}

fn random_mode(seed: u64, count: usize, out: &mut impl Write) -> std::io::Result<()> {
    let mut rng = Rng(seed);
    for case in 0..count {
        let (n, edges) = random_edges(&mut rng);
        let mut b = MoleculeBuilder::new();
        let atoms: Vec<AtomIdx> = (0..n).map(|_| b.add_atom(Atom::aromatic(Element::C))).collect();
        for &(x, y) in &edges {
            b.add_bond(atoms[x], atoms[y], BondOrder::Aromatic).unwrap();
        }
        let mol = b.build();
        // All-carbon graphs keep the N/P exclusion heuristics out of play, so
        // the matcher itself is tested against an arbitrary must-set.
        let must_p = 60 + rng.below(41);
        let on = aromatic_atoms(&mol);
        let must: Vec<bool> = (0..n).map(|i| on[i] && rng.below(100) < must_p).collect();
        let result = kekulize_with(&mol, |a| must[a.0 as usize]);
        emit_case(out, &format!("random-{seed}-{case}"), &mol, &must, &[], result)?;
    }
    Ok(())
}

fn smiles_mode(files: &[String], out: &mut impl Write) -> std::io::Result<()> {
    for file in files {
        let bytes = std::fs::read(file)?;
        let text = String::from_utf8_lossy(&bytes);
        for (line_no, line) in text.lines().enumerate() {
            let Some(smi) = line.split_whitespace().next() else { continue };
            let Ok(mut mol) = chematic_smiles::parse(smi) else { continue };
            let mut on = aromatic_atoms(&mol);
            if !on.iter().any(|&a| a) {
                // Kekulé input: perceive aromaticity first, so the
                // aromatize -> kekulize round trip is exercised too.
                chematic_perception::aromatize(&mut mol);
                on = aromatic_atoms(&mol);
                if !on.iter().any(|&a| a) {
                    continue;
                }
            }
            let must: Vec<bool> = (0..mol.atom_count())
                .map(|i| on[i] && atom_must_be_matched(&mol, AtomIdx(i as u32)))
                .collect();
            // Superset of the atoms `kekulize`'s ring-fusion / bridgehead
            // fallbacks may drop from the must-set: N or P with >= 3 aromatic bonds.
            let excl: Vec<u32> = (0..mol.atom_count())
                .filter(|&i| {
                    let idx = AtomIdx(i as u32);
                    must[i]
                        && matches!(mol.atom(idx).element.atomic_number(), 7 | 15)
                        && mol
                            .neighbors(idx)
                            .filter(|&(_, bd)| mol.bond(bd).order == BondOrder::Aromatic)
                            .count()
                            >= 3
                })
                .map(|i| i as u32)
                .collect();
            let result = kekulize(&mol);
            let name = std::path::Path::new(file)
                .file_name()
                .map(|s| s.to_string_lossy().into_owned())
                .unwrap_or_default();
            emit_case(out, &format!("{name}:{}", line_no + 1), &mol, &must, &excl, result)?;
        }
    }
    Ok(())
}

/// Integer code of a bond order for the round-trip check: the valence
/// contribution for single, double, triple and quadruple bonds; other orders
/// get codes of their own so that a change is still seen.
fn order_code(order: BondOrder) -> u8 {
    match order {
        BondOrder::Zero => 0,
        BondOrder::Single | BondOrder::Up | BondOrder::Down => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
        BondOrder::Aromatic => 9,
        BondOrder::Dative => 5,
        _ => 6,
    }
}

/// One `kekule-check roundtrip` line: `before` (Kekulé form) is aromatized
/// and kekulized again. Molecules with no aromatic bond after perception are
/// skipped.
fn emit_roundtrip(out: &mut impl Write, id: &str, before: &Molecule) -> std::io::Result<()> {
    let mut mid = before.clone();
    chematic_perception::aromatize(&mut mid);
    if !mid.bonds().any(|(_, b)| b.order == BondOrder::Aromatic) {
        return Ok(());
    }
    let mut after = mid.clone();
    if chematic_perception::kekulize_inplace(&mut after).is_err() {
        // An input that already breaks the valence rules (e.g. a carbon
        // with five bonds) is outside the model; report it, don't fail on it.
        let tag = if chematic_core::validate_valence(before).is_empty() {
            "ERR"
        } else {
            "ERR_INVALID_VALENCE"
        };
        return writeln!(out, "{id} | {tag}");
    }
    let same_graph = |m: &Molecule| {
        m.atom_count() == before.atom_count()
            && m.bond_count() == before.bond_count()
            && m.bonds().zip(before.bonds()).all(|((_, x), (_, y))| {
                (x.atom1, x.atom2) == (y.atom1, y.atom2)
            })
    };
    if !same_graph(&mid) || !same_graph(&after) {
        return writeln!(out, "{id} | BAD (bond list changed)");
    }
    let n = before.atom_count();
    write!(out, "{id} |")?;
    for m in [before, &after] {
        for i in 0..n {
            write!(out, " {}", m.implicit_hydrogen_count(AtomIdx(i as u32)))?;
        }
        write!(out, " |")?;
    }
    for m in [before, &after] {
        for i in 0..n {
            write!(out, " {}", m.atom(AtomIdx(i as u32)).charge)?;
        }
        write!(out, " |")?;
    }
    for (((_, b), (_, a)), (_, c)) in before.bonds().zip(mid.bonds()).zip(after.bonds()) {
        write!(
            out,
            " {} {} {} {} {}",
            b.atom1.0,
            b.atom2.0,
            order_code(b.order),
            u8::from(a.order == BondOrder::Aromatic),
            order_code(c.order)
        )?;
    }
    writeln!(out)
}

/// Random fused all-carbon systems, kekulized, as Kekulé-form inputs.
fn roundtrip_random(seed: u64, count: usize, out: &mut impl Write) -> std::io::Result<()> {
    let mut rng = Rng(seed);
    for case in 0..count {
        let (n, edges) = random_edges(&mut rng);
        let mut b = MoleculeBuilder::new();
        let atoms: Vec<AtomIdx> = (0..n).map(|_| b.add_atom(Atom::aromatic(Element::C))).collect();
        for &(x, y) in &edges {
            b.add_bond(atoms[x], atoms[y], BondOrder::Aromatic).unwrap();
        }
        let mut mol = b.build();
        if chematic_perception::kekulize_inplace(&mut mol).is_err() {
            continue;
        }
        emit_roundtrip(out, &format!("roundtrip-{seed}-{case}"), &mol)?;
    }
    Ok(())
}

/// Real molecules: Kekulé-form input as written, aromatic input kekulized
/// first (inputs that cannot be kekulized are skipped; `smiles` covers them).
fn roundtrip_smiles(files: &[String], out: &mut impl Write) -> std::io::Result<()> {
    for file in files {
        let bytes = std::fs::read(file)?;
        let text = String::from_utf8_lossy(&bytes);
        let name = std::path::Path::new(file)
            .file_name()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_default();
        for (line_no, line) in text.lines().enumerate() {
            let Some(smi) = line.split_whitespace().next() else { continue };
            let Ok(mut mol) = chematic_smiles::parse(smi) else { continue };
            if mol.bonds().any(|(_, b)| b.order == BondOrder::Aromatic)
                && chematic_perception::kekulize_inplace(&mut mol).is_err()
            {
                continue;
            }
            emit_roundtrip(out, &format!("{name}:{}", line_no + 1), &mol)?;
        }
    }
    Ok(())
}

fn main() -> std::io::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let mut out = BufWriter::new(std::io::stdout().lock());
    match args.get(1).map(String::as_str) {
        Some("random") => {
            let seed = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(1);
            let count = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(10_000);
            random_mode(seed, count, &mut out)
        }
        Some("smiles") => smiles_mode(&args[2..], &mut out),
        Some("roundtrip-random") => {
            let seed = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(1);
            let count = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(10_000);
            roundtrip_random(seed, count, &mut out)
        }
        Some("roundtrip") => roundtrip_smiles(&args[2..], &mut out),
        _ => {
            eprintln!(
                "usage: kekule-diff-harness (random|roundtrip-random) <seed> <count> | (smiles|roundtrip) <file>..."
            );
            std::process::exit(2)
        }
    }
}
