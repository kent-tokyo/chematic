//! Exports graph-edit and MCS results for the Lean differential checker.
//!
//! ```text
//! graph-diff-harness edit-random <seed> <count>   # random graphs + side tables
//! graph-diff-harness edit-smiles <file>...        # real molecules (+ random side tables)
//! graph-diff-harness mcs-random <seed> <count>    # random labelled graph pairs
//! graph-diff-harness mcs-exact <seed> <count>     # fixed and random small graph pairs
//! graph-diff-harness mcs-smiles <limit> <file>... # molecule vs itself / planted subgraph
//! graph-diff-harness mcs-pairs <limit> <file>...  # consecutive molecules as pairs
//! graph-diff-harness screen <seed> <count>        # atom-only SMARTS screens
//! graph-diff-harness screen-bonds <seed> <count>  # bond / two-bond-path screen bits
//! graph-diff-harness screen-bonds-smiles <file>... # the same on real molecules
//! graph-diff-harness atom-screen <seed> <count>   # atom-label screen bits + accepted atoms
//! graph-diff-harness atom-screen-smiles <file>... # the same on real molecules
//! graph-diff-harness smarts-match <seed> <count>  # bonded SMARTS, <= 4 query / 6 target atoms
//! graph-diff-harness ring-atoms <seed> <count>    # [R] / [!R] per atom
//! graph-diff-harness ring-atoms-smiles <limit> <file>... # the same on real molecules
//! graph-diff-harness canon <seed> <count>         # canonical SMILES of renumberings
//! graph-diff-harness canon-smiles <limit> <file>... # the same on real molecules
//! graph-diff-harness orbit <seed> <count>         # pruned canonical search against every leaf
//! graph-diff-harness orbit-smiles <limit> <file>... # the same on real molecules
//! graph-diff-harness cycle-basis <seed> <count>   # SSSR ring sets (cycle basis check)
//! graph-diff-harness cycle-basis-smiles <limit> <file>... # the same on real molecules
//! ```
//!
//! Output formats are documented in `../lean/Main.lean`.

mod atom_screen;
mod canon;
mod cycle_basis;
mod ring_atoms;
mod screen;
mod screen_bonds;
mod smarts_match;

use std::borrow::Cow;
use std::io::{BufWriter, Write};

use chematic_core::{
    Atom, BondIdx, BondOrder, Element, GenericLabel, Molecule, STEREO_H_SENTINEL, StereoGroup,
    StereoGroupKind,
    molecule::{AtomIdx, MoleculeBuilder},
};
use chematic_perception::with_perceived_aromaticity;
use chematic_smarts::{
    AtomPrimitive, AtomQuery, BondPrimitive, BondQuery, McsAtomComparison, McsBondComparison,
    McsConfig, McsObjective, McsOutcome, McsRdkitOptions, QueryMolecule, find_matches_with_config,
    find_mcs_order_exact_checked, find_mcs_with_options_checked, match_vf2::MatchConfig,
    mcs_query_to_smarts, parse_smarts,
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
        if n == 0 { 0 } else { self.next() % n }
    }
    fn chance(&mut self, num: u64, den: u64) -> bool {
        self.below(den) < num
    }
    fn shuffle<T>(&mut self, v: &mut [T]) {
        for i in (1..v.len()).rev() {
            let j = self.below(i as u64 + 1) as usize;
            v.swap(i, j);
        }
    }
}

fn random_simple_edges(rng: &mut Rng, n: usize, p: u64) -> Vec<(usize, usize)> {
    let mut edges = Vec::new();
    for a in 0..n {
        for b in a + 1..n {
            if rng.below(100) < p {
                edges.push(if rng.chance(1, 2) { (a, b) } else { (b, a) });
            }
        }
    }
    rng.shuffle(&mut edges);
    edges
}

fn read_smiles(files: &[String]) -> Vec<(String, Molecule)> {
    let mut out = Vec::new();
    for file in files {
        let Ok(bytes) = std::fs::read(file) else {
            continue;
        };
        let text = String::from_utf8_lossy(&bytes);
        let name = std::path::Path::new(file)
            .file_name()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_default();
        for (line_no, line) in text.lines().enumerate() {
            let Some(smi) = line.split_whitespace().next() else {
                continue;
            };
            if let Ok(mol) = chematic_smiles::parse(smi) {
                out.push((format!("{name}:{}", line_no + 1), mol));
            }
        }
    }
    out
}

// ---------------------------------------------------------------------------
// edit
// ---------------------------------------------------------------------------

fn atom_payload(mol: &Molecule, idx: AtomIdx) -> String {
    let a = mol.atom(idx);
    // Compare the represented stereo, not the SMILES-specific stored tag:
    // graph edits normalize this one-ring-closure nitrogen convention when
    // discarding parser provenance. A change of representation alone is not
    // an atom-payload change in the graph-edit model.
    let chirality = if mol.has_smiles_trivalent_nitrogen_parity(idx)
        && mol.smiles_ring_closure_count(idx) == 1
    {
        match a.chirality {
            chematic_core::Chirality::Clockwise => chematic_core::Chirality::CounterClockwise,
            chematic_core::Chirality::CounterClockwise => chematic_core::Chirality::Clockwise,
            other => other,
        }
    } else {
        a.chirality
    };
    format!(
        "{}|{:?}|{}|{:?}|{}|{:?}|{}|{:?}|{:?}|{:?}|{:?}",
        a.element.atomic_number(),
        a.isotope,
        a.charge,
        a.hydrogen_count,
        a.aromatic,
        chirality,
        a.wildcard,
        a.atom_map,
        a.cip_code,
        mol.atom_tag(idx).map(|t| t.get()),
        mol.wildcard_label(idx),
    )
    .replace(' ', "")
}

#[cfg(test)]
mod edit_payload_tests {
    use super::*;

    #[test]
    fn bond_removal_keeps_normalized_nitrogen_stereo_payload() {
        // Previously failed as stress-v1.smi:2488 op_rb_4 and :3326 op_rb_21.
        for (smiles, bond) in [
            ("CCC1C(=O)N(CC)C2SC=N[N@@]2C1=O", 4),
            ("N(C(=O)c1sc(C)cc1)c1cc(c(c(C[N@]2CCCC2)c1)O)CN1CCCC1", 21),
        ] {
            let mut mol = chematic_smiles::parse(smiles).unwrap();
            let before: Vec<_> = mol
                .atoms()
                .map(|(idx, _)| atom_payload(&mol, idx))
                .collect();
            mol.remove_bond(BondIdx(bond));
            let after: Vec<_> = mol
                .atoms()
                .map(|(idx, _)| atom_payload(&mol, idx))
                .collect();
            assert_eq!(before, after, "{smiles} bond {bond}");
        }
    }
}

fn emit_mol(out: &mut impl Write, mol: &Molecule) -> std::io::Result<()> {
    writeln!(out, "mol")?;
    for (idx, _) in mol.atoms() {
        writeln!(out, "a {}", atom_payload(mol, idx))?;
    }
    for (_, b) in mol.bonds() {
        writeln!(out, "b {} {} {:?}", b.atom1.0, b.atom2.0, b.order)?;
    }
    for (idx, _) in mol.atoms() {
        write!(out, "j {}", idx.0)?;
        for (nb, bd) in mol.neighbors(idx) {
            write!(out, " {} {}", nb.0, bd.0)?;
        }
        writeln!(out)?;
    }
    for (bidx, _) in mol.bonds() {
        if let Some(d) = mol.bond_direction(bidx) {
            writeln!(out, "d {} {:?}", bidx.0, d)?;
        }
        if let Some(a) = mol.bond_direction_anchor(bidx) {
            writeln!(out, "k {} {}", bidx.0, a.0)?;
        }
        if mol.bond_stereo_is_unspecified(bidx) {
            writeln!(out, "u {}", bidx.0)?;
        }
    }
    for (idx, _) in mol.atoms() {
        if let Some(fr) = mol.stereo_neighbor_order(idx) {
            write!(out, "f {}", idx.0)?;
            for x in fr {
                write!(out, " {x}")?;
            }
            writeln!(out)?;
        }
    }
    for (gi, g) in mol.stereo_groups().iter().enumerate() {
        write!(
            out,
            "g {} {}",
            format!("{:?}", g.kind).replace(' ', ""),
            g.atom_indices.len()
        )?;
        for a in &g.atom_indices {
            write!(out, " {}", a.0)?;
        }
        for b in mol.stereo_group_bond_indices(gi).unwrap_or(&[]) {
            write!(out, " {}", b.0)?;
        }
        writeln!(out)?;
    }
    writeln!(out, "endmol")
}

/// Random side tables on top of whatever the molecule already carries.
fn decorate(rng: &mut Rng, mol: &mut Molecule) {
    let n = mol.atom_count();
    let m = mol.bond_count();
    for i in 0..n {
        let idx = AtomIdx(i as u32);
        if rng.chance(1, 4) {
            mol.set_tag(idx, Some(1 + rng.below(500) as u16));
        }
        if rng.chance(1, 12) {
            mol.set_generic_label(idx, GenericLabel::A);
        }
        if rng.chance(1, 4) && mol.stereo_neighbor_order(idx).is_none() {
            let mut fr: Vec<u32> = mol.neighbors(idx).map(|(nb, _)| nb.0).collect();
            if rng.chance(1, 3) {
                fr.push(STEREO_H_SENTINEL);
            }
            rng.shuffle(&mut fr);
            mol.set_stereo_neighbor_order(idx, fr);
        }
    }
    for b in 0..m {
        let bidx = BondIdx(b as u32);
        if rng.chance(1, 4) {
            let d = if rng.chance(1, 2) {
                BondOrder::Up
            } else {
                BondOrder::Down
            };
            mol.set_bond_direction(bidx, d);
            if rng.chance(1, 2) {
                let e = mol.bond(bidx);
                let a = if rng.chance(1, 2) { e.atom1 } else { e.atom2 };
                mol.set_bond_direction_anchor(bidx, a);
            }
        }
        if mol.bond(bidx).order == BondOrder::Double && rng.chance(1, 3) {
            mol.set_bond_stereo_unspecified(bidx);
        }
    }
    if n > 0 && rng.chance(1, 2) {
        let mut groups = mol
            .stereo_groups()
            .iter()
            .enumerate()
            .map(|(i, g)| {
                (
                    g.clone(),
                    mol.stereo_group_bond_indices(i).unwrap_or(&[]).to_vec(),
                )
            })
            .collect::<Vec<_>>();
        for gk in 0..1 + rng.below(2) {
            let kind = match rng.below(3) {
                0 => StereoGroupKind::Absolute,
                1 => StereoGroupKind::Or(1 + gk as u32),
                _ => StereoGroupKind::And(1 + gk as u32),
            };
            let atoms: Vec<AtomIdx> = (0..n)
                .filter(|_| rng.chance(1, 3))
                .map(|i| AtomIdx(i as u32))
                .collect();
            let bonds: Vec<BondIdx> = (0..m)
                .filter(|_| rng.chance(1, 4))
                .map(|b| BondIdx(b as u32))
                .collect();
            groups.push((StereoGroup::new(kind, atoms), bonds));
        }
        mol.set_stereo_groups_with_bonds(groups);
    }
}

fn random_edit_mol(rng: &mut Rng) -> Molecule {
    let n = 1 + rng.below(11) as usize;
    let mut b = MoleculeBuilder::new();
    let elems = [Element::C, Element::N, Element::O, Element::S, Element::CL];
    for _ in 0..n {
        let mut a = Atom::new(elems[rng.below(elems.len() as u64) as usize]);
        if rng.chance(1, 6) {
            a.charge = rng.below(3) as i8 - 1;
        }
        if rng.chance(1, 8) {
            a.isotope = Some(13);
        }
        if rng.chance(1, 8) {
            a.atom_map = Some(1 + rng.below(9) as u16);
        }
        b.add_atom(a);
    }
    let orders = [
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Triple,
        BondOrder::Aromatic,
        BondOrder::Up,
        BondOrder::Down,
    ];
    let p = 20 + rng.below(50);
    for (x, y) in random_simple_edges(rng, n, p) {
        let o = orders[rng.below(orders.len() as u64) as usize];
        b.add_bond(AtomIdx(x as u32), AtomIdx(y as u32), o).unwrap();
    }
    b.build()
}

fn random_perm(rng: &mut Rng, n: usize) -> Vec<usize> {
    let mut p: Vec<usize> = (0..n).collect();
    match rng.below(4) {
        0 => {} // identity
        1 => p.reverse(),
        _ => rng.shuffle(&mut p),
    }
    p
}

fn edit_case(
    rng: &mut Rng,
    out: &mut impl Write,
    id: &str,
    mut mol: Molecule,
) -> std::io::Result<()> {
    decorate(rng, &mut mol);
    writeln!(out, "c {id}")?;
    emit_mol(out, &mol)?;
    let steps = 1 + rng.below(6);
    for _ in 0..steps {
        let n = mol.atom_count();
        let m = mol.bond_count();
        let choice = rng.below(5);
        if (choice <= 1 && n == 0) || ((choice == 2 || choice == 3) && m == 0) {
            continue;
        }
        match choice {
            0 | 1 => {
                let k = rng.below(n as u64) as u32;
                let (next, remap) = if choice == 0 {
                    writeln!(out, "op ra {k}")?;
                    let mut next = mol.clone();
                    let remap = next.remove_atom(AtomIdx(k));
                    (next, remap)
                } else {
                    writeln!(out, "op wa {k}")?;
                    mol.with_atom_removed(AtomIdx(k))
                };
                write!(out, "rm")?;
                for r in &remap {
                    match r {
                        Some(a) => write!(out, " {}", a.0)?,
                        None => write!(out, " -1")?,
                    }
                }
                writeln!(out)?;
                mol = next;
            }
            2 | 3 => {
                let b = rng.below(m as u64) as u32;
                mol = if choice == 2 {
                    writeln!(out, "op rb {b}")?;
                    let mut next = mol.clone();
                    next.remove_bond(BondIdx(b));
                    next
                } else {
                    writeln!(out, "op wb {b}")?;
                    mol.with_bond_removed(BondIdx(b))
                };
            }
            _ => {
                let perm = random_perm(rng, n);
                let mut inv = vec![0; n];
                for (new, &old) in perm.iter().enumerate() {
                    inv[old] = new;
                }
                let order: Vec<AtomIdx> = perm.iter().map(|&o| AtomIdx(o as u32)).collect();
                let Ok(next) = mol.renumber_atoms(&order) else {
                    // A typed refusal (invalid caller metadata) is not an edit.
                    continue;
                };
                write!(out, "op rn")?;
                for x in &perm {
                    write!(out, " {x}")?;
                }
                write!(out, " /")?;
                for x in &inv {
                    write!(out, " {x}")?;
                }
                writeln!(out)?;
                mol = next;
            }
        }
        emit_mol(out, &mol)?;
    }
    writeln!(out, "end")
}

// ---------------------------------------------------------------------------
// mcs
// ---------------------------------------------------------------------------

fn bond_class(order: BondOrder) -> Option<u8> {
    match order {
        BondOrder::Single | BondOrder::Up | BondOrder::Down => Some(1),
        BondOrder::Double => Some(2),
        BondOrder::Triple => Some(3),
        BondOrder::Aromatic => Some(4),
        _ => None,
    }
}

/// `Some(None)` = unconstrained (a predicate the Lean model does not track),
/// `None` = cannot be summarised as a label set.
type LabelSet = Option<Option<Vec<u8>>>;

fn union(a: LabelSet, b: LabelSet) -> LabelSet {
    match (a?, b?) {
        (Some(mut x), Some(y)) => {
            for v in y {
                if !x.contains(&v) {
                    x.push(v);
                }
            }
            Some(Some(x))
        }
        _ => Some(None),
    }
}

fn intersect(a: LabelSet, b: LabelSet) -> LabelSet {
    match (a?, b?) {
        (Some(x), Some(y)) => Some(Some(x.into_iter().filter(|v| y.contains(v)).collect())),
        (Some(x), None) | (None, Some(x)) => Some(Some(x)),
        (None, None) => Some(None),
    }
}

fn atom_set(q: &AtomQuery) -> LabelSet {
    match q {
        AtomQuery::Primitive(AtomPrimitive::AtomicNum(z)) => Some(Some(vec![*z])),
        AtomQuery::Primitive(AtomPrimitive::Wildcard) => Some(None),
        AtomQuery::Primitive(AtomPrimitive::Symbol(_)) | AtomQuery::Not(_) => None,
        AtomQuery::Primitive(_) => Some(None),
        AtomQuery::Or(l, r) => union(atom_set(l), atom_set(r)),
        AtomQuery::And(l, r) => intersect(atom_set(l), atom_set(r)),
    }
}

fn bond_set(q: &BondQuery) -> LabelSet {
    match q {
        BondQuery::Primitive(p) => match p {
            BondPrimitive::Single | BondPrimitive::Up | BondPrimitive::Down => Some(Some(vec![1])),
            BondPrimitive::Double => Some(Some(vec![2])),
            BondPrimitive::Triple => Some(Some(vec![3])),
            BondPrimitive::Aromatic => Some(Some(vec![4])),
            BondPrimitive::Any | BondPrimitive::Ring => Some(None),
            _ => None,
        },
        BondQuery::Any => Some(Some(vec![1, 4])),
        BondQuery::Or(l, r) => union(bond_set(l), bond_set(r)),
        BondQuery::And(l, r) => intersect(bond_set(l), bond_set(r)),
        BondQuery::Not(_) => None,
    }
}

fn fmt_set(s: &LabelSet, all: std::ops::RangeInclusive<u8>) -> String {
    match s {
        None => "-".into(),
        Some(None) => all.map(|v| v.to_string()).collect::<Vec<_>>().join(","),
        Some(Some(v)) if v.is_empty() => "255".into(), // matches nothing
        Some(Some(v)) => v
            .iter()
            .map(|x| x.to_string())
            .collect::<Vec<_>>()
            .join(","),
    }
}

fn emit_query(out: &mut impl Write, tag: &str, q: &QueryMolecule) -> std::io::Result<()> {
    write!(out, "{tag} {}", q.atoms.len())?;
    for a in &q.atoms {
        write!(out, " {}", fmt_set(&atom_set(&a.query), 0..=118))?;
    }
    writeln!(out)?;
    write!(out, "{tag}b")?;
    for b in &q.bonds {
        write!(
            out,
            " {} {} {}",
            b.atom1,
            b.atom2,
            fmt_set(&bond_set(&b.query), 1..=4)
        )?;
    }
    writeln!(out)
}

fn emit_embedding(
    out: &mut impl Write,
    tag: &str,
    q: &QueryMolecule,
    mol: &Molecule,
) -> std::io::Result<()> {
    let config = MatchConfig {
        max_matches: Some(1),
        ..MatchConfig::default()
    };
    let hits = if q.atoms.is_empty() {
        vec![]
    } else {
        find_matches_with_config(q, mol, &config)
    };
    match hits.first() {
        Some(m) => {
            write!(out, "{tag}")?;
            for i in 0..q.atoms.len() {
                match m.get(&i) {
                    Some(a) => write!(out, " {}", a.0)?,
                    None => write!(out, " 999999")?,
                }
            }
            writeln!(out)
        }
        None => writeln!(out, "{tag} none"),
    }
}

fn emit_graph(out: &mut impl Write, name: &str, mol: &Molecule) -> std::io::Result<()> {
    writeln!(out, "g {name}")?;
    write!(out, "ga")?;
    for (_, a) in mol.atoms() {
        write!(out, " {}", a.element.atomic_number())?;
    }
    writeln!(out)?;
    write!(out, "gb")?;
    for (_, b) in mol.bonds() {
        write!(
            out,
            " {} {} {}",
            b.atom1.0,
            b.atom2.0,
            bond_class(b.order).unwrap_or(0)
        )?;
    }
    writeln!(out)
}

fn run_mcs(
    out: &mut impl Write,
    name: &str,
    (n1, m1): (&str, &Molecule),
    (n2, m2): (&str, &Molecule),
    config: &McsConfig,
) -> std::io::Result<()> {
    let outcome = find_mcs_order_exact_checked(&[m1, m2], config);
    emit_run(out, name, (n1, m1), (n2, m2), outcome)
}

fn emit_run(
    out: &mut impl Write,
    name: &str,
    (n1, m1): (&str, &Molecule),
    (n2, m2): (&str, &Molecule),
    outcome: McsOutcome,
) -> std::io::Result<()> {
    let exh = matches!(outcome, McsOutcome::Exhaustive(_));
    let q = outcome.into_query();
    writeln!(
        out,
        "run {name} {n1} {n2} {}",
        if exh { "exh" } else { "lim" }
    )?;
    emit_query(out, "q", &q)?;
    emit_embedding(out, "e1", &q, m1)?;
    emit_embedding(out, "e2", &q, m2)?;
    match mcs_query_to_smarts(&q)
        .ok()
        .and_then(|s| parse_smarts(&s).ok())
    {
        Some(sq) if !q.atoms.is_empty() => {
            writeln!(out, "s ok")?;
            emit_query(out, "sq", &sq)?;
            emit_embedding(out, "s1", &sq, m1)?;
            emit_embedding(out, "s2", &sq, m2)?;
        }
        _ => writeln!(out, "s err")?,
    }
    writeln!(out, "endrun")
}

fn renumbered(rng: &mut Rng, mol: &Molecule) -> (Molecule, Vec<usize>) {
    let n = mol.atom_count();
    let mut perm: Vec<usize> = (0..n).collect();
    rng.shuffle(&mut perm);
    let order: Vec<AtomIdx> = perm.iter().map(|&o| AtomIdx(o as u32)).collect();
    let mut inv = vec![0; n];
    for (new, &old) in perm.iter().enumerate() {
        inv[old] = new;
    }
    (
        mol.renumber_atoms(&order).expect("plain graph renumbers"),
        inv,
    )
}

/// Whether MCS sees the labels of `mol` as they are. MCS perceives aromaticity
/// first; the exported graphs must carry the labels it compares.
fn labels_are_final(mol: &Molecule) -> bool {
    matches!(with_perceived_aromaticity(mol), Cow::Borrowed(_))
}

/// A random connected induced subgraph of `mol`, in random atom order, and
/// the planted embedding (subgraph atom -> `mol` atom).
fn planted(rng: &mut Rng, mol: &Molecule) -> (Molecule, Vec<usize>) {
    loop {
        let (sub, chosen) = planted_once(rng, mol);
        if labels_are_final(&sub) {
            return (sub, chosen);
        }
    }
}

fn planted_once(rng: &mut Rng, mol: &Molecule) -> (Molecule, Vec<usize>) {
    let n = mol.atom_count();
    let target = 1 + rng.below(n as u64) as usize;
    let mut chosen = vec![rng.below(n as u64) as usize];
    while chosen.len() < target {
        let frontier: Vec<usize> = chosen
            .iter()
            .flat_map(|&a| {
                mol.neighbors(AtomIdx(a as u32))
                    .map(|(nb, _)| nb.0 as usize)
            })
            .filter(|x| !chosen.contains(x))
            .collect();
        if frontier.is_empty() {
            break;
        }
        chosen.push(frontier[rng.below(frontier.len() as u64) as usize]);
    }
    rng.shuffle(&mut chosen);
    let mut b = MoleculeBuilder::new();
    for &a in &chosen {
        b.add_atom(mol.atom(AtomIdx(a as u32)).clone());
    }
    for (_, e) in mol.bonds() {
        let (x, y) = (e.atom1.0 as usize, e.atom2.0 as usize);
        if let (Some(i), Some(j)) = (
            chosen.iter().position(|&c| c == x),
            chosen.iter().position(|&c| c == y),
        ) {
            b.add_bond(AtomIdx(i as u32), AtomIdx(j as u32), e.order)
                .unwrap();
        }
    }
    (b.build(), chosen)
}

fn connected(mol: &Molecule) -> bool {
    let n = mol.atom_count();
    if n == 0 {
        return false;
    }
    let mut seen = vec![false; n];
    let mut stack = vec![0usize];
    seen[0] = true;
    while let Some(a) = stack.pop() {
        for (nb, _) in mol.neighbors(AtomIdx(a as u32)) {
            if !seen[nb.0 as usize] {
                seen[nb.0 as usize] = true;
                stack.push(nb.0 as usize);
            }
        }
    }
    seen.into_iter().all(|s| s)
}

fn emit_cert(out: &mut impl Write, from: &str, to: &str, f: &[usize]) -> std::io::Result<()> {
    write!(out, "cert {from} {to}")?;
    for x in f {
        write!(out, " {x}")?;
    }
    writeln!(out)
}

/// One MCS case: `a` plus a second graph `b` (planted in `a` when `plant` is
/// given). Runs MCS in both orders, under renumbering, and `a` vs itself.
fn mcs_case(
    rng: &mut Rng,
    out: &mut impl Write,
    id: &str,
    a: &Molecule,
    b: &Molecule,
    plant: Option<&[usize]>,
) -> std::io::Result<()> {
    let config = McsConfig::default();
    let ring = McsConfig {
        complete_rings_only: true,
        ring_matches_ring_only: true,
        ..McsConfig::default()
    };
    let (pa, inv_a) = renumbered(rng, a);
    let (pb, inv_b) = renumbered(rng, b);
    writeln!(out, "c {id}")?;
    emit_graph(out, "A", a)?;
    emit_graph(out, "B", b)?;
    emit_graph(out, "PA", &pa)?;
    emit_graph(out, "PB", &pb)?;
    emit_cert(out, "A", "PA", &inv_a)?;
    emit_cert(out, "B", "PB", &inv_b)?;
    if let Some(f) = plant {
        emit_cert(out, "B", "A", f)?;
        // B planted in A also sits in PA, at the renumbered positions.
        let g: Vec<usize> = f.iter().map(|&x| inv_a[x]).collect();
        emit_cert(out, "B", "PA", &g)?;
        emit_cert(out, "PB", "A", &{
            let mut h = vec![0; f.len()];
            for (i, &x) in f.iter().enumerate() {
                h[inv_b[i]] = x;
            }
            h
        })?;
    }
    run_mcs(out, "ab", ("A", a), ("B", b), &config)?;
    run_mcs(out, "ba", ("B", b), ("A", a), &config)?;
    run_mcs(out, "pab", ("PA", &pa), ("B", b), &config)?;
    run_mcs(out, "apb", ("A", a), ("PB", &pb), &config)?;
    run_mcs(out, "aa", ("A", a), ("A", a), &config)?;
    run_mcs(out, "apa", ("A", a), ("PA", &pa), &config)?;
    run_mcs(out, "aa_ring", ("A", a), ("A", a), &ring)?;
    writeln!(out, "same ab ba")?;
    writeln!(out, "same ab pab")?;
    writeln!(out, "same ab apb")?;
    writeln!(out, "same aa apa")?;
    writeln!(out, "end")
}

fn random_labelled(rng: &mut Rng, max_atoms: u64) -> Molecule {
    loop {
        let n = 1 + rng.below(max_atoms) as usize;
        let mut b = MoleculeBuilder::new();
        let elems = [Element::C, Element::C, Element::N, Element::O];
        let atoms: Vec<AtomIdx> = (0..n)
            .map(|_| b.add_atom(Atom::new(elems[rng.below(elems.len() as u64) as usize])))
            .collect();
        let orders = [
            BondOrder::Single,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Aromatic,
        ];
        let p = 25 + rng.below(50);
        for (x, y) in random_simple_edges(rng, n, p) {
            b.add_bond(
                atoms[x],
                atoms[y],
                orders[rng.below(orders.len() as u64) as usize],
            )
            .unwrap();
        }
        let mut mol = b.build();
        let aromatic: Vec<(AtomIdx, AtomIdx)> = mol
            .bonds()
            .filter(|(_, e)| e.order == BondOrder::Aromatic)
            .map(|(_, e)| (e.atom1, e.atom2))
            .collect();
        for (x, y) in aromatic {
            mol.set_atom_aromatic(x, true);
            mol.set_atom_aromatic(y, true);
        }
        let mol = with_perceived_aromaticity(&mol).into_owned();
        if connected(&mol) && labels_are_final(&mol) {
            return mol;
        }
    }
}

fn mcs_graph_ok(mol: &Molecule, limit: usize) -> bool {
    mol.atom_count() <= limit
        && connected(mol)
        && mol
            .atoms()
            .all(|(_, a)| !a.wildcard && a.element.atomic_number() > 0)
        && labels_are_final(mol)
        && mol.bonds().all(|(_, b)| bond_class(b.order).is_some())
}

/// Both orientations are compared with an independent maximum. The limited
/// run exercises the validity-only verdict even when its size is smaller.
fn exact_case(out: &mut impl Write, id: &str, a: &Molecule, b: &Molecule) -> std::io::Result<()> {
    assert!(labels_are_final(a) && labels_are_final(b), "{id}");
    writeln!(out, "c {id}\nexact")?;
    emit_graph(out, "A", a)?;
    emit_graph(out, "B", b)?;
    let config = McsConfig::default();
    run_mcs(out, "ab", ("A", a), ("B", b), &config)?;
    run_mcs(out, "ba", ("B", b), ("A", a), &config)?;
    let limited = McsConfig {
        max_search_nodes: Some(1),
        ..config
    };
    run_mcs(out, "limited", ("A", a), ("B", b), &limited)?;
    run_mcs_bonds(out, "bonds-ab", ("A", a), ("B", b))?;
    run_mcs_bonds(out, "bonds-ba", ("B", b), ("A", a))?;
    writeln!(out, "end")
}

/// The bond-first objective (`McsObjective::BondCount`, RDKit `FindMCS`
/// default) with element / exact-order comparators; the Lean check compares
/// it with the bond-first optimum.
fn run_mcs_bonds(
    out: &mut impl Write,
    name: &str,
    (n1, m1): (&str, &Molecule),
    (n2, m2): (&str, &Molecule),
) -> std::io::Result<()> {
    let outcome = find_mcs_with_options_checked(
        &[m1, m2],
        &McsConfig::default(),
        McsObjective::BondCount,
        McsAtomComparison::Elements,
        McsBondComparison::OrderExact,
        &McsRdkitOptions::new(),
    )
    .expect("supported bond-first options");
    emit_run(out, name, (n1, m1), (n2, m2), outcome)
}

fn labelled_graph(atoms: &[Element], bonds: &[(u32, u32, BondOrder)]) -> Molecule {
    let mut builder = MoleculeBuilder::new();
    for &element in atoms {
        builder.add_atom(Atom::new(element));
    }
    for &(a, b, order) in bonds {
        builder.add_bond(AtomIdx(a), AtomIdx(b), order).unwrap();
    }
    builder.build()
}

fn exact_fixtures(out: &mut impl Write) -> std::io::Result<()> {
    use BondOrder::{Aromatic as Ar, Double as D, Single as S};
    const C: Element = Element::C;
    const N: Element = Element::N;

    // The four-atom common path must be allowed to reach N1 through C3.
    // Reduced from the frontier regression in mcs_input_order_contract.rs.
    let a = labelled_graph(
        &[N, N, C, C],
        &[
            (0, 1, Ar),
            (2, 3, D),
            (3, 1, Ar),
            (2, 0, D),
            (1, 2, S),
            (3, 0, S),
        ],
    );
    let b = labelled_graph(
        &[C, N, N, C, C],
        &[(0, 2, D), (2, 3, S), (1, 3, Ar), (1, 0, D), (1, 4, D)],
    );
    exact_case(out, "frontier-regression", &a, &b)?;

    for (name, a, b) in [
        ("non-induced", "C1CC1", "CCC"),
        ("bond-tiebreak", "C1CC1C", "C1CC1=C"),
        ("no-common-element", "C", "N"),
    ] {
        exact_case(
            out,
            name,
            &chematic_smiles::parse(a).unwrap(),
            &chematic_smiles::parse(b).unwrap(),
        )?;
    }
    Ok(())
}

fn threshold_case(out: &mut impl Write, id: &str, mols: [&Molecule; 3]) -> std::io::Result<()> {
    writeln!(out, "c {id}")?;
    for (name, mol) in ["A", "B", "C"].into_iter().zip(mols) {
        emit_graph(out, name, mol)?;
    }
    let permutations = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    let config = McsConfig::default();
    let options = McsRdkitOptions::new().with_threshold(0.5);
    for (index, order) in permutations.iter().enumerate() {
        let ordered = order.map(|i| mols[i]);
        let outcome = find_mcs_with_options_checked(
            &ordered,
            &config,
            McsObjective::AtomCount,
            McsAtomComparison::Elements,
            McsBondComparison::OrderExact,
            &options,
        )
        .expect("supported threshold options");
        let exhausted = matches!(outcome, McsOutcome::Exhaustive(_));
        let q = outcome.into_query();
        writeln!(
            out,
            "run p{index} A B {}",
            if exhausted { "exh" } else { "lim" }
        )?;
        emit_query(out, "q", &q)?;
        for (i, m) in mols.iter().enumerate() {
            emit_embedding(out, &format!("e{}", i + 1), &q, m)?;
        }
        writeln!(out, "endrun")?;
    }
    let limited = McsConfig {
        max_search_nodes: Some(1),
        ..config
    };
    let outcome = find_mcs_with_options_checked(
        &mols,
        &limited,
        McsObjective::AtomCount,
        McsAtomComparison::Elements,
        McsBondComparison::OrderExact,
        &options,
    )
    .expect("supported threshold options");
    let exhausted = matches!(outcome, McsOutcome::Exhaustive(_));
    let q = outcome.into_query();
    writeln!(
        out,
        "run limited A B {}",
        if exhausted { "exh" } else { "lim" }
    )?;
    emit_query(out, "q", &q)?;
    for (i, m) in mols.iter().enumerate() {
        emit_embedding(out, &format!("e{}", i + 1), &q, m)?;
    }
    writeln!(out, "endrun")?;
    writeln!(out, "end")
}

fn threshold_cases(out: &mut impl Write, seed: u64, count: usize) -> std::io::Result<()> {
    for (name, a, b, c) in [
        ("late-pair", "N", "CC", "CC"),
        ("single", "C", "C", "N"),
        ("empty", "C", "N", "O"),
        ("bond-tie", "C1CC1", "CCC", "C1CC1"),
    ] {
        let mols = [a, b, c].map(|s| chematic_smiles::parse(s).unwrap());
        threshold_case(out, name, [&mols[0], &mols[1], &mols[2]])?;
    }
    let mut rng = Rng(seed);
    for i in 0..count {
        let mols = [
            random_labelled(&mut rng, 6),
            random_labelled(&mut rng, 6),
            random_labelled(&mut rng, 6),
        ];
        threshold_case(
            out,
            &format!("threshold-{seed}-{i}"),
            [&mols[0], &mols[1], &mols[2]],
        )?;
    }
    Ok(())
}

fn main() -> std::io::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let mut out = BufWriter::new(std::io::stdout().lock());
    let seed = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(1);
    let count: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(10_000);
    match args.get(1).map(String::as_str) {
        Some("edit-random") => {
            let mut rng = Rng(seed);
            for case in 0..count {
                let mol = random_edit_mol(&mut rng);
                edit_case(
                    &mut rng,
                    &mut out,
                    &format!("edit-random-{seed}-{case}"),
                    mol,
                )?;
            }
            Ok(())
        }
        Some("edit-smiles") => {
            let mut rng = Rng(7);
            for (id, mol) in read_smiles(&args[2..]) {
                edit_case(&mut rng, &mut out, &id, mol)?;
            }
            Ok(())
        }
        Some("mcs-random") => {
            let mut rng = Rng(seed);
            for case in 0..count {
                let a = random_labelled(&mut rng, 9);
                let id = format!("mcs-random-{seed}-{case}");
                if rng.chance(1, 2) {
                    let (b, f) = planted(&mut rng, &a);
                    mcs_case(&mut rng, &mut out, &id, &a, &b, Some(&f))?;
                } else {
                    let b = random_labelled(&mut rng, 9);
                    mcs_case(&mut rng, &mut out, &id, &a, &b, None)?;
                }
            }
            Ok(())
        }
        Some("screen") => screen::run(&mut out, seed, count),
        Some("ring-atoms") => ring_atoms::run(&mut out, seed, count),
        Some("ring-atoms-smiles") => {
            let limit: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(30);
            ring_atoms::run_smiles(&mut out, limit, &read_smiles(&args[3..]))
        }
        Some("canon") => canon::run(&mut out, seed, count),
        Some("orbit") => canon::run_orbit(&mut out, seed, count),
        Some("orbit-smiles") => {
            let limit: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(40);
            canon::run_orbit_smiles(&mut out, limit, &read_smiles(&args[3..]))
        }
        Some("canon-smiles") => {
            let limit: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(60);
            canon::run_smiles(&mut out, limit, &read_smiles(&args[3..]))
        }
        Some("cycle-basis") => cycle_basis::run(&mut out, seed, count),
        Some("cycle-basis-smiles") => {
            let limit: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(60);
            cycle_basis::run_smiles(&mut out, limit, &read_smiles(&args[3..]))
        }
        Some("smarts-match") => smarts_match::run(&mut out, seed, count),
        Some("screen-bonds") => screen_bonds::run(&mut out, seed, count),
        Some("atom-screen") => atom_screen::run(&mut out, seed, count),
        Some("atom-screen-smiles") => atom_screen::run_smiles(&mut out, &read_smiles(&args[2..])),
        Some("screen-bonds-smiles") => screen_bonds::run_smiles(&mut out, &read_smiles(&args[2..])),
        Some("threshold") => threshold_cases(&mut out, seed, count),

        Some("mcs-exact") => {
            exact_fixtures(&mut out)?;
            let mut rng = Rng(seed);
            for case in 0..count {
                let a = random_labelled(&mut rng, 6);
                let b = random_labelled(&mut rng, 6);
                exact_case(&mut out, &format!("mcs-exact-{seed}-{case}"), &a, &b)?;
            }
            Ok(())
        }
        Some("mcs-smiles") => {
            let limit: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(30);
            let mut rng = Rng(11);
            for (id, mol) in read_smiles(&args[3..]) {
                if !mcs_graph_ok(&mol, limit) {
                    continue;
                }
                let (b, f) = planted(&mut rng, &mol);
                mcs_case(&mut rng, &mut out, &id, &mol, &b, Some(&f))?;
            }
            Ok(())
        }
        Some("mcs-pairs") => {
            // Consecutive corpus molecules: real, unrelated pairs.
            let limit: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(30);
            let mut rng = Rng(13);
            let mols: Vec<_> = read_smiles(&args[3..])
                .into_iter()
                .filter(|(_, m)| mcs_graph_ok(m, limit))
                .collect();
            for pair in mols.chunks_exact(2) {
                let id = format!("{}+{}", pair[0].0, pair[1].0);
                mcs_case(&mut rng, &mut out, &id, &pair[0].1, &pair[1].1, None)?;
            }
            Ok(())
        }
        _ => {
            eprintln!(
                "usage: graph-diff-harness (edit-random|mcs-random|mcs-exact|screen|screen-bonds|smarts-match|ring-atoms|cycle-basis|canon|orbit|threshold) <seed> <count> | (edit|screen-bonds)-smiles <file>... | (mcs-smiles|mcs-pairs|ring-atoms-smiles|cycle-basis-smiles|canon-smiles|orbit-smiles) <max-atoms> <file>..."
            );
            std::process::exit(2)
        }
    }
}
