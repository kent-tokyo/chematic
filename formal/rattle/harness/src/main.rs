//! Writes `Cases.antt`: inputs and what `chematic-fp` computed for them.
//! `Check.agree` in the AnTT project judges each case with the proved models.
//!
//! Also checks, in Rust, the one step the models leave out: the f64 division.

use chematic_core::{Atom, AtomIdx, BondOrder, Element, MolError, MoleculeBuilder};
use chematic_fp::{BitVec2048, BitVecN};
use std::fmt::Write as _;

/// The parser's table of open ring labels, compiled from its source file.
#[path = "../../../../crates/chematic-smiles/src/parser/open_rings.rs"]
mod open_rings;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

fn words_of(bytes: &[u8]) -> Vec<u64> {
    bytes
        .chunks(8)
        .map(|c| {
            let mut w = [0u8; 8];
            w[..c.len()].copy_from_slice(c);
            u64::from_le_bytes(w)
        })
        .collect()
}

/// Random words: empty, sparse, dense or full, so that zero unions and
/// identical vectors occur.
fn random_words(rng: &mut Rng, n: usize) -> Vec<u64> {
    let kind = rng.below(6);
    (0..n)
        .map(|_| match kind {
            0 => 0,
            1 => u64::MAX,
            2 => rng.next(),
            3 => rng.next() & rng.next() & rng.next(),
            4 => rng.next() | rng.next(),
            _ => u64::from(rng.below(8) == 0) << rng.below(64),
        })
        .collect()
}

fn bit(words: &[u64], i: usize) -> bool {
    (words[i / 64] >> (i % 64)) & 1 == 1
}

fn vec2048(words: &[u64]) -> BitVec2048 {
    let mut v = BitVec2048::new();
    (0..2048).filter(|&i| bit(words, i)).for_each(|i| v.set(i));
    v
}

fn vec_n(words: &[u64]) -> BitVecN {
    let mut v = BitVecN::new(words.len() * 64);
    (0..words.len() * 64)
        .filter(|&i| bit(words, i))
        .for_each(|i| v.set(i));
    v
}

/// The exact fraction behind an f64 similarity, checked against it.
fn fraction(value: f64, num: u32, den: u32) -> (u32, u32) {
    let (num, den) = if den == 0 { (1, 1) } else { (num, den) };
    assert_eq!(
        value.to_bits(),
        (f64::from(num) / f64::from(den)).to_bits(),
        "f64 similarity {value} is not {num}/{den}"
    );
    (num, den)
}

/// Every quotient that 2048-bit vectors can produce stays in [0, 1], and is 1
/// only when the numerator equals the denominator.
fn check_float_facts() {
    for den in 1u32..=4096 {
        for num in 0..=den {
            let q = f64::from(num) / f64::from(den);
            assert!((0.0..=1.0).contains(&q) && (q == 1.0) == (num == den));
        }
    }
}

fn list(words: &[u64]) -> String {
    let mut s = String::from("(");
    for w in words {
        let _ = write!(s, "{w} ∷ ");
    }
    s.push_str("[])");
    s
}

/// Labels crowd the boundary at 100 and repeat often, so they are reused.
fn label(rng: &mut Rng) -> u32 {
    match rng.below(8) {
        0..=2 => 96 + rng.below(8) as u32,
        3..=4 => rng.below(4) as u32,
        5 => rng.below(100) as u32,
        6 => 100_000 + rng.below(3) as u32,
        _ => u32::MAX - rng.below(2) as u32,
    }
}

fn option(x: Option<u32>) -> String {
    x.map_or_else(|| "none".into(), |v| format!("(some {v})"))
}

/// One run of random `insert` / `remove` calls and what each answered.
fn ring_case(rng: &mut Rng, case: usize) -> String {
    let mut rings = open_rings::OpenRings::<u32>::new();
    let mut steps = String::new();
    for _ in 0..1 + rng.below(40) {
        let removes = rng.below(2) == 0;
        let k = label(rng);
        let v = rng.below(1000) as u32;
        let got = if removes {
            rings.remove(k)
        } else {
            rings.insert(k, v);
            None
        };
        let _ = writeln!(
            steps,
            "      (record {{ removes = {removes}; label = {k}; value = {v}; got = {}; size = {}; lowest = {} }}) ∷",
            option(got),
            rings.len(),
            option(rings.min_label()),
        );
    }
    format!("ring{case} : Bool\nring{case} =\n    agree_rings (\n{steps}      [])\n\n")
}

fn pairs(items: impl Iterator<Item = (u32, u32)>) -> String {
    let mut s = String::from("(");
    for (a, b) in items {
        let _ = write!(s, "({a}, {b}) ∷ ");
    }
    s.push_str("[])");
    s
}

/// One molecule built by random `add_atom` / `add_bond` calls, with invalid
/// indices, self bonds and duplicates, and few enough atoms that rows grow
/// past the four neighbours stored inline.
fn graph_case(rng: &mut Rng, case: usize) -> String {
    let mut builder = MoleculeBuilder::new();
    let mut steps = String::new();
    let atoms_wanted = 1 + rng.below(9) as usize;
    for _ in 0..1 + rng.below(50) {
        let atom =
            builder.atom_count() < atoms_wanted && (builder.atom_count() < 2 || rng.below(4) == 0);
        let (a, b, answer) = if atom {
            let got = builder.add_atom(Atom::new(Element::C));
            assert_eq!(got.0 as usize + 1, builder.atom_count());
            (0, 0, 0)
        } else {
            let n = builder.atom_count() as u64 + 2;
            let (a, b) = (rng.below(n) as u32, rng.below(n) as u32);
            let before = builder.bond_count();
            let answer = match builder.add_bond(AtomIdx(a), AtomIdx(b), BondOrder::Single) {
                Ok(idx) => {
                    assert_eq!(idx.0 as usize, before);
                    0
                }
                Err(MolError::InvalidAtomIdx(x)) if x.0 == a => 1,
                Err(MolError::InvalidAtomIdx(x)) if x.0 == b => 2,
                Err(MolError::DuplicateBond(_, _)) => 3,
                Err(e) => panic!("unexpected error {e:?}"),
            };
            (a, b, answer)
        };
        let _ = writeln!(
            steps,
            "      (record {{ atom = {atom}; first = {a}; second = {b}; answer = {answer} }}) ∷"
        );
    }
    let mol = builder.build();
    let n = mol.atom_count();
    let degrees: usize = (0..n).map(|i| mol.degree(AtomIdx(i as u32))).sum();
    assert_eq!(degrees, 2 * mol.bond_count());
    let bonds = pairs(mol.bonds().map(|(_, b)| (b.atom1.0, b.atom2.0)));
    let mut rows = String::from("(");
    for i in 0..n {
        let row = mol.neighbor_slice(AtomIdx(i as u32));
        rows.push_str(&pairs(row.iter().map(|&(nb, bond)| (nb.0, bond.0))));
        rows.push_str(" ∷ ");
    }
    rows.push_str("[])");
    format!(
        "graph{case} : Bool\ngraph{case} =\n    agree_graph (\n{steps}      [])\n      {n} {bonds}\n      {rows}\n\n"
    )
}

/// SM06, SM07 and SM08 at the parser: labels on both sides of 100, reuse of a
/// closed label, and rejection of an unclosed one.
fn check_parser() {
    let ok = |s: &str| assert!(chematic_smiles::parse(s).is_ok(), "rejected {s}");
    let bad = |s: &str| assert!(chematic_smiles::parse(s).is_err(), "accepted {s}");
    for s in ["C1CC1C1CC1", "C%99CC%99", "C%(100)CC%(100)"] {
        ok(s);
    }
    // `%(n)` is only for 100 and up, so `%(99)` is refused.
    for s in [
        "C%(99)CC%99",
        "C1CC",
        "C%99CC",
        "C%(100)CC",
        "C%99CC%(100)",
        "C%(100)CC%99",
    ] {
        bad(s);
    }
}

fn main() {
    let mut args = std::env::args().skip(1);
    let seed: u64 = args.next().map_or(1, |s| s.parse().expect("seed"));
    let cases: usize = args.next().map_or(100, |s| s.parse().expect("cases"));
    check_float_facts();
    check_parser();

    let mut rng = Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1);
    let mut out = String::from(
        "from Prim.Native.Nat use ℕ\n\
         from chematic.Check use GStep, Step, agree, agree_graph, agree_rings\n\
         from std.Bool use Bool, cond, false, true\n\
         from std.Option use none, some\n\
         from std.List use List, [], ◌++◌, ◌∷◌\n\n",
    );
    let mut names = Vec::new();
    for case in 0..cases {
        // Every other case is a full BitVec2048; the rest are shorter BitVecN.
        let full = case % 2 == 0;
        let n = if full {
            32
        } else {
            4 * (1 + rng.below(4) as usize)
        };
        let a = random_words(&mut rng, n);
        let b = if rng.below(5) == 0 {
            a.clone()
        } else {
            random_words(&mut rng, n)
        };
        let i = rng.below(n as u64 * 64) as usize;
        let j = if rng.below(2) == 0 {
            i
        } else {
            rng.below(n as u64 * 64) as usize
        };

        let (set, and, or, got, pop, both, tan, dice_value, pop_b);
        if full {
            let (va, vb) = (vec2048(&a), vec2048(&b));
            let mut vs = va.clone();
            vs.set(i);
            set = words_of(&vs.to_le_bytes());
            got = vs.get(j);
            and = words_of(&va.and(&vb).to_le_bytes());
            or = words_of(&va.or(&vb).to_le_bytes());
            pop = va.popcount();
            pop_b = vb.popcount();
            both = va.intersection_popcount(&vb);
            tan = va.tanimoto(&vb);
            assert_eq!(
                tan.to_bits(),
                va.tanimoto_with_counts_f64(&vb, pop, pop_b).to_bits()
            );
            dice_value = va.dice(&vb);
        } else {
            let (va, vb) = (vec_n(&a), vec_n(&b));
            let mut vs = va.clone();
            vs.set(i);
            set = words_of(&vs.to_le_bytes());
            got = vs.get(j);
            // BitVecN has no and/or/dice; compare the model with plain words.
            and = a.iter().zip(&b).map(|(x, y)| x & y).collect();
            or = a.iter().zip(&b).map(|(x, y)| x | y).collect();
            pop = va.popcount();
            pop_b = vb.popcount();
            both = and.iter().map(|w: &u64| w.count_ones()).sum();
            tan = va.tanimoto(&vb);
            dice_value = if pop + pop_b == 0 {
                1.0
            } else {
                2.0 * f64::from(both) / f64::from(pop + pop_b)
            };
        }
        let (tn, td) = fraction(tan, both, pop + pop_b - both);
        let (dn, dd) = fraction(dice_value, 2 * both, pop + pop_b);
        let _ = writeln!(
            out,
            "case{case} : Bool\ncase{case} =\n    agree {} {} {i} {j}\n      {} {} {} {got}\n      {pop} {both} {tn} {td} {dn} {dd}\n",
            list(&a),
            list(&b),
            list(&set),
            list(&and),
            list(&or),
        );
        names.push(case);
    }

    let mut ring_names = Vec::new();
    for case in 0..cases {
        out.push_str(&ring_case(&mut rng, case));
        ring_names.push(case);
    }

    for case in 0..cases {
        out.push_str(&graph_case(&mut rng, case));
    }

    // The ids of the cases the models reject; the expected answer is [].
    let _ = writeln!(out, "pub result : List ℕ");
    out.push_str("result =\n");
    for case in names {
        let _ = writeln!(out, "    cond case{case} [] ({case} ∷ []) ++");
    }
    for case in ring_names {
        let _ = writeln!(out, "    cond ring{case} [] ({} ∷ []) ++", 10_000 + case);
    }
    for case in 0..cases {
        let _ = writeln!(out, "    cond graph{case} [] ({} ∷ []) ++", 20_000 + case);
    }
    out.push_str("    []\n");
    print!("{out}");
}
