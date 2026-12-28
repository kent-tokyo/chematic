//! Writes `Cases.antt`: inputs and what `chematic-fp` computed for them.
//! `Check.agree` in the AnTT project judges each case with the proved models.
//!
//! Also checks, in Rust, the one step the models leave out: the f64 division.

use chematic_fp::{BitVec2048, BitVecN};
use std::fmt::Write as _;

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

fn main() {
    let mut args = std::env::args().skip(1);
    let seed: u64 = args.next().map_or(1, |s| s.parse().expect("seed"));
    let cases: usize = args.next().map_or(100, |s| s.parse().expect("cases"));
    check_float_facts();

    let mut rng = Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1);
    let mut out = String::from(
        "from Prim.Native.Nat use ℕ\n\
         from chematic.Check use agree\n\
         from std.Bool use Bool, cond, false, true\n\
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

    // The ids of the cases the models reject; the expected answer is [].
    let _ = writeln!(out, "pub result : List ℕ");
    out.push_str("result =\n");
    for case in names {
        let _ = writeln!(out, "    cond case{case} [] ({case} ∷ []) ++");
    }
    out.push_str("    []\n");
    print!("{out}");
}
