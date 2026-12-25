//! Exports fingerprint threshold / top-k searches for `fp-check search`.
//!
//! The Rust indexes are built from raw fingerprints through the public
//! snapshot format, then every search's hits are printed with their exact f64
//! bits. Lean recomputes each answer by scoring every fingerprint.
//!
//! Modes:
//!   search SEED DB QUERIES   random 2048-bit database with planted near
//!                            duplicates; thresholds at exact score boundaries
//!   delta SEED CASES         dynamic index delta write / replay (delta.rs)
//!   small                    exhaustive: all 256 fingerprints on 8 bits spread
//!                            over 4 fold blocks, each 16 times, against all 256
//!
//! Output: `D <hex>` per database fingerprint, then per query `Q <hex>` and
//! per search `S <index> <threshold bits> <k> <hits>` followed by
//! `H <index> <score bits>` lines.
mod delta;

use std::fmt::Write as _;
use std::io::{self, BufWriter, Write};

use chematic_fp::{BitVec2048, FpType, PopulationSortedFingerprintIndex, PreparedFingerprintIndex};
use sha2::{Digest, Sha256};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        // splitmix64
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

fn hex(fp: &BitVec2048) -> String {
    let mut s = String::with_capacity(512);
    for b in fp.to_le_bytes() {
        write!(s, "{b:02x}").unwrap();
    }
    s
}

/// Build a `PreparedFingerprintIndex` holding exactly `fps`, in order, via
/// the public snapshot reader (header copied from an empty snapshot).
fn prepared(fps: &[BitVec2048]) -> PreparedFingerprintIndex {
    let mut empty = Vec::new();
    PreparedFingerprintIndex::new(&[], FpType::Ecfp4)
        .write_snapshot(&mut empty)
        .unwrap();
    // magic (8) + version length (1) + version + profile (1), then count (8).
    let header_len = 8 + 1 + empty[8] as usize + 1;
    let mut bytes = empty[..header_len].to_vec();
    bytes.extend_from_slice(&(fps.len() as u64).to_le_bytes());
    for fp in fps {
        bytes.extend_from_slice(&fp.to_le_bytes());
    }
    let digest = Sha256::digest(&bytes);
    bytes.extend_from_slice(&digest);
    PreparedFingerprintIndex::read_snapshot(bytes.as_slice(), fps.len()).unwrap()
}

fn random_fp(rng: &mut Rng, bits: u32) -> BitVec2048 {
    let mut fp = BitVec2048::new();
    for _ in 0..bits {
        fp.set(rng.below(2048) as usize);
    }
    fp
}

fn flip(rng: &mut Rng, fp: &BitVec2048, flips: u32) -> BitVec2048 {
    let mut out = fp.clone();
    for _ in 0..flips {
        let bit = rng.below(2048) as usize;
        if out.get(bit) {
            let mut cleared = BitVec2048::new();
            for b in 0..2048 {
                if b != bit && out.get(b) {
                    cleared.set(b);
                }
            }
            out = cleared;
        } else {
            out.set(bit);
        }
    }
    out
}

/// Move one set bit to the same offset in another 128-bit block: same
/// population and same parity fold, different bits.
fn fold_twin(rng: &mut Rng, fp: &BitVec2048) -> BitVec2048 {
    let set: Vec<usize> = (0..2048).filter(|&b| fp.get(b)).collect();
    if set.is_empty() {
        return fp.clone();
    }
    let from = set[rng.below(set.len() as u64) as usize];
    let free: Vec<usize> = (0..16)
        .map(|block| block * 128 + from % 128)
        .filter(|&b| !fp.get(b))
        .collect();
    if free.is_empty() {
        return fp.clone();
    }
    let to = free[rng.below(free.len() as u64) as usize];
    let mut out = BitVec2048::new();
    for b in set.into_iter().filter(|&b| b != from) {
        out.set(b);
    }
    out.set(to);
    out
}

fn tanimoto(a: &BitVec2048, b: &BitVec2048) -> f64 {
    a.tanimoto_with_counts_f64(b, a.popcount(), b.popcount())
}

fn next_up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}
fn next_down(x: f64) -> f64 {
    if x == 0.0 { 0.0 } else { f64::from_bits(x.to_bits() - 1) }
}

struct Indexes {
    prepared: PreparedFingerprintIndex,
    sorted: PopulationSortedFingerprintIndex,
}

fn emit_searches(
    out: &mut impl Write,
    ix: &Indexes,
    query: &BitVec2048,
    thresholds: &[f64],
    ks: &[usize],
) -> io::Result<()> {
    writeln!(out, "Q {}", hex(query))?;
    for &t in thresholds {
        for &k in ks {
            let runs = [
                ("prepared", ix.prepared.search_fp_threshold(query, t, k)),
                ("sorted", ix.sorted.search_fp_threshold(query, t, k)),
            ];
            for (name, hits) in runs {
                writeln!(out, "S {name} {:016x} {k} {}", t.to_bits(), hits.len())?;
                for (i, s) in hits {
                    writeln!(out, "H {i} {:016x}", s.to_bits())?;
                }
            }
        }
    }
    for &k in ks {
        // Plain top-k (no threshold): the bounded heap for k <= 16.
        let hits = ix.prepared.search_fp(query, k);
        writeln!(out, "S topk {:016x} {k} {}", 0f64.to_bits(), hits.len())?;
        for (i, s) in hits {
            writeln!(out, "H {i} {:016x}", s.to_bits())?;
        }
    }
    Ok(())
}

fn search(seed: u64, db_size: usize, queries: usize) -> io::Result<()> {
    let mut rng = Rng(seed);
    let queries: Vec<BitVec2048> = (0..queries)
        .map(|_| {
            let bits = 1 + rng.below(90) as u32;
            random_fp(&mut rng, bits)
        })
        .collect();
    let mut db = Vec::with_capacity(db_size);
    // Planted neighbours: exact copies, a few bit flips, and fold twins
    // (same population and parity fold as the query, different bits).
    while db.len() < db_size / 2 {
        let q = &queries[rng.below(queries.len() as u64) as usize];
        let choice = rng.below(11) as usize;
        if choice == 10 {
            db.push(fold_twin(&mut rng, q));
        } else {
            let flips = [0, 0, 1, 1, 2, 3, 4, 6, 8, 12][choice];
            db.push(flip(&mut rng, q, flips));
        }
    }
    while db.len() < db_size {
        let bits = rng.below(120) as u32;
        db.push(random_fp(&mut rng, bits));
    }
    // Shuffle so neighbours are not grouped by index.
    for i in (1..db.len()).rev() {
        db.swap(i, rng.below(i as u64 + 1) as usize);
    }
    let prepared = prepared(&db);
    let ix = Indexes {
        sorted: prepared.clone().into_population_sorted(),
        prepared,
    };
    let mut out = BufWriter::new(io::stdout().lock());
    for fp in &db {
        writeln!(out, "D {}", hex(fp))?;
    }
    for q in &queries {
        let mut thresholds = vec![0.0, 0.35, 0.7, 0.85, 1.0];
        // Scores of a few database entries, and the doubles next to them.
        for _ in 0..3 {
            let s = tanimoto(q, &db[rng.below(db.len() as u64) as usize]);
            thresholds.extend([s, next_up(s), next_down(s)]);
        }
        let best = db.iter().map(|d| tanimoto(q, d)).filter(|&s| s < 1.0).fold(0.0, f64::max);
        thresholds.extend([best, next_up(best), next_down(best)]);
        thresholds.retain(|t| (0.0..=1.0).contains(t));
        emit_searches(&mut out, &ix, q, &thresholds, &[1, 5, 16, 17, 100])?;
    }
    out.flush()
}

fn small() -> io::Result<()> {
    // Eight bit positions, two in each of four 128-bit blocks, at the same
    // offsets, so the parity fold merges them.
    const BITS: [usize; 8] = [3, 70, 131, 198, 259, 326, 387, 454];
    let pattern = |m: usize| {
        let mut fp = BitVec2048::new();
        for (j, &b) in BITS.iter().enumerate() {
            if m >> j & 1 == 1 {
                fp.set(b);
            }
        }
        fp
    };
    let db: Vec<_> = (0..16 * 256).map(|i| pattern(i % 256)).collect();
    let prepared = prepared(&db);
    let ix = Indexes {
        sorted: prepared.clone().into_population_sorted(),
        prepared,
    };
    // Every score i / u with u <= 16, and the doubles on either side.
    let mut thresholds = Vec::new();
    for u in 1..=16u32 {
        for i in 0..=u {
            let s = f64::from(i) / f64::from(u);
            thresholds.extend([s, next_up(s), next_down(s)]);
        }
    }
    thresholds.retain(|t| (0.0..=1.0).contains(t));
    thresholds.sort_by(f64::total_cmp);
    thresholds.dedup();
    let mut out = BufWriter::new(io::stdout().lock());
    for fp in &db {
        writeln!(out, "D {}", hex(fp))?;
    }
    for m in 0..256 {
        emit_searches(&mut out, &ix, &pattern(m), &thresholds, &[1, 20])?;
    }
    out.flush()
}

fn main() -> io::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let arg = |i: usize, default: u64| args.get(i).and_then(|s| s.parse().ok()).unwrap_or(default);
    match args.get(1).map(String::as_str) {
        Some("search") => search(arg(2, 1), arg(3, 5000) as usize, arg(4, 256) as usize),
        Some("small") => small(),
        Some("delta") => delta::run(arg(2, 1), arg(3, 2000) as usize),
        _ => {
            eprintln!("usage: fp-diff-harness search SEED DB QUERIES | small | delta SEED CASES");
            std::process::exit(2)
        }
    }
}
