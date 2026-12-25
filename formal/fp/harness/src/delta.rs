//! `delta SEED CASES`: exercises `write_delta` / `apply_delta` on
//! `DynamicFingerprintIndex` for `fp-check delta`.
//!
//! Each case builds a base index by pushes, removals and compactions, then a
//! target (from the base, from a diverged copy, or an older state), and prints
//! both states, what `write_delta` did, and what `apply_delta` returned. It
//! then tampers with the delta (fixing the checksum, so only the logical checks
//! can refuse it) and prints what `apply_delta` did with that.
//!
//! Lines: `B`/`T` state, `D err` or `D <delta>`, `R err` or `R <state>`,
//! `S 0|1` (restored snapshot and search equal the target's), `M <delta>`.
//! A state is `<next> <id:live:fp,...>`; a delta is
//! `<next> <deleted,...> <pruned,...> <id:live:fp,...>`; `-` is empty.
use std::collections::HashMap;
use std::io::{self, BufWriter, Write};

use chematic_core::Molecule;
use chematic_fp::ecfp4;
use chematic_fp::search::{DynamicFingerprintIndex, FpType};
use sha2::{Digest, Sha256};

use super::Rng;

const SMILES: [&str; 12] = [
    "C", "CC", "CCO", "CCN", "c1ccccc1", "c1ccncc1", "CC(=O)O", "CC(C)C", "OCCO", "CCS", "FC(F)F",
    "Nc1ccccc1",
];

/// A large base makes the population buckets appear (from 4096 entries).
const BUCKETS: usize = 4096;
const LIMIT: usize = 1 << 20;

struct Pool {
    molecules: Vec<Molecule>,
    keys: HashMap<[u8; 256], usize>,
    bytes: Vec<[u8; 256]>,
}

impl Pool {
    fn new() -> Self {
        let molecules: Vec<_> = SMILES
            .iter()
            .map(|s| chematic_smiles::parse(s).unwrap())
            .collect();
        let mut pool = Pool {
            molecules,
            keys: HashMap::new(),
            bytes: Vec::new(),
        };
        for i in 0..pool.molecules.len() {
            let bytes = ecfp4(&pool.molecules[i]).to_le_bytes();
            pool.key(bytes);
        }
        pool
    }

    fn key(&mut self, bytes: [u8; 256]) -> usize {
        let next = self.keys.len();
        let k = *self.keys.entry(bytes).or_insert(next);
        if k == next {
            self.bytes.push(bytes);
        }
        k
    }
}

/// An index and the fingerprint key of every ID it was ever given.
#[derive(Clone)]
struct Shadow {
    index: DynamicFingerprintIndex,
    fps: HashMap<u64, usize>,
}

impl Shadow {
    fn push(&mut self, pool: &mut Pool, m: usize) {
        let id = self.index.try_push(&pool.molecules[m]).unwrap();
        let key = pool.key(ecfp4(&pool.molecules[m]).to_le_bytes());
        self.fps.insert(id as u64, key);
    }

    fn edit(&mut self, pool: &mut Pool, rng: &mut Rng, ops: u64) {
        for _ in 0..ops {
            match rng.below(10) {
                0..=4 => {
                    let m = rng.below(pool.molecules.len() as u64) as usize;
                    self.push(pool, m);
                }
                5..=8 => {
                    let (next, _) = slots(&self.index);
                    if next > 0 {
                        // Mostly recent IDs, so large indexes change too.
                        let span = next.min(24);
                        self.index.remove((next - 1 - rng.below(span)) as usize);
                    }
                }
                _ => {
                    self.index.compact();
                }
            }
        }
    }
}

/// `(next, [(id, live)])` read from the snapshot bytes.
fn slots(index: &DynamicFingerprintIndex) -> (u64, Vec<(u64, bool)>) {
    let mut s = Vec::new();
    index.write_snapshot(&mut s).unwrap();
    let u = |at: usize| u64::from_le_bytes(s[at..at + 8].try_into().unwrap());
    let next = u(8);
    let count = u(16) as usize;
    let slots = (0..count)
        .map(|i| (u(24 + 9 * i), s[24 + 9 * i + 8] == 1))
        .collect();
    (next, slots)
}

fn join(items: Vec<String>) -> String {
    if items.is_empty() {
        "-".into()
    } else {
        items.join(",")
    }
}

fn state(shadow: &Shadow) -> String {
    let (next, slots) = slots(&shadow.index);
    let items = slots
        .iter()
        .map(|&(id, live)| format!("{id}:{}:{}", u8::from(live), shadow.fps[&id]))
        .collect();
    format!("{next} {}", join(items))
}

/// A parsed CHDDEL01 delta.
#[derive(Clone)]
struct Delta {
    base: [u8; 32],
    next: u64,
    deleted: Vec<u64>,
    pruned: Vec<u64>,
    added: Vec<(u64, bool, [u8; 256])>,
}

impl Delta {
    fn parse(data: &[u8]) -> Self {
        let mut at = 8;
        let base: [u8; 32] = data[at..at + 32].try_into().unwrap();
        at += 32;
        let u = |at: &mut usize| {
            let v = u64::from_le_bytes(data[*at..*at + 8].try_into().unwrap());
            *at += 8;
            v
        };
        let next = u(&mut at);
        let (nd, np, na) = (u(&mut at), u(&mut at), u(&mut at));
        let deleted = (0..nd).map(|_| u(&mut at)).collect();
        let pruned = (0..np).map(|_| u(&mut at)).collect();
        let added = (0..na)
            .map(|_| {
                let id = u(&mut at);
                let live = data[at] == 1;
                at += 1;
                let fp = data[at..at + 256].try_into().unwrap();
                at += 256;
                (id, live, fp)
            })
            .collect();
        assert_eq!(at + 32, data.len(), "delta layout");
        Delta {
            base,
            next,
            deleted,
            pruned,
            added,
        }
    }

    fn bytes(&self) -> Vec<u8> {
        let mut out = b"CHDDEL01".to_vec();
        out.extend_from_slice(&self.base);
        for v in [
            self.next,
            self.deleted.len() as u64,
            self.pruned.len() as u64,
            self.added.len() as u64,
        ] {
            out.extend_from_slice(&v.to_le_bytes());
        }
        for &id in self.deleted.iter().chain(&self.pruned) {
            out.extend_from_slice(&id.to_le_bytes());
        }
        for (id, live, fp) in &self.added {
            out.extend_from_slice(&id.to_le_bytes());
            out.push(u8::from(*live));
            out.extend_from_slice(fp);
        }
        let digest = Sha256::digest(&out);
        out.extend_from_slice(&digest);
        out
    }

    fn line(&self, pool: &mut Pool) -> String {
        let ids = |v: &[u64]| join(v.iter().map(u64::to_string).collect());
        let added = self
            .added
            .iter()
            .map(|&(id, live, fp)| format!("{id}:{}:{}", u8::from(live), pool.key(fp)))
            .collect();
        format!(
            "{} {} {} {}",
            self.next,
            ids(&self.deleted),
            ids(&self.pruned),
            join(added)
        )
    }

    /// One random change to one field.
    fn tamper(&mut self, rng: &mut Rng, base_next: u64, pool: &Pool) {
        let some_id = |rng: &mut Rng| rng.below(base_next + 4);
        let fp = pool.bytes[rng.below(pool.bytes.len() as u64) as usize];
        match rng.below(8) {
            0 => self.next = some_id(rng),
            1 => self.next = self.next.saturating_sub(1),
            2 => insert(&mut self.deleted, rng, some_id),
            3 => insert(&mut self.pruned, rng, some_id),
            4 => drop_one(&mut self.deleted, rng),
            5 => drop_one(&mut self.pruned, rng),
            6 => {
                let id = some_id(rng);
                let at = rng.below(self.added.len() as u64 + 1) as usize;
                self.added.insert(at, (id, rng.below(2) == 0, fp));
            }
            _ => drop_one(&mut self.added, rng),
        }
    }
}

/// Insert a random ID: usually in order, sometimes anywhere.
fn insert(v: &mut Vec<u64>, rng: &mut Rng, id: impl Fn(&mut Rng) -> u64) {
    let id = id(rng);
    let at = if rng.below(4) == 0 {
        rng.below(v.len() as u64 + 1) as usize
    } else {
        v.partition_point(|&x| x < id)
    };
    v.insert(at, id);
}

fn drop_one<T>(v: &mut Vec<T>, rng: &mut Rng) {
    if !v.is_empty() {
        v.remove(rng.below(v.len() as u64) as usize);
    }
}

/// Apply delta bytes to a copy of `base`; print `R`. Returns the result.
fn apply(
    out: &mut impl Write,
    base: &Shadow,
    delta: &Delta,
    bytes: &[u8],
    pool: &mut Pool,
) -> io::Result<Option<Shadow>> {
    let mut restored = base.clone();
    let before = state(base);
    match restored.index.apply_delta(bytes, LIMIT, LIMIT) {
        Ok(()) => {
            for &(id, _, fp) in &delta.added {
                restored.fps.insert(id, pool.key(fp));
            }
            writeln!(out, "R {}", state(&restored))?;
            Ok(Some(restored))
        }
        Err(_) => {
            // A refused delta must leave the index as it was.
            assert_eq!(before, state(&restored), "refused delta changed the index");
            writeln!(out, "R err")?;
            Ok(None)
        }
    }
}

fn same(a: &DynamicFingerprintIndex, b: &DynamicFingerprintIndex, pool: &Pool) -> bool {
    let snapshot = |i: &DynamicFingerprintIndex| {
        let mut v = Vec::new();
        i.write_snapshot(&mut v).unwrap();
        v
    };
    a.len() == b.len()
        && snapshot(a) == snapshot(b)
        && pool.molecules.iter().all(|m| {
            let q = ecfp4(m);
            a.search_fp_threshold(&q, 0.3, 50) == b.search_fp_threshold(&q, 0.3, 50)
        })
}

pub fn run(seed: u64, cases: usize) -> io::Result<()> {
    let mut rng = Rng(seed);
    let mut pool = Pool::new();
    let mut out = BufWriter::new(io::stdout().lock());
    for case in 0..cases {
        let mut base = Shadow {
            index: DynamicFingerprintIndex::new(FpType::Ecfp4),
            fps: HashMap::new(),
        };
        // A few large cases around the bucket threshold.
        if case % 500 == 0 {
            let size = BUCKETS - 8 + rng.below(16) as usize;
            for i in 0..size {
                base.push(&mut pool, i % SMILES.len());
            }
        }
        let ops = rng.below(14);
        base.edit(&mut pool, &mut rng, ops);
        let older = base.clone();
        let ops = rng.below(10);
        base.edit(&mut pool, &mut rng, ops);
        let kind = rng.below(6);
        let target = match kind {
            // The base moved backwards.
            0 => older.clone(),
            // A sibling branch: same IDs, possibly other fingerprints.
            1 => {
                let mut t = older.clone();
                let ops = rng.below(14);
                t.edit(&mut pool, &mut rng, ops);
                t
            }
            _ => {
                let mut t = base.clone();
                let ops = rng.below(14);
                t.edit(&mut pool, &mut rng, ops);
                t
            }
        };
        writeln!(out, "B {}", state(&base))?;
        writeln!(out, "T {}", state(&target))?;
        let mut bytes = Vec::new();
        if base.index.write_delta(&target.index, &mut bytes).is_err() {
            writeln!(out, "D err")?;
            continue;
        }
        let delta = Delta::parse(&bytes);
        assert_eq!(delta.bytes(), bytes, "delta layout");
        writeln!(out, "D {}", delta.line(&mut pool))?;
        match apply(&mut out, &base, &delta, &bytes, &mut pool)? {
            Some(restored) => writeln!(
                out,
                "S {}",
                u8::from(same(&restored.index, &target.index, &pool))
            )?,
            None => writeln!(out, "S 0")?,
        }
        let (base_next, _) = slots(&base.index);
        for _ in 0..6 {
            let mut bad = delta.clone();
            for _ in 0..1 + rng.below(2) {
                bad.tamper(&mut rng, base_next, &pool);
            }
            writeln!(out, "M {}", bad.line(&mut pool))?;
            apply(&mut out, &base, &bad, &bad.bytes(), &mut pool)?;
        }
    }
    out.flush()
}
