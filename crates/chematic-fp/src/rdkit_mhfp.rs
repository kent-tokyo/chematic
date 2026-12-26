//! RDKit-identical MHFP and SECFP (`rdMHFPFingerprint.MHFPEncoder`,
//! RDKit 2026.09 `MHFP.cpp`).
//!
//! The shingles are RDKit's own SMILES strings
//! ([`chematic_smiles::rdkit::rdkit_mhfp_shingling`]); each is hashed with
//! 32-bit FNV-1a. MHFP keeps, per permutation `j`, the minimum of
//! `(a_j * h + b_j) mod 2^32` over the shingle hashes `h`, with `a_j`, `b_j`
//! drawn from `boost::mt19937` seeded with `seed` exactly as the encoder's
//! constructor draws them. SECFP sets bit `h % length` for every shingle.
//!
//! RDKit writes a hydrogen the input spelled out (`[CH3]`, a molfile H
//! count) into the shingles, so the same molecule can get different
//! fingerprints from different spellings (RDKit discussion 9989).
//! [`RdkitMhfpOptions::normalize_hydrogens`] first rewrites the molecule as
//! RDKit's canonical SMILES and reads it back, which removes that
//! dependence; the result equals RDKit's value for that SMILES.

use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

use chematic_core::Molecule;
use chematic_smiles::RdkitSmilesError;
use chematic_smiles::rdkit::{RdkitMhfpShinglingParams, rdkit_mhfp_shingling};

use crate::bitvec::BitVecN;

/// Shingling options of `EncodeMol` / `EncodeSECFPMol` plus chematic's
/// opt-in hydrogen normalization. The default is RDKit's Python default.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct RdkitMhfpOptions {
    /// `radius`, `rings`, `isomeric`, `kekulize`, `min_radius`.
    pub shingling: RdkitMhfpShinglingParams,
    /// Rewrite the molecule as RDKit's canonical SMILES first, so explicit
    /// hydrogen spellings do not change the fingerprint (chematic option,
    /// default false = RDKit's behaviour).
    pub normalize_hydrogens: bool,
}

/// 32-bit FNV-1a (`FNV::hash` in `MHFP.h`).
fn fnv1a32(s: &str) -> u32 {
    let mut h: u32 = 0x811C_9DC5;
    for &b in s.as_bytes() {
        h = (u32::from(b) ^ h).wrapping_mul(0x0100_0193);
    }
    h
}

/// `boost::mt19937` (the standard 32-bit Mersenne Twister).
struct Mt19937 {
    state: [u32; 624],
    index: usize,
}

impl Mt19937 {
    fn new(seed: u32) -> Self {
        let mut state = [0u32; 624];
        state[0] = seed;
        for i in 1..624 {
            state[i] = 1_812_433_253u32
                .wrapping_mul(state[i - 1] ^ (state[i - 1] >> 30))
                .wrapping_add(i as u32);
        }
        Self { state, index: 624 }
    }

    fn next_u32(&mut self) -> u32 {
        if self.index >= 624 {
            for i in 0..624 {
                let y = (self.state[i] & 0x8000_0000) | (self.state[(i + 1) % 624] & 0x7fff_ffff);
                let mut v = self.state[(i + 397) % 624] ^ (y >> 1);
                if y & 1 != 0 {
                    v ^= 0x9908_b0df;
                }
                self.state[i] = v;
            }
            self.index = 0;
        }
        let mut y = self.state[self.index];
        self.index += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^ (y >> 18)
    }

    /// `uniform_int_distribution<uint32_t>(1, 2^32 - 1)`: boost rejects the
    /// engine's maximum and adds one.
    fn draw_a(&mut self) -> u32 {
        loop {
            let x = self.next_u32();
            if x != u32::MAX {
                return x + 1;
            }
        }
    }
}

/// The permutations of `MHFPEncoder(n_permutations, seed)`.
#[derive(Debug)]
struct Permutations {
    a: Vec<u32>,
    b: Vec<u32>,
}

impl Permutations {
    fn new(n: usize, seed: u32) -> Self {
        let mut rng = Mt19937::new(seed);
        let mut a = vec![0u32; n];
        let mut b = vec![0u32; n];
        for i in 0..n {
            let mut x = rng.draw_a();
            // `uniform_int_distribution(0, 2^32 - 1)` is the engine output.
            let mut y = rng.next_u32();
            while a.contains(&x) {
                x = rng.draw_a();
            }
            // RDKit redraws a duplicate `b` from the `a` distribution, and
            // compares against the whole (zero-filled) vector.
            while b.contains(&y) {
                y = rng.draw_a();
            }
            a[i] = x;
            b[i] = y;
        }
        Self { a, b }
    }
}

type PermutationCache = Mutex<HashMap<(usize, u32), Arc<Permutations>>>;

fn permutations(n: usize, seed: u32) -> Arc<Permutations> {
    static CACHE: OnceLock<PermutationCache> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    if let Some(p) = cache.lock().expect("mhfp cache").get(&(n, seed)) {
        return Arc::clone(p);
    }
    let p = Arc::new(Permutations::new(n, seed));
    let mut guard = cache.lock().expect("mhfp cache");
    if guard.len() >= 16 {
        guard.clear();
    }
    Arc::clone(guard.entry((n, seed)).or_insert(p))
}

/// The shingles `EncodeMol` / `EncodeSECFPMol` hash for `mol`.
pub fn rdkit_mhfp_shingles(
    mol: &Molecule,
    options: &RdkitMhfpOptions,
) -> Result<Vec<String>, RdkitSmilesError> {
    if options.normalize_hydrogens && mol.atom_count() > 0 {
        let smiles =
            chematic_smiles::rdkit_smiles(mol, &chematic_smiles::RdkitSmilesParams::default())?;
        let reread = chematic_smiles::parse(&smiles)
            .map_err(|e| RdkitSmilesError::Unsupported(format!("re-reading {smiles}: {e}")))?;
        return rdkit_mhfp_shingling(&reread, &options.shingling);
    }
    rdkit_mhfp_shingling(mol, &options.shingling)
}

/// `MHFPEncoder(n_permutations, seed).FromStringArray(shingles)`.
pub fn rdkit_mhfp_from_shingles(shingles: &[String], n_permutations: usize, seed: u32) -> Vec<u32> {
    let perms = permutations(n_permutations, seed);
    // A repeated shingle does not change a minimum.
    let mut hashes: Vec<u32> = shingles.iter().map(|s| fnv1a32(s)).collect();
    hashes.sort_unstable();
    hashes.dedup();
    let mut mh = vec![u32::MAX; n_permutations];
    // C++ computes `perms_a_[j] * hashi + perms_b_[j]` in 32 bits; the
    // modulo by the Mersenne prime 2^61 - 1 is then a no-op.
    let permuted = |h: u32, a: u32, b: u32| a.wrapping_mul(h).wrapping_add(b);
    let (fours, rest) = hashes.as_chunks::<4>();
    for &[h0, h1, h2, h3] in fours {
        for ((slot, &a), &b) in mh.iter_mut().zip(&perms.a).zip(&perms.b) {
            let low = permuted(h0, a, b).min(permuted(h1, a, b));
            let high = permuted(h2, a, b).min(permuted(h3, a, b));
            *slot = (*slot).min(low.min(high));
        }
    }
    for &h in rest {
        for ((slot, &a), &b) in mh.iter_mut().zip(&perms.a).zip(&perms.b) {
            *slot = (*slot).min(permuted(h, a, b));
        }
    }
    mh
}

/// `MHFPEncoder(n_permutations, seed).EncodeMol(mol, radius, rings,
/// isomeric, kekulize, min_radius)` for `mol = Chem.MolFromSmiles(s)`
/// (RDKit 2026.09). RDKit's Python defaults are `n_permutations = 2048`,
/// `seed = 42`.
///
/// ```
/// let mol = chematic_smiles::parse("CC(=O)O").unwrap();
/// let fp = chematic_fp::rdkit_mhfp(&mol, 2048, 42, &Default::default()).unwrap();
/// assert_eq!(fp.len(), 2048);
/// ```
pub fn rdkit_mhfp(
    mol: &Molecule,
    n_permutations: usize,
    seed: u32,
    options: &RdkitMhfpOptions,
) -> Result<Vec<u32>, RdkitSmilesError> {
    let shingles = rdkit_mhfp_shingles(mol, options)?;
    Ok(rdkit_mhfp_from_shingles(&shingles, n_permutations, seed))
}

/// `MHFPEncoder.EncodeSECFPMol(mol, radius, rings, isomeric, kekulize,
/// min_radius, length)` (RDKit 2026.09; the encoder's permutations play
/// no part). RDKit's Python default `length` is 2048.
///
/// ```
/// let mol = chematic_smiles::parse("c1ccccc1O").unwrap();
/// let fp = chematic_fp::rdkit_secfp(&mol, 2048, &Default::default()).unwrap();
/// assert!(fp.popcount() > 0);
/// ```
pub fn rdkit_secfp(
    mol: &Molecule,
    length: usize,
    options: &RdkitMhfpOptions,
) -> Result<BitVecN, RdkitSmilesError> {
    if length == 0 {
        return Err(RdkitSmilesError::Unsupported(
            "SECFP length must be positive".into(),
        ));
    }
    let shingles = rdkit_mhfp_shingles(mol, options)?;
    let mut fp = BitVecN::new(length);
    for s in &shingles {
        fp.set(fnv1a32(s) as usize % length);
    }
    Ok(fp)
}

/// `MHFPEncoder.Distance(a, b)` subtracted from one: the fraction of
/// permutations whose minimum hashes agree (`1 - Distance`).
pub fn rdkit_mhfp_similarity(a: &[u32], b: &[u32]) -> f64 {
    if a.is_empty() || a.len() != b.len() {
        return 0.0;
    }
    let same = a.iter().zip(b).filter(|(x, y)| x == y).count();
    same as f64 / a.len() as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mt19937_matches_reference_output() {
        // std::mt19937 with the default seed 5489: the 10000th output is
        // 4123659995 (C++ standard [rand.predef]).
        let mut rng = Mt19937::new(5489);
        let mut last = 0;
        for _ in 0..10_000 {
            last = rng.next_u32();
        }
        assert_eq!(last, 4_123_659_995);
    }

    #[test]
    fn fnv1a32_reference_values() {
        assert_eq!(fnv1a32(""), 0x811C_9DC5);
        assert_eq!(fnv1a32("a"), 0xE40C_292C);
    }

    #[test]
    fn permutations_are_cached_and_distinct() {
        let p = permutations(64, 42);
        let q = permutations(64, 42);
        assert!(Arc::ptr_eq(&p, &q));
        let mut a = p.a.clone();
        a.sort_unstable();
        a.dedup();
        assert_eq!(a.len(), 64);
        assert!(p.a.iter().all(|&x| x != 0));
    }

    #[test]
    fn empty_shingling_gives_max_hashes() {
        assert_eq!(rdkit_mhfp_from_shingles(&[], 4, 42), vec![u32::MAX; 4]);
        assert_eq!(rdkit_mhfp_similarity(&[], &[]), 0.0);
        assert_eq!(rdkit_mhfp_similarity(&[1, 2], &[1, 3]), 0.5);
    }

    #[test]
    fn secfp_rejects_zero_length() {
        let mol = chematic_smiles::parse("CC").unwrap();
        assert!(rdkit_secfp(&mol, 0, &RdkitMhfpOptions::default()).is_err());
    }

    #[test]
    fn normalize_hydrogens_removes_spelling_dependence() {
        let opts = RdkitMhfpOptions {
            normalize_hydrogens: true,
            ..Default::default()
        };
        let a = chematic_smiles::parse("CC(=O)O").unwrap();
        let b = chematic_smiles::parse("[CH3]C(=O)[OH]").unwrap();
        assert_eq!(
            rdkit_mhfp(&a, 128, 42, &opts).unwrap(),
            rdkit_mhfp(&b, 128, 42, &opts).unwrap()
        );
        let c = chematic_smiles::parse("[cH]1[cH][cH][cH][cH]c1[OH]").unwrap();
        let d = chematic_smiles::parse("Oc1ccccc1").unwrap();
        assert_eq!(
            rdkit_secfp(&c, 2048, &opts).unwrap().to_le_bytes(),
            rdkit_secfp(&d, 2048, &opts).unwrap().to_le_bytes()
        );
        let empty = chematic_core::MoleculeBuilder::new().build();
        assert!(rdkit_mhfp_shingles(&empty, &opts).unwrap().is_empty());
    }

    #[test]
    fn grouped_hashes_equal_one_minimum_per_shingle() {
        let words = [
            "C", "CC", "C(C)O", "c1ccccc1", "O", "N", "CC", "C", "S", "[nH]", "Cl",
        ];
        let perms = permutations(32, 42);
        for len in 0..=words.len() {
            let shingles: Vec<String> = words[..len].iter().map(|w| w.to_string()).collect();
            let expected: Vec<u32> = (0..32)
                .map(|j| {
                    let permuted =
                        |s: &String| perms.a[j].wrapping_mul(fnv1a32(s)).wrapping_add(perms.b[j]);
                    shingles.iter().map(permuted).min().unwrap_or(u32::MAX)
                })
                .collect();
            assert_eq!(
                rdkit_mhfp_from_shingles(&shingles, 32, 42),
                expected,
                "{len}"
            );
        }
    }
}
