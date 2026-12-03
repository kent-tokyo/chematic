//! RDKit's synthetic accessibility score as its C++ `calcSAScore` computes
//! it (`rdMolDescriptors.CalcSAScore`, merged into RDKit master for the
//! release after 2026.09): Ertl & Schuffenhauer, *J. Cheminf.* 2009, 1, 8,
//! as implemented in RDKit's `Contrib/SA_Score/sascorer.py`, with that
//! release's two changes:
//!
//! - stereocentres are RDKit's new perception's potential tetrahedral
//!   centres (`findPotentialStereo`), not the legacy ones;
//! - above 8 the score is smoothed with `8 + ln(s - 7)`, continuous at 8,
//!   instead of `8 + ln(s - 8)`, which sent scores just over 8 to about 1
//!   (RDKit issue 8251).
//!
//! The score needs RDKit's fragment-contribution table (705,292 Morgan
//! radius-2 environment ids, from `Contrib/SA_Score/fpscores.pkl.gz`,
//! BSD-3, Copyright (c) 2013 Novartis Institutes for BioMedical Research
//! Inc.). With the `rdkit-sa-score-table` cargo feature (on in the Python
//! package) a compact copy (2.9 MB, `data/rdkit_sascore_fragments.bin`) is
//! built in and [`rdkit_sa_score`] uses it; otherwise load RDKit's own
//! `Data/SA_Score/fpscores.bin` with [`SaScoreTable::from_rdkit_bin`] and
//! call [`rdkit_sa_score_with_table`].
//!
//! [`crate::sa_score`] is chematic's own, older approximation and is not
//! changed.

use chematic_core::Molecule;

/// Contribution of a fragment missing from the table (RDKit's
/// `SAScoreFragmentTable::defaultScore`).
pub const SA_SCORE_DEFAULT_FRAGMENT_SCORE: f64 = -4.0;

/// Why an RDKit SA score could not be computed.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum RdkitSaScoreError {
    /// RDKit raises for an empty molecule.
    EmptyMolecule,
    /// The fragment table bytes are not a valid table.
    InvalidTable(String),
    /// No table was built in (the `rdkit-sa-score-table` feature is off).
    NoBuiltInTable,
    /// The molecule is outside what chematic's RDKit ports model.
    Unsupported(String),
}

impl std::fmt::Display for RdkitSaScoreError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::EmptyMolecule => write!(f, "SA score is not defined for an empty molecule"),
            Self::InvalidTable(why) => write!(f, "invalid SA score fragment table: {why}"),
            Self::NoBuiltInTable => write!(
                f,
                "no built-in SA score fragment table (enable the rdkit-sa-score-table feature \
                 or load one with SaScoreTable::from_rdkit_bin)"
            ),
            Self::Unsupported(why) => write!(f, "unsupported molecule: {why}"),
        }
    }
}

impl std::error::Error for RdkitSaScoreError {}

/// RDKit's SA score fragment table: Morgan bit id -> contribution.
#[derive(Debug, Clone, PartialEq)]
pub struct SaScoreTable {
    scores: Vec<f32>,
    keys: Vec<u32>,
    index: Vec<u16>,
}

fn u32_at(data: &[u8], off: usize) -> Option<u32> {
    data.get(off..off + 4)
        .map(|b| u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
}

fn invalid(why: &str) -> RdkitSaScoreError {
    RdkitSaScoreError::InvalidTable(why.to_string())
}

impl SaScoreTable {
    /// Read RDKit's `Data/SA_Score/fpscores.bin` (magic `RDSASCR1`).
    pub fn from_rdkit_bin(data: &[u8]) -> Result<Self, RdkitSaScoreError> {
        if data.get(..8) != Some(b"RDSASCR1".as_slice()) {
            return Err(invalid("bad magic"));
        }
        let (n_scores, n_keys) = Self::header(data)?;
        let expected = 16 + n_scores * 4 + n_keys * 6;
        if data.len() != expected {
            return Err(invalid("size does not match the header"));
        }
        let scores = Self::scores(data, n_scores);
        let keys_at = 16 + 4 * n_scores;
        let keys = (0..n_keys)
            .map(|i| u32_at(data, keys_at + 4 * i).unwrap_or(0))
            .collect();
        let index = Self::index(data, keys_at + 4 * n_keys, n_keys);
        Self::checked(scores, keys, index)
    }

    /// Read chematic's compact copy (magic `CMSASC01`, written by
    /// `scripts/generators/build_rdkit_sascore_table.py`).
    pub fn from_compact(data: &[u8]) -> Result<Self, RdkitSaScoreError> {
        if data.get(..8) != Some(b"CMSASC01".as_slice()) {
            return Err(invalid("bad magic"));
        }
        let (n_scores, n_keys) = Self::header(data)?;
        let index_at = 16 + 4 * n_scores;
        let mut pos = index_at + 2 * n_keys;
        if data.len() < pos {
            return Err(invalid("truncated"));
        }
        let scores = Self::scores(data, n_scores);
        let index = Self::index(data, index_at, n_keys);
        let mut keys = Vec::with_capacity(n_keys);
        let mut key: u64 = 0;
        for _ in 0..n_keys {
            let (mut delta, mut shift) = (0u64, 0u32);
            loop {
                let byte = *data.get(pos).ok_or_else(|| invalid("truncated keys"))?;
                pos += 1;
                if shift > 28 {
                    return Err(invalid("key delta overflow"));
                }
                delta |= u64::from(byte & 0x7F) << shift;
                shift += 7;
                if byte & 0x80 == 0 {
                    break;
                }
            }
            key += delta;
            keys.push(u32::try_from(key).map_err(|_| invalid("key overflow"))?);
        }
        if pos != data.len() {
            return Err(invalid("trailing bytes"));
        }
        Self::checked(scores, keys, index)
    }

    fn header(data: &[u8]) -> Result<(usize, usize), RdkitSaScoreError> {
        match (u32_at(data, 8), u32_at(data, 12)) {
            (Some(s), Some(k)) => Ok((s as usize, k as usize)),
            _ => Err(invalid("truncated header")),
        }
    }

    fn scores(data: &[u8], n: usize) -> Vec<f32> {
        (0..n)
            .map(|i| f32::from_bits(u32_at(data, 16 + 4 * i).unwrap_or(0)))
            .collect()
    }

    fn index(data: &[u8], at: usize, n: usize) -> Vec<u16> {
        (0..n)
            .map(|i| {
                data.get(at + 2 * i..at + 2 * i + 2)
                    .map_or(0, |b| u16::from_le_bytes([b[0], b[1]]))
            })
            .collect()
    }

    fn checked(
        scores: Vec<f32>,
        keys: Vec<u32>,
        index: Vec<u16>,
    ) -> Result<Self, RdkitSaScoreError> {
        if !keys.windows(2).all(|w| w[0] < w[1]) {
            return Err(invalid("keys are not sorted"));
        }
        if index.iter().any(|&i| usize::from(i) >= scores.len()) {
            return Err(invalid("score index out of range"));
        }
        Ok(Self {
            scores,
            keys,
            index,
        })
    }

    /// Number of fragment ids in the table.
    pub fn len(&self) -> usize {
        self.keys.len()
    }

    /// Whether the table has no fragments.
    pub fn is_empty(&self) -> bool {
        self.keys.is_empty()
    }

    /// Contribution of Morgan bit `bit_id`, or
    /// [`SA_SCORE_DEFAULT_FRAGMENT_SCORE`] when it is not in the table.
    pub fn score(&self, bit_id: u32) -> f64 {
        match self.keys.binary_search(&bit_id) {
            Ok(i) => f64::from(self.scores[usize::from(self.index[i])]),
            Err(_) => SA_SCORE_DEFAULT_FRAGMENT_SCORE,
        }
    }

    /// The table built in with the `rdkit-sa-score-table` feature.
    pub fn built_in() -> Result<&'static SaScoreTable, RdkitSaScoreError> {
        #[cfg(feature = "rdkit-sa-score-table")]
        {
            static TABLE: std::sync::OnceLock<SaScoreTable> = std::sync::OnceLock::new();
            const DATA: &[u8] = include_bytes!("../data/rdkit_sascore_fragments.bin");
            Ok(TABLE.get_or_init(|| {
                SaScoreTable::from_compact(DATA).expect("built-in SA score table is valid")
            }))
        }
        #[cfg(not(feature = "rdkit-sa-score-table"))]
        {
            Err(RdkitSaScoreError::NoBuiltInTable)
        }
    }
}

/// RDKit's SA score (1 easy .. 10 hard) with the built-in fragment table.
pub fn rdkit_sa_score(mol: &Molecule) -> Result<f64, RdkitSaScoreError> {
    rdkit_sa_score_with_table(mol, SaScoreTable::built_in()?)
}

/// RDKit's SA score with an explicit fragment table (RDKit's
/// `calcSAScore(mol, table)`).
pub fn rdkit_sa_score_with_table(
    mol: &Molecule,
    table: &SaScoreTable,
) -> Result<f64, RdkitSaScoreError> {
    let terms = chematic_smiles::with_rdkit_model_molecule(mol, |model| {
        let view = crate::descriptors::descriptor_aromaticity(model);
        sa_terms(mol, &view, table)
    })?;
    Ok(terms.score())
}

/// The terms `calcSAScore` combines.
#[derive(Debug, Clone, Copy, PartialEq)]
struct SaTerms {
    fragment: f64,
    atoms: usize,
    bits: usize,
    chiral: usize,
    spiro: usize,
    bridgeheads: usize,
    macrocycles: usize,
}

fn sa_terms(
    input: &Molecule,
    view: &Molecule,
    table: &SaScoreTable,
) -> Result<SaTerms, RdkitSaScoreError> {
    let atoms = view.atom_count();
    if atoms == 0 {
        return Err(RdkitSaScoreError::EmptyMolecule);
    }
    let unsupported = |e: &dyn std::fmt::Display| RdkitSaScoreError::Unsupported(e.to_string());
    let fp =
        chematic_fp::rdkit_morgan_fingerprint(view, &chematic_fp::RdkitMorganConfig::default())
            .map_err(|e| unsupported(&e))?;
    // RDKit sums over the sparse vector's elements in bit-id order.
    let mut bits: Vec<(u32, u32)> = fp.sparse_counts.into_iter().collect();
    bits.sort_unstable();
    let (mut sum, mut n) = (0.0f64, 0u64);
    for &(bit, count) in &bits {
        n += u64::from(count);
        sum += table.score(bit) * f64::from(count);
    }
    let fragment = if n == 0 { 0.0 } else { sum / n as f64 };
    let chiral = chematic_smiles::rdkit::rdkit_potential_tetrahedral_count(input)
        .map_err(|e| unsupported(&e))?;
    let macrocycles = crate::descriptors::rdkit_ring_list(view)
        .iter()
        .filter(|ring| ring.len() > 8)
        .count();
    Ok(SaTerms {
        fragment,
        atoms,
        bits: bits.len(),
        chiral,
        spiro: crate::descriptors::num_spiro_atoms(view),
        bridgeheads: crate::bridgeheads::num_bridgehead_atoms_v3(view),
        macrocycles,
    })
}

impl SaTerms {
    fn score(&self) -> f64 {
        let n = self.atoms as f64;
        let size = n.powf(1.005) - n;
        let stereo = ((self.chiral + 1) as f64).log10();
        let spiro = ((self.spiro + 1) as f64).log10();
        let bridge = ((self.bridgeheads + 1) as f64).log10();
        let macrocycle = if self.macrocycles > 0 {
            2f64.log10()
        } else {
            0.0
        };
        let complexity = -(size + stereo + spiro + bridge + macrocycle);
        let symmetry = if self.atoms > self.bits {
            (n / self.bits as f64).ln() * 0.5
        } else {
            0.0
        };
        const RAW_MIN: f64 = -4.0;
        const RAW_MAX: f64 = 2.5;
        let raw = self.fragment + complexity + symmetry;
        let mut sa = 11.0 - (raw - RAW_MIN + 1.0) / (RAW_MAX - RAW_MIN) * 9.0;
        if sa > 8.0 {
            sa = 8.0 + (sa - 7.0).ln();
        }
        sa.clamp(1.0, 10.0)
    }
}

#[cfg(test)]
#[path = "rdkit_sa_score_tests.rs"]
mod tests;
