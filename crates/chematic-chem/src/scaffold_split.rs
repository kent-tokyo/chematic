//! Deterministic partitioning of molecules by their Bemis–Murcko scaffold.
//!
//! Ringless molecules share the empty scaffold and are kept together. The
//! split operates on complete molecules; parsing and rejected input handling
//! belong to the caller. Fractions are targets, not guaranteed proportions.

use std::collections::BTreeMap;

use chematic_core::Molecule;
use chematic_smiles::canonical_smiles_stable_key;

use crate::scaffold::murcko_scaffold;

/// A split and its requested and actual sizes, in train/validation/test order.
#[derive(Debug, Clone, PartialEq)]
pub struct ScaffoldSplit {
    /// Input indices in each partition, sorted in input order.
    pub partitions: [Vec<usize>; 3],
    /// Requested fractional sizes.
    pub fractions: [f64; 3],
    /// Number of distinct scaffold groups.
    pub scaffold_count: usize,
}

/// An invalid configuration or a scaffold outside the stable-key domain.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum ScaffoldSplitError {
    /// Fractions must be finite, nonnegative, and sum to one.
    InvalidFractions,
    /// The scaffold for this input could not be represented by a stable key.
    UnsupportedScaffold { index: usize },
}

/// Partition molecules by scaffold. Groups are assigned largest first to the
/// partition with the largest remaining target capacity. Seed affects ties
/// between scaffold groups. Equal inputs and options yield equal results.
///
/// Scaffold identity uses `canonical_smiles_stable_key` and inherits its
/// documented domain and limitations. This is not a universal identity key.
/// Scaffold extraction can differ from RDKit on some phosphorus and sulfur
/// radicals; see `validation/results/scaffold-ps-2026-12-09`.
pub fn scaffold_split(
    molecules: &[Molecule],
    fractions: [f64; 3],
    seed: u64,
) -> Result<ScaffoldSplit, ScaffoldSplitError> {
    if fractions
        .iter()
        .any(|f| !f.is_finite() || *f < 0.0 || *f > 1.0)
        || (fractions.iter().sum::<f64>() - 1.0).abs() > 1e-9
    {
        return Err(ScaffoldSplitError::InvalidFractions);
    }
    let mut groups: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (index, mol) in molecules.iter().enumerate() {
        let scaffold = murcko_scaffold(mol);
        let key = if scaffold.atom_count() == 0 {
            String::new()
        } else {
            canonical_smiles_stable_key(&scaffold)
                .ok_or(ScaffoldSplitError::UnsupportedScaffold { index })?
        };
        groups.entry(key).or_default().push(index);
    }
    let scaffold_count = groups.len();
    let mut groups: Vec<_> = groups.into_iter().collect();
    // Fixed FNV-1a, rather than RandomState, keeps ordering portable.
    let hash = |key: &str| {
        key.bytes().fold(0xcbf29ce484222325u64 ^ seed, |h, b| {
            (h ^ u64::from(b)).wrapping_mul(0x100000001b3)
        })
    };
    groups.sort_by(|a, b| {
        b.1.len()
            .cmp(&a.1.len())
            .then_with(|| hash(&a.0).cmp(&hash(&b.0)))
            .then_with(|| a.0.cmp(&b.0))
    });
    let mut partitions: [Vec<usize>; 3] = Default::default();
    for (_, group) in groups {
        let target = (0..3)
            .filter(|&i| fractions[i] > 0.0)
            .max_by(|&a, &b| {
                let remaining =
                    |i: usize| fractions[i] * molecules.len() as f64 - partitions[i].len() as f64;
                remaining(a)
                    .total_cmp(&remaining(b))
                    .then_with(|| b.cmp(&a))
            })
            .expect("valid fractions include a positive value");
        partitions[target].extend(group);
    }
    for partition in &mut partitions {
        partition.sort_unstable();
    }
    Ok(ScaffoldSplit {
        partitions,
        fractions,
        scaffold_count,
    })
}
