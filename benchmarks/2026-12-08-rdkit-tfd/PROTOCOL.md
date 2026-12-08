# RDKit-compatible torsion fingerprint deviation: pre-registered check

Written and committed before the held-out sets below were run.

## What is checked

chematic's port of RDKit 2026.09.3 `rdkit.Chem.TorsionFingerprints`
(Python `Mol.rdkit_tfd_matrix`, `rdkit_tfd`, `rdkit_torsion_lists`,
`rdkit_torsion_weights`; Rust `chematic_3d::rdkit_tfd*`), against
`TorsionFingerprints.GetTFDMatrix` under four settings: default,
`useWeights=False`, `maxDev='spec'` and `ignoreColinearBonds=False`.

RDKit's `CalculateTFD` adds with Python's built-in `sum()`, which is
compensated (Neumaier) from Python 3.12 on; chematic follows 3.12+. On older
Pythons RDKit's results can differ in the last bit.

## Development set (already seen)

* `validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi` rows 0-1199
  (RDKit `AddHs`, 2-3 ETKDGv3 conformers, seed 0xF00D): 1,188 embedded
  molecules × 4 settings, all equal after the fixes below.
* 31 hand-picked edge molecules (no torsions, triple bonds, cumulenes,
  macrocycles, cages, salts, disconnected): equal, including the 5 that both
  refuse (RDKit raises `IndexError` when no central bond exists).

Before this protocol was written the development runs found three causes of
difference, all fixed: ring order (RDKit 2026.09 `GetSymmSSSR` returns the
relevant cycles normalised by `RingUtils::normalizeRing` and sorted by size,
then lexicographically), RDKit's SMILES bond order for neighbour lists, and
Python 3.12's compensated `sum()`.

## Held-out sets (not yet run for TFD)

* **T1**: `validation/benchmark_corpora/rdkit-js-browser-candidates-v1.smi`
  rows 1000-1999 (never used in this thread; rows 0-999 were used for the
  descriptor and shape checks).
* **T2**: `validation/benchmark_corpora/pdb-recent-ligands-2026h2-v2.sdf`,
  all 300 records (used today for descriptors and shapes, never for TFD),
  read without hydrogens, then RDKit `AddHs`.

Each molecule gets five ETKDGv3 conformers (seed 0xF00D); molecules with
fewer than two conformers are skipped and counted.

## Procedure

`scripts/benchmarks/bench_rdkit_tfd.py`; RDKit 2026.09.3 from PyPI, Python
3.13, chematic built from the commit under test.

## Pass criterion

For every molecule and setting: both refuse, or every entry of the TFD
matrix is equal to RDKit's (exact float equality). Any difference is
reported as found with its cause; the sets are then used.
