# RDKit-compatible 3D descriptor vectors: pre-registered check

Written and committed before the held-out sets below were run.

## What is checked

chematic's new ports of RDKit 2026.09.3 `rdMolDescriptors`:

| chematic (`Mol.` / Rust `chematic_3d::`) | RDKit | Values |
|---|---|---|
| `rdkit_autocorr3d` | `CalcAUTOCORR3D` | 80 |
| `rdkit_rdf` | `CalcRDF` | 210 |
| `rdkit_morse` | `CalcMORSE` | 224 |
| `rdkit_whim` (thresh 0.001) | `CalcWHIM` | 114 |
| `rdkit_getaway` (precision 2) | `CalcGETAWAY` | 273 |
| `rdkit_coulomb_matrix` | `CalcCoulombMat` | n × n |

## Development set (already seen)

`validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi` rows 0-299,
RDKit `AddHs` + `EmbedMolecule(randomSeed=0xF00D)`. 297 molecules embedded;
all six families matched every value before this protocol was written. The
only change made while looking at this set was the WHIM threshold default
(0.01 -> RDKit's Python default 0.001).

## Held-out sets (not yet run)

* **H1**: `validation/benchmark_corpora/pdb-recent-ligands-2026h2-v2.sdf`
  (sha256 `9a10f04e…2e83`), all 300 records, read with `removeHs=False`.
  Heavy atoms only, crystal-derived coordinates: exercises the
  implicit-hydrogen branch of RDKit's I-state weights.
* **H2**: `validation/benchmark_corpora/rdkit-js-browser-candidates-v1.smi`
  (sha256 `1bd06bd8…c98c`) rows 0-999, RDKit `AddHs` +
  `EmbedMolecule(randomSeed=0xF00D)`. These molecules are not in the 10k set.

Neither set has been used for any descriptor work.

## Procedure

`scripts/benchmarks/bench_rdkit_3d_descriptors.py`: RDKit writes each
molecule to a MOL block; RDKit and chematic both read that block and compute
the descriptors from the same 4-decimal coordinates. RDKit 2026.09.3 from
PyPI; chematic built from the commit under test.

GETAWAY is skipped for molecules with more than one fragment, because RDKit
loops to its `1e8` disconnected distance (about 30 s per molecule); a Rust
unit test pins one such case instead.

## Pass criterion

For every family: zero molecules with any differing value (exact equality of
RDKit's 3-decimal-rounded outputs, NaN equals NaN; Coulomb entries within a
relative 1e-9), and zero molecules RDKit reads but chematic cannot.

Any difference is reported as found, with its cause, and the held-out sets
are then considered used.
