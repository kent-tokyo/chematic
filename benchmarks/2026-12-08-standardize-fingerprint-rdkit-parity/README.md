# Fingerprints, descriptors and standardization vs RDKit (2026-12-08)

Goal: no unexplained difference from RDKit 2026.09.3 in the evaluator's
"fingerprints, descriptors, standardization" category, on the development
corpus and on unseen sets registered in [PROTOCOL.md](PROTOCOL.md).

Harness: `scripts/validation/standardize_fingerprint_rdkit_parity.py`
(21 lanes; comparison and classification rules in its docstring).

## Development corpus: rdkit-js 10k

`validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi`, Linux x86-64
cloud host, wheel from this branch, RDKit 2026.9.3. Full result:
[dev-rdkit-js-10k.json](dev-rdkit-js-10k.json).

| Lane | Before this change | Now: mismatch | Now: RDKit defect |
|---|---:|---:|---:|
| ECFP4, atom pair, torsion, RDKit path, layered, pattern, MACCS, Avalon, canonical tautomer, 217 descriptors | 0 | 0 | 0 |
| FCFP4 | no RDKit-compatible API | 0 | 0 |
| ErG | no RDKit-compatible API | 0 | 0 |
| Cleanup | 6 | 0 | 6 |
| LargestFragmentChooser | 5 | 0 | 0 |
| Uncharger | 9 | 0 | 0 |
| FragmentParent | 20 | 0 | 6 |
| ChargeParent | 50 | 0 | 2 |
| IsotopeParent | 149 | 0 | 6 |
| StereoParent | 148 | 0 | 6 |
| TautomerParent | 5 | 0 | 5 |
| SuperParent | 50 | 0 | 2 |

"Before" compares RDKit with the closest chematic function that existed
(`neutralize`, `largest_fragment`, `isotope_parent`, ...), which keep
chematic's own rules and are unchanged.

The RDKit defects are six metal complexes (two ferrocenes, a cobalt
ethylenediamine complex, a copper bis-benzothiazolethiolate, magnesium
acetylacetonate, sodium azide). RDKit's Cleanup result there changes with
the input atom order (ferrocenes: 4 different results over 20 orders; the
cobalt complex: 2, one with `[Co+7]`), is not stable when its own SMILES is
read again (copper complex) or adds hydrogens that were not in the input
(`[MgH2]`, `[NaH]`). chematic returns an order-independent result or refuses
with `CleanupError` for these.

Changes that closed the gaps:

- new `rdkit_fcfp` (Morgan with RDKit's six feature SMARTS as invariants)
  and `rdkit_erg` (RDKit `ReducedGraphs` port);
- `rdkit_uncharge` and `rdkit_largest_fragment`: line-by-line ports of
  RDKit's `Uncharger` (including its signed/unsigned surplus quirk, which
  neutralizes every anion when fixed cations outnumber them) and
  `LargestFragmentChooser` (atoms counted with hydrogens, then RDKit's
  weight, then SMILES);
- the parent functions composed exactly as `MolStandardize.cpp` does
  (Cleanup first in every parent);
- the 1,5-conjugated iminium normalization no longer fires on a Kekulé
  ring that RDKit perceives as aromatic.

Found on the way: RDKit's `GetErGFingerprint` gives different values on a
molecule that an atom-pair fingerprint generator has already processed (163
of 10k molecules, up to 4.7 per bin); the harness gives RDKit a fresh
molecule per fingerprint.

## Unseen sets

Registered in [PROTOCOL.md](PROTOCOL.md) before they were run; results
follow below once the workflow
`.github/workflows/standardize-fingerprint-rdkit-holdout.yml` has run.

### Unseen run v1: condition NOT met

Run [47996011643](https://github.com/kent-tokyo/chematic/actions/runs/47996011643),
commit 079dba44, RDKit 2026.9.3.

- **U1** (rdkit-js candidates outside the 10k, 1,992 compared): **0
  mismatches in every lane.** 1 RDKit defect (a betaine whose RDKit Cleanup
  result is not stable on re-reading). Rows:
  [unseen-v1-u1-differences.jsonl](unseen-v1-u1-differences.jsonl).
- **U2** (PDB components 2024-01..06, 1,270 compared): **not met**, 15
  molecules ([unseen-v1-u2-differences.jsonl](unseen-v1-u2-differences.jsonl)):
  - 14 molecules spell an imine hydrogen as an explicit atom with E/Z
    (`[H]/N=C(\N)...`). RDKit's Cleanup keeps that hydrogen because it is
    the only atom defining the double bond's stereo; chematic removed it and
    the E/Z with it (cleanup and the parents built on it, 6 tautomer/2 super
    parents). The same molecules differ in `NHOHCount`, which chematic
    counted without explicit hydrogen atoms.
  - 1 molecule (A1AQV, a chlorinated cage) differs in `NumBridgeheadAtoms`.

Fixed after v1, from those 15 molecules only: Cleanup keeps a hydrogen atom
that alone defines E/Z, SuperParent canonicalizes tautomers with it still an
atom, `NHOHCount` counts hydrogen atoms, `NumBridgeheadAtoms` uses RDKit's
symmetrized SSSR. rdkit-js 10k stayed at 0 mismatches.

### Unseen run v2: condition MET

Run [48007323018](https://github.com/kent-tokyo/chematic/actions/runs/48007323018),
commit 597c3199, protocol [PROTOCOL-v2.md](PROTOCOL-v2.md).

- **V2** (PDB components released 2023-07..12, 1,518 compared): **0
  mismatches and 0 RDKit defects in all 21 lanes.**
- U1 (regression only): 0 mismatches, same single RDKit defect as v1.
