# Quality-search stereo check on Prime development cases

The quality-oriented ETKDG/MMFF search ranks initial MMFF results without checking their final stereo. To characterize that boundary, [the probe](../scripts/benchmarks/quality_profile_stereo_probe.py) reads the existing 31-record Prime development result file, parses its SMILES independently with chematic and RDKit, and compares each returned coordinate set with RDKit's CIP-assigned tetrahedral atom labels and specified E/Z labels. It verifies indexed atom elements and bond orders before comparing. A mismatch includes an expected label that RDKit cannot reassign from 3D.

On macOS arm64, a locally built chematic source wheel from the #1516 candidate (wheel SHA-256 `8e5ff68e9397edbd20372c91fa931d7ded3c603738de8480d3c227235541fedf`) and RDKit 2026.09.3 returned 88 conformers for the 22 records with RDKit-assigned atom or E/Z stereo. None had a mismatched or unassigned checked label. Nine records had no such labels and were excluded. The checked inputs contained 144 assigned atom labels and 34 E/Z labels. Of the 88 conformers, 36 had MMFF status 0 and 52 had status 1; preserving checked stereo is not evidence that a geometry is a converged minimum. [Per-record results](2026-12-05-quality-stereo/prime-development.json) include the input, all statuses, exclusions, exact extension and corpus hashes, and every stereo comparison.

This is an exposed development sample, not a holdout or a general stereo-safety guarantee. It checks RDKit-assigned tetrahedral and E/Z labels only; unspecified, non-CIP-assigned and other stereo classes are outside this measurement. It does not measure RMSD, conformer diversity, physical correctness, speed, or Linux/x86-64 and published-wheel behavior. A separate exploratory 44-conformer run on `1YXQ_SWI` also found no mismatched or unassigned checked labels, but its per-conformer results were not retained in the JSON.

With the chosen chematic wheel, RDKit and its NumPy dependency installed for the same Python interpreter, reproduce the recorded four-conformer run from the repository root:

```sh
RAYON_NUM_THREADS=1 python scripts/benchmarks/quality_profile_stereo_probe.py --output result.json
```

Use `--name 1YXQ_SWI --count 44` to repeat the larger exploratory case. Seed 42 and 200 MMFF iterations are fixed in the script. Wheel, RDKit, compiler and target changes may change the results.
