# MMFF94 evaluation of saved ETKDGv4 conformers

The [previous experiment](../2026-12-06-etkdg-v4-attempt-diagnostics/README.md)
compared coordinates but did not measure conformer energies. Here the same
saved coordinates are evaluated by a single, pinned RDKit MMFF94 force field.
The three inputs are RDKit's v4 conformer and the local chematic v4 separate
and fused-interpolation conformers. The chematic builds are development builds,
not published wheels. The fixed sample, seed 42, five embedding attempts and
platform are those of the prior experiment; the 492 molecules were gated by
an earlier v3 RDKit success test and are not a held-out or representative
chemistry sample.

For each successful embedding, reconstruct the same explicit-H RDKit molecule,
check atom order and available candidate edge indices, and calculate MMFF94
energy at the saved coordinates. Run the same RDKit minimizer for at most 200
iterations, force tolerance `1e-4`, energy tolerance `1e-6`, then record energy,
status and stereo reassigned from 3D. A zero minimization status counts as
convergence. Initial-energy comparisons include all paired evaluable cases;
final-energy comparisons include only pairs where **both** runs converged.
Energy differences are chematic minus RDKit, in kcal/mol. Differences greater
than 0.01 in magnitude are counted as lower or higher. The 0.01 threshold is
only a reporting threshold, not a physical accuracy criterion.

| Measurement | RDKit | chematic separate | chematic fused |
| --- | ---: | ---: | ---: |
| MMFF94 evaluable / 492 | 424 | 423 | 424 |
| Converged within 200 iterations | 282 | 289 | 285 |
| Embedding failures | 56 | 57 | 56 |
| MMFF parameters unavailable | 12 | 12 | 12 |
| Specified tetrahedral centers / E/Z bonds checked | 65 / 26 | 65 / 26 | 65 / 26 |
| Specified stereo mismatches, before / after minimization | 0 / 0 | 0 / 0 | 0 / 0 |

| Paired energy comparison to RDKit | Pairs | Lower | Within 0.01 | Higher |
| --- | ---: | ---: | ---: | ---: |
| Separate, initial | 423 | 103 | 229 | 91 |
| Fused, initial | 424 | 90 | 240 | 94 |
| Separate, both converged | 281 | 4 | 273 | 4 |
| Fused, both converged | 279 | 2 | 274 | 3 |

The median difference is approximately zero in all four rows. Among the
converged pairs the largest absolute final difference was 4.33 kcal/mol for
separate and 11.28 kcal/mol for fused; the latter is manifest index 44. These
are different converged energies under this force field, not measurements of the
experimental structure or proof of which conformer is correct. In particular,
MMFF energy alone cannot establish physical accuracy, overall conformational
coverage, speed or superiority. The convergence-filtered subset is selected
and differs between modes; it must not be treated as a complete-corpus result.
Only stereo positions specified in the input were checked, using RDKit's 3D
assignment. Other stereo, bond-order/charge/isotope equivalence, Linux and
published chematic wheels were not independently evaluated here.

## Reproduction

On macOS arm64, install the RDKit 2026.09.3 wheel and run:

```sh
python benchmarks/2026-12-06-etkdg-v4-mmff-quality/measure.py /tmp/mmff-quality.json
```

The script verifies hashes of the wheel's ForceField, ForceFieldHelpers and
GraphMol libraries and records hashes of all four input files and itself. It
uses the four saved inputs in the repository and does not regenerate
conformers. It reports per-case errors instead of silently dropping cases.
The saved [results](results.json.gz) contain per-case energies, minimizer status,
stereo mismatches and provenance. The two repeated runs in this environment
produced byte-identical JSON. The compressed results SHA-256 is
`cc4c7f23eb269edb403c3c4884a01551534a84b14db837dcd50211edf4d6f3ac`;
the uncompressed JSON SHA-256 is
`9c6ebe0022ec2b345b2f8ff36531e798b3c903f9a74afdd35951256699476bea`.
