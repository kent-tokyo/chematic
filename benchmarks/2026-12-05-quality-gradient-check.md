# Optional gradient check for quality-search conformers

The compatibility MMFF optimizer follows RDKit's status convention and can report status 0 with a large remaining gradient. The [fixed-seed reproduction in the parent PR](2026-12-05-quality-diversity/rdkit-gradient-case.json) has maximum absolute RDKit gradient 9022.17 kcal/mol/Å; applying chematic's RDKit-compatible optimizer to the same coordinates also returns status 0 with that gradient. This does not establish that the quality-search API selected this geometry. The Rust regression test injects the recorded coordinates into the quality gradient checker and verifies that status 0 is demoted to status 1 without changing the coordinates or energy.

The opt-in `gradient_tolerance` checks each status-0 quality result in a fresh MMFF94 field at its returned coordinates, before and after bounded retries. Invalid or nonfinite coordinates, nonfinite energy or gradient, field setup failure, and any component with magnitude above the threshold are treated as status 1. A candidate demoted before retries is eligible for the caller's normal retry budget. The setting is absent by default, preserving the original results and compatibility optimizer. It does not verify stereochemistry or geometry, prove a global minimum, or gradient-check the candidate ranking before selection.

## Development measurement

[The probe](../scripts/benchmarks/quality_gradient_check_development.py) reran the same 80 exposed Platinum development records at offset 20 from the parent diversity report. Both arms used the same locally built candidate wheel, diversity threshold 0.1 Å, seed 42, four requested outputs, 200 initial MMFF steps and up to four retries of 400 steps. One arm left `gradient_tolerance` unset; the other used 0.01 kcal/mol/Å. Each input was measured once, unchecked before checked, with one Rayon thread. A separate RDKit field re-evaluated each result's energy and gradient. RDKit's own comparison arm used the checked arm's elapsed time as a non-preemptive completion deadline; its outcome is not needed to establish the optional check's behavior.

All 80 inputs completed. Both chematic arms returned 320 conformers, 316 with status 0, and their statuses, reported energies and coordinate arrays were identical for every input. All 316 status-0 outputs in each arm had an independent RDKit maximum absolute gradient component ≤0.01 kcal/mol/Å; the maximum was 0.00684. Consequently this sample demonstrates the unchanged ordinary path, not a measured correction of a quality-search output. The median checked/unchecked elapsed-time ratio was 1.009 (range 0.864–1.045) in single, fixed-order timings; this is not a general overhead guarantee. [Per-case data](2026-12-05-quality-gradient-check/platinum-development.json) records all statuses, coordinate-equality flags, independent gradient values and input hashes.

These inputs were exposed for development and are not a holdout. The pinned mirror's graph, record name and index were checked against the split and exposure manifest, but its reference-coordinate identity to the differently hashed split source is unverified. The local macOS arm64 CPython 3.12.13 candidate wheel SHA-256 was `4b97b7914418b2bd4bdccb55a467f8329ea4f2701a2a1e752b5ff3f2bc6e37b7`; it was built before a documentation-only wording change and relocation of the test fixture; it is not a published release. Reproduce with that wheel, RDKit and the pinned mirror:

```sh
RAYON_NUM_THREADS=1 python scripts/benchmarks/quality_gradient_check_development.py \
    --sdf-gz /path/to/mirrored-platinum.sdf.gz --output result.json \
    --offset 20 --limit 80 --repeat 1
```
