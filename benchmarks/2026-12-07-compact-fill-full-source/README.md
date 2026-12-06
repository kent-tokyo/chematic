# Compact fill: source build on all exposed PDB inputs

This directly runs the release-profile source build from PR #1687 (`a11889f3`) on all 300 previously exposed PDB ligands. It follows the [public-wheel simulation](../2026-12-07-compact-fill-exposed/README.md), whose 0.5 Å fill threshold was investigated after examining these data. This is not a holdout, an independent source of chemistry, or a general superiority claim.

Each input requests 50 candidates with seed 42, at most 500 MMFF94 iterations (UFF fallback where available), a 1.0 Å primary threshold, 0.5 Å fill threshold and at most ten outputs. Input atom order, element, formal charge, indexed bond types, isotope scope and heavy-atom prefix were verified against RDKit for all 300 inputs. The actual source-build selection indices, primary-prefix lengths and returned crystal RMSDs matched the earlier published-wheel selection simulation on all 298 MMFF94-scoped inputs, within 1e-6 Å for scores. The simulation did not cover the two UFF-scope inputs.

| Outcome | Inputs or conformers |
| --- | ---: |
| Input molecules | 300 |
| Returned with MMFF94 | 298 |
| Returned with UFF | 1 |
| Rejected: missing MMFF94 and UFF parameters | 1 |
| Inputs with a returned pose within 1 Å, primary prefix | 195 / 300 |
| Inputs with a returned pose within 1 Å, filled output | 206 / 300 |
| Returned conformers, including 541 supplements | 2,669 |
| Returned conformers with optimizer status zero | 2,665 |

The UFF return is `9UEH_A1EO1`; the unsupported selenium-containing input is `9U45_A1EN2`. Four nonconverged returned conformers all belong to the **primary prefix** of `29IA_A1J2Q`; they were not created by filling. A status of zero is not proof of a physical minimum. The 11 additional inputs with a near-crystal output are named in `summary.json`; the filled result contains the primary prefix, so its best reference RMSD cannot be worse for those fixed coordinates. It returns more outputs, which may increase downstream work and weakens the minimum-distance contract for supplements to 0.5 Å.

The common RDKit-based screen found no contradictions or unevaluable entries for the declared atom/E/Z stereo and no remote heavy-atom close contacts under the previously documented 0.6-times-van-der-Waals threshold. Of the returned conformers, 1,633 have at least one declared atom or double-bond stereo element to test; 1,036 do not. A separate RDKit symmetry-aware pairwise RMS check (up to 1,000 mappings) found no pair below 1.0 Å within the primary prefix or below 0.5 Å where a supplement is involved, with a 1e-7 Å numerical tolerance. These screens do not certify unspecified or axial stereo, hydrogen contacts, full geometry, physical stability or general symmetry behavior beyond the mapping cap.

All returned full-coordinate conformers, convergence flags, per-conformer scores and screens, every input outcome and simulation comparison are in `rows.jsonl.gz`. The summary independently rebuilds the indexed graph, rescans each returned coordinate set for RMSD and the same stereo/contact screens, recalculates all pairwise RMS checks, and verifies simulation agreement. The raw file SHA-256 is `2afcd46697a61421902e5c652f41332c963487fb66b9a197feb13d93815d76eb`; its metadata pins the SDF, simulation, scripts, loaded extensions and runtime. The candidate release wheel SHA-256 is `57a1608c63b90b50e8297f7c027bf107de68408341259df534229eb6ce988017`, and the published RDKit 2026.09.3 wheel SHA-256 is `945d9e3178bee7474706dd558e12669b92662b7e8ebfafbdef169727bdc968bb`.

This run was on macOS arm64, CPython 3.13.6 and one thread. It is not a timed or equal-deadline comparison; see the separate small-sample deadline study. To rerun with the pinned candidate and RDKit wheels:

```sh
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python scripts/validation/compact_fill_full_source_probe.py --output /tmp/compact-fill-source.jsonl
python scripts/validation/summarize_compact_fill_full_source.py /tmp/compact-fill-source.jsonl
```
