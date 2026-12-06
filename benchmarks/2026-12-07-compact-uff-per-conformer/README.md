# UFF field construction for compact conformers

The compact ensemble previously initialized one UFF field from the first embedded candidate and reused it for every candidate. UFF's five-coordinate angle assignment and initial nonbonded pair selection can depend on that first geometry. This changes which energy surface later candidates are optimized against.

This focused development probe uses two synthetic molecules, `FP(F)(F)(F)F` and `C[PH](F)(Cl)Br`, on macOS arm64 and CPython 3.13. For each molecule, eight ETKDG candidates are generated at seed 42; the compact API uses UFF, 50 minimizer iterations, zero RMS threshold and an eight-conformer limit. The input atom sequence and indexed bond graph are checked against RDKit 2026.09.3 before each comparison. For each returned candidate, the probe compares the compact coordinates and status with chematic's standalone UFF optimization from the same candidate, and evaluates the compact coordinates using an RDKit UFF field constructed from that candidate's initial coordinates. RDKit's status is also recorded.

| Count out of 16 candidates | Published chematic 1.3.0 | Local source candidate |
|---|---:|---:|
| Coordinates differ from standalone by more than 1e-8 Å | 11 | 0 |
| Convergence status differs from standalone | 5 | 0 |
| Convergence status differs from RDKit | 5 | 0 |
| Energy differs from RDKit evaluation at compact coordinates | 11 | 0 |

The energy comparison permits absolute error 1e-6 plus relative error 1e-8. Coordinates are compared directly, without alignment, because the starting coordinates and indexed graph are identical. The source candidate rebuilds a UFF field for each candidate, retaining its selected initial-geometry-dependent terms. It also recomputes energy at the returned coordinates. The tests do not establish general conformer quality or superiority, and these two synthetic structures are not a holdout. Both libraries' convergence flags are reported as returned; they are not independent certification of local minima.

A separate numerical boundary is visible in the raw data: for `FP(F)(F)(F)F` candidate 4, the standalone chematic UFF optimizer reports a cached energy around `7.5e9` while evaluating its returned coordinates with the original RDKit field gives about `110.31`. In this probe RDKit's field `CalcEnergy()` without explicit coordinates also gives the large cached value, whereas `CalcEnergy(explicit_returned_coordinates)` gives about `110.31`. The compact API explicitly evaluates at the returned coordinates. This change does not modify the standalone API or settle that cached-energy behavior.

The public wheel SHA-256 is `31fa0df7262b415f1752d97917c54a7d71a3efc8373ea2c91bd72c560eb95590`; the local source-built debug wheel is `792bc6cb46aeb1a888e7ed14dbf9e5c986bdbfc753839831150d75326ce44fe7`, and the RDKit wheel is `945d9e3178bee7474706dd558e12669b92662b7e8ebfafbdef169727bdc968bb`. The native extension hashes, every candidate result and the script hash are stored in the JSON files. This comparison is about correctness, not speed: public and source builds have different optimization settings. Constructing one field per UFF candidate adds setup work; its performance impact has not been measured under equal build conditions.

```sh
python scripts/validation/compact_uff_per_conformer_probe.py /tmp/compact-uff.json
```
