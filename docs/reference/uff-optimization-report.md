# UFF optimization report

`Mol.rdkit_uff_optimize_report` returns the RDKit-compatible optimizer status and cached energy alongside quantities freshly evaluated at the returned coordinates. It constructs one UFF field from the supplied initial coordinates and uses that same field for optimization, energy and gradient evaluation. Call it on a molecule with explicit hydrogens and coordinates in graph atom order.

```python
report = molecule.rdkit_uff_optimize_report(coordinates, max_iters=200)
print(report['status'])              # RDKit-compatible optimizer status
print(report['cached_energy'])       # optimizer's compatibility value, kcal/mol
print(report['energy_at_position'])  # freshly evaluated at returned coordinates, kcal/mol
print(report['max_abs_gradient'])    # largest raw Cartesian component, kcal/mol/Å
coordinates = report['coordinates']
```

A status of zero does not by itself certify a small final gradient, a local minimum, plausible geometry, or experimental accuracy. The report does not prescribe a gradient threshold: it exposes the raw maximum component so callers can apply a criterion appropriate to their task. The cached and freshly evaluated energy can differ because the compatibility optimizer may retain its last trial-point distance cache when it restores earlier coordinates. The existing `rdkit_uff_optimize` API is unchanged.

The report rejects coordinates of the wrong length, non-finite coordinates, non-positive or non-finite van der Waals thresholds, missing UFF parameters, and non-finite initial or final evaluations. When the result is finite, it returns a negative line-search status as data rather than silently describing it as convergence. This is not a guarantee that every optimization terminates quickly or produces physically valid geometry.

The Node/WASM method `MolHandle.rdkit_uff_optimize_report_json(coords_json, max_iters, vdw_thresh, ignore_interfrag_interactions)` returns the equivalent camelCase fields. It additionally limits molecules to 512 atoms, iterations to 10,000 and coordinate JSON to 100,000 bytes. The Rust `RdkitUffField::optimize_with_report` method mutates the supplied flat coordinates and returns `RdkitUffOptimizationReport`; a Rust caller constructing a field must check parameter coverage before construction.

In the exposed `FP(F)(F)(F)F` candidate described in the [compact UFF diagnostic](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-07-compact-uff-per-conformer/README.md), a macOS arm64 source build produced status 0, cached energy approximately `7.5e9`, returned-position energy approximately `110.31` and maximum raw gradient approximately `100.19`. RDKit 2026.09.3, when asked to evaluate the explicit returned coordinates in the field built from the same initial coordinates, agreed with the latter energy and gradient. That example demonstrates why the values are separate; it does not measure general optimizer accuracy or imply that this structure is experimentally stable.
