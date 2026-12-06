# Charged wildcard exact-mass correction

The exposed [stress corpus](../../validation/cosmolkit_comparison/corpora/stress-v1.smi)
contains charged dummy atoms. RDKit 2026.09.3 includes the electron-mass
correction for `[*-]` and `[*+]` in `ExactMolWt`; the original chematic wheel
returned zero for both. The correction adds or removes electron mass for a
charged dummy while retaining zero nuclear mass, including for `[13*-]`.
Rust and Python regressions cover positive and negative charges, mixtures and
isotope-labelled dummies.

For broader context, [compare.py](../2026-12-06-charged-descriptor-stress/compare.py)
selects RDKit-parsed inputs with formal charge or one of the explicitly listed
metal atomic numbers, then reparses RDKit canonical isomeric SMILES in both
tools. Of 4,072 source rows, RDKit rejected 14 before selection; 1,083 rows
were selected and compared. Using relative or absolute `1e-6`, matching NaNs
as equal, rows with at least one observed descriptor difference decreased from
11 to nine. The two resolved rows were `[*-]` and `[*+]`; the remaining nine
case records were identical. In each run 209 descriptor values were unavailable
(`None`) and excluded, so a row without a reported difference is not necessarily
a complete agreement. Other differences include partial charges on coordinate
bonds and `Chi0n`/`Chi0v` for `[BH4-]`; these were not fixed here.

The [before](../2026-12-06-charged-descriptor-stress/before.json) and
[after](../2026-12-06-charged-descriptor-stress/after.json) records include
the selected metal set, error counts, per-descriptor differences and hashes of
the corpus, script, wheel and loaded extension. Both are local macOS arm64
CPython 3.12 source-build wheels; the before wheel contains unrelated compact
ensemble changes and the full lost source history was not reconstructed.
This exposed stress set does not establish independent chemistry correctness,
public-wheel behavior, or the absence of other differences.

```sh
python benchmarks/2026-12-06-charged-descriptor-stress/compare.py /path/to/chematic.whl /tmp/stress.json
```
