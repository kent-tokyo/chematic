# Published MCS explicit-hydrogen probe

On macOS arm64, CPython 3.12, the published chematic 1.3.5 wheel and RDKit
2026.09.3 were compared on 11 fixed, constructed SMILES, including graph
hydrogens and deuterium. The wheel SHA-256 and every installed package file
are checked by [run.py](run.py); [results.json](results.json) retains each
ordered pair, SMARTS, counts, witness outcome and timeout flag.

For each of 121 ordered input pairs and four atom comparators (elements,
RDKit-compatible any-heavy, any, isotopes), both searches used bond-first
optimization and RDKit's bond-order comparison, with a five-second timeout.
Atom elements and isotopes in input order and bond endpoints and orders
matched before the comparison. RDKit was configured to retain explicit graph
hydrogens. All 484 comparisons completed; atom/bond counts agreed and both
RDKit and chematic matched each nonempty chematic SMARTS to both inputs.
No comparison timed out.

This is a small development probe, not an independent holdout or proof of
all explicit-H semantics. It tests the published wheel, not this branch's
source changes or the older `any_heavy_atom` policy, which intentionally
excludes explicit hydrogen. A wildcard input was excluded because the
published `to_moljson()` projects `*` to carbon, so that API could not verify
the probe's input atom identity for that case. This finding concerns that
projection; the 484 reported comparisons contain no wildcard atoms.

Run with the named wheel installed in an environment with RDKit 2026.09.3:

```sh
python benchmarks/2026-12-12-mcs-explicit-h/run.py \
  --wheel /path/to/chematic-1.3.5-cp312-cp312-macosx_11_0_arm64.whl \
  --output results.json
```
