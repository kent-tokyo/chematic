# Checked MOL2 with V2000 fallback

`smiles_to_mol2_or_mol_checked` tries the checked 3D MOL2 path first. When
that path rejects a molecule, it writes a 2D V2000 MOL block and checks its
canonical identity using chematic's own V2000 reader. The result contains the
text, the actual format (`mol2` or `mol`), and the MOL2 rejection reason on
fallback. A V2000 block is neither MOL2 nor a 3D conformer. Both checks use
in-process code; an independent reader may disagree.

The 400 inputs are the same exposed development corpus used for the earlier
[checked 3D MOL2 comparison](../2026-12-06-mol2-charge-fallback/README.md).
A local source-built macOS arm64 CPython 3.13.6 debug wheel used seed 42,
at most two embedding attempts, four worker processes, one Rayon thread per
worker, and a 90-second per-worker timeout. Each returned text was independently
read by RDKit 2026.09.3 and Open Babel 3.2.1; the Open Babel canonical SMILES
was parsed and canonicalized by RDKit for comparison with the source.

| Output | RDKit exact, Open Babel exact | RDKit exact, Open Babel different |
| --- | ---: | ---: |
| Screened 3D MOL2 | 266 | 1 |
| 2D V2000 MOL | 133 | 0 |
| Total | 399 | 1 |

All 400 outputs matched independent RDKit canonical isomeric SMILES; no row
was refused and there were no worker errors or timeouts. Of the 133 V2000
fallbacks, 132 followed a MOL2 identity mismatch and one followed an embedding
failure after two attempts. These data are exposed, not a holdout and not a general
cross-reader, metadata, stereo-class, or geometry guarantee. The local wheel
is not a published artifact.

The one Open Babel mismatch is zero-based row 90, a large polycyclic molecule
whose one specified double-bond stereo is absent from Open Babel's SMILES.
It also differs when Open Babel directly reads the original SMILES and writes
canonical SMILES; `openbabel-direct-smiles.json` records this separate probe.
That observation concerns this specific Open Babel release and input, not all
readers or all macrocycles. The API's in-process check did not detect that
external discrepancy.

For context, on the prior 307 accepted *planar MOL2* results, Open Babel differed
on 91. Its [MOL2 reader](https://github.com/openbabel/openbabel/blob/openbabel-3-2-1/src/formats/mol2format.cpp)
does not set wedge/hash flags from the parsed bond type. In its
[3D stereo perception](https://github.com/openbabel/openbabel/blob/openbabel-3-2-1/src/stereo/perception.cpp),
a zero signed volume does not by itself cause a tetrahedral center to become
unspecified. This helps explain why flattening coordinates alone did not resolve
the tested example; it is not a proof about every possible MOL2 representation.

`full400.json` contains every output format, MOL2 rejection reason, comparison
and executable/input hash. Its SHA-256 is
`96c0eef2668e35dd3b0c5f7867d84b989fff94687394ffb630c1b6615345b33f`.
The source-built wheel SHA-256 is
`fe65159d4e285d0c088a23654e68e73e0843e4eff555454c5d217cc4983509f2`.
With the candidate wheel, RDKit 2026.09.3 and Open Babel 3.2.1 installed:

```sh
python scripts/validation/mol2_or_mol_differential.py \
  validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi /tmp/mol2-or-mol.json
python scripts/validation/mol2_or_mol_direct_smiles.py \
  validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi /tmp/direct-smiles.json
```
