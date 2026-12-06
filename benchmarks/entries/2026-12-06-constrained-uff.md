# Reject incomplete UFF fields in constrained embedding

`rdkit_constrained_embed` embeds, aligns and minimizes a molecule with UFF.
Previously it could return success when one or more atoms had no UFF type,
leaving interactions out of the cleanup. `C[Xe]` and aromatic selenium are
examples. The function now validates UFF coverage and returns a typed error
instead. This is an intentional compatibility change for unsupported inputs;
the coordinate-map-only embedding functions do not use this UFF cleanup.

The [local comparison](../2026-12-06-constrained-uff/compare.py) uses the first
20 records of the exposed [recent PDB ligand set](../2026-12-06-3d-pdb-recent/README.md)
plus the previously identified aromatic-selenium ligand `9U45_A1EN2`.
RDKit canonical SMILES are parsed and hydrogenated in chematic; each run uses
one fixed atom and seed 2342, with and without tethers. The first 20 molecules
have UFF parameters and all 40 before/after results had identical serialized
coordinates and RMS values. The selenium case lacks UFF parameters: the
previous wheel returned coordinates in both modes, while the candidate
returns an error in both. [Before](../2026-12-06-constrained-uff/before.json)
and [after](../2026-12-06-constrained-uff/after.json) retain every result and
hashes of input, script, wheel and native extension.

Both wheels were local macOS arm64 CPython 3.12 debug builds. The before wheel
also includes an unrelated exact-mass correction; these tests do not claim the
wheels are otherwise identical. A one-atom anchor does not validate realistic
core alignment or physical conformer quality. The PDB set is exposed, not an
independent holdout. Linux, WASM and published packages were not tested.
