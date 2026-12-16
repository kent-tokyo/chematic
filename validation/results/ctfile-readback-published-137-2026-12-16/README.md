# CTfile readback: published 1.3.7 wheel against RDKit 2026.09.3

This reruns the [2026-12-05 readback audit](../../../benchmarks/2026-12-05-ctfile-readback-refresh/README.md)
on published artifacts: the chematic 1.3.7 wheel from PyPI and RDKit 2026.09.3
from PyPI, CPython 3.13, Linux x86-64. The earlier records used local debug
wheels and RDKit 2025.09.3, so counts are not directly comparable. The corpus is
the previously exposed 4,072-row stress corpus (`stress-v1.smi`, SHA-256
prefix `879166ab5481`); this is development evidence, not a holdout.

```sh
pip install chematic==1.3.7 rdkit==2026.9.3
python scripts/validation/rdkit_molblock_readback_parity.py --expected-rdkit 2026.09.3 \
  --output results.json
```

## Counts

| Outcome | Rows |
|---|---:|
| chematic block read by RDKit equals RDKit's own write/read | 4,038 |
| stereo-only difference from RDKit's own write/read | 18 |
| input incompatible (chematic and RDKit read the SMILES differently) | 14 |
| RDKit could not write the input | 2 |

On the 4,056 rows with compatible input and two readable blocks, the
readback's canonical isomeric SMILES differs from the input for 44 chematic
blocks and 62 RDKit blocks.

- **Stereo-only differences (18):** in every row chematic's readback equals the
  input and RDKit's own write/read does not.
- **chematic readbacks that differ from the input (44):** RDKit's own
  write/read differs from the input in all 44 as well.
  - 36 rows carry square-planar, trigonal-bipyramidal or octahedral stereo
    (`@SP`, `@TB`, `@OH`). A MOL block has no field for it.
  - 6 rows have a tetrahedral centre bonded by a dative bond. chematic writes
    the wedge, and RDKit 2026.09.3's reader drops it; chematic's own V3000
    reader keeps all six
    (`crates/chematic-py/tests/test_v3000_dative_stereo_roundtrip.py`).
  - Row 2457 has an E/Z bond next to a `[C+]` carbon. RDKit reads no E/Z
    from chematic's block or from its own; chematic's reader of the same
    block keeps it.
  - Row 2692 has E/Z on a two-coordinate vinyl cation (`/[C+]=C/`). Both
    layouts draw that carbon linear, so the coordinates carry no E/Z.

## Outcome

No row is a chematic writer defect under this metric. One silent loss was
found: `Mol.rdkit_mol_block_2d()` dropped non-tetrahedral stereo without
notice, as RDKit does. It now returns the same block with a
`StereoLossWarning` naming the atoms (`strict=True` raises), and the loss
report names such centres "non-tetrahedral" instead of "square-planar".

Canonical SMILES does not capture every CTfile feature. `results.json` keeps
every residual and input-changed row.
