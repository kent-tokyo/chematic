# Stored fingerprints across releases

Fingerprints from two releases are comparable only if their **version** is the
same. Ask the installed release for it and store it next to the bits:

```python
import chematic
chematic.fingerprint_version("ecfp4_chiral")   # 66816 (0x00010500)
```

```rust
assert_eq!(chematic_fp::fingerprint_version("mhfp"), Some(0x0001_0500));
```

## What changed

| Fingerprint (`Mol` method) | Up to 1.3.15 | 1.3.16 to 1.4.x | From 1.5.0 |
|---|---|---|---|
| `ecfp4_chiral`, `mhfp`, `layered_fp`, `erg` | `0x00010309` | `0x00010310` | `0x00010500` |
| `ecfp4`, `ecfp6`, `fcfp4`, `topo_path` | `0x00010309` | `0x00010309` | `0x00010500` |
| `maccs`, `rdkit_ecfp4` | `0x00010309` | `0x00010309` | `0x00010309` |

**1.5.0** perceives aromatic rings before computing the bits. Values made from
SMILES whose aromatic rings are all written as aromatic (`Oc1ccccc1`) stay the
same: 0 of 20,000 canonical RDKit SMILES changed. Values made from Mol blocks,
SDF files or Kekulé SMILES change; rebuild those. If you do not know how the
input was written, rebuild. `atom_pair`, `torsion`, `pattern`, `avalon`, `hdf`
and the native path fingerprint changed in the same way and have no version
number.

**1.3.16** changed the four fingerprints in the first row for every input.

The BCUT values of `descriptors` also changed in 1.3.16; recompute stored
descriptor tables that include them. Fingerprints not listed here have no
version number yet.

`fingerprint_version` itself is new in 1.3.17. For values saved by an earlier
release, use the release number that wrote them and the table above.

## How to rebuild

1. Keep the source structures (SMILES or SDF); bits cannot be converted.
2. Recompute every stored fingerprint of the affected kinds with one release.
3. Replace the whole set at once. Do not mix old and new bits in one search.
4. Record `chematic.__version__` and the fingerprint version with the data.

## Saved search indexes

An index snapshot records the fingerprint version of its profile. A snapshot of
`ecfp4`, `ecfp6`, `ecfp4_chiral`, `fcfp4` or `topo_path` written before 1.5.0 is
refused when loaded; rebuild it from the structures. Snapshots of `maccs` and
`rdkit_ecfp4` load as before.
`PreparedFingerprintIndex.inspect_snapshot(path)` shows the recorded version as
`algorithm_epoch`.

## Spelling of the input

From 1.5.0, `C1=CC=C(C=C1)O`, `Oc1ccccc1` and a Mol block of phenol give the
same bits: rings that RDKit's model calls aromatic are treated as aromatic
however they were written. A ring written as aromatic stays aromatic even if
RDKit's model disagrees. Before 1.5.0 the native fingerprints read the bonds as
written, so write all structures one way when you use an older release.

## Checks

A test pins the bits of a few molecules for every version listed above, so a
change of bits cannot ship under an old number. A weekly workflow runs
`scripts/validation/fingerprint_order_invariance.py` on three sets, about 20,000
molecules (10,000 from rdkit-js, 5,000 from ChEMBL and 5,000 from NCI): one
molecule written in two atom orders must give the same bits, and inverting one
stereocentre must change `ecfp4_chiral`. The NCI set has no stereochemistry, so
it tests only the first rule. One bridged tertiary amine is a known
exception to the first rule for `ecfp4_chiral`; the script names it.
