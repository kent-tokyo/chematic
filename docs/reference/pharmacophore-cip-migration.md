# Migrating saved pharmacophore fingerprints and CIP labels

In chematic 1.2.13 the default 2D and 3D pharmacophore fingerprint layout changed from version 1 to version 2. In 2D, version 1 retains distance bits for only pairs containing a donor. In 3D, version 1 keeps only pairs whose first detected feature is a donor, so feature order matters. Version 2 covers all 21 unordered pairs. A 2D layout and a 3D layout also encode different distances. The 256-byte raw fingerprints do not identify their layout or dimension, so the generic `chematic.tanimoto` cannot detect an incompatible comparison.

## Save fingerprints with their layout

`PharmacophoreFingerprintRecord` stores the dimension, layout version, generator version and bytes. Its `tanimoto` method rejects comparisons across layout versions or dimensions. Its dictionary can be stored as JSON.

```python
import json
import chematic

mol = chematic.from_smiles("Cc1ccccc1C")
record = chematic.PharmacophoreFingerprintRecord.from_molecule(mol, layout_version=2)
text = json.dumps(record.to_dict())
restored = chematic.PharmacophoreFingerprintRecord.from_dict(json.loads(text))
assert record.tanimoto(restored) == 1.0
```

Pass `coords=...` to `from_molecule` for a 3D fingerprint. The coordinates must match the molecule's atom order. `generator_version` records the producing chematic version when created from a molecule. For manually wrapped data it can be supplied if known, or left `None`. The comparison checks dimension and layout version. It does not authenticate the bytes, compare generator versions, or establish that different chematic versions use identical feature detection. Preserve the source molecule, preprocessing details and coordinates separately when reproducibility matters.

## Migrate an existing index

1. Back up the old index and retain each record's source molecule and, for 3D, the coordinates used to create it.
2. Establish the actual format of each existing fingerprint from its provenance. Do not guess its version or dimensionality from its bytes. If either is unknown, regenerate it from the source or keep it out of version-checked comparisons until the provenance is resolved.
3. For an index known to use version 1, wrap existing bytes with `PharmacophoreFingerprintRecord(old_bytes, dimension="2d", layout_version=1, generator_version="1.2.12")`. Use `dimension="3d"` for a 3D index, and omit `generator_version` if it is unknown. Version 1 can still be generated with `mol.pharmacophore_fp(version=1)` or `mol.pharmacophore_fp_3d(coords, version=1)`.
4. To move to version 2, regenerate every fingerprint from its source molecule and original processing inputs. Version 1 omitted information, so version 2 cannot be reconstructed from version 1 bytes alone. Build a separate index and query fingerprints with `layout_version=2`.
5. Validate record counts, identifiers and representative query results before switching the application to the rebuilt index. Keep the old index and its metadata until the application has completed its own validation.

Raw-byte APIs and existing indexes are unchanged. Comparisons made through them do not acquire version checking automatically. Use the record method for checked comparisons, and enforce matching metadata at any index boundary that accepts raw bytes.

## Preserve old CIP results

`mol.cip_stereo()` defaults to `mode="accurate"` starting in 1.2.13. To request the legacy algorithm explicitly, use `mol.cip_stereo(mode="legacy")`. Store the chematic version and mode with saved labels, and retain the source molecule and atom ordering. Atom indices refer to that molecule's ordering. Before replacing labels in an existing dataset, compute both modes on the retained inputs and review changed labels.

Legacy mode selects the legacy algorithm in the installed release. Exact reproduction of a historical result also depends on the original release, input structure and preprocessing, so retain the original environment when exact historical replay is required.

A correction after 1.2.13 changes some accurate-mode labels for explicitly tagged neutral three-coordinate nitrogen with three non-hydrogen ligands in ring-closure SMILES. For example, atom 9 of `Cn1cc(C2=NC[C@@]3(C[N@@]4CC[C@@H]3C4)O2)c2ccccc21` changes from `R` in the published 1.2.13 Python wheel to `S`, matching the RDKit 2026.09.3 SMILES reader. Recompute and review stored accurate-mode labels against the source molecules when upgrading; do not assume the labels are interchangeable. This correction does not change the legacy CIP algorithm, but exact historical replay still requires the original release.
