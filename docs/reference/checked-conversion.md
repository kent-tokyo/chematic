# Chemical comparison and checked conversion

Two Rust APIs in `chematic-mol` answer "did this conversion keep the
chemistry?":

* `chem_diff::diff_molecules(source, target)` compares two molecules aspect
  by aspect.
* `hub_convert_checked(input, input_format, output_format, options, policy)`
  converts through the format hub, writing every record on its own, reading
  it back with chematic's reader for the output format, and comparing it
  with the source.

## Aspects and statuses

| Aspect | Compared |
| --- | --- |
| `atoms` | Heavy-atom element counts |
| `connectivity` | Bond graph (elements and bonds, no orders) |
| `bond_orders` | Bond orders; aromatic and Kekulé spellings of the same structure are `normalized` |
| `charges` | Formal charges per atom |
| `hydrogens` | Total hydrogen count per heavy atom; explicit H atoms vs counts are `normalized` |
| `isotopes` | Isotope labels |
| `tetrahedral_stereo` | Tetrahedral centres (CIP R/S, and centres CIP does not label such as S=O) |
| `double_bond_stereo` | E/Z double bonds |
| `atom_maps` | Atom-map numbers |

| Status | Meaning |
| --- | --- |
| `preserved` | The same on both sides |
| `normalized` | The same chemistry written differently |
| `inferred` | Present in the target only (for example stereo perceived from 3D coordinates) |
| `unverified` | Could not be compared (no atom correspondence) |
| `lost` | Present in the source, missing from the target |
| `changed` | Present on both sides and different |

Verdicts come from canonical forms of hydrogen-suppressed graphs, so atom
order and SMILES spelling do not matter. The atoms listed for an aspect
come from a canonical atom correspondence and are diagnostic.

## Policies

| Policy | Rejects |
| --- | --- |
| `strict` (default) | `changed`, `lost`, `unverified` |
| `allow_loss` | `changed`, `unverified` |
| `report_only` | nothing |

Title, SD data fields and coordinates are reported per record as
`preserved` / `lost` / `changed` / `inferred` but do not decide acceptance,
because many output formats cannot hold them.

## What it catches

On the first 1,000 molecules of the RDKit-JS browser corpus written from
SMILES and converted to SDF, MOL, SMILES, CML, MRV, CDXML and CDX, every
record read back with every aspect preserved; plain MOL2 lost a tetrahedral centre in 180
records (MOL2 written without coordinates cannot carry it; use
`hub_convert_to_mol2_checked`, which falls back to a 3D conformer or a MOL
block). Starting from 300 3D PDB ligands (SDF), the check found chematic's
own losses: 10 CDXML records with a lost or changed stereocentre, one MOL2
record with a dropped `[S-]` charge, and one double bond whose E/Z changes
on an SDF round trip. These checks are in-process: another program may
still read the output differently.

The comparison engine was checked on all 10,000 corpus molecules against a
random respelling, the canonical SMILES and a MOL round trip (0 false
differences), and against a flipped stereocentre (0 missed).

## Python and JavaScript

```python
import chematic

diff = chematic.diff_molecules(chematic.from_smiles("C[C@H](N)O"), chematic.from_smiles("CC(N)O"))
diff["worst"]  # "lost"

result = chematic.convert_checked(open("in.sdf").read(), "sdf", "cdxml", policy="strict")
result["accepted"], result["rejected"]
for record in result["records"]:
    if not record["accepted"]:
        print(record["index"], record["title"], record["diff"]["worst"], record["error"])
```

WASM: `diff_molecules_json(sourceHandle, targetHandle)` and
`convert_checked_json(text, inputFormat, outputFormat, policy, fileName,
allFrames, perceiveBonds)` return the same documents as JSON (CDX output is
not available in WASM).
