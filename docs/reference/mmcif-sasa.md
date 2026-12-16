# Solvent-accessible surface area of mmCIF selections

`MmcifStructure.sasa` (Rust: `MmcifMacromolecule::sasa`) measures the
solvent-accessible surface area of a selection with the Shrake-Rupley
method. Only the selected atoms take part, so a chain selected on its own is
measured as if its partners were absent.

```python
from pathlib import Path

import chematic

structure = chematic.MmcifStructure.from_text(Path("1AKE.cif").read_text())
protein = structure.select(kind="polymer", model=1, first_alt=True)
result = structure.sasa(protein)
print(round(result["total"], 1), round(result["polar"], 1), round(result["apolar"], 1))
# 21231.0 9592.6 11638.4

chain_a = structure.select(kind="polymer", chain="A", first_alt=True)
alone = structure.sasa(chain_a)["total"]
in_complex = sum(a["area"] for a in result["atoms"] if a["atom_index"] in chain_a)
buried_by_b = alone - in_complex
```

## Method

- Each atom is a sphere of its van der Waals radius plus the probe radius.
  `sphere_points` test points are placed with the golden-section spiral used
  by FreeSASA; a point is accessible when it lies outside every other
  inflated sphere of the selection. The atom's area is the accessible
  fraction of its sphere's area, in Å².
- Radii: ProtOr radii (Tsai et al., *J. Mol. Biol.* 290, 253, 1999) with
  their polar/apolar class, as FreeSASA 2.2.1's default classifier assigns
  them to standard amino-acid and nucleotide atoms and water. Other atoms
  (modified residues, ligands) get a Bondi element radius and count as
  `unclassified`. Elements without a radius, metals included, are refused
  rather than guessed: leave them out of the selection.
- Hydrogens are left out by default (ProtOr radii already include them) and
  listed in `skipped_hydrogens`; `include_hydrogens=True` gives them a
  1.10 Å radius.

## Options

| Option | Default | Meaning |
| --- | --- | --- |
| `probe_radius` | 1.4 | probe radius in Å; 0 gives the van der Waals surface |
| `sphere_points` | 100 | test points per atom, 1 to 100,000 |
| `include_hydrogens` | `False` | measure selected hydrogens too |

## Result

`total`, `polar`, `apolar` and `unclassified` (Å²); `atoms`, one entry per
measured atom in source order (`atom_index`, `radius`, `radius_source`
`"protor"` or `"element"`, `polar` `True`/`False`/`None`, `area`); `residues`,
one entry per residue with a measured atom (`residue_index`, `total`,
`polar`, `apolar`, `unclassified`); and `skipped_hydrogens`.

## Refusals

A `ValueError` (Rust `MmcifStructureError`) is raised, with no partial
result, when the selection is empty, spans several models
(`MultipleModels`), holds two alternate locations of one residue
(`AlternateLocationRequired`; select with `first_alt=True` or `alt_id=`),
contains an element without a radius (`SasaRadius`), or the options are out
of range (`InvalidSasaOptions`).

## Validation

On the nine mmCIF test files in the repository (16,999 atoms, proteins,
DNA, tRNA, an NMR model and an assembly), every atom's area equals FreeSASA
2.2.1's Shrake-Rupley result on the same coordinates and radii, and every
atom FreeSASA's default classifier types gets the same radius
([record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/mmcif-sasa-freesasa-2026-12-16/README.md)).
The comparison script is `scripts/validation/mmcif_sasa_freesasa.py`; the
workflow `mmcif-sasa-freesasa.yml` runs it on a pre-registered set of PDB
entries. Shrake-Rupley results carry sampling error that shrinks with more
points; FreeSASA's default Lee-Richards method gives slightly different
values.
