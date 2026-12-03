# Any-to-any format conversion

`chematic convert` (CLI), `chematic.convert` (Python), `convert_formats`
(WASM) and Rust `hub_convert` convert between any two registered formats, the
way `obabel -i X -o Y` does. Format IDs follow Open Babel's names and aliases
(`g09`, `g16`, `orca`, `gamout`, `nwo`, `tmol`, `mol2`, `sdf`, ...).
`chematic formats` (or `chematic.formats()`, `conversion_formats_json()`)
lists every ID with its aliases and whether it reads, writes or both.

```sh
chematic convert -i auto -o can dvb_gopt.log      # program sniffed from the banner
chematic convert -i xyz -o sdf water.xyz --all-frames
chematic formats --json
```

## What the conversion does

Every reader produces the same structure: elements, an optional molecular
graph, coordinates (3D, or 2D for drawings), optional cell, partial charges,
total charge, multiplicity, energy, residue labels and properties.

- **Bonds from coordinates.** Formats without bonds (XYZ, quantum-chemistry
  outputs, PDB without CONECT) get bonds from covalent radii
  (`r_i + r_j + 0.40` Å) and bond orders from repeated maximum matching
  (Edmonds blossom) over atoms with free valence, short bonds first. Nitro,
  sulfonyl, phosphoryl and quaternary-N patterns get formal charges; a stated
  negative total charge goes to atoms left one bond short. `--no-bond-perception`
  turns this off.
- **PDB.** Standard amino-acid and nucleotide residues take their double bonds
  from residue templates (the RDKit `StandardPDBDoubleBond` rules). PDB files
  without hydrogens are read with implicit hydrogens from bond angles and
  lengths; other formats are not (an XYZ `C O` pair stays a radical, as in
  Open Babel).
- **Stereo.** Tetrahedral and double-bond stereo is read from 3D coordinates.
- **Frames.** Trajectories and optimization outputs give the last frame
  (Open Babel's behavior); `--all-frames` gives every frame.
- **Writers.** 2D-capable writers (SMILES, SDF, MOL2, CML, CDXML, CJSON) lay out
  a structure without coordinates; 3D-only writers (XYZ, PDB, input decks)
  refuse it. Single-structure formats refuse multi-structure input.

## Accuracy against Open Babel

Canonical SMILES of every record were compared with Open Babel 3.1.0 output
(both normalized with RDKit):

| Corpus | Identical | Remaining differences |
|---|---|---|
| cclib regression outputs (220 files, 12 programs) | 199 | Open Babel gives no structure for 18 ADF outputs and garbled ones for 3 ORCA scans |
| Open Babel `test/files` structures (184 records) | 161 | Open Babel radicals on CDXML; alias expansion; wedge-only stereo cases |

Format-specific APIs remain the route when source-exact preservation matters;
see the [format capability matrix](format-capabilities.md).
