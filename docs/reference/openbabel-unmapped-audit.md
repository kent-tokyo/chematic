# Unmapped Open Babel format audit

This is a triage of the 76 IDs still marked `unmapped` in the
[Open Babel 3.2.1 inventory](openbabel-format-inventory.md), after the FPS
entry was matched. It records what the installed Open Babel's `-L <id>`
descriptions say and separates different work types. `Unmapped` is not proof
that chematic lacks every corresponding feature; the remaining items need
entry-point and preservation checks before changing the main matrix.

| Work area | IDs | What needs investigation |
|---|---|---|
| Calculation outputs and grids | `abinit`, `acesout`, `adfband`, `adfdftb`, `aoforce`, `c09out`, `dallog`, `got`, `gukout`, `moo`, `mopout`, `mpqc`, `siesta`, `t41` | Output dialects differ from input decks. `aoforce` exposes vibrational data; `t41` reads ASCII grids. Check each output's geometry, units and other fields separately. |
| Calculation inputs and geometry | `acesin`, `caccrt`, `cacint`, `dalmol`, `fh`, `gukin`, `mopin`, `mpqcin`, `pqs`, `zin` | Geometry-only output is not a full runnable calculation deck. Internal coordinates must not be treated as Cartesian. |
| Molecule, crystal and reaction records | `acr`, `box`, `bs`, `cac`, `cache`, `ccc`, `cht`, `ck`, `cof`, `crk2d`, `crk3d`, `csr`, `ct`, `feat`, `mcdl`, `mmd`, `mmod`, `msi`, `pc`, `pcm`, `pos`, `prep`, `tdd`, `therm`, `wln`, `xed`, `yob` | Review graph, coordinates, types, periodicity, reaction or thermo data for the particular format. Similar names and file extensions are not sufficient to declare support. |
| Reports, identifiers, search or rendering utilities | `ascii`, `confabreport`, `copy`, `fpt`, `fs`, `k`, `mna`, `molreport`, `mpd`, `msms`, `nul`, `paint`, `pointcloud`, `pov`, `report`, `rinchi`, `stl`, `text`, `txt` | These include derived outputs, search indexes, rendering and text utilities; they are not all molecular structure interchange. Check the actual contract before matching existing chematic features. |
| Automatic dispatchers | `dat`, `log`, `out`, `output`, `xml` | Open Babel describes the first four as automatic computational-output detection, and `xml` as namespace-based dispatch. Existing dedicated parsers do not by themselves prove equivalent dispatch. |
| Insufficient description | `fix` | Open Babel labels this SMILES FIX but the installed help gives no further description. Investigate its grammar and intended output. |

The following distinctions matter when comparing nearby chematic APIs:

- `pc` is PubChem **XML**, while the existing `pcjson` adapter is JSON.
- `moo` and `mopout` are MOPAC output IDs. The existing MOPAC Cartesian
  input and final-geometry archive reader do not establish general output-log
  compatibility. `mopin` is an internal-coordinate input, not the Cartesian
  profile.
- `pos` is not ordinary XYZ. In the Open Babel 3.2.1
  [POS reader](https://github.com/openbabel/openbabel/blob/openbabel-3-2-1/src/formats/posformat.cpp),
  the body looks for primitive vectors and a seven-column basis table; the
  first three numeric columns and final three coordinates are distinct.
  Its unit conventions and wider dialects need independent confirmation.
- `cac`/`cache`, `mmd`/`mmod`, `moo`/`mopout`, `tdd`/`therm`, and the four
  generic output IDs have matching help descriptions. This is a cue to inspect
  shared implementations, not proof of byte-identical behavior.

## Bounded local probes

[The machine-readable results](openbabel-unmapped-probes.json) were produced
by `python3 tools/format_audit/probe_unmapped_openbabel.py` using Open Babel
3.2.1 and the frozen PubChem CID 702 3D ethanol fixture. Twenty unannotated IDs
were tried as output and, when output existed, read back to XYZ with bonding
disabled. Every subprocess has a three-second timeout. The comparison sorts
atoms by element and coordinates, then compares those fields only; it does
not establish graph, atom identity, title, charge, metadata, stereo or general
file-format preservation. Each roundtrip uses Open Babel at both ends.

For this fixture, `bs`, `caccrt`, `crk2d`, `crk3d`, `dalmol`, `feat`,
`gukin`, `mmd`, `mmod`, `pcm`, `pqs`, and `yob` returned nine atoms with the
same elements and at most 0.00001 Å coordinate difference at XYZ output
precision. `ct` and `mopin` returned the same element counts but different
absolute coordinates; this comparison does not account for rotations or
translations. `box` returned eight placeholder atoms and `txt` returned an
empty geometry. `mcdl` wrote text but its read reported an error. `gukout`,
`tdd`, and `therm` emitted no data for this molecule despite zero exit codes;
the latter two reported missing thermochemical data. None of those empty
outputs establish the full input or output capabilities of the formats.

These probes identify candidates for fixture-driven implementation, not
chematic support. Re-run against the relevant Open Babel build and additional
real files before using them as acceptance evidence.
