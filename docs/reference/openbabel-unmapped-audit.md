# Unmapped Open Babel format audit

This is a triage of the 64 IDs still marked `unmapped` in the
[Open Babel 3.2.1 inventory](openbabel-format-inventory.md), after the FPS, POS, PQS, DALTON, CRK, Ball and Stick, Cacao Cartesian, MacroModel, PCModel, Feature and PubChem XML
entries were matched. It records what the installed Open Babel's `-L <id>`
descriptions say and separates different work types. `Unmapped` is not proof
that chematic lacks every corresponding feature; the remaining items need
entry-point and preservation checks before changing the main matrix.

| Work area | IDs | What needs investigation |
|---|---|---|
| Calculation outputs and grids | `abinit`, `acesout`, `adfband`, `adfdftb`, `aoforce`, `c09out`, `dallog`, `got`, `gukout`, `moo`, `mopout`, `mpqc`, `siesta`, `t41` | Output dialects differ from input decks. `aoforce` exposes vibrational data; `t41` reads ASCII grids. Check each output's geometry, units and other fields separately. |
| Calculation inputs and geometry | `acesin`, `cacint`, `fh`, `gukin`, `mopin`, `mpqcin`, `zin` | Geometry-only output is not a full runnable calculation deck. Internal coordinates must not be treated as Cartesian. |
| Molecule, crystal and reaction records | `acr`, `box`, `cac`, `cache`, `ccc`, `cht`, `ck`, `cof`, `csr`, `ct`, `mcdl`, `msi`, `prep`, `tdd`, `therm`, `wln`, `xed`, `yob` | Review graph, coordinates, types, periodicity, reaction or thermo data for the particular format. Similar names and file extensions are not sufficient to declare support. |
| Reports, identifiers, search or rendering utilities | `ascii`, `confabreport`, `copy`, `fpt`, `fs`, `k`, `mna`, `molreport`, `mpd`, `msms`, `nul`, `paint`, `pointcloud`, `pov`, `report`, `rinchi`, `stl`, `text`, `txt` | These include derived outputs, search indexes, rendering and text utilities; they are not all molecular structure interchange. Check the actual contract before matching existing chematic features. |
| Automatic dispatchers | `dat`, `log`, `out`, `output`, `xml` | Open Babel describes the first four as automatic computational-output detection, and `xml` as namespace-based dispatch. Existing dedicated parsers do not by themselves prove equivalent dispatch. |
| Canonical SMILES and conformer coordinates | `fix` | The installed help gives no grammar. The 3.2.1 source and a local probe are described below; no matching chematic FIX writer has been established. |

## Named export and contract check for selected utilities

The installed Open Babel 3.2.1 help describes the following write-only
utilities. At commit `502ff0426fb5d25fdddb7f7b8570fc839817b7f3`, a search of
Rust source and Python stubs under `chematic-mol`, `chematic-py`,
`chematic-wasm`, `chematic-depict`, `chematic-3d` and `chematic-fp` found no
`parse_<id>` or `write_<id>` export for the IDs below; searches for
`confabreport`, `molprint2d`, `povray`, `pov-ray` and `stereolithography`
also returned no match. This is a named-export check, not proof that no
equivalent capability exists under a different name. In particular, a general
depiction, shape descriptor or fingerprint is not evidence that it emits the
Open Babel output grammar. No corresponding format-level test is established
by this check, so these IDs remain unmapped.

| ID | Open Babel output contract to match |
|---|---|
| `ascii` | ASCII 2D depiction of a single molecule. |
| `confabreport` | Conformer-generator performance against reference structures. |
| `mna` | Multilevel Neighborhoods of Atoms descriptors. |
| `molreport` | A summary of the atoms and bonds in a molecule. |
| `mpd` | MolPrint2D atom-environment fingerprint. |
| `msms` | Input for the MSMS molecular-surface program. |
| `pointcloud` | Points on a van der Waals surface with a probe radius. |
| `pov` | POV-Ray scene input. |
| `stl` | Stereolithography mesh for 3D printing. |

## Computational formats: named-entry-point review

The installed Open Babel 3.2.1 descriptions and flags identify the targets
below. A search in the Rust source and Python stubs under `chematic-mol`,
`chematic-py`, `chematic-wasm`, and `chematic-crystal` for the program names,
format IDs and the listed terms did not identify a dedicated corresponding
format entry point, except for the nearby APIs described in the last column.
The string `DALTON output` in the WASM input writer refers to an output-size
limit, not a DALTON calculation-log reader. This search is not a proof that a
differently named parser cannot handle a particular file; no matching
format-level test has been established for these IDs.

| Open Babel ID | Described format | Existing code distinction |
|---|---|---|
| `abinit` | ABINIT calculation output | No ABINIT-named reader found. |
| `acesin`, `acesout` | ACES calculation input and output | No ACES-named input writer or output reader found. |
| `adfband`, `adfdftb` | ADF Band and DFTB calculation outputs | The existing ADF input and ADF output APIs do not establish either dialect. |
| `aoforce` | Turbomole AOFORCE vibrational frequencies and intensities | Turbomole geometry parsing does not establish frequency/intensity retention. |
| `c09out` | CRYSTAL 09 calculation output | No CRYSTAL 09 output reader identified; crystal structures alone do not establish log support. |
| `dallog` | DALTON calculation output | `parse_dalton_input` handles the molecular input profile, not the output log. |
| `got` | GULP calculation output | No GULP-named output reader found. |
| `gukin`, `gukout` | GAMESS-UK input and output | The existing GAMESS output reader does not establish GAMESS-UK dialect compatibility. |
| `moo`, `mopout` | MOPAC calculation output | The archive parser covers final-geometry restart decks, not a general output log. |
| `mpqc`, `mpqcin` | MPQC output and simplified input | No MPQC-named parser or writer found. |
| `siesta` | SIESTA calculation output | No SIESTA-named output reader found. |
| `t41` | ADF TAPE41 ASCII grid | Existing ADF geometry/output readers do not establish grid support. |
| `cacint` | Cacao internal-coordinate input | `parse_cacao` covers the separate Cartesian `DIST` profile. |
| `fh` | Fenske-Hall Z-matrix output | No Fenske-Hall-named writer found. |
| `mopin` | MOPAC internal-coordinate input | The Cartesian input reader is a separate profile; archive internal coordinates are retained as fields. |
| `zin` | ZINDO input | No ZINDO-named writer found. |

## Other structure and utility IDs

Open Babel 3.2.1's format help describes the following contracts. A search of
the Rust sources and Python stubs in `chematic-mol`, `chematic-py`,
`chematic-wasm`, `chematic-depict`, `chematic-3d`, `chematic-fp`,
`chematic-crystal`, and `chematic-rxn` found no named format implementation
for CaRIne, Chemtool, ChemKin, Culgi, Quanta, MCDL, Cerius, Amber Prep,
Wiswesser, YASARA, or Fastsearch. A search for `NASA polynomial`, `NASA7`,
`NASA-7` and `therm.dat` also found no match in that scope. This is a scoped
name search; equivalent behavior under other names and complete format
compatibility remain unverified. The table records nearby features without
claiming that they implement the same file contract.

| Open Babel ID | Description and current distinction |
|---|---|
| `acr` | CaRIne ASCII Crystal input; crystal models do not establish this syntax. |
| `box` | Dock 3.5 Box; the installed help supplies no grammar. |
| `cac`, `cache` | CAChe MolStruct output; distinct from Cacao Cartesian `caccrt`. |
| `ccc` | CCC input; the installed help supplies no grammar. |
| `cht` | Chemtool output. |
| `ck` | ChemKin, including an optional external thermochemistry file. |
| `cof` | Culgi object file. |
| `csr` | Accelrys/MSI Quanta CSR output. |
| `ct` | ChemDraw Connection Table; not established by CDX or CDXML support. |
| `mcdl` | Modular Chemical Descriptor Language. |
| `msi` | Accelrys/MSI Cerius II MSI input. |
| `prep` | Amber Prep input. |
| `tdd`, `therm` | Old-style fixed-format NASA thermochemical polynomials. |
| `wln` | Wiswesser Line Notation input. |
| `xed` | XED output; the installed help supplies no grammar. |
| `yob` | YASARA.org format; the installed help supplies no grammar. |
| `dat`, `log`, `out`, `output` | Automatic calculation-output dispatch; dedicated parsers do not establish equivalent detection. |
| `xml` | Namespace-based automatic XML dispatch; dedicated XML parsers do not establish equivalent dispatch. |
| `copy` | Exact raw-text copy utility; source-retaining APIs are format-specific rather than proof of general dispatch. |
| `fpt` | Fingerprint generation/display; the FPS file API does not establish this output grammar or algorithm selection. |
| `fs` | Fingerprint-aided Fastsearch index and search. |
| `k` | Compare molecules using InChIs; an InChI generator alone does not establish this reporting utility. |
| `nul` | Output nothing. |
| `paint` | Painter commands used for a 2D depiction. |
| `report` | Open Babel's detailed molecular geometry and property report; a property API alone does not establish this report format. |
| `text` | Raw boilerplate text input/output. |
| `txt` | Read and display molecule titles. |

The following distinctions matter when comparing nearby chematic APIs:

- `pc` is PubChem **XML** and `pcjson` is JSON; the separate bounded readers retain their respective source documents.
- `moo` and `mopout` are MOPAC output IDs. The existing MOPAC Cartesian
  input and final-geometry archive reader do not establish general output-log
  compatibility. `mopin` is an internal-coordinate input, not the Cartesian
  profile.
- `cac`/`cache`, `moo`/`mopout`, `tdd`/`therm`, and the four
  generic output IDs have matching help descriptions. This is a cue to inspect
  shared implementations, not proof of byte-identical behavior.
- `rinchi` is a Reaction InChI writer in Open Babel. chematic exposes
  [`reaction_inchi`](https://github.com/kent-tokyo/chematic/blob/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-inchi/src/lib.rs), but its own
  documentation describes a nonstandard approximation, including nonstandard
  component identifiers and reaction layering. The
  [role-layer tests](https://github.com/kent-tokyo/chematic/blob/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-inchi/tests/pure_inchi_layer_edge_contract.rs)
  exercise that approximation; they do not establish Open Babel or standard
  RInChI equivalence. Therefore the inventory leaves `rinchi` unmapped.
  In a local Open Babel 3.2.1 probe, `CCO>>CC=O` with `-irsmi -orsmi`
  converted one reaction, while `-irsmi -orinchi` produced no output and
  reported zero molecules. This observation does not establish general RInChI
  behavior or equivalence between the two implementations.
- `fix` is labeled SMILES FIX without a specification in the installed help.
  The [Open Babel 3.2.1 implementation](https://github.com/openbabel/openbabel/blob/openbabel-3-2-1/src/formats/smilesformat.cpp#L4281-L4378)
  writes canonical SMILES and then attempts to write each conformer's
  Cartesian coordinates in canonical atom order, with three decimal places.
  With a three-atom water XYZ input, the local `obabel -ixyz -ofix` reported
  one molecule but emitted only `O` followed by a newline; `-xh` emitted
  `O([H])[H]` and likewise no coordinate lines. These two observations do
  not establish how other molecules or Open Babel versions behave. chematic
  exposes [`canonical_smiles_with_atom_order`](https://github.com/kent-tokyo/chematic/blob/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-smiles/src/lib.rs)
  and a [`Conformer`](https://github.com/kent-tokyo/chematic/blob/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-core/src/annotated.rs) type, but
  no matching FIX output contract is established, so this ID remains unmapped.

## Bounded local probes

[The machine-readable results](openbabel-unmapped-probes.json) were produced
by `python3 tools/format_audit/probe_unmapped_openbabel.py` using Open Babel
3.2.1 and the frozen PubChem CID 702 3D ethanol fixture. Twenty IDs that the
listing did not label read-only or write-only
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
