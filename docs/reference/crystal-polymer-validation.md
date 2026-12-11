# Crystal, structure and polymer validation

What chematic's crystal, macromolecular-structure, trajectory and polymer
support has been checked against, with the result and the record. Each row
names its reference tool or data and whether the set was pre-registered
(fixed before chematic was run on it). Misses are listed with the hits.

## Small-molecule crystal CIF

| Check | Reference | Result | Record |
|---|---|---|---|
| Space-group table: operations of every setting | gemmi 0.7.5 (564 settings), spglib 2.8.0 (530 standard) | 0 mismatches; every extended name resolves to its own Hall symbol | [space groups](space-groups.md), `scripts/validation/space_group_table_vs_gemmi.py` |
| Writer with symmetry, every setting | chematic's explicit-list reader | 564/564 settings rebuild `order` sites from the written list and from the Hall symbol alone | `cif/tests.rs` |
| Declared space group vs the file's own operation list, real files (pre-registered) | COD, 2,500 ids | 1,132 files with a complete reference cell: **0 different**; 2 refused (1 contradictory declaration, 1 Hall symbol rejected); 0 crashes. 11 more rows marked `different` had no usable operation list (harness flaw, expectation 1 missed as worded) | [result](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-11-space-group-cod-check/RESULT.md) |
| CIF → complete molecules, development set (101 PyXtal / CrystaLattE CIFs) | `_chemical_formula_moiety`, RDKit, Open Babel 3.1.1 | 101/101 read and RDKit-valid; moiety formulas 31/32 (Open Babel 24/32, 2 unreadable) | [PR #1884](https://github.com/kent-tokyo/chematic/pull/1884) |
| CIF → complete molecules, unseen COD v1 (pre-registered) | COD `_chemical_formula_moiety`, RDKit 2026.09.3, Open Babel 3.2.1 | **missed**: moiety 285/416 (68.5 %, target 90 %), RDKit-valid 923/996 (92.7 %, target 99 %), 3 files over 120 s; Open Babel 153/416 | [result](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-10-cif-molecules-cod-holdout/RESULT.md) |
| CIF → complete molecules, unseen COD v2 (pre-registered after the v1 fixes) | same | pending | [protocol](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-10-cif-molecules-cod-holdout-v2/PROTOCOL.md) |
| Periodic minimum image and neighbour lists, triclinic cells | brute-force image enumeration | identical neighbour sets on 16 fixed and 12 seeded triclinic fixtures, 10 cut-offs | `validation/results/periodic-neighbor-triclinic-cell-list-v1.0.10.json` |

The v1 misses were diagnosed on the consumed v1 files (disordered solvent
left as fragments, metal-ligand contacts, salts written as one moiety) and
fixed before v2 was registered; v2 decides what CIF scope chematic claims.

## Macromolecular structure (mmCIF / PDB)

| Check | Reference | Result | Record |
|---|---|---|---|
| Ligand environments in a biological assembly (1STP, four biotins) | PDB's distributed assembly file, exhaustive scan | same neighbour residues and nearest distances (0.002 Å); atoms within 0.001 Å | [environments](mmcif-environment.md) |
| Selection output re-read | chematic, gemmi 0.7.5, Biopython 1.88 | identifiers, coordinates, occupancies, B factors, charges and models exact (chematic); gemmi and Biopython read every atom and coordinate | [selection output](mmcif-export.md) |
| Ligand SDF from mmCIF | wwPDB CCD graph + deposited coordinates | refuses unobserved heavy atoms instead of inventing them | [ligand SDF and JSON](mmcif-ligand-sdf-json.md) |
| Numeric preservation | source text | values kept as written | [numeric preservation](mmcif-numeric-preservation.md) |

## Trajectories

| Check | Reference | Result | Record |
|---|---|---|---|
| XTC / TRR / DCD real files (pre-registered) | MDAnalysis 2.11.0, mdtraj 1.11.2 on MDAnalysisTests fixtures | 18/20 read and equal (positions within 1.4e-5 Å); 2 DCDs refused by default for an ambiguous cell convention, equal to MDAnalysis with the convention named | [result](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-10-trajectory-real-files/README.md) |
| Wheel, CLI and WASM on the same fixtures | each other | identical reads and written files | `distributed-artifact-parity.yml` |

## Polymers

| Check | Reference | Result | Record |
|---|---|---|---|
| BigSMILES homopolymers ↔ `SRU` | RDKit 2026.09.3 MOL reader and writer | 5/5 polymers read by RDKit with the same SRU atoms and crossing bonds; RDKit SRU blocks read back | [BigSMILES](bigsmiles.md) |
| BigSMILES copolymers ↔ `COP` + child `SRU`s | RDKit 2026.09.3 | 10/10: same S-group types, atoms, crossing bonds, `PARENT`, `CONNECT`, `SUBTYPE` in V2000 and V3000; RDKit's V3000 output converts back | `scripts/validation/bigsmiles_copolymer_rdkit.py` |

RDKit 2026.09.3 has no BigSMILES reader or writer, so the polymer checks
compare the CTfile S-groups both tools share.

## Not claimed

Space-group determination from coordinates, Wyckoff positions, Niggli
reduction, powder diffraction, BigSMILES end groups inside the braces,
nested or multiple stochastic objects, and alternating or block copolymer
subtypes. See [crystal scope](crystal_scope.md) and [BigSMILES](bigsmiles.md).
