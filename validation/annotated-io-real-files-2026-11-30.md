# Annotated I/O on third-party files (2026-11-30)

Question: when a real MOL, SD or CDXML file is read into `AnnotatedMol`,
edited and written again, does everything that is lost show up in
`omitted`, and can chematic and RDKit read the result?

Script: [`scripts/validation/annotated_io_real_files.py`](../scripts/validation/annotated_io_real_files.py).
Raw results:
[branch](results/annotated-io-real-files-2026-11-30-branch.json),
[published 1.2.10](results/annotated-io-real-files-2026-11-30-published-1.2.10.json),
[branch with tolerant reads](results/annotated-io-real-files-2026-11-30-tolerant-reads.json),
[branch with query atoms](results/annotated-io-real-files-2026-11-30-query-atoms.json)
(paths are relative to the two checkouts below).

## Corpus

Every `.mol`, `.sdf` and `.cdxml` file under:

| Tree | Commit |
|---|---|
| RDKit `Code/GraphMol/FileParsers/test_data`, `External/ChemDraw` | Release_2026_09_3, `2b54009e` |
| Indigo `api/` | `ce4ff354` |

1,058 files, 1,598 records (583 MOL, 798 SD, 217 CDXML; at most 50 records
per file). Writers named in the header line include RDKit, ChemDraw, Indigo,
Marvin (several versions), ISIS, Symyx, SciTegic, OEChem, ACD and Ketcher.
chematic reads 1,389 records; 230 carry S-groups. RDKit 2026.09.3 from PyPI.

## Method

For each record chematic reads, two edits:

- **E1** reverse the atom order (`renumber_atoms`);
- **E2** delete atom 0 (`remove_atoms([0])`).

Each edited document is written as V3000, V2000 and (CDXML sources) CDXML,
then read back. A record is

- *complete* when the reread document matches the edited one (atoms,
  bonds, charges, S-groups and their fields, properties, conformers) and
  `omitted` is empty;
- *lossy, reported* when something differs and every difference is named
  in `omitted`;
- *silent loss* when something differs that `omitted` does not name.

RDKit then reads the original and chematic's E1 V3000 output, and the two
canonical SMILES, S-group types and property names are compared.

## Results

Re-read refusals and silent losses (documents):

| Lane | Documents | 1.2.10 refused / silent | Branch refused / silent |
|---|---:|---:|---:|
| E1 → V3000 | 1,389 | 3 / 0 | **0 / 0** |
| E1 → V2000 | 1,389 | 4 / 0 | **0 / 0** |
| E1 → CDXML | 200 | 0 / 0 | 0 / 0 |
| E2 → V3000 | 1,327 | 3 / 3 | **0 / 0** |
| E2 → V2000 | 1,327 | 2 / 2 | **0 / 0** |
| E2 → CDXML | 165 | 0 / 0 | 0 / 0 |

No write was refused in either version. On the branch, 1,371 / 1,389 E1
V3000 documents are complete and the other 18 are lossy with the loss
reported. V2000 reports more (140) because V2000 has no place for CDXML
node ids, Marvin `vN` atom/bond properties or haptic `ENDPTS`.

Most common reported omissions: CDXML abbreviation S-groups when writing
CDXML (72, the CDXML writer has no S-groups), `cdxml:node_id` S-group fields
in V2000 (72), Marvin `vN` properties in V2000 (45 atom, 16 bond), V3000
`FIELDTYPE` (17), references to a deleted atom (`SAP`, `PATOMS`, `CBONDS`,
`XBCORR`).

### What was fixed on the branch

| Found | Fix |
|---|---|
| Deleting an atom dropped `PATOMS`, `CBONDS` and `XBHEAD` entries that pointed at it without reporting it (3 documents) | Reported as `RemovedReference` |
| A V3000 S-group whose atoms were all deleted was written without `ATOMS=`, which the reader refuses | `ATOMS=(0)` is always written |
| A molecule over 999 atoms was written as V2000, which cannot hold it | `write_annotated_mol(.., V2000)` writes V3000 above 999 atoms or bonds |
| `M  SDI` bracket coordinates wider than the F10.4 columns (or filling all ten, so they glued onto the next value) made unreadable V2000 | Not written, reported as an `SGroupField` omission |
| An "either" double bond (V2000 stereo 3, V3000 `CFG=2`) was written as a plain double bond, so the reread document had E/Z from the drawn coordinates | Annotated writers keep it marked either |
| V2000 `M  RAD` was ignored, so radicals were read as closed-shell atoms | Read; RDKit SMILES agreement on E1 V3000 rose from 1,078 to 1,090 |

Each has a regression test in `crates/chematic-mol/tests/annotated_io_roundtrip.rs`
or `crates/chematic-mol/tests/v2000_radicals.rs`.

### RDKit cross-check (E1 → V3000)

| | 1.2.10 | Branch |
|---|---:|---:|
| Records RDKit reads (original and output) | 1,162 | 1,162 |
| RDKit reads chematic's output | 1,160 | 1,160 |
| Same canonical SMILES | 1,078 | 1,090 |
| Same S-group types | 1,160 | 1,160 |
| Same property names | 1,158 | 1,158 |

The 70 remaining SMILES differences: 53 stereo only (46 of them in Indigo's
`acd2d_err.sdf`), 5 radicals the V2000 rule above does not cover, 6
organometallic or dative bond orders and hydrogen counts (CrBz, FeCO5,
H3BNH3, bond order 0), 3 charges (ferrocene variants), 1 hydrogen-bond
type 10, 1 hydrogen count, 1 3D atropisomer. These are reader
differences between chematic and RDKit on the source file, not losses in
the round trip.

CDXML, per file because the two readers order fragments differently: of
43 files RDKit reads, 41 give the same fragment count and 24 the same
multiset of SMILES. For all 19 others chematic's SMILES are the same
before and after the edit and write, so the difference is in reading:
RDKit attaches reaction-scheme text labels as `*` fragments (13 files),
chematic's output has no tetrahedral stereo where RDKit's has it
(`Issue3514824.cdxml`, `geometry-tetrahedral-4.cdxml`), and four other files
(abnormal valence, an empty 3D page in two copies, aromatic flags).

### Context: RDKit's own reorder and save

The script also runs RDKit's closest path, `Chem.RenumberAtoms` (reversed
order) then `MolToV3KMolBlock`. In RDKit 2026.09.3 `RenumberAtoms` drops
substance groups: 0 of 142 records with S-groups keep them, and none
survive the renumbering step itself. A plain `MolToV3KMolBlock` without
renumbering keeps them (66 of 66 MOL files). This is a different API and
only context for the numbers above.

### Follow-up: reading what RDKit reads

A second change makes the CTfile readers accept spellings RDKit 2026.09.3
reads and chematic refused:

| Spelling | Example file | Now |
|---|---|---|
| `D` / `T` atom symbols | `D_in_CTAB.mol`, `T_in_CTAB.mol` | Hydrogen with mass 2 / 3 |
| Element symbols in the wrong case (`BR`, `CL`) | `github741.mol` | Read as the element |
| Counts line with no `V2000` tag | `issue148.mol` (MACCS-II) | Read as V2000 |
| A V3000 continuation (`-`) splitting a token | Indigo `sgroups-V3000.mol` | Joined literally, as the CTfile spec says |
| V3000 `DEFAULT` line in an S-group block | Indigo `v3000-default-line.mol` | Fields apply to later records that lack them |
| V3000 CTAB with no bonds and no `BOND` block | Indigo copolymer file | Read |
| V3000 S-group with no `ATOMS=` | Indigo `sgroups-V3000.mol` | An S-group with no atoms |

Rerun over the same files: chematic refuses 174 records instead of 208,
and RDKit reads 45 of them instead of 72. Every lane still has 0 re-read
refusals and 0 silent losses, now over 1,423 documents (E1) and 1,361
(E2). RDKit reads all 1,189 E1 V3000 outputs it can compare and gives the
same canonical SMILES for 1,119. Regression tests:
`crates/chematic-mol/tests/rdkit_tolerant_reads.rs`.

### Follow-up: query atoms

The annotated readers then took the CTfile query atoms the 45 still
included. Atom lists (V2000 `L` with `M  ALS` or the old atom-list block,
V3000 `[C,N,O]` and `"NOT [O]"`) become wildcard atoms with the atom
property `ctfile:atom_list`; V2000 `M  SUB`, `M  RBC` and `M  UNS` become
`SUBST=`, `RBCNT=` and `UNSAT=` in `ctfile:v3000`, as V3000 files already
carry them. Both writers put them back (`L` + `M  ALS`, `[...]`,
`M  SUB`/`SUBST=`). Before, the annotated reader took `M  SUB` for an
S-group line and refused six RDKit files with a wrong error. The plain
readers (`from_mol_block`) still refuse atom lists, because a plain
`Molecule` has no list atom.

Rerun: chematic refuses 156 records, and RDKit reads 29 of them. Every
lane still has 0 re-read refusals and 0 silent losses (1,441 E1 and 1,379
E2 documents). RDKit reads all 1,205 comparable E1 V3000 outputs and gives
the same canonical SMILES for 1,135; all 16 newly read documents match.

The 29 still refused: nested CDXML fragments (14, refused by design, see
#1317), deliberately malformed Indigo S-group files (8 name an S-group with
no `M  STY`, 2 list a parent after its child, 2 write `M  SAP` with three
numbers), SD data after `M  END` in a V3000 block (1), a miscounted V3000
S-group block (1) and an R-group number above 32 (1).

## Not covered

- Records chematic still refuses to read (156; RDKit reads 29), listed
  above.
- Test-data trees contain deliberately malformed files, so the refusal
  count is not a real-world rate.
- SD data items are checked through `to_sdf`. `to_molblock` writes no data
  section and does not list the items in `omitted`.
- One host (Linux x86-64), one run; results are deterministic.
