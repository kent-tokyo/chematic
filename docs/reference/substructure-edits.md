# Substructure queries and edits

chematic provides RDKit-style molecule-as-query matching and the three common
`ChemTransforms` edits. All are available in Rust and Python, and through
`chematic.rdkit_compat`.

| Task | RDKit | chematic (Python) | Rust |
|---|---|---|---|
| Match a molecule query | `m.GetSubstructMatches(Chem.MolFromSmiles(q))` | `chematic.mol_substruct_matches(m, q)` | `chematic_smarts::substruct_matches_mol` |
| Test a molecule query | `m.HasSubstructMatch(qmol)` | `chematic.has_mol_substruct(m, q)` | `chematic_smarts::has_substruct_mol` |
| Delete matches | `Chem.DeleteSubstructs(m, q, onlyFrags)` | `chematic.delete_substructs(m, q, only_frags)` | `chematic_chem::substruct_edit::delete_substructs` |
| Replace matches | `Chem.ReplaceSubstructs(m, q, r, replaceAll, replacementConnectionPoint)` | `chematic.replace_substructs(m, q, r, replace_all, replacement_connection_point)` | `chematic_chem::substruct_edit::replace_substructs` |
| Keep a core, label side chains | `Chem.ReplaceSidechains(m, core)` | `chematic.replace_sidechains(m, core)` | `chematic_chem::substruct_edit::replace_sidechains` |

| Screened search over a collection | `rdSubstructLibrary.SubstructLibrary` | `chematic.SubstructLibrary` | `chematic_chem::substruct_library::SubstructLibrary` |
| Tautomer-insensitive query | `rdTautomerQuery.TautomerQuery` | `chematic.TautomerQuery` | `chematic_chem::substruct_library::TautomerQuery` |

The edit functions take SMARTS text or a `Mol` as the query. In
`rdkit_compat`, `Mol.HasSubstructMatch`, `GetSubstructMatch` and
`GetSubstructMatches` with a `Mol` query, and `DeleteSubstructs`,
`ReplaceSubstructs` and `ReplaceSidechains` (also under `AllChem`), use these
functions.

## Molecule-query semantics

A molecule query follows RDKit's `Atom::Match` and `Bond::Match`, not SMARTS:

- atomic numbers must be equal; a dummy atom `*` matches only dummy atoms;
- a nonzero query formal charge, isotope or radical count must be equal; a
  neutral, unlabelled query atom matches any charge or isotope;
- hydrogen counts and atom-map numbers are ignored;
- bond types must be equal after aromaticity perception of both molecules, so
  `C1=CC=CC=C1` matches aromatic benzene and `C=C` does not.

Matches list target atoms in query-atom order and are uniquified by atom set
by default. Before this API, `rdkit_compat` matched a `Mol` query through its
SMILES as SMARTS, which reported atoms in SMILES-writer order and applied
SMARTS rules (an aliphatic `C` would not match aromatic carbon).

## Edit semantics

- `delete_substructs` removes every atom of every unique match; with
  `only_frags` only matches covering a whole fragment are removed.
- `replace_substructs` returns one product per unique match. The replacement
  is appended after the source atoms, bonds from the match's first atom to the
  rest of the molecule are re-created from the replacement's connection atom,
  and matched atoms are removed. As in RDKit, outside bonds of the other
  matched atoms are dropped. `replace_all` gives every match its own copy of
  the replacement in a single product.
- `replace_sidechains` keeps the first core match. Neighbours of core atoms
  with extra connections become dummies `[1*]`, `[2*]`, ... in visiting
  order, with single bonds to the core; dummies keep their formal charge.

Surviving atoms keep their order and attributes, and organic-subset atoms
recompute implicit hydrogens. Results are not sanitized, as in RDKit.

Differences from RDKit:

- A stereocentre bonded to a replaced atom keeps its configuration: the
  replacement takes the removed neighbour's place in the stereo frame. RDKit
  keeps the chiral tag while appending the new bond, which inverts the
  configuration whenever that changes the neighbour parity (for example
  `C[C@H](Cl)CC` with `Cl` replaced by `Br`).
- `useChirality=True` is not supported; `rdkit_compat` raises
  `NotImplementedError` for it.
- The order of `replace_substructs` products follows chematic's match order,
  which can differ from RDKit's for symmetric or multi-match queries.

## Differential check

`scripts/validation/rdkit_substruct_edit_differential.py` compares the
results with RDKit on a SMILES corpus (match atom sets; edit topology with H
counts and stereo flags ignored). On 2026-11-29 (Linux x86-64, chematic source
build of this change, RDKit 2026.09.2, 29 queries, seed 7, 1,500 rows each):

| Corpus | Matches | Deletes | Replacements | Side chains |
|---|---:|---:|---:|---:|
| `scripts/fixtures/chembl_accuracy_corpus_4999.smi` | 43,500 / 0 mismatched | 9,000 / 0 | 9,000 / 1 | 9,000 / 0 |
| `scripts/fixtures/nci_first_5k_smiles_only.smi` | 43,413 / 0 | 8,982 / 0 | 8,982 / 1 | 8,982 / 0 |

Both replacement mismatches have the same products in a different order.

## Substructure library and tautomer queries

`SubstructLibrary` keeps each molecule's RDKit Pattern fingerprint. A
molecule query is matched only against molecules whose fingerprint contains
every query bit; a substructure embedding maps each pattern embedding of the
query onto a distinct target embedding with the same elements and bond types,
so the screen skips only molecules that cannot match. SMARTS queries are
matched without the screen. `get_matches(query, max_results)` returns
ascending indices; `count_matches` and `has_match` are also provided.

`TautomerQuery` matches a target when any tautomer of the query matches it
with molecule-query semantics, reporting unique matches in query-atom order.
Tautomers come from chematic's native enumerator, whose rules differ from
RDKit's: it has no oxime/nitroso rule, so an oxime query does not reach
nitroso-like targets that RDKit's query matches.

`scripts/validation/rdkit_substruct_library_differential.py` (2026-11-29,
same host and RDKit, seed 7, 3,000 rows each):

| Corpus | Library: 30 queries | TautomerQuery: 15 queries |
|---|---|---|
| ChEMBL accuracy corpus | 3,000 molecules, 0 mismatched queries (also equal to an unscreened scan) | 45,000 comparisons, 1 mismatched |
| NCI first 5k | 2,996 molecules, 0 mismatched | 44,940 comparisons, 33 mismatched, all from the oxime query `CC=NO` |
