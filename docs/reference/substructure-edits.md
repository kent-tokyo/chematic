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
| Many SMARTS against each molecule | loop of `HasSubstructMatch` | [`chematic.SmartsSet`](smarts-set.md) | `chematic_smarts::SmartsSet` |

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

## Chirality (`useChirality=True`)

`mol_substruct_matches(..., use_chirality=True)` (Rust
`chematic_chem::substruct_edit::substruct_matches_mol_with_chirality`, or
`chematic_smarts::substruct_matches_mol_chiral` with explicit stereo sets),
`has_mol_substruct`, the three edits, `SubstructLibrary.get_matches` /
`count_matches` / `has_match`, and `rdkit_compat`'s `HasSubstructMatch`,
`GetSubstructMatch(es)`, `DeleteSubstructs`, `ReplaceSubstructs` and
`ReplaceSidechains` take RDKit's `useChirality` flag. After a complete
embedding, as RDKit's final check does:

- a query atom with a tetrahedral tag and at least three bonded neighbours
  needs a tagged target atom with the same handedness relative to the mapped
  neighbours; a target ligand the query does not map (a heavy atom where the
  query has H) takes the query's unmapped position;
- a query double bond with E/Z needs an E/Z target bond with the same
  relative sides of the mapped substituents;
- unspecified query stereo matches any target, and specified query stereo
  never matches an unspecified target.

Only the declarations RDKit's `MolFromSmiles` keeps count: a tag on an atom
that is not a stereocentre (`C[C@H](C)O`) or E/Z in a small ring is ignored on
both sides, using chematic's port of RDKit's legacy stereo perception. SMARTS
queries with the flag enforce their `@`/`@@` and `/`/`\` primitives.
`TautomerQuery.substruct_matches` / `is_substruct_of` also take
`use_chirality` (since 1.2.10): as in RDKit's template query, stereo on atoms
whose H count or charge changes in some tautomer, and on bonds whose order
changes, is ignored; the rest must agree. `GetSubstructMatches` now follows
RDKit's keyword order (`uniquify`, `useChirality`, ..., `maxMatches`).

`scripts/validation/rdkit_substruct_chirality_differential.py` cuts queries
from stereo-bearing molecules (radius-1/2 environments of each stereocentre
and E/Z bond), adds each query's enantiomer, its E/Z flip and a
random-atom-order SMILES, and matches them against the source molecule and 20
other stereo molecules. It compares ordered matches with `uniquify=False`, so
symmetric embeddings and query-atom order must agree too. On 2026-11-29 (Linux
x86-64, source build of this change, RDKit 2026.09.2, seed 7, 1,500
molecules each):

| Corpus | Comparisons | With RDKit matches | Mismatched |
|---|---:|---:|---:|
| `scripts/fixtures/chembl_accuracy_corpus_4999.smi` | 153,111 | 39,728 | 0 |
| `scripts/fixtures/descriptor_census_corpus.smi` | 157,038 | 47,438 | 0 |

(The NCI fixture has no stereo. Fragment queries RDKit cannot parse, such
as aromatic atoms cut out of their ring, are skipped.)

### Validated scope

`scripts/validation/rdkit_substruct_chirality_scope.py` adds the cases the
corpus cut does not stress, and counts false positives (FP, embeddings
chematic reports and RDKit does not) and false negatives (FN) separately,
again with ordered `uniquify=False` matches. Categories: **symmetric** (meso,
C2, ring cis/trans and pseudo-asymmetric ring centres, curated plus corpus
molecules with tied canonical ranks among stereo atoms; every stereoisomer
against every other), **partial** (half of the query's stereo marks removed),
**unspecified** (stereo removed from all or half of the target, or from the
whole query), **ez** (radius 1-3 cuts around double bonds with one end
flipped, plus imines, oximes, azo, dienes and 8-ring double bonds),
**permutation** (query and target both in random atom order),
**heteroatom** (S, S+, P, N+, Si and implicit-H centres) and **tautomer**
(`TautomerQuery` against `rdTautomerQuery` with `useChirality`; comparisons
whose tautomer sets already differ without chirality are skipped, so only the
stereo step is tested). On 2026-11-29 (Linux x86-64, source build, RDKit
2026.09.2, seed 11, 1,000 molecules per corpus):

| Category | ChEMBL comparisons | FP | FN | Descriptor-census comparisons | FP | FN |
|---|---:|---:|---:|---:|---:|---:|
| symmetric | 820 | 0 | 0 | 1,240 | 0 | 0 |
| partial | 46,332 | 0 | 0 | 47,322 | 0 | 0 |
| unspecified | 4,722 | 0 | 0 | 4,887 | 0 | 0 |
| ez | 5,850 | 0 | 0 | 6,750 | 0 | 0 |
| permutation | 3,148 | 0 | 0 | 3,258 | 0 | 1 |
| heteroatom | 172 | 0 | 0 | 172 | 0 | 0 |
| tautomer | 3,724 | 8 → 0 | 0 | 4,024 | 0 | 0 |
| **total** | **64,768** | **8 → 0** | **0** | **67,653** | **0** | **1** |

FP and FN are embedding counts; no comparison had a match on one side and
none on the other except the permutation FN. Before the fix below the
tautomer lane also had a phosphinic-acid FP.

Known differences:

- **Three-coordinate bridgehead centres with a ring-opening digit.** In
  small bridged bicycles (1-azabicyclo[2.2.1]heptane and its P and S+
  analogues), where RDKit keeps lone-pair stereo, RDKit reads `[N@]` on an
  atom that opens a ring bond with the opposite sense to OpenSMILES (lone
  pair in the implicit-H position). chematic follows OpenSMILES: the carbon
  analogue of `C1[N@]2CC[C@@H](C2)C1` (`C1[C@H]2CC[C@@H](C2)C1`) cannot be
  embedded, yet RDKit treats the N form as the same molecule as
  `C1[C@H]2CC[N@](C2)C1`. Queries and targets written with the centre on a
  ring-opening digit can then disagree with RDKit (the single permutation FN).
  Monocyclic and [2.2.2] centres are unaffected (RDKit drops their stereo).
- **Tautomer stereo masks follow each enumerator.** A centre that is
  tautomerically labile for one enumerator and not the other is ignored by
  one side only. Until 1.2.10 chematic also turned the N-methyl enamine of the
  threonine side chain of `CN[C@H](C(=O)N)[C@@H](C)O` into an imine, which
  gave all 8 ChEMBL tautomer FPs (actinomycin analogues). The enamine rule
  above removed them (re-run 2026-11-30, RDKit 2026.09.3: 3,773 tautomer
  comparisons, 0 FP, 0 FN).
- A tautomer that only relabels the query (moving H between the equivalent
  oxygens of `CC[P@@](C)(=O)O`) used to let the enantiomer match under
  `useChirality`; `TautomerQuery` now keeps one tautomer per constitution.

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
RDKit's. An oxime query reaches its nitroso tautomer (`oxime-nitroso` rule,
added in 1.2.8) as in RDKit. After 1.2.8, a 1,3 H shift from carbon onto an
imine nitrogen (`C-C=N` to `C=C-N(H)`) follows RDKit's "aliphatic imine"
transform: it is made only when that nitrogen already carries an H or an aryl
group. An oxime therefore no longer reaches its N-hydroxy enamine (`CC=NO` to
`ONC=C`), which matched the `C=C-N-O` part of nitroalkenes, and N-alkyl imines
no longer reach enamines. That change left `canonical_tautomer` the same for
the 1,200 molecules with a non-aromatic `C=N` in the three corpora below.
(`canonical_tautomer` in this section is `native_canonical_tautomer` since 1.4.1.)

Since 1.2.11 the reverse shift, N-H onto carbon (`N(H)-C=C` to `N=C-C(H)`),
follows RDKit too: from an `NH2` or `NH`-aryl donor ("aliphatic imine r"), or
from any other N-H whose neighbours are all carbon onto an acyclic CH2/CHR
with no heteroatom neighbour ("special imine f"). An N-H shift onto carbon
across a nitrogen (hydrazone `C=N-NH2` to azo `C(H)-N=NH`) is not made, as in
RDKit. This changes `canonical_tautomer` for 700 of the 14,625 molecules in
the three corpora, and its agreement with RDKit 2026.09.3's
`CanonicalTautomer` rises from 10,901 to 11,443 (550 gained, 8 lost, mostly
anilides that are no longer drawn as dearomatized imines).

`scripts/validation/rdkit_substruct_library_differential.py` (2026-11-29,
Linux x86-64, source build, RDKit 2026.09.2, seed 7, 3,000 rows unless noted;
the imine lane is 10 oxime, imine, enamine and hydrazone queries):

| Corpus | Library: 30 queries | TautomerQuery: 15 queries | Imine lane: 10 queries |
|---|---|---|---|
| ChEMBL accuracy corpus | 3,000 molecules, 0 mismatched queries (also equal to an unscreened scan) | 45,000 comparisons, 0 mismatched | 30,000, 1 mismatched |
| NCI first 5k | 2,996 molecules, 0 mismatched | 44,940, 0 mismatched | 29,960, 4 mismatched |
| rdkit-js browser 10k (all 10,000 rows, not used while fixing) | 10,000 molecules, 0 mismatched | 150,000, 6 mismatched | 100,000, 20 mismatched |

In 1.2.7 the TautomerQuery lane had 1 (ChEMBL) and 33 (NCI) mismatches, and
7 in 1.2.8, all from the oxime query. Every remaining mismatch predates this
change and is a known enumerator difference, not an oxime: the hydrazone
query `CC=NN` also reaches its azo tautomer (`N=NCC`), which RDKit does not,
and so matches azides and azo compounds (all imine-lane mismatches); and
`Nc1ncccn1` misses an amidine-like imino tautomer that RDKit enumerates in six
fused 2-iminopyrimidines (rdkit-js lane, missing matches). On the same rows
the 1.2.8 enumerator had 179 mismatched comparisons across both tautomer
lanes (1/47, 6/19 and 15/91); this change removes 148 over-matches and adds
no missing match.

Re-run after the enamine and hydrazone rules (2026-11-30, RDKit 2026.09.3,
same seeds; the script now also has an enamine lane of 6 queries, including
the threonine fragment):

| Corpus | Library | TautomerQuery | Imine lane | Enamine lane |
|---|---|---|---|---|
| ChEMBL accuracy corpus | 0 mismatched | 45,000, 0 | 30,000, **0** (was 1) | 18,000, 0 |
| NCI first 5k | 0 mismatched | 44,940, 0 | 29,960, **0** (was 4) | 17,976, 0 |
| rdkit-js browser 10k | 0 mismatched | 150,000, 6 | 100,000, **0** (was 20) | 60,000, 0 |

The 6 remaining mismatches are the `Nc1ncccn1` fused 2-iminopyrimidine
tautomers above (missing matches).
