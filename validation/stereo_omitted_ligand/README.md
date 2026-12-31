# Omitted ligands at `@` and `@@`

A test table for one question: when a tetrahedral centre has only three written
ligands, where does a toolkit put the fourth? The fourth can be an implicit
hydrogen, a lone pair, or, in SMARTS, a ligand that the pattern does not mention.
The answer decides which mirror image `[S@](=O)(C)CC` is.

The table shows what each toolkit does. It does not say which reading is right.
It is plain tab-separated text, so any language can use it.

## Two readings

| Reading | Rule | `[S@](=O)(C)CC` looks from |
|---|---|---|
| `at_centre` | The omitted ligand stands where the centre is written, like the H of `[C@H]`. | the lone pair |
| `last` | The omitted ligand comes after all written ligands. | O |

They differ only when the centre is the first atom of its component. With one
atom in front of the centre, as in `C[S@](=O)CC`, both give the same arrangement.
The references in this table are written that way.

## Files

| File | Content |
|---|---|
| [`cases.tsv`](cases.tsv) | 31 SMILES and 18 SMARTS inputs with two references each |
| [`pairs.tsv`](pairs.tsv) | 8 SMARTS and SMILES pairs, where both sides depend on the reading |
| [`results.tsv`](results.tsv) | What each toolkit did, one row for each case |
| [`check.py`](check.py) | Derives the readings from the ligand orders and checks the tables; standard library only |
| [`run_python_toolkits.py`](run_python_toolkits.py), [`RunCdk.java`](RunCdk.java) | The programs that made `results.tsv` |

Columns of `cases.tsv`:

- `input`: the SMILES or SMARTS under test. For the mirrored test, swap `@` and
  `@@`; the result must swap too.
- `form_1`, `form_2`: the same centre with `@` and `@@`, written with an atom in
  front. For SMARTS they are the two target molecules.
- `ligands`: the written ligands in reading order. `^` is where the centre is
  written. A ring-closure digit counts at the place of the digit.
- `reference_ligands`: the same for `form_1`.
- `at_centre`, `last`: the form that each reading gives.

Values in `results.tsv`:

| Value | SMILES | SMARTS |
|---|---|---|
| `form_1`, `form_2` | the input is this molecule | the pattern matches only this molecule |
| `unspecified` | the toolkit does not keep the mark | |
| `both` | | the mark has no effect |
| `neither` | | no match |
| `inconsistent` | swapping `@` and `@@` does not swap the result | same |
| `error` | the toolkit rejects the input or a reference | same |

`pairs.tsv` rows are `match` or `no match`.

## Results

RDKit 2026.09.3, chematic 1.4.0, CDK 2.14.1, Open Babel 3.2.1 and Indigo 1.49.0,
run on Linux x86-64 on 2026-12-31.

**SMILES**

| Centre | Example | RDKit, chematic | CDK, Open Babel, Indigo |
|---|---|---|---|
| Hydrogen, written first | `[C@H](O)(C)CC` | `at_centre` | `at_centre` |
| Lone pair, written first | `[S@](=O)(C)CC` | `last` | `at_centre` |
| Lone pair, atom in front | `O=[S@](C)CC` | both readings agree | both readings agree |
| Lone pair, single bonds only, one ring-closure digit | `CC1CC[S@+]1[O-]` | the opposite of what both readings give | both readings agree |
| Same, written first | `[S@+]1([O-])CCC1C` | equals `at_centre` (the two effects cancel) | `at_centre` |
| Three-ligand carbon without H | `[C@](O)(C)CC` | RDKit drops the mark; chematic `last` | Indigo `at_centre`; the others drop the mark |

Not every toolkit keeps a mark on every element. Open Babel drops it on
three-ligand P, As and Se, CDK on As, and Indigo rejects it on As and Se.

**SMARTS**

| Pattern | Example | RDKit | chematic | CDK |
|---|---|---|---|---|
| H stated | `[C@H](O)(C)CC` | `at_centre` | `at_centre` | `at_centre` |
| Fourth ligand not mentioned, target has H or a heavy atom there | `[C@](O)(C)CC` | `last` | `at_centre` | `at_centre` |
| Fourth ligand not mentioned, target has a lone pair there | `[S@](=O)(C)CC` | `last` | `last` | `at_centre` |
| One ring-closure digit | `CC1CC[C@]1O` | the opposite of what both readings give | both readings agree | both readings agree |

Open Babel applies the mark in `[C@H](O)(C)CC` and when all four ligands are
written; for the other patterns it has no effect. Indigo's `loadSmarts` does not
apply it in any of these patterns, also not when all four ligands are written.

Two consequences:

- In RDKit, `[C@](O)(C)CC` and `[C@H](O)(C)CC` match opposite mirror images.
- In chematic, `[C,S;@](~O)(CC)C` matches C and S centres of opposite arrangement
  when the targets are written with an atom in front (`q-list-first-target-c` and
  `q-list-first-target-s`). CDK and RDKit each treat the two alike. This example
  and `pairs.tsv` come from
  [OpenSMILES issue 14](https://github.com/opensmiles/OpenSMILES/issues/14).

## How the results were made

Each toolkit is compared only with itself: it reads the input and both
references, and the comparison uses its own canonical SMILES (CDK: its identity
search). So a result does not depend on how another toolkit writes SMILES. Each
input was also run with `@` and `@@` swapped; no toolkit was inconsistent.

The references mean the same molecule in every toolkit. For all `form_1` strings,
RDKit, CDK, Open Babel and Indigo give the same standard InChI, or one without
that stereo layer where the toolkit drops the mark.

SMARTS stereo was switched on with `useChirality=True` in RDKit and
`use_chirality=True` in chematic; the others have no switch.

```bash
cd validation/stereo_omitted_ligand
pip install rdkit==2026.9.3 openbabel==3.2.1 epam.indigo==1.49.0 chematic==1.4.0
python3 run_python_toolkits.py rdkit      # also: openbabel, indigo, chematic
java -cp cdk-2.14.1.jar RunCdk.java .     # JDK 17 or newer
python3 check.py
```

In chematic's own tests, `crates/chematic-smarts/tests/omitted_ligand_table.rs`
runs every case. It also checks that `parse_lone_pair_as_hydrogen` gives the
`at_centre` form for every SMILES case.

## Limits

- Only tetrahedral centres with one omitted ligand. Not covered: centres that omit
  both a hydrogen and a lone pair (`C[P@H]CC`), allenes, and E/Z marks.
- The table records observations of the versions above, not the documented
  behaviour of the toolkits.
