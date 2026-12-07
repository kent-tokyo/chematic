# Checked 3D MOL2 on Open Babel stereo discrepancies

This is an exposed, targeted follow-up to the charged-corpus comparison in
[PR #1664](https://github.com/kent-tokyo/chematic/pull/1664). It is not an
independent estimate of either reader's or the writer's general accuracy.
From the 882 charged input molecules in that comparison, 268 differed from the
source as canonical isomeric SMILES after Open Babel read-back. All 268 pairs
had equal non-isomeric canonical SMILES. RDKit 2026.09.3 graph substructure
matching identified 19 for which the Open Babel result contained the input
pattern without chirality but could not match it with chirality enabled.
This is an incompatibility under that matcher; it does not by itself classify
whether each declared center was inverted, lost, or otherwise represented.
The other discrepancies are outside this selected set.

`fixture.json` holds those 19 source and baseline Open Babel canonical SMILES.
It was selected after seeing the 882-row results, which were themselves
exposed during development. `select_mol2_stereo_cases.py` reconstructs the
fixture from `openbabel-882-comparison.json.gz` in PR #1664; the fixture records
the compressed comparison's SHA-256 and RDKit version.

The optional checked 3D converter from PR #1658 was run on the 19 inputs with
seed 42 and at most two attempts. The unpublished macOS arm64 CPython 3.13
source debug wheel had SHA-256
`44122bac0d01c4ee02b5d08b254054a1137034fc011d2d2ec1b3eea6f9bfc854`.
RDKit 2026.09.3 and Open Babel 3.2.1 were used independently to read each
returned MOL2; Open Babel's SMILES was canonicalized by RDKit for comparison.

| Result | Cases |
|---|---:|
| Returned and exact with both readers | 15 |
| Refused because checked identity differed | 4 |
| Timeout or worker failure | 0 |

The four refusals were rows 489, 762, 3249 and 4040. Each diagnostic indicated
an additional specified atom stereo on the converter's own read-back. The
converter's internal check uses its RDKit-compatible port; the external reads
above are separate checks. A rejection prevents a misleading output on those
four examples, but does not solve their conversion. Even on returned examples,
this small exposed set does not prove absence of false acceptance on other
molecules, for other readers, or for other seeds. It does not establish
coordinate accuracy or 3D energy quality. It covers the source Python build,
not a published wheel or a browser WASM build.

`results.json` contains each outcome, exact-match checks, errors, comparator
versions, timeout, and hashes. Reproduce with the optional checked-converter
build, RDKit 2026.09.3 and Open Babel 3.2.1:

```sh
python scripts/validation/mol2_checked_openbabel_stereo.py \
  benchmarks/2026-12-06-mol2-openbabel-stereo/fixture.json /tmp/results.json
```

## Exploratory 3D V3000 reader probe

As a separate feasibility check, `probe_sdf3d_unknown_stereo.py` used the same
four refused inputs and the source debug wheel to generate 3D coordinates with
`etkdg_embed_corrected_checked(seed=42, max_seeds=2)`. Explicit-H atom numbers,
formal charges and bond endpoint/types were checked against the RDKit graph.
The existing RDKit-based strict geometry verifier reported no contradiction or
unevaluable declared atom/bond stereo in the generated coordinates. That
screen is heuristic and does not prove conformer quality.

**RDKit**, not chematic, wrote each V3000 block using those coordinates. The
probe compared its ordinary block with a second block where, for each
unconfigured tetrahedral atom, it selected one single bond and set its bond
direction to `UNKNOWN`, preferring an explicit-H bond. It is a test of those
specific choices, not a search over every possible V3000 representation.

| Writer mode | RDKit exact input match | Open Babel exact input match |
|---|---:|---:|
| No added unknown-bond mark | 0 / 4 | 0 / 4 |
| Selected unknown-bond marks | 2 / 4 | 0 / 4 |

The two RDKit matches were rows 489 and 762, where an explicit-H bond was
marked. Rows 3249 and 4040 had unconfigured sulfur without an attached H;
the probe marked the first available single bond and neither reader produced
an exact match for those chosen blocks. For all returned molecules, the
input's specified stereo matched in the forward chirality-aware substructure
comparison; the non-exact outputs did not match in the reverse direction.
This describes the comparison procedure, not a general proof of atom-level
stereo correctness or reader behavior. Open Babel exited successfully in all
runs. The result does not establish that V3000 cannot encode these cases or
that any particular alternative writer must fail. It also does not test
chematic's own V3000 writer or the released package.

`sdf3d-probe.json` records selected atoms/bonds, exact matches, both matching
directions, reader versions, coordinate-stereo checks and hashes. Reproduce
with the debug wheel and readers described above:

```sh
python scripts/validation/probe_sdf3d_unknown_stereo.py \
  benchmarks/2026-12-06-mol2-openbabel-stereo/fixture.json /tmp/sdf3d-probe.json
```
