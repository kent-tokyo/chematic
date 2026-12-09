# Cleanup: refresh of 47 exposed residuals

On 2026-12-09 JST, the 47 previously exposed rows in
`rdkit-cleanup-v1.2.2-source-stress-2026-11-21.json` were rechecked with a
local CPython 3.13.6 macOS arm64 wheel built from source candidate
`31b771e4` (based on `24bb2930`, plus the trajectory Python binding). This is
not the published v1.3.3 wheel. RDKit was 2025.09.3; the historical audit used
RDKit 2026.09.1. The table is not a same-condition before/after comparison.
Wheel, loaded extension and corpus hashes are recorded in `results.json`.

| Result | Rows |
| --- | ---: |
| Different after reparsing and RDKit sanitization | 44 |
| Cannot compare that way because RDKit's own Cleanup SMILES cannot be reparsed | 3 |
| Exact SMILES or equality after reparsing | 0 |
| Input/operation errors | 0 |

For the 44 differences the existing heuristic classifier assigns 30 to metal
disconnection policy, 2 to metal charge assignment and 12 to acid/base
reionization. These are broad triage labels, not independently adjudicated
causes, correctness judgments, or proof that the rows share one root cause.
The remaining three have reparsable chematic output but non-reparsable RDKit
Cleanup output on this RDKit version; no graph-equivalence result is asserted
for them. An additional in-memory audit (below) compares atom and bond data for all
47 rows. All inputs were previously exposed, so this is not a holdout or a
population accuracy estimate.

To repeat with this exact local wheel and RDKit 2025.09.3, install the wheel in
an isolated location and set `PYTHONPATH` to it, then run:

```sh
python3 scripts/validation/refresh_cleanup47.py --wheel /path/to/chematic.whl --output /tmp/cleanup47.json
```

The script checks that the loaded native extension matches the wheel's bytes.
Different Python versions, builds or comparator versions need a separately
identified run; the hashes in the JSON identify this observation.

## In-memory follow-up

`in-memory.json` uses the existing atom/connectivity audit against the same
wheel and RDKit. It verifies installed package files against the wheel except
for cached Python bytecode, which pip may regenerate. The loaded extension is
verified in both runs. The audit compares atom element, charge and attached H
and connectivity by graph isomorphism; where these agree it also compares
isotope and bond order after a MOL conversion, then sanitizes the RDKit
in-memory result. It records separately whether the original input-to-output
formula changes.

- 15 rows have matching tested graphs and matching SMILES after sanitizing the
  RDKit in-memory result. All 15 were among the 44 serialization differences
  above; this is evidence of a representation difference under this method.
- 32 rows enter the audit's `chemical_difference` category, including all
  three non-reparsable RDKit outputs. That category includes formula changes
  and graph differences and does not determine which behavior is correct.
  Independent adjudication of those rows remains open.

The counts come from different methods and should not be added to the first
table. Neither method proves equality of every stereo or radical property.
Reproduce the in-memory run in the same environment with:

```sh
python3 scripts/validation/audit_cleanup_regressions.py \
  --wheel /path/to/chematic.whl --candidate-commit 31b771e4 \
  --chematic-version 1.3.3 --rdkit-version 2025.09.3 --skip-wheel-pyc \
  --output /tmp/cleanup47-in-memory.json
```

## Post-hoc tautomer-key check

For the 32 in-memory `chemical_difference` rows, `tautomer-keys.json` compares
the reparsed output SMILES using the default RDKit 2025.09.3 canonical tautomer
rules. The canonical keys differed for all 29 pairs that RDKit could parse;
the remaining three could not be compared because RDKit could not reparse its
own output. No comparison raised an enumerator error. The script, two input
records and RDKit version are identified by hashes in the result.

This is a limited post-hoc triage result. Different canonical tautomer keys do
not prove that two structures cannot be related by any tautomeric, resonance,
metal-coordination, or other chemical transformation, nor do they adjudicate
which Cleanup output is correct. In particular, the rules may be incomplete
for these structures. The original 32 rows remain open for independent review.

```sh
python3 scripts/validation/audit_cleanup_tautomer_keys.py \
  --output /tmp/cleanup-tautomer-keys.json
cmp /tmp/cleanup-tautomer-keys.json \
  validation/results/cleanup47-rdkit-2025-2026-12-09/tautomer-keys.json
```

## Explicit metal-hydrogen diagnostic

Two of the 32 residuals, indices **2025** and **2203**, contain an explicitly
written hydrogen on Fe or Pt. On the same pinned candidate wheel and RDKit
2025.09.3, both input parsers record one such hydrogen. Chematic's cleaned
in-memory atom table retains one attached hydrogen on the metal and its input
formula. RDKit's `MetalDisconnector` alone sets the metal's explicit-hydrogen
count to zero, and full `Cleanup` also has zero; the in-memory RDKit formula
has one fewer hydrogen. This is a source-supported explanation of a concrete
behavioral difference, rather than evidence that the difference is merely
SMILES serialization. It does not by itself settle the intended chemistry for
every metal hydride or adjudicate all other changes in these molecules.

The same observation was reproduced in seven constructed examples involving
Fe, Pt, Co and Ni, with the candidate's input/output formula unchanged in all
seven. The pinned RDKit source's
[`MetalDisconnector::adjust_charges`](https://github.com/rdkit/rdkit/blob/fd677c59b21ffbf50157752102216660324ac1f1/Code/GraphMol/MolStandardize/Metal.cpp#L243-L252)
sets the metal atom's explicit H count to zero in that routine. The retrieved
`Metal.cpp` SHA-256 was
`3e691d1a38409643fafdc1937eaef5bb72204286a0eb17b88c9b2aaab358ed53`.
The source behavior and observations are specific to this pinned version;
they are not a claim about later releases. Chematic's atom table reports total
attached H, while RDKit's reported value is the explicit-H field; the
constructed and original inputs have one explicitly bracketed metal H.

`metal-h-diagnostic.json` records all nine rows, formulas, metal atom fields,
source-case and script hashes. The diagnostic verifies the candidate wheel
hash and 50 installed wheel files, excluding pip-rewritten `RECORD` and
regenerated bytecode. Reproduce with RDKit 2025.09.3 and the exact local
candidate wheel installed on `PYTHONPATH`:

```sh
PYTHONPATH=/path/to/candidate/site-packages \
  python3 scripts/validation/audit_cleanup_metal_h.py \
  --wheel /path/to/chematic-1.3.3-candidate.whl \
  --output /tmp/cleanup-metal-h.json
cmp /tmp/cleanup-metal-h.json \
  validation/results/cleanup47-rdkit-2025-2026-12-09/metal-h-diagnostic.json
```

The mechanistic explanation narrows two cases; all 32 remain in the historical
`chemical_difference` count, and the broader chemical-correctness review
remains open.

## Fused O−/N+ charge-recombination diagnostic

The three RDKit outputs that could not be reparsed are indices **1497**,
**1630** and **2677**. Each input has an O− and N+ separated by a five-atom
path. Applying only RDKit 2025.09.3's in-place
[1,5-separated-charge rule](https://github.com/rdkit/rdkit/blob/fd677c59b21ffbf50157752102216660324ac1f1/Code/GraphMol/MolStandardize/TransformCatalog/normalizations.in#L49-L51)
changes those two charges to neutral in all three cases; the full RDKit
`Cleanup` does the same. In index 1630 other parts of the molecule also change,
so the isolated rule is used only to identify this charge-pair transformation,
not to claim it explains every difference.

The pinned chematic candidate retains the O−/N+ pair in these three inputs,
and RDKit can parse the candidate's serialized output. RDKit cannot parse its
own serialized `Cleanup` output for any of the three. The candidate's source
and [regression test](https://github.com/kent-tokyo/chematic/blob/e98b6f1ee9a0d70080a150b30bc2f86de2ff2366/crates/chematic-chem/src/standardize/cleanup.rs#L906-L930)
explicitly retain the original form when the proposed neutralized form cannot
be Kekulé-assigned by chematic. This is an observed, guarded behavior difference
in these fixed inputs, not proof of either toolkit's general chemical
correctness. The previous 32-row audit count is unchanged.

`fused-charge-diagnostic.json` stores the three atom-indexed paths, charge
states and outputs, together with source and script hashes. It verifies the
same candidate wheel and installed package as the metal-hydrogen diagnostic.
The pinned RDKit `normalizations.in` SHA-256 was
`5463fdb3c308a5635645958d3014164a1d021838fe7809db33edea462b000aaa`.

```sh
PYTHONPATH=/path/to/candidate/site-packages \
  python3 scripts/validation/audit_cleanup_fused_charge.py \
  --wheel /path/to/chematic-1.3.3-candidate.whl \
  --output /tmp/cleanup-fused-charge.json
cmp /tmp/cleanup-fused-charge.json \
  validation/results/cleanup47-rdkit-2025-2026-12-09/fused-charge-diagnostic.json
```

## Reionization-stage trace

For the remaining 27 of the 32 rows, the previously identified differing
atom indices were followed through the pinned RDKit Cleanup sequence:
remove hydrogens, disconnect metals, normalize in place, then reionize in
place. These are the stages in the pinned
[`cleanupInPlace`](https://github.com/rdkit/rdkit/blob/fd677c59b21ffbf50157752102216660324ac1f1/Code/GraphMol/MolStandardize/MolStandardize.cpp#L184-L192).

In 26 of 27 rows, the formal-charge or attached-H state of at least one
tracked atom changed during the RDKit reionization step. The other row was
index 3849. All 27 final tracked states matched the earlier in-memory RDKit
audit. At the tracked atoms only, the chematic final states already matched
the pre-reionization RDKit states in four rows (403, 1366, 1854 and 3154).
This does not assert equality of the complete intermediate molecules, locate
every cause of the differences, or choose a chemically correct protonation
state. The broader classification and chemical review remain open.

`reionization-stage-diagnostic.json` contains every tracked atom, state and
source hash. Reproduce with RDKit 2025.09.3:

```sh
python3 scripts/validation/audit_cleanup_reionization_stage.py \
  --output /tmp/cleanup-reionization-stage.json
cmp /tmp/cleanup-reionization-stage.json \
  validation/results/cleanup47-rdkit-2025-2026-12-09/reionization-stage-diagnostic.json
```

## Reionizer loop-avoidance logs

The pinned RDKit reionizer's info logs were captured separately for the same
27 stage-trace rows. It logged its loop-avoidance abort in **18 of 27** rows;
17 of those also had a changed tracked charge/H state during reionization,
and one did not. These are internal diagnostic messages: Cleanup still
returned an output, and the log does not establish that either output is
chemically wrong or that every possible proton placement is equivalent.
Other rows and other RDKit versions may behave differently.

`reionization-log-diagnostic.json` records each message and its source hashes.
Timestamps and whitespace were normalized for repeatability. Reproduce with
RDKit 2025.09.3:

```sh
python3 scripts/validation/audit_cleanup_reionization_logs.py \
  --output /tmp/cleanup-reionization-logs.json
cmp /tmp/cleanup-reionization-logs.json \
  validation/results/cleanup47-rdkit-2025-2026-12-09/reionization-log-diagnostic.json
```

## Serialization, formula and independent parser follow-up

A post-hoc audit examined all 47 rows using the pinned candidate wheel, RDKit
2025.09.3 and a separate Indigo 1.46.0 parser. It distinguishes the in-memory
Cleanup result from the molecule obtained by writing and reparsing SMILES:

| Check | Outcome |
| --- | ---: |
| Candidate in-memory formula vs its SMILES reparsed by RDKit | 47 / 47 match |
| RDKit raw Cleanup SMILES reparsed by RDKit | 44 / 47 parse |
| Of those 44, formula changes from RDKit's in-memory Cleanup result | 20 / 44 |
| RDKit raw Cleanup result sanitized before writing, then reparsed | 47 / 47 parse and retain the sanitized in-memory formula |

In the 20 affected cases, the raw RDKit output gains one or two hydrogens on
reparsing. All 20 raw-versus-sanitized SMILES pairs also yield different gross
formulas when independently read by Indigo. Indigo's gross formula does not
encode isotopes or charge; this check concerns the observed hydrogen difference.
Indigo parses all 47 strings from each Cleanup output; it reports aromatic
nitrogen valence/implicit-H warnings for RDKit outputs 1497, 1630 and 2677,
which are also the three raw RDKit outputs that RDKit cannot reparse. It reports
no such warnings for candidate output strings. Indigo rejects three original
input strings for stereochemical errors. A successful parse or absence of a
warning is not proof of chemical correctness.

All 15 rows previously classified `representation_difference_after_sanitize`
are among the 20 affected by the raw RDKit serialization formula change. That
classification means that *after separately sanitizing* the RDKit in-memory
result, its tested graph and SMILES agree with the candidate; it must not be
read as saying that the raw serialized RDKit result preserves its in-memory
formula. The other five affected rows are in the existing 32-row chemical-
difference category. These findings clarify the comparison boundary; they do
not adjudicate the remaining graph differences or establish that all radicals,
isotopes or stereochemistry are preserved. In particular, raw and sanitized
SMILES are distinct observations and should not be substituted for each other.

`serialization-formula.json` records every result, including independent parser
warnings, RDKit radical counts, the native Indigo binary hash, and both earlier
input hashes. The exact script output reproduced byte-for-byte on a second run.
The Indigo version recorded is `1.46.0.0-gb36d38f52-aarch64-darwin-appleclang-17000013`.

```sh
PYTHONPATH=/path/to/candidate/site python3 scripts/validation/audit_cleanup_serialization_formula.py \
  --wheel /path/to/chematic-1.3.3-cp313-cp313-macosx_11_0_arm64.whl \
  --output /tmp/cleanup-serialization-formula.json
```

### Radical-assignment and RDKit version probe

The same 47 inputs were independently run with pinned macOS arm64 CPython 3.13
wheels for RDKit 2025.09.3 and 2026.03.6. For these records the two versions
produced identical recorded raw Cleanup SMILES, in-memory formula and radical
counts, and results after the two interventions below. The conclusion is
limited to these versions and this exposed corpus.

Before writing the Cleanup product, we applied only RDKit's
`SANITIZE_FINDRADICALS` step to a copy, without running full sanitization.
Radical counts changed in 21 of 47 cases. For all 20 cases whose raw Cleanup
SMILES had changed the formula on reparsing, the radical-only intervention made
the reparsed formula match the original in-memory formula. One further case
had a changed radical count without a formula change in its raw round trip.
The three raw outputs that RDKit could not reparse (1497, 1630, 2677) still
could not be reparsed after the radical-only intervention; full sanitization
made all three reparsable. Thus, radical assignment identifies a specific
boundary affecting the 20 formula round trips, but it does not by itself
address all three aromatic-N failures or prove preservation of the entire
chemical graph.

The [2025.09.3 Cleanup source](https://github.com/rdkit/rdkit/blob/fd677c59b21ffbf50157752102216660324ac1f1/Code/GraphMol/MolStandardize/MolStandardize.cpp#L179-L193)
shows that the Cleanup pipeline removes H, disconnects metals, normalizes,
reionizes and assigns stereochemistry without a final full sanitization. That
source observation and the isolated intervention explain the observed
serialization boundary for these cases; they are not a claim about RDKit
versions in general or an independent correctness verdict.

The artifact `rdkit-radical-versions.json` records the raw, radical-only and
fully sanitized output and formula for each version and row. The driver checks
wheel hashes and installed wheel files and uses a separate process per version.
The complete result was reproduced byte-for-byte:

```sh
python3 scripts/validation/audit_cleanup_rdkit_radicals.py \
  --rdkit-2025-wheel /path/to/rdkit-2025.9.3-cp313-cp313-macosx_11_0_arm64.whl \
  --rdkit-2025-site /path/to/rdkit2025/site \
  --rdkit-2026-wheel /path/to/rdkit-2026.3.6-cp313-cp313-macosx_11_0_arm64.whl \
  --rdkit-2026-site /path/to/rdkit2026/site --output /tmp/cleanup-radicals.json
```

## Adjudication of the 32 rows (2026-12-09)

`adjudication-rdkit-2026-09-3.json` closes the open review of the 32
`chemical_difference` rows with fixed criteria instead of a chemical oracle.
It was produced on Linux x86-64 from main `e7463d0f` using the Rust
`cleanup_rdkit_dump` example (the Cleanup path the bindings call) and RDKit
2026.09.3, the current parity comparator. For each row it checks:

- whether each written SMILES, reparsed by RDKit, keeps the input formula and
  net charge, and whether RDKit's in-memory product keeps the input formula;
- whether a second Cleanup of each output returns the same string.

| Verdict | Rows | Meaning |
| --- | ---: | --- |
| `chematic_defect` | 0 | Chematic output changes formula or charge, cannot be reparsed, or is not a fixed point |
| `rdkit_output_not_conserving` | 8 | Chematic passes; RDKit's written or in-memory product changes formula or charge, or cannot be reparsed |
| `rdkit_not_fixed_point` | 16 | Both conserve formula and charge; RDKit's own output changes on a second Cleanup, chematic's does not |
| `accepted_policy_divergence` | 8 | Both pass every check and differ only in where a charge or hydrogen is placed |

Decision: no Cleanup code change. Chematic's output passes every check in all
32 rows. The eight RDKit non-conserving rows are the metal-hydride rows 2025
and 2203 (RDKit's in-memory product drops the metal hydrogen), the fused
O−/N+ rows 1497, 1630 and 2677 (RDKit cannot reparse its own output), and the
radical rows 1471, 3849 and 4027 (RDKit's written SMILES gains one hydrogen on
reparse). The eight accepted divergences
(65, 83, 101, 809, 911, 1664, 2076, 2855) are carbanion placements after
reionization or metal disconnection. For the five cyclic polyenide rows,
chematic's standalone `reionize` gives RDKit's string; Cleanup differs because
it rejects a proton transfer to an equally strong acid site, which keeps
Cleanup idempotent. Neither placement is chemically preferred by these
criteria, and changing the guard would alter hash-pinned standardization
evidence, so the divergence is accepted and documented rather than aligned.

These are exposed rows, not a holdout. The criteria are necessary conditions
for a sound result, not proof of chemical correctness.

```sh
cargo build --release -p chematic-chem --example cleanup_rdkit_dump
python3 scripts/validation/adjudicate_cleanup32.py \
  --dump-bin target/release/examples/cleanup_rdkit_dump --output /tmp/adjudication.json
```
