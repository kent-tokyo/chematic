# MOL2 formal-charge reader interoperability

The hub's writer previously emitted `charge` entries in UNITY_ATOM_ATTR.
RDKit's MOL2 reader instead uses numeric `AtomExpr` entries; in the absence of
those entries it guesses formal charges. For example, the published chematic
1.3.0 macOS wheel wrote `[CH3-]` such that RDKit 2026.09.3 read `[CH3]`, and
RDKit could not sanitize its `[CH3+]` output. A locally built source wheel
writes both attributes, and RDKit read both back with their original charges.

A numeric AtomExpr suppresses RDKit's charge-guessing path. Thus adding the
attribute alone broke RDKit read-back of `[O-]C=O` and the zwitterion
`[NH3+]CC(=O)[O-]`: their carboxylate `ar` bonds had depended on that path.
The hub writer now retains the explicit single/double orders for carboxylates.
This changes generated MOL2 bond tokens; it does not establish equivalence for
all MOL2 readers. The loss-aware editable record writer synchronizes a numeric
AtomExpr with `charge` when both exist, while preserving AtomExpr-only and
non-numeric opaque source attributes.

Fifteen targeted charged structures, including carbon anions and cations,
formate, a zwitterion, nitrobenzene, ammonium, chloride, borohydride and Fe(II),
matched their input canonical SMILES after read-back by RDKit 2026.09.3,
RDKit 2026.03.3 and Open Babel 3.2.1. The first two read the output directly;
Open Babel's canonical SMILES was reparsed and canonicalized by RDKit 2026.09.3
for comparison. These are targeted compatibility checks, not a broad claim
about charge preservation for arbitrary elements and readers.

A paired comparison on exposed corpus rows 1,000–1,999 used the public 1.3.0
Python wheel as baseline and a local debug source wheel as candidate on macOS
arm64 CPython 3.13.6 with RDKit 2026.09.3. The read-back SMILES were unchanged
on all 1,000 rows; both matched the original input on 745/1,000. A separate
previously recorded published-WASM 400-row export and the local Python source
wheel gave identical RDKit read-back SMILES on all 400, with 307/400 exact for
both. These corpora were used in development and the remaining mismatches
include other stereo/representation issues; neither run proves independent or
general correctness.

The same paired procedure was subsequently extended to all 10,000 exposed
rows. RDKit read-back was identical for 9,890 rows; exact isomeric-SMILES
matches increased from 7,245 to 7,255, with no previously exact row becoming
inexact. Of the 110 changed rows, both versions produced readable outputs for
108. In 107 of those 108 the candidate's total formal charge matched the
source while the baseline's did not; both outputs remain different from the
source on many of these structures because of other representation or stereo
differences. One previously unreadable output became readable, and one
previously readable output became unreadable. The latter is corpus row 8341,
an iron-containing organometallic structure: after the explicit charges are
applied, RDKit's MOL2 sanitization rejects the emitted carbon valence. The
baseline was readable but had different connectivity/charge representation
from the source. This is a real reader-availability regression and remains
unresolved. These observations do not imply that all changed structures are
chemically correct.

For row 8341 specifically, Open Babel 3.2.1 read both outputs and produced a
SMILES that RDKit 2026.09.3 canonicalized to the input. RDKit's default MOL2
reader rejected the candidate, while parsing it with `sanitize=False` and
`removeHs=False`, then applying `Chem.SanitizeMol`, removing hydrogens and
assigning stereochemistry, produced the input's canonical SMILES. The same
explicit sequence on the baseline did not match the input. In this example,
full sanitization converts an anionic carbon-to-iron single bond to a dative
bond; the unsanitized candidate carries the source formal charges. RDKit's
[MOL2 parser](https://github.com/rdkit/rdkit/blob/Release_2026_09_3/Code/GraphMol/FileParsers/Mol2FileParser.cpp)
deliberately excludes organometallic cleanup from its default sanitization.
Full sanitization changes bond interpretation and does not follow the normal
MOL2 reader's exact stereo-processing order. This single example is neither a
general workaround nor evidence that it is safe for other molecules.

`organometallic-baseline.json` and `organometallic-candidate.json` record the
two builds and all three reader paths. To reproduce each in an environment
with RDKit and Open Babel:

```sh
python scripts/validation/mol2_organometallic_boundary.py \
  --corpus validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi \
  --output /tmp/mol2-organometallic.json
```

`published-10k.json.gz` and `source-10k.json.gz` record all per-row outputs.
`scripts/validation/mol2_charge_wheel_all10k.py` reruns this wider comparison
one build at a time; the same wheel hashes and environment apply.

`published-1000.json.gz` and `source-1000.json.gz` contain the per-row
comparison inputs and outputs, extension hashes, corpus hash and environment.
The public wheel SHA-256 is
`31fa0df7262b415f1752d97917c54a7d71a3efc8373ea2c91bd72c560eb95590`;
the unpublished debug wheel SHA-256 is
`1be81c29bf72b9538bbac12b0f2b21c64818da496498960582dbc0a181095bf6`.
`wasm-400-summary.json` records the hash of the prior local WASM export and
counts. Reproduce each side of the 1,000-row run in an environment containing
the desired chematic build and RDKit 2026.09.3:

```sh
python scripts/validation/mol2_charge_wheel_differential.py /tmp/mol2-results.json
```

The 15-case regression test is
`crates/chematic-py/tests/test_hub_mol2_formal_charge_rdkit.py`. Rust tests also
check single/double carboxylate bonds and updating paired charge attributes.

## Charged-corpus Open Babel comparison

On the same exposed 10,000-row corpus, RDKit 2026.09.3 selected the 882 inputs
containing at least one formally charged atom. The public Python wheel and the
local source wheel exported all 882 to named MOL2 records. Open Babel 3.2.1
converted both streams to canonical SMILES. Its two output files were
byte-identical; after reparsing and canonicalizing with RDKit 2026.09.3, both
matched the input on 614/882 rows, with no parse failures and no differences
between builds. This checks output equivalence on this charged subset, not
whether either output is chemically correct on the other 268 rows. Open Babel
reported 26 atom-type translation warnings concerning 25 named records; the
two warning logs were also byte-identical. This does not cover uncharged input,
other Open Babel versions, or all MOL2 readers.

All 882 pairs produced the same RDKit SMILES when `isomericSmiles=False` was
used on each side. That serialization omits stereo and isotope distinctions;
it does not establish that the full input records are equivalent or by itself
identify which omitted feature caused any particular mismatch.

The CLI reported `Open Babel 3.2.1 -- Jul 11 2026 -- 19:21:27`; its executable
SHA-256 was `733b2c925d60b17a5c9d8ce9ec841e918cc20c7634301e23f9008a187d1d9bc5`
(this hash does not cover shared libraries). Both uncompressed SMILES outputs
had SHA-256 `ea4e618205cc753cb7f7c9e94df5b4a63513b4a47f85643eccdba4af1d92bd91`.
The compressed report contains per-row canonical results, the two manifests
record wheel-extension and MOL2 hashes, and the identical output and warning
log are archived alongside it.

To reproduce, run the export command once in an environment containing the
published wheel and once with the source wheel, choosing distinct file names:

```sh
python scripts/validation/mol2_openbabel_export.py \
  validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi /tmp/base.mol2 /tmp/base.json
# Repeat with the other wheel to create /tmp/candidate.mol2 and /tmp/candidate.json.
obabel -imol2 /tmp/base.mol2 -ocan -O /tmp/base.smi
obabel -imol2 /tmp/candidate.mol2 -ocan -O /tmp/candidate.smi
python scripts/validation/mol2_openbabel_compare.py \
  validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi \
  /tmp/base.smi /tmp/candidate.smi /tmp/base.json /tmp/candidate.json /tmp/compare.json
```

## Node WASM source build

An unpublished Node-target `wasm-pack --dev` build of this branch, exercised
with Node 24.5.0 on the same machine, produced MOL2 for the same 15 charged
structures and the first 400 exposed corpus rows. RDKit 2026.09.3 read all 15
targeted examples as their input canonical SMILES. Its read-back of the 400
corpus rows was identical to the previously recorded published-WASM output,
including 307 exact input matches and 93 mismatches. No export or read-back
failed. These results use a source build, not a published npm package or a
browser test. The WASM module SHA-256 was
`fee513ee0405ab7b0bc9628f68b56d960196ddf0af4d0f98500366ff24ace699`, and the
generated JS glue SHA-256 was
`e433342e395d395b3b127996f4b1ea87b8e281cd4cb3fb8d5a5ee2e2a43b3c23`.
The raw generated output SHA-256 was
`f8c8ae2c42432c015f490b6d30e52ec2524072c71ae782de233ea16eb3469b01`.
The Node binding also passed the checked-in `hub_mol2_formal_charge.test.mjs`
test against this build.

`published-wasm-400.json.gz` and `source-wasm.json.gz` contain the archived
baseline and candidate exports. To regenerate and compare the WASM output:

```sh
node scripts/validation/mol2_wasm_charge_export.cjs /path/to/chematic_wasm.js \
  validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi /tmp/wasm-charge.json
gzip -dc benchmarks/2026-12-06-mol2-formal-charge/published-wasm-400.json.gz > /tmp/published-wasm-400.json
python scripts/validation/mol2_wasm_charge_compare.py /tmp/wasm-charge.json \
  /tmp/published-wasm-400.json /tmp/wasm-comparison.json
```
