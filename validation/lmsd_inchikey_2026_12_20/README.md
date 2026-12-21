# LMSD InChIKey comparison

The LMSD SDF ZIP downloaded from LIPID MAPS has SHA-256 `d95bba9ca112b326855747ec44bc3963be0c0c427a8159e2e492068e8b917065`, matching the 2026-12-20 dataset recorded by [dioxus](https://github.com/Adafede/dioxus/blob/fb661f7ee0b1b82ad79e19e8d71356bf7995699f/data/manifest.toml). LMSD data is attributed to LIPID MAPS, CC BY 4.0. The dataset itself is not included here.

Run `python scripts/validation/lmsd_inchikey_comparison.py LMSD.zip results.jsonl` with chematic 1.3.10 and RDKit 2025.09.3 installed. The script selects the 3,000 eligible records with the smallest SHA-256 of LM_ID, with LM_ID as the tie-breaker. `sample_ids.txt` records the resulting ordered IDs. Eligibility requires nonempty LM_ID, SMILES and INCHI_KEY fields. This is an independently selected sample; the 3,000 records used in the external report have not been identified.

This measurement used the published macOS arm64 CPython 3.13 wheel of chematic 1.3.10 and RDKit 2025.09.3. A local 1.3.10 build produced byte-identical per-row JSONL results. Every row parsed and produced all four keys. Results below are exact whole-key comparisons over 3,000 records.

| Generated key | Matches LMSD | Matches RDKit |
| --- | ---: | ---: |
| RDKit | 2,950 | 3,000 |
| chematic nonstandard | 0 | 0 |
| chematic standard | 2,952 | 2,998 |
| chematic standard RDKit SMILES model | 2,950 | 3,000 |

Of the 50 LMSD vs RDKit differences, 27 differ in the first key block and 23 share the first block but differ elsewhere. These counts identify the affected key blocks, not the underlying chemical causes. The two standard chematic vs RDKit mismatches are LMST03020628 and LMST03020616; for both, the graph-preserving chematic standard key equals LMSD and the RDKit SMILES model equals RDKit. Input processing differs, and additional structural analysis is required before assigning a cause. Rows including inputs, outputs and errors are produced in the requested JSONL output.

To investigate the 50 differences, run `python scripts/validation/lmsd_sdf_crosscheck.py LMSD.zip results.jsonl sdf-results.jsonl` with the same RDKit version. RDKit regenerated the LMSD key from the SDF structure in 44/50 cases. Six remained different: LMFA07040146, LMST03020616, LMPR0103700004, LMPR01070330, LMPR01070331 and LMPR01070891. All six share the first key block with LMSD. Comparing RDKit-generated SDF InChI against the LMSD INCHI field shows differences in the tetrahedral stereo layer (`/t`) for all six. Five contain an unspecified stereo center in one representation; LMFA07040146 loses the entire stereo layer in the RDKit SDF result. This identifies the differing InChI layer, but does not establish the origin of the difference.

For `CCO`, the published Python wheel and npm WASM package and the locally built CLI returned the standard key `LFQSCWFLJHTTHZ-UHFFFAOYSA-N`. The Rust `standard_inchi` integration test passed for ethanol and 16 other tests; one corpus test was ignored. These are functional smoke checks, not additional LMSD-wide cross-binding measurements.

A locally built Python wheel without `native-inchi` raised `RuntimeError` naming `native-inchi` for both `standard_inchi` and `standard_inchikey`. A local WASM nodejs build without `standard-inchi` raised errors naming `standard-inchi` for both standalone standard InChI functions, as exercised by `crates/chematic-wasm/tests/standard_inchi_disabled.test.mjs`.

Comparing the RDKit SMILES-derived InChI with the LMSD INCHI field, all 27 first-block differences also differ in formula, connectivity and hydrogen layers. Among the remaining 23, 17 differ only in the double-bond stereo layer (`/b`), three only in the tetrahedral stereo layer (`/t`), and three differ in combinations of stereo layers (`/b`, `/t`, `/m` or `/s`). These are output-layer classifications; the cause in the input structures has not been determined for each record.

## Follow-up: input structure and stereo differences

The expanded cross-check reports molecular formulas, non-isomeric canonical
graphs and both isomeric SMILES representations in JSONL. On the original 50
rows, 27 have different formulas and different non-isomeric graphs between
the LMSD SMILES field and SDF structure. All 27 SDF-derived keys match the LMSD
key. This is a disagreement between representations in the dataset, rather than
evidence that the SMILES-to-InChI conversion calculated the wrong key.

The other 23 have equal formulas and equal non-isomeric canonical graphs. For
16, the RDKit isomeric SMILES differ and the SDF-derived key matches LMSD. For
seven of these, the SMILES interpretation lacks one or more double-bond stereo
assignments present in the SDF interpretation; other cases require separate
stereo analysis. These comparisons do not prove which input is chemically correct.

Among the six SDF-derived keys that still differ from LMSD, LMFA07040146,
LMPR01070330, LMPR01070331 and LMPR01070891 have cumulene/allene structure
corresponding to the differing stereo layer. Three of their SMILES explicitly
declare axial stereo; LMPR01070891 does not. RDKit 2025.09.3 does not recover
the registered axial configuration in these cases. LMST03020616 instead has an
unspecified tetrahedral centre in the RDKit SDF output, while LMSD specifies it.
LMPR0103700004 has a different tetrahedral stereo assignment in the RDKit SMILES
and SDF interpretations, and the registered InChI leaves that centre unspecified.

LMST03020628 illustrates an additional serialization limitation: the SDF-derived
InChI reproduces LMSD, but its RDKit isomeric SMILES serializes identically to the
SMILES-field interpretation, whose InChI differs. Thus equal RDKit isomeric SMILES
are not proof of equal retained input stereo.

The measurements above describe released chematic 1.3.10. That version can silently
discard explicitly declared axial stereo in the graph-preserving standard API. The
first follow-up revision rejected such inputs rather than returning an identifier
that lost the declaration. The opt-in RDKit SMILES model has a separately
documented lossy projection.

Re-running the same 3,000 inputs with a locally built Python wheel containing
the guard produced errors for exactly LMFA07040146, LMPR01070330 and
LMPR01070331. All other fields and rows were identical to the released-wheel
results. Of the remaining 2,997 standard outputs, 2,952 match LMSD and 45 do
not. The separate RDKit SMILES model still produces the original 3,000 results.


## Full archive and allene references

Use the pinned ZIP above and RDKit 2025.09.3. Run the following with the
candidate wheel on the Python import path:

```sh
python scripts/validation/lmsd_inchikey_comparison.py LMSD.zip results.jsonl --all
python scripts/validation/lmsd_molfile_reference.py LMSD.zip raw-sdf.jsonl
python scripts/validation/lmsd_sdf_crosscheck.py LMSD.zip results.jsonl sdf-results.jsonl --include-chematic
```

The archive has 50,651 records. The SMILES comparison covers all 50,070
records with an ID, SMILES and registered key. The other 581 have no SMILES,
and 572 of those also have no registered key. Three eligible SMILES contain
polymer syntax such as `C{+n}` that both parsers reject.

| SMILES-based method | Matches registered key | Differs | Errors |
| --- | ---: | ---: | ---: |
| RDKit 2025.09.3 | 49,086 | 981 | 3 |
| chematic standard, previous error guard | 49,101 | 855 | 114 |
| chematic standard, allene support | 49,126 | 941 | 3 |
| chematic RDKit SMILES model | 49,086 | 981 | 3 |

The candidate changes exactly 111 standard results from errors to keys.
Of those, 25 reproduce the registration and 86 differ. The published 1.3.10
wheel lost the axial declaration for this subset and reproduced one registered
key. For example, LMFA01030774 and LMFA01030914 shared the same generated key
on 1.3.10. The candidate produces two distinct keys that both match registration. Comparing the baseline and candidate
JSONL files confirms that all other rows and result fields are
unchanged. The RDKit SMILES model matches RDKit on all 50,067 successful
outputs and, by design, can discard allene stereo.

The raw Molfile path calls the reference InChI library directly through
`rdinchi.MolBlockToInchi`. It reproduces 50,077 registered keys, including
nine records with no SMILES. Two regenerated keys differ, LMPK09000012 and
LMPK09000013. Their Molfiles distinguish spiro stereoisomers while their
registered keys omit stereo. Another two generate keys with no registered
key to compare. Of 570 errors, 415 Molfiles are empty and 155 have element
placeholders such as R or R#. These 570 records have no SMILES.

All 941 successful candidate SMILES outputs that differ from registration
match the registration when the original Molfile is passed directly to
the reference library. The SMILES-derived InChI formula differs in 508
of those 941 cases. Comparing candidate and raw-Molfile InChI layers shows
stereo-layer differences in the other 433, including 312 with only the
double-bond layer differing. This layer comparison identifies the differences
for triage. It does not adjudicate the correct structure for each row.

For the 111 declared-allene records, direct Molfile generation matches
registration in every case. Reversing only the allene tag in the source
SMILES reproduces the registration in 82 of the 86 differing cases; 79
of those 82 have a ring digit written immediately after the terminal atom
following the allene center. The ring-order reference below confirms that
moving the ring digit past a branch requires reversing the tag to preserve
the same geometry. These results establish a representation difference for
the 82 cases. They do not establish which source representation is chemically
correct or the original encoder's convention. The other four cases involve
additional or unspecified stereo in the source representations.

Two other records, LMST03020051 and LMST03020052, differ at a cyclic
sulfoxide sulfur. The raw Molfile and RDKit SMILES outputs agree for these
rows. In a smaller cyclic sulfoxide, RDKit's SMILES path yields opposite
parity when rewriting S=O as [S+]-[O-] with the same lexical stereo order,
while direct InChI from matched 3D coordinates gives the same key for both
forms. The allene candidate retained the sulfur handling for a separate
follow-up. Its other pre-existing chematic/RDKit differences are confined
to 18 sterol records where the chematic standard key matches the registered
key and raw Molfile key.

### Independent allene stereo references

Generate reference keys using `rdinchi.MolBlockToInchi` on 3D Molfiles with
no stereo tags. Place the terminal atoms at (0,0,-1) and (0,0,1), and the
central atom at the origin. Place the first terminal's ordered substituents
at (1,0,-1.6) and (-1,0,-1.6). Place the second terminal's ordered
substituents at (0,1,1.6) and (0,-1,1.6). An implicit hydrogen occupies
the unfilled position. Reflect across y=0 for the axial stereoisomer.

| First end, ordered | Second end, ordered | Positive-Y first ligand key | Reflected key |
| --- | --- | --- | --- |
| F, Cl | Br, I | ICJKEPTXAWKWBN-SFOWXEAESA-N | ICJKEPTXAWKWBN-PVQJCKRUSA-N |
| D, H | Br, I | AYWUVVLUZBNLLK-WXFRSGHQSA-N | AYWUVVLUZBNLLK-IMKSVOIDSA-N |
| methyl, H | Cl, H | ATIACLGGQZJTFO-GSVOUGTGSA-N | ATIACLGGQZJTFO-VKHMYHEASA-N |
| F, Cl | ring-closure C, next C in `FC(Cl)=C=C1COCCC1` | SNCMCJVDQVJEGL-BYPYZUCNSA-N | SNCMCJVDQVJEGL-SCSAIBSYSA-N |

For the ring fixture, traverse the ring from the next C to the closure C.
Place the remaining four atoms at (0,-1,2.7), (0,0,3.4), (0,1,2.7), and
(0,1,1.6) after the next C at (0,-1,1.6), with the last point belonging to
the closure C. The Rust test also covers reordered substituents, explicit and
implicit H, ring digit order, and the matching SMILES/Molfile for
LMFA07040146. A four-double-bond cumulene returned the same achiral key for
both 3D mirror images in the reference Molfile path. Declared axial stereo
on longer cumulenes therefore continues to produce an explicit error.


## Follow-up on the cyclic sulfoxide pair

LMST03020051 and LMST03020052 differ only in their declared sulfur configuration.
The graph-preserving SMILES path previously returned the registered keys in
reverse order. The original SDF molfiles, passed directly to reference InChI,
and Open Babel 3.2.1 on the original charged SMILES independently reproduce the
two registered keys. Both records start with the tagged sulfur. For this
charge-separated sulfoxide class, the reader now records its lone pair as a
virtual ligand before ring digits and branches at a component start, or after
the preceding atom elsewhere. The native adapter uses the sulfur index for that
virtual ligand. Canonical SMILES round-trips preserve both corrected keys.

| LMSD ID | Standard key after correction |
| --- | --- |
| LMST03020051 | WOGXXUYWQKFSGA-UGMXJWQDSA-N |
| LMST03020052 | WOGXXUYWQKFSGA-HBOBPDLOSA-N |

On the same 50,070 eligible records, standard results changed only for these
two IDs. Registration matches rose from 49,126 to 49,128, with 939 differences
and three parse errors. The nonstandard keys changed on four related rows
(LMST03020049 through LMST03020052), reflecting the stereo now recorded in the
parsed graph. The RDKit SMILES model results were identical. The fixed ChEMBL
and PubChem samples, 3,000 inputs each, remained byte-identical per row.
