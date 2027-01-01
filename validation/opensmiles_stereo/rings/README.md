# Ring closures and E/Z stereochemistry in SMILES

Reader comparison for the OpenSMILES discussion. Run on 2027-01-01 JST on Linux x86-64 with CPython 3.12 and OpenJDK 21. This is a reader test. It makes no claims about round trips or the overall quality of a toolkit.

Start with [the 96-row matrix](baseline/matrix.tsv). [The input table](cases.tsv) includes the reference structures. [The 576 observations](baseline/results.tsv) include the versions and rejection messages. Per-engine stderr logs use case identifiers in brackets. Time prefixes and trailing spaces have been removed from the logs.

## Observations

| Engine | Rule-based positive matches /54 | Consistent paired directions /16 | Ordinary invalid inputs rejected /10 | Conflicting paired directions /16 |
|---|---:|---:|---:|---|
| chematic 1.4.1 | 54 | 16 | 10 | 16 rejected |
| RDKit 2026.09.3 | 47 | 14 | 6 | 7 E, 7 Z, 2 syntax errors at %01 |
| Open Babel 3.2.1 | 54 | 16 | 4 | 16 unspecified with warnings |
| Indigo 1.49.0 | 52 | 16 | 8 | 16 rejected |
| CDK 2.14.1, strict off | 54 | 16 | 8 | 16 unspecified with warnings |
| CDK 2.14.1, strict on | 47 | 14 | 10 | 14 directional conflicts, 2 syntax errors at %01 |

On all 14 conflicts without a padded ring number, RDKit returned a configuration consistent with retaining the second mark alone. This is an observation about outputs. It does not establish the implementation strategy. Open Babel and CDK with strict mode off warned and returned unspecified stereo. The other three configurations rejected these inputs. The two remaining conflicts also contain %01 and therefore cannot isolate the direction policy in RDKit or strict CDK.

The valid numeric cases isolate a separate difference. RDKit and strict CDK rejected the nine otherwise consistent cases with %00 or %01. CDK with strict mode off accepted them with warnings. Indigo rejected ring number zero in both forms. No reader flipped an expected E to Z or vice versa on an accepted, consistent input.

## How to read the cases

The first eight strings follow [issue 14](https://github.com/opensmiles/OpenSMILES/issues/14) in order. The next eight follow [the PR 15 table](https://github.com/opensmiles/OpenSMILES/pull/15/files) at commit 249fe4ef31032badb75d494063b7f67c71739df3. Subsequent groups exercise exocyclic bonds next to N and O, dot-separated endpoints, mixed numeric spellings, two simultaneous closures, branch direction, unspecified stereo and ordinary ring syntax. The 96 distinct strings have no exact string overlap with the [126 cistrans.smi entries](https://github.com/nextmovesoftware/smilesreading/blob/master/4-stereosmiles/cistrans.smi) checked at blob c6fcb4ba835ae7db2eddc857940ed8e65e6ce12a. That comparison allows overlapping chemical structures.

* The rule group uses [OpenSMILES 1.0](https://github.com/opensmiles/OpenSMILES/blob/9240a2887158699503605bc838e1de9a9f7883f4/opensmiles.asciidoc), particularly Rings, Disconnected Structures, Cis/Trans configuration of Double Bonds and Nonstandard Forms. It contains 36 directional, two unspecified, 16 graph and ten invalid inputs. A reader can recover from invalid inputs. Acceptance alone does not establish whether it warned or how it recovered.
* The proposal group contains 16 consistent and 16 conflicting pairs. Section 3.4 leaves the directional case ambiguous. These labels use the interpretation discussed in PR 15. They do not imply an adopted requirement for error recovery.
* The path gives four zero-based atom positions in written order of appearance, listed along the chosen ligand–C=C–ligand path. Each ligand is the higher-priority one at its end for these structures. Orient every mark along the path, reversing the sign when traversed backwards. Equal normalized signs across the double bond give E, opposite signs give Z. Two marks on the same closure must agree after reorientation. For example, in issue14-06 the opening slash and closing backslash represent the same direction. In issue14-05 the two slashes disagree.
* U means unspecified. Graph checks compare ordered atom symbols and the unordered set of edges with bond orders. The graph check assumes the reader retains input atom order. Accepted invalid controls record only acceptance. A graph difference or an unresolved result is kept separate from a parser rejection.

## Reproduce

See the [setup and commands](../README.md#reproduce). The recorded results use the versions above. The optional reference check verifies the 18 E, Z and unspecified reference strings.

Each toolkit runs in a separate process. chematic uses from_smiles and cip_stereo. RDKit uses MolFromSmiles and selected stereo atoms. Open Babel uses OBStereoFacade and IsTrans/IsCis. Indigo uses reciprocal exactMatch with ALL against E, Z and unspecified references because a one-way check can match an unspecified query to either isomer. CDK uses SmilesParser and IDoubleBondStereochemistry. CDK and RDKit directions are adjusted to the selected ligands. The auxiliary check_refs.py checks reference connectivity and E/Z labels with RDKit, expanding %01 to 1 only in that auxiliary check. Every measured reader receives the unmodified input.
