# Explicitly unknown V2000 double-bond stereo

V2000 double-bond stereo code 3 means the configuration is explicitly unknown. Previously the V2000 reader used that information during its initial geometry analysis but did not retain it in the graph, and both 2D and 3D V2000 writers could omit the code. A later reader could then infer a specified E/Z isomer from an arbitrary conformer. The reader now stores the existing `bond_stereo_is_unspecified` marker and both V2000 writers emit code 3 for marked bonds. The existing V3000 writer can also carry the marker as `CFG=2`.

On macOS arm64 / CPython 3.12.13, the published chematic 1.2.13 wheel and a source-built candidate were compared with RDKit 2026.09.3 on the same 195 inputs used in [PR #1506](https://github.com/kent-tokyo/chematic/pull/1506): one charged fixture and 194 RDKit-generated 3D V2000 blocks from a 200-SMILES sample. Six sampled inputs were excluded; the source CTfile hashes were identical for all 195 across runs.

| SDF → hub → SDF comparison | Published wheel | Source candidate |
|---|---:|---:|
| Inputs evaluated / errors | 195 / 0 | 195 / 0 |
| Atom element/charge/isotope/hydrogen-count differences | 2 | 2 |
| Bond endpoint/type differences | 0 | 0 |
| RDKit isomeric SMILES differences | 17 | 2 |

The 15 corrected cases previously acquired specified double-bond geometry after their explicit unknown marker was omitted. No previously matching case became different. The remaining two are the separate hydrogen-count issue addressed in PR #1506; this branch does not contain that fix. RDKit independently read the small unknown and specified alkene fixtures as `STEREOANY` and `STEREOE` respectively both before and after conversion. The [baseline](2026-12-04-v2000-unknown-stereo/baseline.json) and [candidate](2026-12-04-v2000-unknown-stereo/candidate.json) records include per-case input hashes and source/output isomeric SMILES.

The published wheel SHA-256 was `4dbde8f3b9e2f55548ca6e6fa081022b0ecc97b698ec61ec75593d2d9d570ab6` and the candidate wheel SHA-256 was `5a8560ae4eff8088636cb379c68270b70454bea73c5a2cfff01da83be3915302`; the candidate is a local source build, not a release. The fixed sample and molecule-specific comparisons do not prove general stereo preservation or handle all CTfile unknown-stereo encodings. The comparison script and corpus protocol are in [PR #1506](https://github.com/kent-tokyo/chematic/pull/1506).

## Combined with the 3D valence fix

An isolated checkout combined the implementations from PR #1506 (`54303e95f`) and this PR (`ffe14d6e1`). The local wheel SHA-256 was `7182c8c62d192318663bc6b8bbd99681f829268b25a1164496b7f0891fb101e2`. All 195 source CTfile hashes matched the baseline inputs. The combined wheel had zero conversion errors and zero atom-field, bond endpoint/type or RDKit isomeric-SMILES differences on this fixed set; the 17 baseline SMILES differences were all resolved. The six sample exclusions were unchanged. [Per-case combined results](2026-12-04-v2000-unknown-stereo/combined-candidate.json) record the measurements.

`cargo test -p chematic-mol` passed on the combined checkout (1,055 library tests plus integration/doc tests), as did the five Python hub tests against the combined wheel. This integration run did not include the separate SDF source-retention PR and does not establish behavior outside the measured paths or corpus.
