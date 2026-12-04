# Trivalent nitrogen CIP and SMILES round trips

The published 1.2.13 Python wheel reads `Cn1cc(C2=NC[C@@]3(C[N@@]4CC[C@@H]3C4)O2)c2ccccc21` directly with accurate CIP label R at atom 9; RDKit 2026.09.3 assigns S. Atom 9 is a tagged neutral three-coordinate N with three non-hydrogen ligands. The earlier ETKDG investigation also found that chematic's random SMILES could serialize this center with the opposite RDKit interpretation. The fix accounts for the reader's single-ring-closure parity convention for this class, preserves the convention while permuting/writing ordinary and canonical SMILES, and normalizes the stored tag before graph edits discard ring-closure provenance. It changes some accurate CIP labels and SMILES output; see the [migration guide](../../docs/reference/pharmacophore-cip-migration.md). It does not add three-coordinate nitrogen 3D stereo verification or claim a physical inversion barrier.

Measurements use the published chematic 1.2.13 wheel and a local source candidate, RDKit 2026.09.3, NumPy, and CPython 3.12.13 on macOS arm64. The published wheel SHA-256 is `4dbde8f3b9e2f55548ca6e6fa081022b0ecc97b698ec61ec75593d2d9d570ab6`; the candidate wheel is `d00f5baef88c075a915e764473534f19da3fc267ad14cb21e760e19109c33d98`. The RDKit wheel is `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`. The candidate is not published.

## Bridgehead enantiomers and output spellings

[`bridgehead_nitrogen_roundtrip.py`](../../scripts/validation/bridgehead_nitrogen_roundtrip.py) creates 64 atom-mapped RDKit randomized SMILES for each of the two N configurations of the same molecular graph. For every source it compares chematic's N CIP label to RDKit, then checks RDKit's N label after chematic canonical SMILES and 16 random SMILES outputs. These are 128 spellings of two enantiomers, not 128 independent structures.

| Measure | Published | Candidate |
| --- | ---: | ---: |
| Sources / errors | 128 / 0 | 128 / 0 |
| N CIP mismatches | 66 | 0 |
| Writer outputs / errors | 2,176 / 0 | 2,176 / 0 |
| Writer N CIP mismatches | 532 | 0 |

[Published per-case records](published-roundtrip.json.gz) and [candidate records](candidate-roundtrip.json.gz) include all source and output strings. A separate 64-spelling fixture has SHA-256 `26f1da6a5127c26f4b88184b8b33acb3efb26dd95e38153ab9f2f11db4a4c8a7`; Rust tests compare its N labels to RDKit before and after adding/removing H. Additional tests verify accurate labels survive unrelated bond/atom edits and the RDKit-compatible conversion. N centers with an explicit hydrogen ligand are excluded from this correction; two bracket-H examples preserve their pre-existing labels through H expansion and removal.

## Pinned 10,000-row corpus

[`rdkit_raw_cip_differential.py`](../../scripts/validation/rdkit_raw_cip_differential.py) checks direct `from_smiles` and `rdkit_parsed()` routes against RDKit atom CIP labels, excluding double-bond labels. Each processed all 10,000 rows without an error; 1,311 molecules have an atom label on at least one side.

| Route | Published differing molecules | Candidate differing molecules |
| --- | ---: | ---: |
| Direct `from_smiles` | 1 | 0 |
| `rdkit_parsed()` | 0 | 0 |

Only direct-read row 2960 changed between wheels (N R→S); no `rdkit_parsed()` labels changed. The earlier published 1,687-molecule result includes double-bond labels and uses `rdkit_parsed()`, so it has a different denominator and does not contradict the direct-read mismatch. [Published rows](published-raw.json.gz) and [candidate rows](candidate-raw.json.gz) retain every input and result.

[`rdkit_cip_writer_roundtrip.py`](../../scripts/validation/rdkit_cip_writer_roundtrip.py) checks all 10,000 source molecules by mapping RDKit atom CIP labels through `smiles_with_atom_order()` and re-reading in RDKit. It checks mapped atomic numbers and undirected connectivity, but does not prove preservation of every molecular property. Both wheels processed all rows without errors or atom-label mismatches; canonical strings did not change in this corpus. [Published rows](published-canonical.json.gz) and [candidate rows](candidate-canonical.json.gz) retain mappings, strings and labels.

Run each script separately against each extracted wheel with the same RDKit and NumPy environment and `--output result.json`. Corpus and script hashes are recorded in the data. These are fixed, previously used data and one host; they do not prove universal stereo correctness or cross-platform behavior.
