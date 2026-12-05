# Explicit single bonds beside aromatic nitrogen

The core Kekulé matcher treated every neutral aromatic N/P with a non-aromatic heavy-atom bond as a lone-pair donor. For `c1cc-ncc1`, however, N has only two heavy neighbors and the explicit single bond connects it to another aromatic ring atom; it is not an additional substituent. Treating N as a donor prevented a valid matching, so native standard InChI failed. The same pattern occurred in two stress-corpus molecules.

A two-heavy-neighbor N/P with a single bond to another aromatic atom now remains a match candidate. Three-heavy-neighbor substituted donor atoms, non-aromatic multiple bonds, and single bonds to non-aromatic substituents retain the previous rule. Regression tests check exact pinned RDKit InChIs for explicit-single pyridine and phosphinine spellings, both stress inputs, pyridine, N-methyl and N-phenyl pyrrole, caffeine, `[nH]`, and charged nitrogen controls. Separate structural checks exercise the boundary of the rule. This is a core Kekulization change; the sampled InChI comparison does not establish behavior for every consumer or every nitrogen chemistry.

## Same-source wheel comparison

On macOS arm64 / CPython 3.12.13, a local baseline wheel built from `bd19591f7` and a candidate built from main `cd1ac7259` plus this patch were compared against RDKit 2026.09.3. The baseline's only Python identity-file difference from main is 3D documentation; core, chem, CIP, perception, SMILES and InChI sources are identical. Both were release builds with `CARGO_PROFILE_RELEASE_LTO=false`. Baseline and candidate SHA-256: `603cec63bc3d962e8cea983f7f0098d26ef6f84ff987b32d7b9b6767ac9242c4`, `42960353a5d23c901d37b03bbf08505f0cac0eec563e22c83e4868aa797d5782`; RDKit wheel `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`.

| Corpus | Rows | RDKit InChI outputs | Exact baseline → candidate | chematic refusals on RDKit outputs baseline → candidate |
| --- | ---: | ---: | ---: | ---: |
| Generated six-membered rings | 4,368 | 4,368 | 480 → 4,368 | 1,944 → 0 |
| Local stress corpus | 4,072 | 3,859 | 3,839 → 3,841 | 7 → 5 |
| Checked-in browser corpus | 10,000 | 9,999 | 9,999 → 9,999 | 0 → 0 |

Generated rows are all C/N/P six-membered ring spellings with at least one N/P and one explicit single bond in each possible ring position. RDKit canonical SMILES and InChI each collapse them to 91 distinct outputs: the 4,368 rows are not independent compounds and include unusual structures. Of 3,888 changed rows, 1,944 changed from refusal and 1,944 from a different InChI to the RDKit result; there were no new disagreements in this generated set. In the stress set only rows 2123 and 2651 changed, both from refusal to the exact reference; the 10k outputs and errors were unchanged.

Reproduce the generated set with `python scripts/validation/generate_aromatic_nitrogen_rings.py /tmp/rings.smi` (SHA-256 `49fdcfea9474b488e59424cb9fda82c37e27b018b0777749f7485794b9d4fd52`). In each wheel environment run `python scripts/validation/rdkit_inchi_aromatic_nitrogen_differential.py CORPUS OUTPUT.json`, then compare `actual` and `error` by index while verifying RDKit references match. The local stress corpus is not included (SHA-256 `879166ab5481cac805ecd2d77f37d628383ec124085b90e2ee1659d55ce76277`); the [checked-in corpus](../../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi) SHA-256 is `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`. The 34 core Kekulization tests, native InChI suite, 467 SMILES library tests and three targeted Python wheel checks passed. These findings are bounded to one host and these corpora.
