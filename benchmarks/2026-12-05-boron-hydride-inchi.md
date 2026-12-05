# Kekulization of aromatic boron hydrides

A boron bearing a saturating hydrogen in a two-ring-bond environment was always required to take an additional aromatic double bond. This made the shared Kekulé matcher reject valid inputs such as `c1ccc2c(c1)[bH]c1ccccc12`; consequently standard InChI generation failed. For neutral two-ring-bond B with one explicit H, and anionic two-ring-bond B with two explicit H, the matcher now leaves the boron unmatched. Explicit graph H/D/T and bracket hydrogens are counted. Other boron environments retain the previous rule.

The regression tests cover the fused ring, four five-membered examples, graph H, deuterium, and `[bH2-]`; they compare exact reference InChI strings with RDKit 2026.09.3 and check that the incident aromatic bonds become single. A boron without a saturating hydrogen remains a match candidate. This is not a general claim about all organoboron structures.

## Paired source-wheel comparison

On macOS arm64 / CPython 3.12.13, compared local source wheels against RDKit 2026.09.3 on the same input rows. The baseline wheel was built from `bd19591f7` (its only Python identity-file difference from main `cd1ac7259` is 3D documentation; core, chem, CIP, perception, SMILES and InChI sources are identical). The candidate is `cd1ac7259` plus this patch. Both were release builds with `CARGO_PROFILE_RELEASE_LTO=false`. Wheel SHA-256: baseline `603cec63bc3d962e8cea983f7f0098d26ef6f84ff987b32d7b9b6767ac9242c4`; candidate `a577d7ff403dfce4ba0ead764bfc558202ae69cc16e79d79330db4984368322f`. RDKit wheel SHA-256 `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`.

| Corpus | Inputs | RDKit InChI outputs | Exact baseline → candidate | chematic refusals on RDKit outputs baseline → candidate |
| --- | ---: | ---: | ---: | ---: |
| Local stress corpus | 4,072 | 3,859 | 3,839 → 3,840 | 7 → 6 |
| Checked-in browser corpus | 10,000 | 9,999 | 9,999 → 9,999 | 0 → 0 |

The sole changed result was stress row 875, the fused `[bH]` case above: a Kekulé error became the exact RDKit InChI. The remaining inputs produced identical chematic results, including errors. The stress corpus is local and not included; its SHA-256 is `879166ab5481cac805ecd2d77f37d628383ec124085b90e2ee1659d55ce76277`. The [checked-in corpus](../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi) has SHA-256 `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`.

To reproduce, install each source wheel separately with the pinned RDKit wheel and NumPy, and run `python scripts/validation/rdkit_inchi_boron_differential.py CORPUS OUTPUT.json`; compare `actual` and `error` by index between outputs, and verify the RDKit reference values match between runs. The corpus comparison assesses standard InChI output, not every downstream use of Kekulization. The 34 core Kekulé tests and native InChI suite passed; additional tests are described in the pull request.
