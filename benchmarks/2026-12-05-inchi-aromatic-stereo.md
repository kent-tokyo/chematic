# Stereo-preserving aromatic InChI recovery

> This records the original #1569 scope. A later [hydrogen-count correction](2026-12-05-aromatic-odd-bond-hcount/README.md) recovers the fused tetrahedral case previously rejected here.

The [preceding recovery](2026-12-05-inchi-aromatic-recovery.md) rejects any directional bonds or atom stereo when ordinary Kekulization fails. This follow-up takes the sanitized model's Kekulé bond orders and applies them to the original graph with `apply_kekule`, which preserves atom indices, stereo-neighbor order, bond-direction side channels and stereo groups. The existing checks still require the same elements, isotopes, charges, explicit and implicit hydrogen counts, connectivity and non-aromatic bond orders. Explicit graph H, wildcards, unsupported atom stereo, allene stereo, atropisomers, enhanced stereo groups, unspecified bond stereo, and any failed normalization or graph check remain out of scope and retain the original error. Tetrahedral tags require recorded source neighbor order; single-bond directions may be retained. The source molecule is not mutated.

Rust tests check both E/Z forms of a selenium-containing molecule and an added tetrahedral center's two enantiomers against RDKit 2026.09.3 InChIs. They also verify the source atoms, bonds, stereo-neighbor order and bond directions remain unchanged. A separate tetrahedral stress input and its enantiomer remain rejected because the model changes an implicit hydrogen count; two other cases remain rejected because a non-aromatic bond changes. One valid E/Z stress input is recovered.

To check atom-order dependence, use the exact input set and Python procedure in `scripts/validation/rdkit_aromatic_stereo_permutations.py`: for each of four stereo structures, parse with RDKit sanitization disabled, preserve stereo while applying 24 seeded random atom permutations plus the identity order, and write a noncanonical SMILES. The 100 generated SMILES were distinct; RDKit's sanitized InChI matched its original reference for all 100. A baseline #1568 wheel refused all 100; the candidate returned the same reference InChI in all 100. These are variants of four exposed structures, not 100 independent molecules or a general stereochemistry proof. `?` on the tricoordinate selenium in two reference InChIs is undefined stereo, not a successfully assigned label.

## Paired source-wheel comparison

On macOS arm64 / CPython 3.12.13, the baseline source is #1568 commit `eb6fa1e5a`, and the candidate is that commit plus this patch. Release builds use `CARGO_PROFILE_RELEASE_LTO=false`. Wheel SHA-256: baseline `d51786927f6acf885b21c5dfc7a3ce0add8ed4c52ee87b968386b59f3ad087a8`; candidate `e917a8cb6f098e90bb0f4d9326a6722747cf7506868a7cf1015e3e025daa70bd`; pinned RDKit 2026.09.3 wheel `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`.

| Corpus | Inputs | RDKit InChI outputs | Exact baseline → candidate | chematic refusals on RDKit outputs baseline → candidate |
| --- | ---: | ---: | ---: | ---: |
| Local stress corpus | 4,072 | 3,859 | 3,842 → 3,843 | 4 → 3 |
| Checked-in browser corpus | 10,000 | 9,999 | 9,999 → 9,999 | 0 → 0 |

Only stress row 1598 changed, from a Kekulization error to the exact RDKit InChI with E/Z stereochemistry. All other returned values and errors were identical. The stress corpus is local (SHA-256 `879166ab5481cac805ecd2d77f37d628383ec124085b90e2ee1659d55ce76277`); the [checked-in corpus](../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi) SHA-256 is `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`. For corpus comparison run the parent script `scripts/validation/rdkit_inchi_boron_differential.py` in each wheel environment and compare results by index. The native InChI suite passed. These results do not prove general preservation of all stereochemistry, aromaticity or 3D behavior.
